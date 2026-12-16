//! `monte-carlo`: a Monte Carlo dispersion run about one load (a fixed number of shots, or
//! `--adaptive` batches until the hit probability is known well enough) and its `--wez`
//! hit-probability sweep, for the installed CLI and the browser terminal alike.
//!
//! Moved here from the CLI binary unchanged (0.53.0), so both surfaces fly the same shots with
//! the same defaults, draw the same numbers from the same `--seed`, and print the same bytes.
//! Up to 0.52.0 the browser terminal ran a Monte Carlo of its own: a 10 fps (3 m/s) velocity
//! spread and a 2 mph (0.5 m/s) wind spread where the CLI's are 1, a fixed 0.001 rad azimuth
//! spread where the CLI's is half the angle spread, no `--seed`, wind, target or CEP, and a
//! plain-text summary of its own.
//!
//! The caller parses the flags (the CLI with clap; the browser terminal by hand, refusing what
//! clap refuses in clap's words, [`super::usage`]), loads a drag table if it has one, checks
//! `--cd-scale` against it, says [`monte_carlo_sight_height_note`] when it applies, and hands
//! the rest to [`monte_carlo`]. What the CLI writes to stderr comes back through `note`, in the
//! order the CLI writes it; what it writes to stdout comes back as the `Ok` text.

use super::boxes::SummaryBox;
use super::{
    monte_carlo_dispersion_footnote, monte_carlo_dispersion_rows, monte_carlo_zero_angle_deg,
    resolve_wind_reference, UnitConverter, MONTE_CARLO_LEVEL_SIGHT_HEIGHT_NOTE,
};
use crate::atmosphere::RelativeHumidity;
use crate::cli_api::{
    run_monte_carlo_adaptive_seeded, run_monte_carlo_with_station_presence, AdaptiveMcReportV1,
    BallisticInputs, BcReferenceStandard, McConvergence, McStopReason, MonteCarloParams,
    UnitSystem, WindConditions, BC_REFERENCE_STANDARD_INERT_WARNING, DEFAULT_HIT_RADIUS_M,
};
use crate::drag::DragTable;
use crate::wez::{compute_wez_with_sight_height, parse_target_size, WezResult, WezRow};
use crate::wind::{ParsedWindDirection, WindReference};
use crate::{ConfidenceLevel, DragModel};
use serde::Serialize;
use std::error::Error;

/// The bore's height above the ground in every `monte-carlo` shot, metres (MBA-967): each
/// shot stops at a realistic ground impact rather than flying to the integrator's range cap.
pub const MONTE_CARLO_BORE_HEIGHT_M: f64 = 1.5;

/// `--adaptive`'s `--min-samples` when not given: [`McConvergence::default`]'s, the legacy
/// fixed-count run's own 1,000 shots as the floor.
pub const DEFAULT_MC_MIN_SAMPLES: u64 = 1_000;

/// `--adaptive`'s `--max-samples` when not given: [`McConvergence::default`]'s.
pub const DEFAULT_MC_MAX_SAMPLES: u64 = 100_000;

/// [`HitProbabilityCi::method`]'s only value on the fixed-count path: the classic fixed-`n`
/// Wilson score interval (MBA-1352), as opposed to `--adaptive`'s anytime-valid confidence
/// sequence (`AdaptiveMcReportV1::method`, a different string entirely -- the two must never
/// be confused, since only one of them is still valid after optional stopping).
const MC_FIXED_COUNT_CI_METHOD: &str = "wilson_fixed_n";

/// `monte-carlo -o`: what the run prints.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MonteCarloFormat {
    /// `summary` (the default): the summary box, or the `--wez` table, in `--units`.
    Summary,
    /// `json` (also `full`): the whole report as pretty JSON, SI whatever `--units`.
    Json,
    /// `statistics`: CSV, SI whatever `--units` (the `--wez` sweep's ranges in `--units`).
    Statistics,
}

impl MonteCarloFormat {
    /// The format a `-o` value names, in any case, as the CLI reads it (`full` is `json`'s
    /// older name), or `None`.
    pub fn parse(value: &str) -> Option<Self> {
        match value.to_ascii_lowercase().as_str() {
            "summary" => Some(Self::Summary),
            "json" | "full" => Some(Self::Json),
            "statistics" => Some(Self::Statistics),
            _ => None,
        }
    }
}

/// The `--wez` sweep's own flags, in the run's display units.
#[derive(Debug, Clone, PartialEq)]
pub struct MonteCarloWez {
    /// `--target-size`, as typed (`18x30`, `circle:24`); required.
    pub target_size: Option<String>,
    /// `--wind-call-error`, mph / m/s.
    pub wind_call_error: f64,
    /// `--wez-start`, yd / m.
    pub start: f64,
    /// `--wez-end`, yd / m, inclusive.
    pub end: f64,
    /// `--wez-step`, yd / m.
    pub step: f64,
}

impl Default for MonteCarloWez {
    /// The CLI's defaults: no target size, no wind-call error, 200 to 1000 by 100.
    fn default() -> Self {
        Self {
            target_size: None,
            wind_call_error: 0.0,
            start: 200.0,
            end: 1000.0,
            step: 100.0,
        }
    }
}

/// `--adaptive`'s own flags.
///
/// `min_samples` and `max_samples` stay `Option` so the refusal of an out-of-order pair can
/// say which side is a default the user never typed.
#[derive(Debug, Clone, PartialEq)]
pub struct MonteCarloAdaptive {
    /// `--target-ci-half-width`, probability units.
    pub target_half_width: f64,
    /// `--min-samples` ([`DEFAULT_MC_MIN_SAMPLES`] when not given).
    pub min_samples: Option<u64>,
    /// `--max-samples` ([`DEFAULT_MC_MAX_SAMPLES`] when not given).
    pub max_samples: Option<u64>,
    /// `--mc-batch-size`.
    pub batch_size: u64,
}

impl Default for MonteCarloAdaptive {
    /// The CLI's defaults: a 0.02 half-width, in batches of 500.
    fn default() -> Self {
        Self {
            target_half_width: 0.02,
            min_samples: None,
            max_samples: None,
            batch_size: 500,
        }
    }
}

/// Which run `monte-carlo` makes.
#[derive(Debug, Clone, PartialEq)]
pub enum MonteCarloMode {
    /// `--num-sims` shots (the default).
    Fixed,
    /// `--wez`: hit probability against `--target-size` at each range of a sweep.
    Wez(MonteCarloWez),
    /// `--adaptive`: batches of shots until the hit probability's interval is narrow enough.
    Adaptive(MonteCarloAdaptive),
}

/// Everything `monte-carlo` flies and prints, in the run's display units (fps / m/s, grains /
/// grams, inches / mm, yards / metres, mph / m/s, degrees), resolved by the surface that read
/// the flags. [`MonteCarloRequest::new`] fills in the CLI's defaults.
#[derive(Debug, Clone)]
pub struct MonteCarloRequest {
    /// `-v`, the mean muzzle velocity.
    pub velocity: f64,
    /// `-a`, the bore angle in degrees, held level by default.
    pub angle: f64,
    /// `--auto-zero`: zero at this range first; overrides `angle`.
    pub auto_zero: Option<f64>,
    /// `-b`.
    pub bc: f64,
    /// `--drag-model`, the model `bc` is referenced to.
    pub drag_model: DragModel,
    /// `--bc-reference`.
    pub bc_reference: BcReferenceStandard,
    /// `-m`.
    pub mass: f64,
    /// `-d`.
    pub diameter: f64,
    /// `-n`: shots, or shots per range step under `--wez`.
    pub num_sims: usize,
    /// `--velocity-std`.
    pub velocity_std: f64,
    /// `--angle-std`, degrees.
    pub angle_std: f64,
    /// `--bc-std`.
    pub bc_std: f64,
    /// `--wind-std`.
    pub wind_std: f64,
    /// `--wind-direction-std`, degrees.
    pub wind_direction_std: f64,
    /// `--wind-speed`.
    pub wind_speed: f64,
    /// `--wind-direction`, as parsed (degrees, and whether it was a clock position).
    pub wind_direction: ParsedWindDirection,
    /// `--wind-ref`.
    pub wind_reference: WindReference,
    /// `--shot-direction`, a compass bearing in degrees.
    pub shot_direction: Option<f64>,
    /// `--wind-vertical`, positive up.
    pub wind_vertical: f64,
    /// `--humidity`, percent, already held to the one humidity rule: a sensor reading within
    /// 5 points outside 0-100 is the end it reads as, and one farther out was refused.
    pub humidity: f64,
    /// `--target-distance`; `None` puts the target plane at the unperturbed shot's ground
    /// impact.
    pub target_distance: Option<f64>,
    /// `--target-radius`; `None` is [`DEFAULT_HIT_RADIUS_M`].
    pub target_radius: Option<f64>,
    /// The drag table every shot flies in place of `drag_model` and `bc`, if any.
    pub custom_drag_table: Option<DragTable>,
    /// `--cd-scale` on that table, 1.0 when not given.
    pub cd_scale: f64,
    /// `--cant`, degrees.
    pub cant: f64,
    /// `--sight-offset`, inches / mm, positive right.
    pub sight_offset: Option<f64>,
    /// `--sight-height`, inches / mm; `None` is every command's 2 in / 50 mm.
    pub sight_height: Option<f64>,
    /// `--wez`, `--adaptive` or neither.
    pub mode: MonteCarloMode,
    /// `--confidence` of the hit probability's interval.
    pub confidence: Option<ConfidenceLevel>,
    /// `--seed`; `None` draws fresh randomness.
    pub seed: Option<u64>,
    /// `-o`.
    pub format: MonteCarloFormat,
}

impl MonteCarloRequest {
    /// The load given (`-v`, `-b`, `-m`, `-d`) with every other flag at the CLI's default.
    pub fn new(velocity: f64, bc: f64, mass: f64, diameter: f64) -> Self {
        Self {
            velocity,
            angle: 0.0,
            auto_zero: None,
            bc,
            drag_model: DragModel::G1,
            bc_reference: BcReferenceStandard::Icao,
            mass,
            diameter,
            num_sims: 1000,
            velocity_std: 1.0,
            angle_std: 0.1,
            bc_std: 0.01,
            wind_std: 1.0,
            wind_direction_std: 0.0,
            wind_speed: 0.0,
            wind_direction: ParsedWindDirection {
                degrees: 0.0,
                was_clock: false,
            },
            wind_reference: WindReference::Shooter,
            shot_direction: None,
            wind_vertical: 0.0,
            humidity: crate::atmosphere::DEFAULT_HUMIDITY_PERCENT,
            target_distance: None,
            target_radius: None,
            custom_drag_table: None,
            cd_scale: 1.0,
            cant: 0.0,
            sight_offset: None,
            sight_height: None,
            mode: MonteCarloMode::Fixed,
            confidence: None,
            seed: None,
            format: MonteCarloFormat::Summary,
        }
    }
}

/// [`MONTE_CARLO_LEVEL_SIGHT_HEIGHT_NOTE`] when it applies, which both surfaces say before
/// anything else: a sight height was typed (`typed`) for a level shot (`cant` 0) with no
/// `--wez` and no `--auto-zero`, where it cannot move the answer.
pub fn monte_carlo_sight_height_note(
    typed: bool,
    cant: f64,
    wez: bool,
    auto_zero: bool,
) -> Option<&'static str> {
    (typed && cant == 0.0 && !wez && !auto_zero).then_some(MONTE_CARLO_LEVEL_SIGHT_HEIGHT_NOTE)
}

/// `--confidence`'s value: 90, 95 or 99, or why not (the CLI's parser names the flag and the
/// value in front of the reason).
pub fn parse_confidence_level(s: &str) -> Result<ConfidenceLevel, String> {
    match s {
        "90" => Ok(ConfidenceLevel::P90),
        "95" => Ok(ConfidenceLevel::P95),
        "99" => Ok(ConfidenceLevel::P99),
        _ => Err(format!("confidence level '{s}' must be one of: 90, 95, 99")),
    }
}

/// `--target-ci-half-width`'s value: finite and greater than zero, the rule
/// [`McConvergence::validate`] holds the field it feeds to, checked when the flag is read so a
/// bad value names `--target-ci-half-width` (MBA-1352) rather than the library's
/// `McConvergence.target_half_width`.
pub fn parse_positive_half_width(s: &str) -> Result<f64, String> {
    let v: f64 = s
        .parse()
        .map_err(|_| format!("half-width '{s}' is not a valid number"))?;
    if !v.is_finite() || v <= 0.0 {
        return Err(format!(
            "half-width '{s}' must be a finite value greater than zero (probability units, e.g. 0.02 = +-2 percentage points)"
        ));
    }
    Ok(v)
}

/// `monte-carlo`: the run `request` asks for, in `units`. Returns what the CLI prints to
/// stdout; each line it writes to stderr goes to `note` first, in its order. An `Err` is the
/// refusal or failure the CLI reports after its `Error: `.
///
/// The caller has already said [`monte_carlo_sight_height_note`] and the `--cd-scale` range
/// warning, and refused a non-finite sight height and a `--cd-scale` without a drag table.
pub fn monte_carlo(
    request: MonteCarloRequest,
    units: UnitSystem,
    note: &mut dyn FnMut(&str),
) -> Result<String, Box<dyn Error>> {
    let MonteCarloRequest {
        velocity,
        angle,
        auto_zero,
        bc,
        drag_model,
        bc_reference,
        mass,
        diameter,
        num_sims,
        velocity_std,
        angle_std,
        bc_std,
        wind_std,
        wind_direction_std,
        wind_speed,
        wind_direction,
        wind_reference,
        shot_direction,
        wind_vertical,
        humidity,
        target_distance,
        target_radius,
        custom_drag_table,
        cd_scale,
        cant,
        sight_offset,
        sight_height,
        mode,
        confidence,
        seed,
        format,
    } = request;
    // MBA-1396: lateral sight-mount offset (inches imperial / mm metric -> meters).
    let sight_offset_lateral_m = sight_offset
        .map(|v| super::sight_offset_display_to_metric(v, units))
        .unwrap_or(0.0);
    // Every command's 2 in / 50 mm when omitted.
    let sight_height_m = UnitConverter::sight_height_to_metric(
        sight_height.unwrap_or_else(|| super::default_sight_height(units)),
        units,
    );
    // Convert inputs to metric (MBA-716)
    let velocity_metric = UnitConverter::velocity_to_metric(velocity, units);
    let mass_metric = UnitConverter::mass_to_metric(mass, units);
    let diameter_metric = UnitConverter::diameter_to_metric(diameter, units);
    let velocity_std_metric = UnitConverter::velocity_to_metric(velocity_std, units);
    let wind_std_metric = UnitConverter::wind_to_metric(wind_std, units);
    let wind_speed_metric = UnitConverter::wind_to_metric(wind_speed, units);
    let wind_vertical_metric = UnitConverter::wind_to_metric(wind_vertical, units);
    let target_distance_metric =
        target_distance.map(|d| UnitConverter::distance_to_metric(d, units));
    // Hit-zone radius in meters: default 0.3 m, or the user's --target-radius (in the
    // selected unit). MBA-971.
    let target_radius_metric = target_radius
        .map(|r| UnitConverter::distance_to_metric(r, units))
        .unwrap_or(DEFAULT_HIT_RADIUS_M);

    // MBA-1368: a compass bearing becomes shooter-relative HERE — before
    // MonteCarloParams is built and therefore before ANY dispersion sampling
    // (the direction sigma disperses around the converted base). Shooter mode
    // passes the entered degrees through untouched (bit-identical).
    let wind_direction_relative_deg = resolve_wind_reference(
        wind_reference,
        wind_direction.degrees,
        wind_direction.was_clock,
        shot_direction,
    )?;

    // MBA-1365: --bc-reference army-standard-metro has no effect once a custom
    // drag table replaces the BC-based retardation model entirely.
    if custom_drag_table.is_some() && matches!(bc_reference, BcReferenceStandard::ArmyStandardMetro)
    {
        note(BC_REFERENCE_STANDARD_INERT_WARNING);
    }

    // --auto-zero: the bore angle every path below disperses about, zeroed on the
    // command's own unperturbed shot (its 1.5 m bore, sight height, load, wind and
    // sea-level air), as trajectory --auto-zero zeroes.
    let angle = match auto_zero {
        Some(range) => {
            let unperturbed = BallisticInputs {
                muzzle_velocity: velocity_metric,
                bc_value: bc,
                bc_type: drag_model,
                bc_reference_standard: bc_reference,
                bullet_mass: mass_metric,
                bullet_diameter: diameter_metric,
                muzzle_height: MONTE_CARLO_BORE_HEIGHT_M,
                ground_threshold: 0.0,
                custom_drag_table: custom_drag_table.clone(),
                cd_scale,
                sight_offset_lateral_m,
                sight_height: sight_height_m,
                humidity_percent: humidity,
                ..Default::default()
            };
            let wind = WindConditions {
                speed: wind_speed_metric,
                direction: wind_direction_relative_deg.to_radians(),
                vertical_speed: wind_vertical_metric,
            };
            monte_carlo_zero_angle_deg(
                &unperturbed,
                &wind,
                UnitConverter::distance_to_metric(range, units),
            )
            .map_err(|e| {
                format!(
                    "--auto-zero {range}: {}",
                    e.in_terminal_words(units, "--temperature")
                )
            })?
        }
        None => angle,
    };

    let reporting = MonteCarloReporting {
        units,
        zeroed: auto_zero.is_some(),
    };
    let flight = MonteCarloFlight {
        velocity: velocity_metric,
        angle,
        bc,
        drag_model,
        bc_reference_standard: bc_reference,
        mass: mass_metric,
        diameter: diameter_metric,
        velocity_std: velocity_std_metric,
        angle_std,
        bc_std,
        wind_std: wind_std_metric,
        wind_direction_std,
        wind_speed: wind_speed_metric,
        wind_direction: wind_direction_relative_deg,
        wind_vertical: wind_vertical_metric,
        custom_drag_table,
        cd_scale,
        cant,
        sight_offset_lateral_m,
        sight_height_m,
        humidity,
    };

    match mode {
        MonteCarloMode::Wez(wez) => {
            // MBA-1317: WEZ (Weapon Employment Zone) sweep mode.
            // MBA-1352 review I2: --confidence/--seed are genuine no-ops here (the sweep's
            // per-row p_hit carries no interval at all, and the sweep seeds itself internally)
            // -- disclosed rather than silent, since an unseeded WEZ run is itself reproducible
            // run-to-run (compute_wez_with_sight_height has no per-call randomness of its own to
            // seed), which would otherwise make --seed look honored when tested the obvious
            // way. The run still succeeds unchanged.
            if confidence.is_some() {
                note(
                    "note: --confidence has no effect with --wez (the sweep reports a bare hit probability, no confidence interval)",
                );
            }
            if seed.is_some() {
                note(
                    "note: --seed has no effect with --wez (the sweep seeds itself internally with a fixed per-range-step seed, not --seed)",
                );
            }
            run_wez(flight, num_sims, wez, format, units)
        }
        MonteCarloMode::Adaptive(adaptive) => run_adaptive(
            flight,
            target_distance_metric,
            target_radius_metric,
            adaptive,
            confidence,
            seed,
            format,
            reporting,
            note,
        ),
        MonteCarloMode::Fixed => run_fixed(
            flight,
            num_sims,
            target_distance_metric,
            target_radius_metric,
            seed,
            confidence.unwrap_or(ConfidenceLevel::P95),
            format,
            reporting,
            note,
        ),
    }
}

/// The shot every path disperses about, SI: metres, m/s, kg, degrees for the angles and the
/// wind direction (already shooter-relative), percent for the humidity.
struct MonteCarloFlight {
    velocity: f64,
    angle: f64,
    bc: f64,
    drag_model: DragModel,
    bc_reference_standard: BcReferenceStandard,
    mass: f64,
    diameter: f64,
    velocity_std: f64,
    angle_std: f64,
    bc_std: f64,
    wind_std: f64,
    wind_direction_std: f64,
    wind_speed: f64,
    wind_direction: f64,
    wind_vertical: f64,
    custom_drag_table: Option<DragTable>,
    cd_scale: f64,
    cant: f64,
    /// MBA-1396: lateral sight-mount offset, METERS (positive = sight right of bore).
    /// monte-carlo solves no zero, so only the physical initial displacement applies.
    sight_offset_lateral_m: f64,
    sight_height_m: f64,
    humidity: f64,
}

impl MonteCarloFlight {
    /// The base inputs each sample perturbs. MBA-967: the standard 1.5 m bore height over the
    /// ground, so each simulation stops at a realistic ground impact instead of flying to the
    /// integrator's range cap. The drag table rides here so the deck applies to every
    /// simulated shot (MBA-1285), and so does `bc_reference_standard` (MBA-1365): the ASM->ICAO
    /// conversion is inherited by every simulation with no separate code path.
    fn base_inputs(&self) -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: self.velocity,
            muzzle_angle: self.angle.to_radians(),
            bc_value: self.bc,
            bc_type: self.drag_model,
            bc_reference_standard: self.bc_reference_standard,
            bullet_mass: self.mass,
            bullet_diameter: self.diameter,
            muzzle_height: MONTE_CARLO_BORE_HEIGHT_M,
            ground_threshold: 0.0,
            custom_drag_table: self.custom_drag_table.clone(),
            cd_scale: self.cd_scale,
            cant_angle: self.cant.to_radians(),
            sight_offset_lateral_m: self.sight_offset_lateral_m,
            sight_height: self.sight_height_m,
            // The Monte Carlo sampler builds every trial's atmosphere from these inputs.
            humidity_percent: self.humidity,
            ..Default::default()
        }
    }

    fn base_wind(&self) -> WindConditions {
        WindConditions {
            speed: self.wind_speed,
            direction: self.wind_direction.to_radians(),
            vertical_speed: self.wind_vertical,
        }
    }
}

/// How `monte-carlo` reports: the summary's `--units`, and whether `--auto-zero` set the angle.
#[derive(Debug, Clone, Copy)]
struct MonteCarloReporting {
    units: UnitSystem,
    zeroed: bool,
}

/// The share of shots that must fall short of `--target-distance` before `monte-carlo` says why
/// on stderr: more than half, which is "most shots fall short" (the 0.53.0 changelog's words;
/// the code printed the note at any shortfall, 0.9 % included). A smaller shortfall is a few
/// shots striking the ground early, and the summary already prints it as its Target Shortfall
/// line; only when most shots fall short is the missing zero the thing to say.
pub const MONTE_CARLO_SHORTFALL_NOTE_ABOVE: f64 = 0.5;

/// What `monte-carlo` says on stderr when most shots fall short of `--target-distance` (more
/// than [`MONTE_CARLO_SHORTFALL_NOTE_ABOVE`]) and no zero was solved: `shortfall` is the
/// fraction that fell short, `angle_deg` the bore angle held. Distances are in the run's
/// `units`, the bore height included (1.5 m is 4.9 ft in an imperial run).
fn monte_carlo_shortfall_note(
    shortfall: f64,
    angle_deg: f64,
    target_distance_m: f64,
    units: UnitSystem,
) -> Option<String> {
    let target = UnitConverter::distance_from_metric(target_distance_m, units);
    let target = if (target - target.round()).abs() < 1e-6 {
        format!("{target:.0}")
    } else {
        format!("{target:.1}")
    };
    let bore_height = match units {
        UnitSystem::Imperial => format!(
            "{:.1} ft",
            MONTE_CARLO_BORE_HEIGHT_M * crate::constants::FEET_PER_METER
        ),
        UnitSystem::Metric => format!("{MONTE_CARLO_BORE_HEIGHT_M} m"),
    };
    (shortfall > MONTE_CARLO_SHORTFALL_NOTE_ABOVE).then(|| {
        format!(
            "note: {:.1} % of the shots fell short of --target-distance: the bore is held at \
             --angle {angle_deg} degrees from {bore_height} above the ground, \
             with no zero solved; --auto-zero {target} zeroes the rifle at the target first, as \
             trajectory --auto-zero does",
            shortfall * 100.0
        )
    })
}

/// Additive companion to [`MonteCarloResult::hit_probability`]: the same point estimate's
/// fixed-`n` Wilson interval (MBA-1352), plus the method name, confidence level, and `n`
/// needed to interpret it without cross-referencing anything else in the payload.
#[derive(Debug, Serialize)]
struct HitProbabilityCi {
    method: String,
    confidence_percent: u32,
    low: f64,
    high: f64,
    samples: u64,
}

/// `monte-carlo -o json`'s report of a fixed-count run.
#[derive(Debug, Serialize)]
struct MonteCarloResult {
    mean_range: f64,
    std_range: f64,
    mean_impact_velocity: f64,
    std_impact_velocity: f64,
    /// Median radial miss among simulations that reached the target plane; `None` when no
    /// simulation reached it.
    cep: Option<f64>,
    target_shortfall_fraction: f64,
    hit_probability: Option<f64>,
    /// `Some` exactly when `hit_probability` is (i.e. only when `--target-distance` was given);
    /// additive -- absent from no `MonteCarloResult` that existed before MBA-1352, and always
    /// present (possibly JSON `null`, matching `hit_probability`'s own null-not-absent
    /// convention) after it.
    hit_probability_ci: Option<HitProbabilityCi>,
    /// The arrivals' miss radii about their own mean point of impact, metres (0.53.0); JSON
    /// `null` when fewer than two simulations reached the target plane.
    dispersion: Option<MonteCarloDispersion>,
}

/// [`MonteCarloResult::dispersion`]: every field of
/// [`crate::monte_carlo::RadialDispersion`] (x lateral, positive right; y vertical, positive
/// up; metres), plus which measured percentiles rest on at least 10 shots beyond them.
#[derive(Debug, Serialize)]
struct MonteCarloDispersion {
    #[serde(flatten)]
    stats: crate::monte_carlo::RadialDispersion,
    measured_supported: MeasuredSupported,
}

/// [`RadialDispersion::measured_is_supported`](crate::monte_carlo::RadialDispersion::measured_is_supported)
/// for each measured percentile the JSON carries.
#[derive(Debug, Serialize)]
struct MeasuredSupported {
    r50: bool,
    r90: bool,
    r95: bool,
    r99: bool,
}

impl MonteCarloDispersion {
    fn new(stats: crate::monte_carlo::RadialDispersion) -> Self {
        Self {
            stats,
            measured_supported: MeasuredSupported {
                r50: stats.measured_is_supported(0.5),
                r90: stats.measured_is_supported(0.9),
                r95: stats.measured_is_supported(0.95),
                r99: stats.measured_is_supported(0.99),
            },
        }
    }
}

/// `serde_json::to_string_pretty`, then the newline the CLI's `println!` ends it with.
fn pretty_json<T: Serialize>(value: &T) -> Result<String, Box<dyn Error>> {
    Ok(format!("{}\n", serde_json::to_string_pretty(value)?))
}

#[allow(
    clippy::too_many_arguments,
    reason = "flat arguments mirror the stable Monte Carlo command shape"
)]
fn run_fixed(
    flight: MonteCarloFlight,
    num_sims: usize,
    target_distance: Option<f64>,
    target_radius: f64,
    // MBA-1352: an explicit --seed makes this run reproducible (a seeded `StdRng`); `None`
    // draws from the process-global RNG, as the run did before --seed existed.
    seed: Option<u64>,
    // MBA-1352: confidence level for the additive Wilson companion below. Default (95) is
    // ConfidenceLevel::P95, matching `run_monte_carlo_adaptive_seeded`'s own default level.
    confidence: ConfidenceLevel,
    format: MonteCarloFormat,
    reporting: MonteCarloReporting,
    note: &mut dyn FnMut(&str),
) -> Result<String, Box<dyn Error>> {
    let angle = flight.angle;
    let base_inputs = flight.base_inputs();
    let base_wind = flight.base_wind();

    // Set up Monte Carlo parameters
    let mc_params = MonteCarloParams {
        num_simulations: num_sims,
        velocity_std_dev: flight.velocity_std,
        angle_std_dev: flight.angle_std.to_radians(),
        bc_std_dev: flight.bc_std,
        wind_speed_std_dev: flight.wind_std,
        target_distance,
        base_wind_speed: flight.wind_speed,
        base_wind_direction: flight.wind_direction.to_radians(),
        azimuth_std_dev: flight.angle_std.to_radians() * 0.5, // Use half of elevation std for horizontal spread
    };

    // Run Monte Carlo simulation: the same sampler, seeded or not, presence-blind (the
    // 15 C / 1013.25 hPa sea-level air), as `run_monte_carlo_with_wind_and_direction_std_dev`
    // and its `_seeded` twin run it.
    let results = run_monte_carlo_with_station_presence(
        base_inputs,
        base_wind,
        mc_params,
        flight.wind_direction_std.to_radians(),
        seed,
        crate::atmosphere::StationAtmospherePresence::NEITHER,
    )?;

    // Calculate statistics
    let mean_range = results.ranges.iter().sum::<f64>() / results.ranges.len() as f64;
    let variance_range: f64 = results
        .ranges
        .iter()
        .map(|r| (r - mean_range).powi(2))
        .sum::<f64>()
        / results.ranges.len() as f64;
    let std_range = variance_range.sqrt();

    let mean_velocity =
        results.impact_velocities.iter().sum::<f64>() / results.impact_velocities.len() as f64;
    let variance_velocity: f64 = results
        .impact_velocities
        .iter()
        .map(|v| (v - mean_velocity).powi(2))
        .sum::<f64>()
        / results.impact_velocities.len() as f64;
    let std_velocity = variance_velocity.sqrt();

    // CEP is conditional on actually reaching the target plane. Samples that fall short stay in
    // all result vectors (and in the hit-probability denominator), but their finite -1e9 marker is
    // not a physical target-plane impact and must not become the median (MBA-1159).
    let cep = results.target_plane_cep();
    // The same arrivals' miss radii about their own center (n counts arrivals only).
    let dispersion = results.target_plane_dispersion();
    let target_shortfall_fraction = results.target_shortfall_fraction();

    // MBA-971: hit probability is the fraction of samples landing within the hit radius of the
    // point of aim at the target plane (shared MonteCarloResults::hit_probability), matching the
    // FFI. Only with a --target-distance.
    let hit_probability = target_distance.map(|_target| results.hit_probability(target_radius));
    // MBA-1352: additive Wilson companion to the point estimate above -- `Some` under the exact
    // same condition as `hit_probability`, and its `p_hat` is byte-identical to
    // `hit_probability`'s since `hit_probability_wilson` calls the very same
    // `MonteCarloResults::hit_probability` internally.
    let hit_probability_ci =
        target_distance.map(|_target| results.hit_probability_wilson(target_radius, confidence));

    // Shots that fell short with no zero solved: say why, and what zeroes the rifle.
    if let Some(target_m) = target_distance.filter(|_| !reporting.zeroed) {
        if let Some(shortfall) =
            monte_carlo_shortfall_note(target_shortfall_fraction, angle, target_m, reporting.units)
        {
            note(&shortfall);
        }
    }

    let mut out = String::new();
    match format {
        MonteCarloFormat::Summary => {
            // In --units: ranges (and the CEP, a radius like --target-radius) in yd / m,
            // velocities in fps / m/s.
            let units = reporting.units;
            let (range_unit, velocity_unit) = match units {
                UnitSystem::Imperial => ("yd", "fps"),
                UnitSystem::Metric => ("m", "m/s"),
            };
            let range = |m: f64| UnitConverter::distance_from_metric(m, units);
            let speed = |mps: f64| UnitConverter::velocity_from_metric(mps, units);
            let mut summary_box = SummaryBox::new(40);
            summary_box.line("      MONTE CARLO RESULTS");
            summary_box.line(format!("      {} simulations", num_sims));
            summary_box.rule();
            summary_box.line(format!(
                " Mean Range:        {:>8.2} {range_unit}",
                range(mean_range)
            ));
            summary_box.line(format!(
                " Std Dev Range:     {:>8.2} {range_unit}",
                range(std_range)
            ));
            summary_box.line(format!(
                " Mean Impact Vel:   {:>8.2} {velocity_unit}",
                speed(mean_velocity)
            ));
            summary_box.line(format!(
                " Std Dev Velocity:  {:>8.2} {velocity_unit}",
                speed(std_velocity)
            ));
            if let Some(cep) = cep {
                summary_box.line(format!(
                    " CEP (arrivals):    {:>8.2} {range_unit}",
                    range(cep)
                ));
            } else {
                summary_box.line(" CEP (arrivals):         N/A");
            }
            summary_box.line(format!(
                " Target Shortfall:  {:>8.1} %",
                target_shortfall_fraction * 100.0
            ));
            if let Some(prob) = hit_probability {
                summary_box.line(format!(" Hit Probability:   {:>8.1} %", prob * 100.0));
            }
            summary_box.rule();
            for row in monte_carlo_dispersion_rows(dispersion.as_ref(), units) {
                summary_box.line(row);
            }
            out.push_str(&summary_box.render());
            if let Some(footnote) = monte_carlo_dispersion_footnote(dispersion.as_ref()) {
                out.push_str(&footnote);
                out.push('\n');
            }
            // MBA-1352: additive line, printed after the box (not padded into its fixed-width
            // frame -- [lo, hi] has no fixed width, unlike every field the box itself prints).
            // Probability units throughout, matching --target-ci-half-width's own units rule.
            // 4 decimal places, matching the adaptive block's precision: at 3 dp a small-p,
            // large-n interval can round both bounds to the same "[0.000, 0.000]".
            if let Some((_, (lo, hi), n)) = hit_probability_ci {
                out.push_str(&format!(
                    "Hit probability {}% CI: [{lo:.4}, {hi:.4}] (Wilson, n={n})\n",
                    confidence.as_percent()
                ));
            }
        }

        MonteCarloFormat::Json => {
            let mc_result = MonteCarloResult {
                mean_range,
                std_range,
                mean_impact_velocity: mean_velocity,
                std_impact_velocity: std_velocity,
                cep,
                target_shortfall_fraction,
                hit_probability,
                hit_probability_ci: hit_probability_ci.map(|(_, (lo, hi), n)| HitProbabilityCi {
                    method: MC_FIXED_COUNT_CI_METHOD.to_string(),
                    confidence_percent: confidence.as_percent(),
                    low: lo,
                    high: hi,
                    samples: n,
                }),
                dispersion: dispersion.map(MonteCarloDispersion::new),
            };
            out.push_str(&pretty_json(&mc_result)?);
        }

        MonteCarloFormat::Statistics => {
            out.push_str(
                "range_min,range_max,range_mean,range_std,vel_min,vel_max,vel_mean,vel_std\n",
            );
            let range_min = results.ranges.iter().fold(f64::INFINITY, |a, &b| a.min(b));
            let range_max = results
                .ranges
                .iter()
                .fold(f64::NEG_INFINITY, |a, &b| a.max(b));
            let vel_min = results
                .impact_velocities
                .iter()
                .fold(f64::INFINITY, |a, &b| a.min(b));
            let vel_max = results
                .impact_velocities
                .iter()
                .fold(f64::NEG_INFINITY, |a, &b| a.max(b));

            out.push_str(&format!(
                "{:.2},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2},{:.2}\n",
                range_min,
                range_max,
                mean_range,
                std_range,
                vel_min,
                vel_max,
                mean_velocity,
                std_velocity
            ));
        }
    }

    Ok(out)
}

#[allow(
    clippy::too_many_arguments,
    reason = "flat arguments mirror the stable Monte Carlo command shape"
)]
fn run_adaptive(
    flight: MonteCarloFlight,
    target_distance: Option<f64>,
    target_radius: f64,
    controls: MonteCarloAdaptive,
    confidence: Option<ConfidenceLevel>,
    seed: Option<u64>,
    format: MonteCarloFormat,
    reporting: MonteCarloReporting,
    note: &mut dyn FnMut(&str),
) -> Result<String, Box<dyn Error>> {
    let angle = flight.angle;
    let base_inputs = flight.base_inputs();
    let base_wind = flight.base_wind();

    // `num_simulations: 0` makes "ignored by the adaptive driver" visible in the value itself
    // rather than only in a comment: --min-samples is the floor instead. There is no
    // --wind-direction-std here at all -- MonteCarloParams carries no direction-sigma field,
    // and the adaptive driver always passes 0.0 (matching `run_monte_carlo_with_wind`), so
    // that flag has no effect under --adaptive; this is documented on the flag itself.
    let mc_params = MonteCarloParams {
        num_simulations: 0,
        velocity_std_dev: flight.velocity_std,
        angle_std_dev: flight.angle_std.to_radians(),
        bc_std_dev: flight.bc_std,
        wind_speed_std_dev: flight.wind_std,
        target_distance,
        base_wind_speed: flight.wind_speed,
        base_wind_direction: flight.wind_direction.to_radians(),
        azimuth_std_dev: flight.angle_std.to_radians() * 0.5,
    };

    let min_samples = controls.min_samples.unwrap_or(DEFAULT_MC_MIN_SAMPLES);
    let max_samples = controls.max_samples.unwrap_or(DEFAULT_MC_MAX_SAMPLES);

    // MBA-1352 review I3: an out-of-order pair is refused naming `--max-samples`/`--min-samples`
    // -- not `McConvergence::validate`'s field-qualified message, which names a library struct
    // the terminal user has never heard of. Each side says when its value is an untouched
    // default rather than something the user typed.
    if max_samples < min_samples {
        let describe = |flag: &str, value: Option<u64>, default: u64| match value {
            Some(v) => format!("{flag} ({v})"),
            None => format!("{flag} (default {default})"),
        };
        return Err(format!(
            "{} must be at least {}",
            describe(
                "--max-samples",
                controls.max_samples,
                DEFAULT_MC_MAX_SAMPLES
            ),
            describe(
                "--min-samples",
                controls.min_samples,
                DEFAULT_MC_MIN_SAMPLES
            ),
        )
        .into());
    }

    let convergence = McConvergence {
        level: confidence.unwrap_or(ConfidenceLevel::P95),
        target_half_width: controls.target_half_width,
        min_samples,
        max_samples,
        batch_size: controls.batch_size,
    };

    // No --seed: draw one fresh random seed for this run -- the same "unseeded means
    // nondeterministic run to run" contract the fixed-count path keeps.
    // `run_monte_carlo_adaptive_seeded` has no unseeded entry point of its own, since every
    // caller must supply *some* concrete seed. `RngExt`, not `Rng`: rand 0.10 moved
    // `random::<T>()` onto `RngExt`.
    use rand::RngExt as _;
    let seed = seed.unwrap_or_else(|| rand::rng().random::<u64>());

    let report = run_monte_carlo_adaptive_seeded(
        &base_inputs,
        &base_wind,
        &mc_params,
        &convergence,
        target_radius,
        seed,
    )
    .map_err(|e| format!("--adaptive: {e}"))?;

    // Shots that fell short with no zero solved: say why, and what zeroes the rifle.
    if let Some(target_m) = target_distance.filter(|_| !reporting.zeroed && report.samples > 0) {
        let shortfall = 1.0 - report.arrivals as f64 / report.samples as f64;
        if let Some(line) = monte_carlo_shortfall_note(shortfall, angle, target_m, reporting.units)
        {
            note(&line);
        }
    }

    match format {
        MonteCarloFormat::Summary => Ok(adaptive_summary(&report, reporting.units)),
        MonteCarloFormat::Json => pretty_json(&report),
        // The adaptive driver retains no per-trial ranges/velocities (that O(1)-memory property
        // is the whole point, see `AdaptiveMcReportV1`'s own doc comment), so there is nothing
        // to tabulate the way the fixed-count path's CSV rows do: refused naming the flag,
        // never fallen back from or fabricated.
        MonteCarloFormat::Statistics => Err("--output statistics is not supported with \
             --adaptive (the adaptive driver retains no per-trial data to tabulate); use \
             --output summary or --output full/json instead"
            .into()),
    }
}

/// The `--adaptive` table-output summary block (MBA-1352): p_hit, its interval, the three
/// sample cardinalities, why the run stopped, the method/level, the hit geometry, and the six
/// Welford statistics -- everything [`AdaptiveMcReportV1`] carries except `schema_version` and
/// the `assumptions` sentences (see `-o json` for those verbatim). `stop_reason` is spelled out
/// with the identical snake_case token the JSON wire form serializes ([`McStopReason`]'s
/// `#[serde(rename_all = "snake_case")]`), so the two output formats read as one report told
/// twice.
///
/// Lengths and speeds follow `--units` (0.53.0; metric always, up to 0.52.0): the hit radius
/// and target distance in yd / m, like `--target-radius` and `--target-distance`, the impact
/// velocity in fps / m/s, the drop and drift in inches / metres.
fn adaptive_summary(report: &AdaptiveMcReportV1, units: UnitSystem) -> String {
    let stop_reason = match report.stop_reason {
        McStopReason::TargetHalfWidthMet => "target_half_width_met",
        McStopReason::MaxSamplesReached => "max_samples_reached",
    };
    let (range_unit, velocity_unit, offset_unit, offset_per_m) = match units {
        UnitSystem::Imperial => ("yd", "fps", "in", 1.0 / 0.0254),
        UnitSystem::Metric => ("m", "m/s", "m", 1.0),
    };
    let range = |m: f64| UnitConverter::distance_from_metric(m, units);
    let speed = |mps: f64| UnitConverter::velocity_from_metric(mps, units);
    let mut out = String::new();
    out.push_str("Adaptive Monte Carlo (confidence-controlled sampling, MBA-1352)\n");
    out.push_str(&format!("  method:            {}\n", report.method));
    out.push_str(&format!(
        "  confidence level:  {}%\n",
        report.confidence_percent
    ));
    out.push_str(&format!(
        "  hit probability:   {:.4}  ({}% CI: [{:.4}, {:.4}])\n",
        report.hit_probability, report.confidence_percent, report.ci_low, report.ci_high
    ));
    out.push_str(&format!(
        "  samples:           {}  (attempts: {}, arrivals: {})\n",
        report.samples, report.attempts, report.arrivals
    ));
    out.push_str(&format!("  stop reason:       {stop_reason}\n"));
    out.push_str(&format!(
        "  hit radius:        {:.4} {range_unit}\n",
        range(report.hit_radius_m)
    ));
    out.push_str(&format!(
        "  target distance:   {:.4} {range_unit}\n",
        range(report.target_distance_m)
    ));
    out.push_str(&format!(
        "  impact velocity:   mean {:.3} {velocity_unit}, std {:.3} {velocity_unit}\n",
        speed(report.mean_impact_velocity_mps),
        speed(report.std_impact_velocity_mps)
    ));
    out.push_str(&format!(
        "  drop at target:    mean {:.4} {offset_unit}, std {:.4} {offset_unit}\n",
        report.mean_drop_at_target_m * offset_per_m,
        report.std_drop_at_target_m * offset_per_m
    ));
    out.push_str(&format!(
        "  drift at target:   mean {:.4} {offset_unit}, std {:.4} {offset_unit}\n",
        report.mean_wind_drift_at_target_m * offset_per_m,
        report.std_wind_drift_at_target_m * offset_per_m
    ));
    out
}

/// `--wez`: the seeded sweep ([`compute_wez_with_sight_height`]) and its three renderers.
fn run_wez(
    flight: MonteCarloFlight,
    num_sims: usize,
    wez: MonteCarloWez,
    format: MonteCarloFormat,
    units: UnitSystem,
) -> Result<String, Box<dyn Error>> {
    let target_size_spec = wez
        .target_size
        .as_deref()
        .ok_or("--target-size is required with --wez (e.g. --target-size 18x30)")?;
    let target_size =
        parse_target_size(target_size_spec).map_err(|e| format!("--target-size: {e}"))?;
    // MBA-1365: `compute_wez_with_sight_height` owns its own solve plumbing and has no
    // `BcReferenceStandard` field to carry the conversion through, so apply the one ASM->ICAO
    // multiply here instead — to both the mean and its std dev, which is linear-equivalent to
    // converting every sampled BC downstream (k*(bc + std*z) == k*bc + (k*std)*z).
    let to_icao = |bc: f64| match flight.bc_reference_standard {
        BcReferenceStandard::Icao => bc,
        BcReferenceStandard::ArmyStandardMetro => bc * crate::constants::ASM_TO_ICAO_BC,
    };
    let result = compute_wez_with_sight_height(
        flight.velocity,
        flight.angle,
        to_icao(flight.bc),
        flight.mass,
        flight.diameter,
        num_sims,
        flight.velocity_std,
        flight.angle_std,
        to_icao(flight.bc_std),
        flight.wind_std,
        flight.wind_direction_std,
        flight.wind_speed,
        flight.wind_direction,
        flight.wind_vertical,
        UnitConverter::wind_to_metric(wez.wind_call_error, units),
        target_size.to_metric(units),
        UnitConverter::distance_to_metric(wez.start, units),
        UnitConverter::distance_to_metric(wez.end, units),
        UnitConverter::distance_to_metric(wez.step, units),
        // --drag-model (default G1, the model every sweep flew before the flag existed).
        flight.drag_model,
        flight.custom_drag_table,
        flight.cd_scale,
        flight.cant,
        flight.sight_offset_lateral_m,
        RelativeHumidity::try_percent(flight.humidity)?,
        flight.sight_height_m,
    )?;

    match format {
        // `-o json`: the entire [`WezResult`] (the 0.25.0 JSON contract).
        MonteCarloFormat::Json => pretty_json(&result),
        MonteCarloFormat::Statistics => Ok(wez_statistics(&result, units)),
        MonteCarloFormat::Summary => Ok(wez_summary(&result, units)),
    }
}

/// Dominant-bucket label shared by the summary-table and statistics-CSV renderers.
fn wez_dominant_label(row: &WezRow) -> String {
    if row.attribution_unavailable {
        "n/a".to_string()
    } else {
        row.dominant_error_source
            .map(|b| b.to_string())
            .unwrap_or_else(|| "none".to_string())
    }
}

/// `-o statistics`: one CSV row per range step.
fn wez_statistics(result: &WezResult, units: UnitSystem) -> String {
    let mut out =
        String::from("range,p_hit,dominant_error_source,wind_call_share,mv_sd_share,other_share\n");
    for row in &result.rows {
        out.push_str(&format!(
            "{:.2},{:.4},{},{:.4},{:.4},{:.4}\n",
            UnitConverter::distance_from_metric(row.range_m, units),
            row.p_hit,
            wez_dominant_label(row),
            row.wind_call_share,
            row.mv_sd_share,
            row.other_share
        ));
    }
    out
}

/// Default `-o summary`: the human-readable sweep table.
fn wez_summary(result: &WezResult, units: UnitSystem) -> String {
    let dist_unit = match units {
        UnitSystem::Imperial => "yd",
        UnitSystem::Metric => "m",
    };
    let wind_unit = match units {
        UnitSystem::Imperial => "mph",
        UnitSystem::Metric => "m/s",
    };
    let mut out = format!(
        "WEZ sweep: {} sims/step, wind call {:.2} {wind_unit} + wind std {:.2} {wind_unit} (quadrature) = {:.2} {wind_unit} effective\n",
        result.num_sims_per_step,
        UnitConverter::wind_from_metric(result.wind_call_error_mps, units),
        UnitConverter::wind_from_metric(result.wind_speed_std_mps, units),
        UnitConverter::wind_from_metric(result.combined_wind_speed_std_mps, units),
    );
    out.push_str("┌────────────┬──────────┬───────────────┬───────────┬───────────┬───────────┐\n");
    out.push_str(&format!(
        "│ Range ({dist_unit:>2}) │  P(hit)  │ Dominant      │ Wind call │  MV SD    │ Other/grp │\n"
    ));
    out.push_str("├────────────┼──────────┼───────────────┼───────────┼───────────┼───────────┤\n");
    for row in &result.rows {
        out.push_str(&format!(
            "│ {:>10.1} │ {:>7.1}% │ {:<13} │ {:>8.1}% │ {:>8.1}% │ {:>8.1}% │\n",
            UnitConverter::distance_from_metric(row.range_m, units),
            row.p_hit * 100.0,
            wez_dominant_label(row),
            row.wind_call_share * 100.0,
            row.mv_sd_share * 100.0,
            row.other_share * 100.0,
        ));
    }
    out.push_str("└────────────┴──────────┴───────────────┴───────────┴───────────┴───────────┘\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(request: MonteCarloRequest, units: UnitSystem) -> (Result<String, String>, Vec<String>) {
        let mut notes = Vec::new();
        let out = monte_carlo(request, units, &mut |line| notes.push(line.to_string()))
            .map_err(|e| e.to_string());
        (out, notes)
    }

    /// `-v 0` passes the CLI's `0.0..=6000` velocity range check (the lower bound is allowed)
    /// but fails the solver's stricter "> 0" gate. Up to MBA-1317 the sweep's `.expect(...)` on
    /// that failure turned this into a panic; it must be a clean `Err`, as the fixed-count run
    /// returns for the same input.
    #[test]
    fn a_zero_muzzle_velocity_sweep_is_a_clean_error_not_a_panic() {
        let mut request = MonteCarloRequest::new(0.0, 0.475, 10.886, 7.82);
        request.num_sims = 10;
        request.velocity_std = 0.0;
        request.angle_std = 0.0;
        request.bc_std = 0.0;
        request.wind_std = 0.0;
        request.mode = MonteCarloMode::Wez(MonteCarloWez {
            target_size: Some("45.72x76.2".to_string()),
            start: 200.0,
            end: 300.0,
            ..MonteCarloWez::default()
        });
        let (out, _) = run(request, UnitSystem::Metric);
        let err = out.expect_err("a zero muzzle velocity must not solve successfully");
        assert!(err.contains("muzzle_velocity"), "{err}");
    }

    /// The same seed draws the same shots: two seeded runs print the same bytes, and the
    /// summary is the CLI's box.
    #[test]
    fn a_seeded_run_prints_the_same_box_twice() {
        let request = || {
            let mut request = MonteCarloRequest::new(2700.0, 0.475, 168.0, 0.308);
            request.num_sims = 20;
            request.seed = Some(42);
            request
        };
        let (first, notes) = run(request(), UnitSystem::Imperial);
        let first = first.unwrap();
        assert!(notes.is_empty(), "{notes:?}");
        assert!(first.starts_with("╔"), "{first}");
        assert!(first.contains("      20 simulations"), "{first}");
        assert_eq!(run(request(), UnitSystem::Imperial).0.unwrap(), first);
    }

    /// A target the level bore cannot reach says so on stderr (through `note`) and how to zero,
    /// and `--auto-zero` at the target silences it.
    #[test]
    fn a_shortfall_is_a_note_unless_the_rifle_is_zeroed() {
        let mut request = MonteCarloRequest::new(2700.0, 0.475, 168.0, 0.308);
        request.num_sims = 10;
        request.seed = Some(1);
        request.target_distance = Some(800.0);
        let (out, notes) = run(request.clone(), UnitSystem::Imperial);
        assert!(out.unwrap().contains("Hit Probability"));
        assert_eq!(notes.len(), 1, "{notes:?}");
        assert!(
            notes[0].starts_with("note: 100.0 % of the shots fell short of --target-distance"),
            "{notes:?}"
        );
        assert!(notes[0].ends_with(
            "--auto-zero 800 zeroes the rifle at the target first, as trajectory --auto-zero does"
        ));
        assert!(
            notes[0].contains("from 4.9 ft above the ground"),
            "an imperial run says feet: {notes:?}"
        );
        let metric = monte_carlo_shortfall_note(1.0, 0.0, 800.0, UnitSystem::Metric).unwrap();
        assert!(metric.contains("from 1.5 m above the ground"), "{metric}");
        request.auto_zero = Some(800.0);
        let (_, notes) = run(request, UnitSystem::Imperial);
        assert!(notes.is_empty(), "{notes:?}");
    }

    /// The note is for "most shots fall short": a shortfall of half or less (0.9 %, 6.3 % and
    /// 1.2 % were seen at 0.53.0, which noted any) prints only in the summary.
    #[test]
    fn the_shortfall_note_needs_most_shots_short() {
        for shortfall in [0.0, 0.009, 0.063, 0.5] {
            assert_eq!(
                monte_carlo_shortfall_note(shortfall, 0.0, 800.0, UnitSystem::Imperial),
                None,
                "{shortfall}"
            );
        }
        for shortfall in [0.501, 0.9, 1.0] {
            assert!(
                monte_carlo_shortfall_note(shortfall, 0.0, 800.0, UnitSystem::Imperial).is_some(),
                "{shortfall}"
            );
        }
    }

    /// `--seed` and `--confidence` change nothing under `--wez`, and say so, in that order.
    #[test]
    fn a_sweep_says_seed_and_confidence_do_nothing() {
        let mut request = MonteCarloRequest::new(2700.0, 0.475, 168.0, 0.308);
        request.num_sims = 5;
        request.seed = Some(3);
        request.confidence = Some(ConfidenceLevel::P95);
        request.mode = MonteCarloMode::Wez(MonteCarloWez {
            target_size: Some("18x30".to_string()),
            start: 200.0,
            end: 200.0,
            ..MonteCarloWez::default()
        });
        let (out, notes) = run(request, UnitSystem::Imperial);
        assert!(out.unwrap().starts_with("WEZ sweep: 5 sims/step"));
        assert_eq!(notes.len(), 2);
        assert!(notes[0].starts_with("note: --confidence has no effect with --wez"));
        assert!(notes[1].starts_with("note: --seed has no effect with --wez"));
    }

    /// `-o statistics` under `--adaptive` is refused naming the flag, and an out-of-order
    /// `--min-samples`/`--max-samples` names the default side as a default.
    #[test]
    fn adaptive_refusals_name_the_flags() {
        let mut request = MonteCarloRequest::new(2700.0, 0.475, 168.0, 0.308);
        request.seed = Some(5);
        request.target_distance = Some(100.0);
        request.mode = MonteCarloMode::Adaptive(MonteCarloAdaptive {
            min_samples: Some(200_000),
            ..MonteCarloAdaptive::default()
        });
        let (out, _) = run(request.clone(), UnitSystem::Imperial);
        assert_eq!(
            out.unwrap_err(),
            "--max-samples (default 100000) must be at least --min-samples (200000)"
        );
        request.mode = MonteCarloMode::Adaptive(MonteCarloAdaptive {
            min_samples: Some(10),
            max_samples: Some(20),
            batch_size: 10,
            ..MonteCarloAdaptive::default()
        });
        request.format = MonteCarloFormat::Statistics;
        let (out, _) = run(request, UnitSystem::Imperial);
        assert!(out
            .unwrap_err()
            .starts_with("--output statistics is not supported with --adaptive"));
    }

    #[test]
    fn the_format_names_are_the_clis() {
        assert_eq!(
            MonteCarloFormat::parse("JSON"),
            Some(MonteCarloFormat::Json)
        );
        assert_eq!(
            MonteCarloFormat::parse("full"),
            Some(MonteCarloFormat::Json)
        );
        assert_eq!(
            MonteCarloFormat::parse("Statistics"),
            Some(MonteCarloFormat::Statistics)
        );
        assert_eq!(
            MonteCarloFormat::parse("summary"),
            Some(MonteCarloFormat::Summary)
        );
        assert_eq!(MonteCarloFormat::parse("table"), None);
        assert_eq!(MonteCarloFormat::parse("csv"), None);
    }

    #[test]
    fn the_sight_height_note_is_for_a_level_shot_without_a_zero() {
        assert!(monte_carlo_sight_height_note(true, 0.0, false, false).is_some());
        assert!(monte_carlo_sight_height_note(false, 0.0, false, false).is_none());
        assert!(monte_carlo_sight_height_note(true, 1.0, false, false).is_none());
        assert!(monte_carlo_sight_height_note(true, 0.0, true, false).is_none());
        assert!(monte_carlo_sight_height_note(true, 0.0, false, true).is_none());
    }
}
