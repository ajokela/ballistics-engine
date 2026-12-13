//! Commands both terminals run through one implementation: the installed `ballistics` CLI
//! (`src/main.rs`) and the browser terminal (`WasmBallistics::run_command` in `src/wasm.rs`,
//! which powers ballistics.sh and ballistics.rs).
//!
//! Each command here takes its arguments already resolved and returns the text the CLI prints
//! to stdout, plus the warnings it prints to stderr. Resolving the arguments stays with each
//! surface: the CLI parses its flags with clap and may read a saved profile from disk; the
//! browser terminal parses its own argv and has no disk. The solve and every printed byte are
//! shared, so the same flags give the same table, CSV and JSON on both surfaces by
//! construction:
//!
//! - `come-ups`: [`come_ups`]
//! - `range-table`: [`range_table`]
//! - `compare`: [`compare`]
//! - `stability`: [`stability`]
//! - `monte-carlo`: [`monte_carlo::monte_carlo`], with its `--wez` sweep and `--adaptive` runs
//!
//! [`boxes`] draws their box-drawn tables and summary boxes, so every line of one lines up.
//!
//! [`usage`] words the refusals of a command line the CLI's parser refuses (an argument the
//! command does not take, an option without its value), so the browser terminal refuses it alike.
//!
//! [`CLI_COMMANDS`] lists every `ballistics` subcommand and whether the browser terminal runs
//! it, so a command that exists only in the installed CLI is answered as one, never as an
//! unknown word.
//!
//! No feature gate: this module compiles for `wasm32-unknown-unknown` with no default features
//! (no `fs`, no `clap`, no `pdf`).

pub mod boxes;
mod cards;
pub mod monte_carlo;
mod short_flight;
mod stability;
pub mod usage;

pub use cards::{
    card_distance_unit, card_no_rows_error, card_row_sample, card_truncation, card_truncation_json,
    check_compare_loads, come_up_drop_label_width, come_up_header_line, come_up_row_line, come_ups,
    come_ups_wind_column, compare, dsf_table_summary, parse_compare_load_spec, range_table,
    range_table_row_line, range_table_unit_line, windage_click_value_noop_warning, ComeUpsRequest,
    CompareLoad, CompareRequest, RangeTableRequest,
};
pub use short_flight::{short_flight, ShortFlight, ShortFlightCause};
pub use stability::{stability, StabilityRequest};

use crate::adjustment::{parse_click_value, AdjustmentUnit, ClickValue};
use crate::atmosphere::{
    check_altitude_flag, check_pressure_flag, check_temperature_flag, AirField, AirUnits,
    AtmosphereError, FlightAboveAtmosphere, PressureReferenceMode, StationAtmospherePresence,
    StationOrigin, DEFAULT_HUMIDITY_PERCENT,
};
use crate::cli_api::{AtmosphericConditions, BallisticsError, UnitSystem};
use crate::constants::GRAINS_TO_KG;
use crate::profile::{validate_tracking_cf, ProfileData};
use std::error::Error;

/// The flags a terminal reads the shot day's station air from, in the order the air refusals
/// take them: humidity, temperature, pressure, altitude.
const SHOT_AIR_FLAGS: [&str; 4] = ["--humidity", "--temperature", "--pressure", "--altitude"];

/// Conversions between a terminal's display units (`--units imperial|metric`) and the SI units
/// the solvers take. The one set of factors the CLI and the browser terminal's shared commands
/// use, so a value converts to the same bits on both.
pub struct UnitConverter;

impl UnitConverter {
    /// fps or m/s to m/s.
    pub fn velocity_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * 0.3048, // fps to m/s
        }
    }

    /// Grains or grams to kg.
    pub fn mass_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val * 0.001,          // grams to kg
            UnitSystem::Imperial => val * GRAINS_TO_KG, // grains to kg
        }
    }

    /// Yards or metres to metres.
    pub fn distance_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * 0.9144, // yards to meters
        }
    }

    /// Inches or mm to metres.
    pub fn diameter_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val * 0.001,    // mm to meters
            UnitSystem::Imperial => val * 0.0254, // inches to meters
        }
    }

    /// Inches or mm to metres.
    pub fn sight_height_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val * 0.001,    // mm to meters
            UnitSystem::Imperial => val * 0.0254, // inches to meters
        }
    }

    /// mph or m/s to m/s.
    pub fn wind_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * 0.44704, // mph to m/s
        }
    }

    /// °F or °C to °C.
    pub fn temperature_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => (val - 32.0) * 5.0 / 9.0, // Fahrenheit to Celsius
        }
    }

    /// Convert a temperature *difference* (delta), not an absolute point.
    /// A 1 F delta equals a 5/9 C delta (no -32 offset). Used to convert
    /// per-degree quantities such as powder temperature sensitivity (MBA-963).
    pub fn temperature_delta_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * 5.0 / 9.0, // Fahrenheit delta to Celsius delta
        }
    }

    /// inHg or hPa to hPa.
    pub fn pressure_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * crate::constants::HPA_PER_INHG, // inHg to hPa
        }
    }

    /// Resolve the pressure CLI argument AFTER --units is known.
    ///
    /// `None` -> the per-unit ICAO standard sea-level pressure: 1013.25 hPa, in inHg
    /// [`crate::constants::STANDARD_PRESSURE_INHG`] (29.921 26, the same 1013.25 hPa; it was the
    /// rounded 29.92 inHg, 1013.2079 hPa, before 0.53.0).
    /// `Some(v)` -> checked by the one station-pressure rule every surface applies (finite and
    /// above 0, [`check_pressure_flag`]; a near vacuum and twice sea level fly) and returned IN
    /// USER UNITS (the caller still applies `pressure_to_metric`).
    pub fn resolve_pressure(val: Option<f64>, units: UnitSystem) -> Result<f64, String> {
        match (val, units) {
            (None, UnitSystem::Imperial) => Ok(crate::constants::STANDARD_PRESSURE_INHG),
            (None, UnitSystem::Metric) => Ok(crate::constants::STANDARD_PRESSURE_HPA),
            (Some(v), units) => {
                check_pressure_flag("--pressure", v, matches!(units, UnitSystem::Imperial))
                    .map(|()| v)
            }
        }
    }

    /// Resolve the temperature CLI argument AFTER --units is known.
    ///
    /// `None` -> the per-unit standard temperature (59 F / 15 C).
    /// `Some(v)` -> checked by the one station-temperature rule every surface applies (finite
    /// and above absolute zero, [`check_temperature_flag`]; outside -100..100 C the humidity
    /// terms are extrapolated, never refused) and returned IN USER UNITS (the caller still
    /// applies `temperature_to_metric`).
    pub fn resolve_temperature(val: Option<f64>, units: UnitSystem) -> Result<f64, String> {
        match (val, units) {
            (None, UnitSystem::Imperial) => Ok(59.0),
            (None, UnitSystem::Metric) => Ok(15.0),
            (Some(v), units) => {
                check_temperature_flag("--temperature", v, matches!(units, UnitSystem::Imperial))
                    .map(|()| v)
            }
        }
    }

    /// Feet or metres to metres.
    pub fn altitude_to_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * 0.3048, // feet to meters
        }
    }

    /// m/s to fps or m/s.
    pub fn velocity_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val / 0.3048, // m/s to fps
        }
    }

    /// kg to grains or grams.
    pub fn mass_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val * 1000.0,         // kg to grams
            UnitSystem::Imperial => val / GRAINS_TO_KG, // kg to grains
        }
    }

    /// Metres to inches or mm.
    pub fn diameter_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val * 1000.0,   // meters to mm
            UnitSystem::Imperial => val / 0.0254, // meters to inches
        }
    }

    /// Metres to inches or mm.
    pub fn sight_height_from_metric(val: f64, units: UnitSystem) -> f64 {
        Self::diameter_from_metric(val, units)
    }

    /// Metres to yards or metres.
    pub fn distance_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val / 0.9144, // meters to yards
        }
    }

    /// m/s to mph or m/s.
    pub fn wind_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val / 0.44704, // m/s to mph
        }
    }

    /// °C to °F or °C.
    pub fn temperature_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * 9.0 / 5.0 + 32.0, // Celsius to Fahrenheit
        }
    }

    /// hPa to inHg or hPa.
    pub fn pressure_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val / crate::constants::HPA_PER_INHG, // hPa to inHg
        }
    }

    /// Metres to feet or metres.
    pub fn altitude_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val / 0.3048, // meters to feet
        }
    }

    /// Joules to ft-lb or J.
    pub fn energy_from_metric(val: f64, units: UnitSystem) -> f64 {
        match units {
            UnitSystem::Metric => val,
            UnitSystem::Imperial => val * crate::constants::FOOT_POUNDS_PER_JOULE, // Joules to ft-lbs
        }
    }
}

/// MBA-1358: resolve one axis's tracking CF — an explicit flag beats the saved
/// profile's field, default 1.0 (no correction). The flag value is validated here
/// (profile values were already validated on load, but re-validating is harmless and
/// keeps this the single resolution point).
pub fn resolve_tracking_cf(
    flag: Option<f64>,
    profile_value: Option<f64>,
    flag_name: &str,
) -> Result<f64, String> {
    let value = flag.or(profile_value).unwrap_or(1.0);
    validate_tracking_cf(value, flag_name)?;
    Ok(value)
}

/// Refuse a malformed turret click graduation the run was given (`--elevation-click-value`,
/// `--windage-click-value`), whatever the adjustment unit, in the parser's words, as the clicks
/// path refuses it and as the card service refuses one. A well-formed one beside another unit
/// is read only by `--adjustment-unit clicks` and changes nothing. Up to 0.52.0 a malformed one
/// beside another unit was silently ignored. Shared by the CLI and the browser terminal.
pub fn check_click_value_flags(values: &[Option<&str>]) -> Result<(), String> {
    for raw in values.iter().flatten() {
        parse_click_value(raw)?;
    }
    Ok(())
}

/// Resolves the per-axis turret click graduations for `--adjustment-unit clicks` (MBA-1355).
///
/// Precedence per axis: an explicit CLI flag beats the saved profile's field. Windage
/// falls back to the resolved elevation graduation when neither `flag_wind` nor
/// `profile.windage_click` is set (most turrets share one graduation between the two
/// knobs). Elevation MUST resolve from at least one source — clicks output has nowhere
/// else to get a graduation from — so a missing elevation source is the only failure
/// mode, and the error names `--elevation-click-value` so the fix is obvious from the
/// message alone. The browser terminal, which has no saved profiles, uses
/// [`resolve_click_flags`].
pub fn resolve_click_values(
    flag_elev: Option<&str>,
    flag_wind: Option<&str>,
    profile: Option<&ProfileData>,
) -> Result<Option<(ClickValue, ClickValue)>, String> {
    resolve_click_graduations(
        flag_elev
            .map(str::to_string)
            .or_else(|| profile.and_then(|p| p.elevation_click.clone())),
        flag_wind
            .map(str::to_string)
            .or_else(|| profile.and_then(|p| p.windage_click.clone())),
        "--adjustment-unit clicks requires a turret elevation graduation: pass \
         --elevation-click-value <SIZE><UNIT> (e.g. 0.25moa or 0.1mil), or save one on \
         the profile with `profile save --elevation-click`",
    )
    .map(Some)
}

/// [`resolve_click_values`] for the browser terminal, which has no saved profiles: the
/// graduations come from the flags alone, and a missing elevation graduation is refused without
/// the CLI's pointer to `profile save`, a command the browser does not run.
pub fn resolve_click_flags(
    flag_elev: Option<&str>,
    flag_wind: Option<&str>,
) -> Result<(ClickValue, ClickValue), String> {
    resolve_click_graduations(
        flag_elev.map(str::to_string),
        flag_wind.map(str::to_string),
        "--adjustment-unit clicks requires a turret elevation graduation: pass \
         --elevation-click-value <SIZE><UNIT> (e.g. 0.25moa or 0.1mil)",
    )
}

/// The elevation graduation (required, else `missing`) and the windage one (else the
/// elevation's), each parsed by [`parse_click_value`].
fn resolve_click_graduations(
    elevation: Option<String>,
    windage: Option<String>,
    missing: &str,
) -> Result<(ClickValue, ClickValue), String> {
    let Some(elevation) = elevation else {
        return Err(missing.to_string());
    };
    let elevation = parse_click_value(&elevation)?;
    let windage = match windage {
        Some(s) => parse_click_value(&s)?,
        None => elevation,
    };
    Ok((elevation, windage))
}

/// Resolves an independent windage-axis unit (MBA-1410) against the elevation axis
/// (`--adjustment-unit`): an explicit `--windage-unit` wins, otherwise windage falls back
/// to the elevation unit -- the same shape `resolve_click_values` already uses for the
/// click GRADUATIONS. `clicks` is only reachable on the windage axis when the elevation
/// axis is ALSO `clicks`: turret click output needs a resolved elevation graduation
/// (`resolve_click_values`'s own precondition), so an explicit `--windage-unit clicks`
/// paired with a non-clicks `--adjustment-unit` has no graduation to resolve against and
/// is rejected here rather than silently displaying a raw angle.
pub fn resolve_windage_unit(
    elevation_unit: AdjustmentUnit,
    windage_unit: Option<AdjustmentUnit>,
) -> Result<AdjustmentUnit, String> {
    let resolved = windage_unit.unwrap_or(elevation_unit);
    if matches!(resolved, AdjustmentUnit::Clicks)
        && !matches!(elevation_unit, AdjustmentUnit::Clicks)
    {
        return Err(
            "--windage-unit clicks requires --adjustment-unit clicks (turret click output \
             needs the resolved elevation graduation)"
                .to_string(),
        );
    }
    Ok(resolved)
}

/// The sight height above bore every command flies when none is given (no flag, no saved
/// profile): 2 in imperial, 50 mm metric. One value for every command on both surfaces, so a
/// load gives the same answer on `compare` as on `trajectory` (`compare` used to default to a
/// bare 1.5, which flew as 1.5 in imperial and 1.5 mm metric).
pub fn default_sight_height(units: UnitSystem) -> f64 {
    match units {
        UnitSystem::Imperial => 2.0,
        UnitSystem::Metric => 50.0,
    }
}

/// `trajectory`'s muzzle velocity when nothing supplies one (no `-v`, CSV profile or saved
/// profile): [`TRAJECTORY_DEFAULT_VELOCITY_FPS`] in either unit system, 853.44 m/s in metric.
/// The CLI and the browser terminal both fly it.
pub fn trajectory_default_velocity(units: UnitSystem) -> f64 {
    match units {
        UnitSystem::Imperial => TRAJECTORY_DEFAULT_VELOCITY_FPS,
        UnitSystem::Metric => TRAJECTORY_DEFAULT_VELOCITY_FPS * 0.3048,
    }
}

/// A bullet's whole length typed or read as `source`, in `units`' length unit (inches imperial,
/// mm metric), returned unchanged when [`crate::stability::bullet_length_refusal`] accepts it and
/// otherwise refused in the source's own words: `--bullet-length = -1.24 in: the bullet length
/// must not be negative` (0.54.0). The CLI and the browser terminal share it.
pub fn check_bullet_length(length: f64, units: UnitSystem, source: &str) -> Result<f64, String> {
    match crate::stability::bullet_length_refusal(length) {
        None => Ok(length),
        Some(reason) => {
            let unit = match units {
                UnitSystem::Imperial => "in",
                UnitSystem::Metric => "mm",
            };
            Err(format!("{source} = {length} {unit}: {reason}"))
        }
    }
}

/// `trajectory`'s plastic tip, typed or read in the run's length unit (inches imperial, mm
/// metric) with the name of where it came from, checked against the stated `bullet_length`
/// (same unit) and returned in metres; `0.0` for none (0.54.0). A tip needs a stated bullet
/// length (an estimated one is a metal bullet's), named to the user by `length_source`, and
/// must be at least 0 and shorter than it, by the solvers' one rule
/// ([`crate::stability::plastic_tip_length_refusal`]).
pub fn resolve_plastic_tip_length_m(
    tip: Option<(f64, &str)>,
    bullet_length: Option<f64>,
    units: UnitSystem,
    length_source: &str,
) -> Result<f64, String> {
    let Some((tip, source)) = tip else {
        return Ok(0.0);
    };
    let unit = match units {
        UnitSystem::Imperial => "in",
        UnitSystem::Metric => "mm",
    };
    let missing_length = format!(
        "a plastic tip length needs the bullet's whole length, tip included: give {length_source}"
    );
    let reason = match bullet_length {
        None if tip != 0.0 => Some(missing_length.as_str()),
        length => crate::stability::plastic_tip_length_refusal(tip, length.unwrap_or(0.0)),
    };
    if let Some(reason) = reason {
        return Err(match bullet_length {
            Some(length) => {
                format!("{source} = {tip} {unit} with a bullet length of {length} {unit}: {reason}")
            }
            None => format!("{source} = {tip} {unit}: {reason}"),
        });
    }
    Ok(match units {
        UnitSystem::Imperial => tip * 0.0254,
        UnitSystem::Metric => tip * 0.001,
    })
}

/// `trajectory`'s fallback muzzle velocity, fps.
pub const TRAJECTORY_DEFAULT_VELOCITY_FPS: f64 = 2800.0;

/// `trajectory`'s ballistic coefficient when nothing supplies one (no `-b`, CSV profile or saved
/// profile), on both surfaces.
pub const TRAJECTORY_DEFAULT_BC: f64 = 0.5;

/// `trajectory`'s `--max-range` when not given: 1000 yards imperial, 1000 metres metric, on
/// both surfaces (the CLI's clap default; its tests hold the two equal).
pub const TRAJECTORY_DEFAULT_MAX_RANGE: f64 = 1000.0;

/// MBA-1359: convert a `--zero-poi-up`/`--zero-poi-right` value (inches for imperial,
/// centimeters for metric — Kestrel-style small POI offsets) to meters.
pub fn zero_poi_display_to_metric(value: f64, units: UnitSystem) -> f64 {
    match units {
        UnitSystem::Imperial => value * 0.0254, // inches -> meters
        UnitSystem::Metric => value * 0.01,     // centimeters -> meters
    }
}

/// MBA-1396: convert a `--sight-offset` value (inches for imperial, millimeters for metric —
/// mount geometry, same units as `--sight-height`) to meters.
pub fn sight_offset_display_to_metric(value: f64, units: UnitSystem) -> f64 {
    match units {
        UnitSystem::Imperial => value * 0.0254, // inches -> meters
        UnitSystem::Metric => value * 0.001,    // millimeters -> meters
    }
}

/// Apply a command's `--pressure-type` to its `--pressure` (MBA-1416).
///
/// The calculator subcommands (`mpbr`, `come-ups`, `range-table`, and the rest) do not run
/// `trajectory`'s full station-conditions resolution — they take `--pressure` as given and hand
/// it straight to `AtmosphericConditions`. Before this, that meant they silently treated every
/// pressure as absolute station pressure, so a weather-report barometer value entered at
/// elevation was wrong by the ISA reduction on every command except `trajectory` and `zero`.
///
/// This applies just the QNH reduction, keyed off the command's own `--altitude`, so `qnh` means
/// the same thing everywhere it is accepted. `Absolute` (and an omitted flag) returns the
/// pressure untouched, which keeps every existing invocation byte-identical.
///
/// `pressure_display` and the returned pressure are in the command's display units (inHg
/// imperial / hPa metric), the units [`UnitConverter::resolve_pressure`] returns. The reduction
/// itself takes hPa: since MBA-1605 it is the altimeter-setting relation, which is not a plain
/// ratio, so an inHg value fed to it directly would come out badly wrong. The reduction runs on
/// the hPa value, and the display value is then scaled by the station/QNH ratio it found rather
/// than converted back from hPa: at sea level that ratio is exactly 1, so the reading comes back
/// bit-exact (an inHg value converted to hPa and back is not; 30.31 became 30.309999999999995),
/// and in metric the result is exactly the library's station pressure. `altitude_display` is
/// likewise in display units (feet imperial / meters metric) and is converted here, because
/// feeding feet to a reduction expecting meters would be a large and completely silent error.
pub fn apply_pressure_mode(
    pressure_display: f64,
    altitude_display: f64,
    mode: Option<PressureReferenceMode>,
    units: UnitSystem,
) -> f64 {
    match mode.unwrap_or(PressureReferenceMode::Absolute) {
        PressureReferenceMode::Absolute => pressure_display,
        PressureReferenceMode::Qnh => {
            let altitude_m = UnitConverter::altitude_to_metric(altitude_display, units);
            let qnh_hpa = UnitConverter::pressure_to_metric(pressure_display, units);
            let station_hpa =
                crate::atmosphere::reduce_qnh_to_station_pressure(qnh_hpa, altitude_m);
            pressure_display * (station_hpa / qnh_hpa)
        }
    }
}

/// A failed command's error as a terminal states it: a refusal of air that cannot exist aloft
/// names the temperature by `temperature_label`, in the run's `units`
/// ([`BallisticsError::in_terminal_words`]); a flight that left the modelled atmosphere names
/// its speeds in the run's units ([`FlightAboveAtmosphere::message_in`]); any other error, and
/// one already stated so, unchanged.
pub fn in_terminal_words(
    error: Box<dyn Error>,
    units: UnitSystem,
    temperature_label: &str,
) -> Box<dyn Error> {
    if let Some(flight) = FlightAboveAtmosphere::in_error(&*error) {
        // Stated once in the run's units; a message that already says more (a load's name, a
        // flag) keeps its own words around it.
        let words = flight.message_in(matches!(units, UnitSystem::Imperial));
        let message = error.to_string().replace(&flight.to_string(), &words);
        return message.into();
    }
    // An inner solve may already have applied its own station (notably the zero day).
    if let Some(named) = error.downcast_ref::<BallisticsError>() {
        if named
            .atmosphere_error()
            .is_some_and(|air| named.to_string() != air.to_string())
        {
            return error;
        }
    }
    match AtmosphereError::in_error(&*error) {
        Some(air) => {
            Box::new(air.temperature_refusal(AirField::named(temperature_label), air_units(units)))
        }
        None => error,
    }
}

/// A terminal's units for an air refusal.
fn air_units(units: UnitSystem) -> AirUnits {
    match units {
        UnitSystem::Imperial => AirUnits::IMPERIAL,
        UnitSystem::Metric => AirUnits::METRIC,
    }
}

/// The station a calculator command flies, in the run's display units, with the presence of
/// each reading and the name of each one the way the user can see it.
///
/// The CLI builds one from what was typed, a saved profile's stored weather and the command's
/// defaults; the browser terminal, which has no saved profiles, from what was typed and the
/// defaults alone ([`Self::from_flags`]).
#[derive(Debug, Clone, PartialEq)]
pub struct FlownStation {
    /// Temperature, °F / °C.
    pub temperature: f64,
    /// Station pressure, inHg / hPa: a QNH already reduced at `altitude`.
    pub pressure: f64,
    /// Relative humidity, percent, as the flight flies it: a sensor reading within 5 points of
    /// 0-100 % (`HUMIDITY_SENSOR_TOLERANCE_PERCENT`) has already been read as 0 or 100.
    pub humidity: f64,
    /// Altitude, feet / meters.
    pub altitude: f64,
    /// Which readings fly as given.
    pub presence: StationAtmospherePresence,
    /// Where each reading came from, in the order humidity, temperature, pressure, altitude:
    /// the flag, the profile field, or the density altitude that gave it.
    pub labels: [String; 4],
    /// Where the readings came from: a density altitude's station
    /// ([`StationOrigin::density_altitude`]), or the pressure as entered, a QNH before its
    /// reduction ([`StationOrigin::resolving`]), so a refusal quotes the QNH as typed.
    pub origin: Option<StationOrigin>,
}

impl FlownStation {
    /// The station a command flies from its typed station flags alone, each `None` when not
    /// typed, in the run's display units: a typed temperature, pressure or altitude flies as
    /// typed, checked by the one rule every surface applies and refused in the flag's words;
    /// an omitted one is the command's default (59 °F / 15 °C, 29.92 inHg / 1013.25 hPa,
    /// 50 %, 0). A declared QNH is reduced at the altitude ([`apply_pressure_mode`]).
    ///
    /// This is the station the CLI's commands resolve when no saved profile is loaded and no
    /// density altitude is given (`come-ups`, `range-table`, `compare`, `stability`), reading
    /// for reading.
    pub fn from_flags(
        temperature: Option<f64>,
        pressure: Option<f64>,
        pressure_type: Option<PressureReferenceMode>,
        humidity: Option<f64>,
        altitude: Option<f64>,
        units: UnitSystem,
    ) -> Result<Self, String> {
        let imperial = matches!(units, UnitSystem::Imperial);
        let temperature_value = UnitConverter::resolve_temperature(temperature, units)?;
        let pressure_value = UnitConverter::resolve_pressure(pressure, units)?;
        if let Some(value) = altitude {
            check_altitude_flag("--altitude", value, imperial)?;
        }
        let altitude_value = altitude.unwrap_or(0.0);
        let presence = StationAtmospherePresence::new(temperature.is_some(), pressure.is_some());
        Ok(Self {
            temperature: temperature_value,
            pressure: apply_pressure_mode(pressure_value, altitude_value, pressure_type, units),
            humidity: humidity.unwrap_or(DEFAULT_HUMIDITY_PERCENT),
            altitude: altitude_value,
            presence,
            labels: SHOT_AIR_FLAGS.map(String::from),
            // From the pressure as entered, a QNH before its reduction.
            origin: Some(StationOrigin::resolving(
                UnitConverter::pressure_to_metric(pressure_value, units),
                UnitConverter::altitude_to_metric(altitude_value, units),
                pressure_type.unwrap_or(PressureReferenceMode::Absolute),
                presence,
            )),
        })
    }

    /// The labels as the refusals take them.
    pub fn label_refs(&self) -> [&str; 4] {
        self.labels.each_ref().map(String::as_str)
    }

    /// The same air in metric (°C, hPa, percent, m), as the solvers take it.
    pub fn metric(&self, units: UnitSystem) -> AtmosphericConditions {
        AtmosphericConditions {
            temperature: UnitConverter::temperature_to_metric(self.temperature, units),
            pressure: UnitConverter::pressure_to_metric(self.pressure, units),
            humidity: self.humidity,
            altitude: UnitConverter::altitude_to_metric(self.altitude, units),
        }
    }

    /// Whether a solve of this air and one of `other` fly the same air.
    pub fn same_air(&self, other: &Self) -> bool {
        [
            (self.temperature, other.temperature),
            (self.pressure, other.pressure),
            (self.humidity, other.humidity),
            (self.altitude, other.altitude),
        ]
        .iter()
        .all(|(a, b)| a.to_bits() == b.to_bits())
            && self.presence == other.presence
    }

    /// Refuse `atmosphere` (this station's air as the command hands it to its solver) before
    /// any work, in a terminal's words: a humidity outside the sensor band, a temperature at
    /// or below absolute zero, a pressure at or below 0, a reading that is not finite, air that
    /// cannot exist. Each reading is named by [`Self::labels`], the temperature and pressure
    /// are the station values in the run's `units`.
    pub fn refuse(
        &self,
        atmosphere: &AtmosphericConditions,
        units: UnitSystem,
    ) -> Result<(), String> {
        let origin = self
            .origin
            .unwrap_or_else(|| atmosphere.station_origin(self.presence));
        match atmosphere.air_refusal_named_from(self.presence, origin, units, self.label_refs()) {
            Some(refusal) => Err(refusal.message().to_string()),
            None => Ok(()),
        }
    }

    /// An error a flight or a search of this air found after the station check, with its
    /// temperature named the same way: air that cannot exist aloft names the temperature by
    /// this station's temperature label, and a density altitude's temperature as that density
    /// altitude's.
    pub fn flight_error(
        &self,
        error: impl Into<Box<dyn Error>>,
        units: UnitSystem,
    ) -> Box<dyn Error> {
        let error = error.into();
        if let (Some(origin), Some(air)) = (self.origin, AtmosphereError::in_error(&*error)) {
            return Box::new(air.temperature_refusal_from(
                AirField::named(&self.labels[1]),
                air_units(units),
                origin.temperature,
            ));
        }
        in_terminal_words(error, units, &self.labels[1])
    }

    /// This air for a note, in the run's units: `95.0 °F, 25.50 inHg, 90.0 %, 5000 ft`.
    pub fn summary(&self, units: UnitSystem) -> String {
        let (temperature_unit, pressure_unit, pressure_digits, altitude_unit) = match units {
            UnitSystem::Imperial => ("°F", "inHg", 2, "ft"),
            UnitSystem::Metric => ("°C", "hPa", 1, "m"),
        };
        format!(
            "{:.1} {temperature_unit}, {:.*} {pressure_unit}, {:.1} %, {:.0} {altitude_unit}",
            self.temperature, pressure_digits, self.pressure, self.humidity, self.altitude
        )
    }
}

/// The output a command was asked for (`-o`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CommandFormat {
    /// The human-readable table.
    Table,
    /// One pretty-printed JSON document.
    Json,
    /// A header line and one line per row.
    Csv,
    /// The CLI's `-o pdf`: `come-ups`, `range-table` and `stability` print their table for it
    /// (only the dope card commands make a PDF), and `compare` refuses it.
    Pdf,
}

impl CommandFormat {
    /// Parse a `-o` value as the CLI spells it (`table`, `json`, `csv`, `pdf`), `None` for
    /// anything else.
    pub fn parse(value: &str) -> Option<Self> {
        match value {
            "table" => Some(Self::Table),
            "json" => Some(Self::Json),
            "csv" => Some(Self::Csv),
            "pdf" => Some(Self::Pdf),
            _ => None,
        }
    }
}

/// What a command prints: `stdout` is the CLI's standard output, byte for byte (the browser
/// terminal returns it), and `warnings` are the lines the CLI then prints to standard error,
/// each without its newline (a card that stopped short of its `--end`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommandOutput {
    /// The card in the requested format, every line ending in a newline.
    pub stdout: String,
    /// What the CLI writes to stderr after the card, one line each.
    pub warnings: Vec<String>,
}

/// Where a `ballistics` subcommand runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CommandAvailability {
    /// In the installed CLI and the browser terminal. `feature` names the Cargo feature that
    /// builds the command into the browser terminal (all of them are in `wasm-terminal`);
    /// `None` for a command that is always built in.
    Browser {
        /// The `wasm-*` feature, or `None` when the command is never gated.
        feature: Option<&'static str>,
    },
    /// In the installed CLI only.
    CliOnly,
}

/// One `ballistics` subcommand, by the name the CLI takes it under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CliCommand {
    /// The subcommand as typed: `come-ups`, `wind-card`.
    pub name: &'static str,
    /// Whether the browser terminal runs it.
    pub availability: CommandAvailability,
}

const fn browser(name: &'static str, feature: &'static str) -> CliCommand {
    CliCommand {
        name,
        availability: CommandAvailability::Browser {
            feature: Some(feature),
        },
    }
}

const fn cli_only(name: &'static str) -> CliCommand {
    CliCommand {
        name,
        availability: CommandAvailability::CliOnly,
    }
}

/// Every subcommand of the installed `ballistics` CLI, in the order its help lists them, and
/// whether the browser terminal runs it. The CLI's own tests hold this list to its command
/// enum, so a subcommand added later is listed here or the build's tests fail; the browser
/// terminal answers a [`CommandAvailability::CliOnly`] command by pointing at the installed CLI
/// ([`not_in_browser_message`]) rather than calling it unknown.
pub const CLI_COMMANDS: &[CliCommand] = &[
    cli_only("solve-json"),
    cli_only("mcp"),
    cli_only("login"),
    cli_only("logout"),
    cli_only("recommend-powder"),
    cli_only("recommend-twist"),
    cli_only("recommend-col"),
    cli_only("calibrate-bc"),
    CliCommand {
        name: "trajectory",
        availability: CommandAvailability::Browser { feature: None },
    },
    browser("monte-carlo", "wasm-monte-carlo"),
    browser("zero", "wasm-zero"),
    browser("estimate-bc", "wasm-estimate-bc"),
    browser("bc-convert", "wasm-bc-convert"),
    cli_only("generate-bc-segments"),
    browser("true-velocity", "wasm-truing"),
    browser("true-wind", "wasm-truing"),
    cli_only("plan-truing"),
    cli_only("tall-target"),
    cli_only("mpbr"),
    browser("come-ups", "wasm-come-ups"),
    cli_only("dsf"),
    browser("lead", "wasm-lead"),
    browser("powder", "wasm-powder"),
    browser("recoil", "wasm-recoil"),
    browser("power-factor", "wasm-power-factor"),
    cli_only("wind-card"),
    browser("stability", "wasm-stability"),
    browser("range-table", "wasm-range-table"),
    browser("compare", "wasm-compare"),
    cli_only("profile"),
    browser("drag-curve", "wasm-drag-curve"),
    cli_only("hold-corridor"),
    cli_only("mark-to-range"),
    cli_only("bdc-match"),
    cli_only("optimal-zero"),
    cli_only("explain"),
    cli_only("tolerance"),
    cli_only("error-budget"),
    browser("reticle", "wasm-reticle"),
    cli_only("dial-plan"),
    cli_only("adaptive-card"),
    cli_only("completions"),
];

/// The listed subcommand named `name`, if the CLI has one.
pub fn cli_command(name: &str) -> Option<&'static CliCommand> {
    CLI_COMMANDS.iter().find(|command| command.name == name)
}

/// How to get the installed CLI, as the README gives it: the download page first (most people
/// who reach this have no Rust toolchain), the shell installer, then crates.io.
const CLI_INSTALL_HINT: &str = "Download it for your system at https://ballistics.zip, or \
     install it with `cargo install ballistics-engine`.\nIn a Unix shell: curl --proto '=https' \
     --tlsv1.2 -sSf https://ballistics.zip/install.sh | sh";

/// The one rule for a barrel twist rate on every command that takes one: a number of inches
/// (imperial) or millimetres (metric) per turn, finite and above zero. A twist of zero or less
/// is no barrel: refused in the words the library's own truing request validation uses.
pub fn check_twist_rate(value: f64) -> Result<f64, String> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(TWIST_RATE_REFUSAL.to_string())
    }
}

/// Why [`check_twist_rate`] refuses a twist.
pub const TWIST_RATE_REFUSAL: &str = "twist rate must be positive and finite";

/// What `monte-carlo` prints when `--sight-height` is typed for a level shot outside `--wez`, on
/// both terminals. The command solves no zero and its results are each shot's departure from the
/// unperturbed one, so the sight height cancels unless `--cant` turns the bore about the line of
/// sight or a `--wez` sweep centers its target box on that line. Disclosed, not refused: the flag
/// is a real input whenever either is in play.
pub const MONTE_CARLO_LEVEL_SIGHT_HEIGHT_NOTE: &str = "note: --sight-height changes nothing on a level shot without --auto-zero or --wez: monte-carlo then solves no zero, so it moves only a canted shot or the --wez target box";

/// What `estimate-bc` refuses with when it was given no drop data and no velocity data, on both
/// terminals.
pub const ESTIMATE_BC_NO_DATA_REFUSAL: &str = "No data provided. Supply drop data (--data \"d,drop;...\" or --distance1/--drop1/--distance2/--drop2) and/or velocity data (--velocity-data \"d,vel;...\").";

/// `monte-carlo --auto-zero`: the bore angle, degrees, that zeroes the command's rifle at
/// `zero_range_m`, the angle every shot then disperses about, as `trajectory --auto-zero`
/// zeroes: `inputs` is the command's unperturbed shot (its bore height above the ground, its
/// sight height, its load and its air, the 15 °C / 1013.25 hPa sea-level air every Monte Carlo
/// shot flies), zeroed level (no cant) through `wind`, the line of sight
/// `inputs.sight_height` above the bore. Shared by the CLI and the browser terminal.
///
/// Up to 0.52.0 the command had no zero: its default `--angle 0` holds the bore level from
/// 1.5 m above the ground, so every shot at a target past about 400 m fell short.
pub fn monte_carlo_zero_angle_deg(
    inputs: &crate::BallisticInputs,
    wind: &crate::WindConditions,
    zero_range_m: f64,
) -> Result<f64, BallisticsError> {
    let zero_inputs = crate::BallisticInputs {
        muzzle_angle: 0.0,
        cant_angle: 0.0,
        ..inputs.clone()
    };
    let atmosphere = AtmosphericConditions {
        temperature: zero_inputs.temperature,
        pressure: zero_inputs.pressure,
        humidity: zero_inputs.humidity_percent,
        altitude: zero_inputs.altitude,
    };
    let line_of_sight_m = zero_inputs.muzzle_height + zero_inputs.sight_height;
    crate::calculate_zero_angle_with_resolved_conditions(
        zero_inputs,
        zero_range_m,
        line_of_sight_m,
        wind.clone(),
        atmosphere,
    )
    .map(f64::to_degrees)
}

/// The mark `monte-carlo`'s summary puts after a measured radius that rests on fewer than
/// [`crate::monte_carlo::MEASURED_PERCENTILE_MIN_SHOTS_BEYOND`] shots beyond it.
pub const MONTE_CARLO_UNSUPPORTED_MARK: char = '*';

/// The rows `monte-carlo`'s summary prints for its group's miss radii, on both terminals: the
/// measured and Rayleigh figures of [`crate::cli_api::MonteCarloResults::target_plane_dispersion`]
/// side by side, in yards or metres. A measured radius that
/// [`RadialDispersion::measured_is_supported`](crate::monte_carlo::RadialDispersion::measured_is_supported)
/// does not support carries [`MONTE_CARLO_UNSUPPORTED_MARK`], explained by
/// [`monte_carlo_dispersion_footnote`]. With fewer than two shots at the target, one row says
/// N/A. No row is wider than 39 columns, so the CLI's 40-column summary box keeps its width.
pub fn monte_carlo_dispersion_rows(
    dispersion: Option<&crate::monte_carlo::RadialDispersion>,
    units: UnitSystem,
) -> Vec<String> {
    let Some(d) = dispersion else {
        return vec![" Radii about mean point of impact:  N/A".to_string()];
    };
    let unit = match units {
        UnitSystem::Imperial => "yd",
        UnitSystem::Metric => "m",
    };
    let distance = |m: f64| format!("{:.2}", UnitConverter::distance_from_metric(m, units));
    // (measured value, its mark) and the Rayleigh value.
    let row = |label: &str, measured: Option<(f64, char)>, rayleigh: f64| {
        let (measured, mark) = measured.map_or((String::new(), ' '), |(value, mark)| {
            (distance(value), mark)
        });
        format!(" {label:<19}{measured:>8}{mark}{:>9}", distance(rayleigh))
    };
    let percentile = |value: f64, p: f64| {
        let mark = if d.measured_is_supported(p) {
            ' '
        } else {
            MONTE_CARLO_UNSUPPORTED_MARK
        };
        Some((value, mark))
    };
    vec![
        format!(" Radii about mean point of impact ({unit})"),
        format!(
            " {:<19}{:>8} {:>9}",
            format!("{} shots", d.n),
            "Measured",
            "Rayleigh"
        ),
        row("R50:", percentile(d.r50, 0.5), d.rayleigh_r50),
        // The mean radius uses every shot: no percentile rule, never marked.
        row(
            "Mean Radius:",
            Some((d.mean_radius, ' ')),
            d.rayleigh_mean_radius,
        ),
        row("R90:", percentile(d.r90, 0.9), d.rayleigh_r90),
        row("R95:", percentile(d.r95, 0.95), d.rayleigh_r95),
        row("R99:", percentile(d.r99, 0.99), d.rayleigh_r99),
        row("Sigma:", None, d.rayleigh_sigma),
        // The chi-square interval for the true sigma, one row under it: "lower - upper".
        format!(
            " {:<19}{:>18}",
            format!("Sigma {:.0}% CI:", d.sigma_confidence * 100.0),
            format!(
                "{} - {}",
                distance(d.rayleigh_sigma_lower),
                distance(d.rayleigh_sigma_upper)
            ),
        ),
    ]
    .into_iter()
    .map(|row| row.trim_end().to_string())
    .collect()
}

/// The line under `monte-carlo`'s summary explaining [`MONTE_CARLO_UNSUPPORTED_MARK`], when
/// [`monte_carlo_dispersion_rows`] marked any measured radius; `None` when it marked none.
pub fn monte_carlo_dispersion_footnote(
    dispersion: Option<&crate::monte_carlo::RadialDispersion>,
) -> Option<String> {
    let d = dispersion?;
    let marked = [0.5, 0.9, 0.95, 0.99]
        .iter()
        .any(|&p| !d.measured_is_supported(p));
    marked.then(|| {
        format!(
            "{MONTE_CARLO_UNSUPPORTED_MARK} Rests on fewer than {} shots beyond it: the Rayleigh \
             figure is the better estimate.",
            crate::monte_carlo::MEASURED_PERCENTILE_MIN_SHOTS_BEYOND
        )
    })
}

/// Why `lead` refuses `--sight-height` on both terminals. Lead flies the bore level and solves
/// no zero, and its answer is a time of flight and the lateral lead it gives, so no sight height
/// can move it: a typed one would be an input silently ignored.
pub const LEAD_SIGHT_HEIGHT_REFUSAL: &str =
    "lead solves no zero, so a sight height cannot change its answer; leave --sight-height off";

/// One wind direction a terminal was given (`--wind-direction`, or a `--wind-segment` angle), in
/// the frame `--wind-ref` names, as the shooter-relative wind-FROM degrees the solvers take.
///
/// Shooter mode returns `direction_deg` untouched. Compass mode refuses a clock position
/// (`entered_as_clock`: a clock position is shooter-relative by definition) and a missing
/// `--shot-direction` (it never treats a bearing as shooter-relative), then re-references the
/// bearing with [`crate::wind::compass_bearing_to_shooter_relative_deg`]. The CLI and the browser
/// terminal both resolve every wind direction here, so they refuse in the same words.
pub fn resolve_wind_reference(
    reference: crate::wind::WindReference,
    direction_deg: f64,
    entered_as_clock: bool,
    shot_direction_deg: Option<f64>,
) -> Result<f64, String> {
    match reference {
        crate::wind::WindReference::Shooter => Ok(direction_deg),
        crate::wind::WindReference::Compass => {
            if entered_as_clock {
                return Err(
                    "clock positions are shooter-relative by definition; use degrees \
                     with --wind-ref compass"
                        .to_string(),
                );
            }
            let Some(azimuth) = shot_direction_deg else {
                return Err(
                    "--wind-ref compass requires --shot-direction (earth-fixed wind \
                     bearings are re-referenced against the shot azimuth; omitting it would \
                     silently treat bearings as shooter-relative)"
                        .to_string(),
                );
            };
            Ok(crate::wind::compass_bearing_to_shooter_relative_deg(
                direction_deg,
                azimuth,
            ))
        }
    }
}

/// `trajectory`'s `--wind-layer` values as engine layers: each parsed by
/// [`crate::wind_shear::parse_wind_layer_str_detailed`] (`imperial`: mph and feet) and its
/// angle resolved by [`resolve_wind_reference`], as `--wind-segment`'s are. Two layers at one
/// height are refused, naming both as typed. Shared by the CLI and the browser terminal.
pub fn parse_wind_layer_flags(
    values: &[String],
    imperial: bool,
    reference: crate::wind::WindReference,
    shot_direction_deg: Option<f64>,
) -> Result<Vec<crate::wind_shear::WindLayer>, String> {
    let mut layers: Vec<crate::wind_shear::WindLayer> = Vec::with_capacity(values.len());
    for value in values {
        let (mut layer, was_clock) =
            crate::wind_shear::parse_wind_layer_str_detailed(value, imperial)?;
        layer.direction_deg = resolve_wind_reference(
            reference,
            layer.direction_deg,
            was_clock,
            shot_direction_deg,
        )?;
        if let Some(first) = layers.iter().position(|l| l.altitude_m == layer.altitude_m) {
            return Err(format!(
                "--wind-layer {} and --wind-layer {value} are at one height: each height can \
                 carry one layer",
                values[first]
            ));
        }
        layers.push(layer);
    }
    Ok(layers)
}

/// What `trajectory` was given for wind shear, as the CLI and the browser terminal check it
/// ([`check_trajectory_wind_shear`]).
#[derive(Debug, Clone, Copy)]
pub struct TrajectoryWindShearFlags<'a> {
    /// `--enable-wind-shear`.
    pub enable_wind_shear: bool,
    /// `--wind-shear-model`, canonical.
    pub model: &'a str,
    /// `--latitude`, degrees.
    pub latitude_deg: Option<f64>,
    /// How many `--wind-layer`s.
    pub layer_count: usize,
    /// A nonzero `--wind-speed`, a `--wind-direction` or a nonzero `--wind-vertical`.
    pub entered_wind: bool,
    /// Any `--wind-segment`.
    pub wind_segments: bool,
}

/// Whether `trajectory`'s wind shear flags can be flown, in the flags' words. Shared by the
/// CLI and the browser terminal, so they refuse alike:
///
/// * `--wind-layer` needs `--enable-wind-shear --wind-shear-model custom_layers`, which needs
///   at least one `--wind-layer`; the layers are the wind, so they refuse `--wind-speed`,
///   `--wind-direction`, `--wind-vertical` and `--wind-segment` beside them;
/// * `--wind-shear-model ekman_spiral` needs `--latitude`, at least 5 degrees from the equator.
///
/// The model is read only with `--enable-wind-shear`.
pub fn check_trajectory_wind_shear(flags: TrajectoryWindShearFlags<'_>) -> Result<(), String> {
    let model = if flags.enable_wind_shear {
        flags.model
    } else {
        "none"
    };
    if flags.layer_count > 0 && model != "custom_layers" {
        return Err(
            "--wind-layer is flown only by --enable-wind-shear --wind-shear-model custom_layers; \
             add them, or leave the layers out"
                .to_string(),
        );
    }
    match model {
        "custom_layers" => {
            if flags.layer_count == 0 {
                return Err(
                    "--wind-shear-model custom_layers needs at least one --wind-layer \
                     SPEED:ANGLE:HEIGHT: the layers are the wind"
                        .to_string(),
                );
            }
            if flags.entered_wind || flags.wind_segments {
                return Err(
                    "--wind-layer is the wind: give the layers, or --wind-speed, \
                     --wind-direction, --wind-vertical and --wind-segment, not both"
                        .to_string(),
                );
            }
        }
        "ekman_spiral" => {
            let Some(latitude_deg) = flags.latitude_deg else {
                return Err(
                    "--wind-shear-model ekman_spiral needs --latitude: the Ekman layer's depth, \
                     its geostrophic wind and which way it turns all follow from the Coriolis \
                     parameter f = 2 Omega sin(latitude)"
                        .to_string(),
                );
            };
            crate::wind_shear::check_ekman_latitude(latitude_deg)
                .map_err(|error| format!("--latitude: {error}"))?;
        }
        _ => {}
    }
    Ok(())
}

/// `trajectory --enable-coriolis` without `--latitude`, refused in the flags' words. Shared by
/// the CLI and the browser terminal ([`check_trajectory_coriolis`]).
pub const CORIOLIS_NEEDS_LATITUDE: &str =
    "--enable-coriolis needs --latitude: the Coriolis deflection follows from the latitude, \
     which has no default; add --latitude <DEGREES> (and --shot-direction <DEGREES>, else the \
     shot is taken as due north)";

/// Whether `trajectory`'s Coriolis flags can be flown: `--enable-coriolis` needs `--latitude`.
/// Up to 0.52.0 the flag alone flew no Coriolis at all and said nothing (the solver applies
/// Coriolis only with a latitude), though its help said it required one. Shared by the CLI and
/// the browser terminal, so they refuse alike, before anything is solved or sent.
pub fn check_trajectory_coriolis(
    enable_coriolis: bool,
    latitude_deg: Option<f64>,
) -> Result<(), String> {
    if enable_coriolis && latitude_deg.is_none() {
        return Err(CORIOLIS_NEEDS_LATITUDE.to_string());
    }
    Ok(())
}

/// What the browser terminal says for a CLI subcommand it does not run: a
/// [`CommandAvailability::CliOnly`] command, or a browser command this build of the terminal
/// was built without (its `wasm-*` feature off). Ends in a newline.
pub fn not_in_browser_message(command: &CliCommand) -> String {
    match command.availability {
        CommandAvailability::CliOnly => format!(
            "'{}' runs in the installed `ballistics` CLI, not in the browser terminal.\n\
             {CLI_INSTALL_HINT}\n",
            command.name
        ),
        CommandAvailability::Browser { feature } => format!(
            "'{}' is not built into this browser terminal{}. It also runs in the installed \
             `ballistics` CLI.\n{CLI_INSTALL_HINT}\n",
            command.name,
            feature
                .map(|feature| format!(" (it needs the `{feature}` feature)"))
                .unwrap_or_default()
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_listed_name_is_unique() {
        let mut names: Vec<&str> = CLI_COMMANDS.iter().map(|command| command.name).collect();
        names.sort_unstable();
        let before = names.len();
        names.dedup();
        assert_eq!(names.len(), before, "a CLI command is listed twice");
    }

    #[test]
    fn the_cli_only_message_names_the_command_and_how_to_install_the_cli() {
        let message = not_in_browser_message(cli_command("mpbr").expect("mpbr is listed"));
        assert_eq!(
            message,
            "'mpbr' runs in the installed `ballistics` CLI, not in the browser terminal.\n\
             Download it for your system at https://ballistics.zip, or install it with \
             `cargo install ballistics-engine`.\n\
             In a Unix shell: curl --proto '=https' --tlsv1.2 -sSf \
             https://ballistics.zip/install.sh | sh\n"
        );
        assert!(cli_command("no-such-command").is_none());
    }

    /// The installer is fetched from its own path: the bare domain serves the HTML download
    /// page, which piped into `sh` is no installer.
    #[test]
    fn the_install_hint_pipes_the_installer_script_not_the_page() {
        let (piped, _) = CLI_INSTALL_HINT
            .split_once(" | sh")
            .expect("the hint has the one-liner");
        assert!(
            piped.ends_with("https://ballistics.zip/install.sh"),
            "{piped}"
        );
    }

    #[test]
    fn the_shared_defaults_are_one_load_in_either_unit_system() {
        assert_eq!(default_sight_height(UnitSystem::Imperial), 2.0);
        assert_eq!(default_sight_height(UnitSystem::Metric), 50.0);
        assert_eq!(trajectory_default_velocity(UnitSystem::Imperial), 2800.0);
        assert_eq!(trajectory_default_velocity(UnitSystem::Metric), 853.44);
    }

    #[test]
    fn a_twist_rate_must_be_positive_and_finite() {
        assert_eq!(check_twist_rate(10.0), Ok(10.0));
        assert_eq!(check_twist_rate(1219.2), Ok(1219.2));
        for bad in [0.0, -10.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                check_twist_rate(bad),
                Err("twist rate must be positive and finite".to_string())
            );
        }
    }

    #[test]
    fn a_gated_out_browser_command_names_its_feature() {
        let message = not_in_browser_message(cli_command("come-ups").expect("come-ups is listed"));
        assert!(
            message.starts_with(
                "'come-ups' is not built into this browser terminal (it needs the \
                 `wasm-come-ups` feature)."
            ),
            "{message}"
        );
    }

    /// An omitted pressure is the ICAO standard 1013.25 hPa in either unit system, to the bit,
    /// once converted the way every surface converts it. The imperial one was the rounded
    /// 29.92 inHg, 1013.2079 hPa, before 0.53.0, so the same shot flew other air in imperial.
    #[test]
    fn an_omitted_pressure_is_1013_25_hpa_in_both_unit_systems() {
        for units in [UnitSystem::Imperial, UnitSystem::Metric] {
            let entered = UnitConverter::resolve_pressure(None, units).unwrap();
            assert_eq!(
                UnitConverter::pressure_to_metric(entered, units).to_bits(),
                1013.25_f64.to_bits(),
                "{units:?}: {entered}"
            );
        }
    }

    /// The station the browser terminal flies from flags alone: defaults where nothing was
    /// typed, a typed reading checked in the flag's words, a QNH reduced at the altitude.
    #[test]
    fn a_station_from_flags_defaults_checks_and_reduces() {
        let omitted =
            FlownStation::from_flags(None, None, None, None, None, UnitSystem::Imperial).unwrap();
        assert_eq!(
            (
                omitted.temperature,
                omitted.pressure,
                omitted.humidity,
                omitted.altitude
            ),
            (59.0, crate::constants::STANDARD_PRESSURE_INHG, 50.0, 0.0)
        );
        assert_eq!(omitted.presence, StationAtmospherePresence::NEITHER);
        let metric =
            FlownStation::from_flags(None, None, None, None, None, UnitSystem::Metric).unwrap();
        assert_eq!((metric.temperature, metric.pressure), (15.0, 1013.25));

        let qnh = FlownStation::from_flags(
            Some(20.0),
            Some(1013.25),
            Some(PressureReferenceMode::Qnh),
            Some(30.0),
            Some(1500.0),
            UnitSystem::Metric,
        )
        .unwrap();
        assert_eq!(
            qnh.pressure.to_bits(),
            crate::atmosphere::reduce_qnh_to_station_pressure(1013.25, 1500.0).to_bits()
        );
        assert_eq!(qnh.presence, StationAtmospherePresence::BOTH);

        let refused =
            FlownStation::from_flags(None, Some(-1.0), None, None, None, UnitSystem::Imperial)
                .unwrap_err();
        assert!(refused.starts_with("--pressure"), "{refused}");
    }

    /// The dispersion rows line up under the summary box's value column, stay inside its 40
    /// columns, and mark exactly the measured percentiles with fewer than 10 shots beyond them.
    #[test]
    fn monte_carlo_dispersion_rows_mark_unsupported_percentiles() {
        // 150 shots: R50 and R90 supported, R95 (7.5 beyond) and R99 (1.5 beyond) not.
        let x: Vec<f64> = (0..150).map(|i| (i as f64 * 0.37).sin() * 0.2).collect();
        let y: Vec<f64> = (0..150).map(|i| (i as f64 * 0.73).cos() * 0.1).collect();
        let d = crate::monte_carlo::radial_dispersion(&x, &y).unwrap();
        let rows = monte_carlo_dispersion_rows(Some(&d), UnitSystem::Metric);
        assert_eq!(rows[0], " Radii about mean point of impact (m)");
        assert_eq!(rows[1], " 150 shots          Measured  Rayleigh");
        let marked: Vec<bool> = rows[2..7].iter().map(|row| row.contains('*')).collect();
        assert_eq!(marked, [false, false, false, true, true], "{rows:#?}");
        assert!(rows[2].starts_with(" R50:"));
        assert!(rows[7].starts_with(" Sigma:"));
        assert!(rows[8].starts_with(" Sigma 90% CI:"), "{rows:#?}");
        assert!(rows[8].contains(" - "), "{rows:#?}");
        assert!(rows[8].starts_with(" Sigma 90% CI:"), "{rows:#?}");
        assert!(rows[8].contains(" - "), "{rows:#?}");
        for row in &rows {
            assert!(row.chars().count() <= 39, "{row:?}");
            assert_eq!(row.trim_end(), row);
        }
        // The measured column ends where the box's other values end (column 28).
        assert_eq!(
            rows[2].find(&format!("{:.2}", d.r50)).unwrap() + format!("{:.2}", d.r50).len(),
            28
        );
        assert_eq!(
            monte_carlo_dispersion_footnote(Some(&d)).as_deref(),
            Some(
                "* Rests on fewer than 10 shots beyond it: the Rayleigh figure is the better \
                 estimate."
            )
        );

        let imperial = monte_carlo_dispersion_rows(Some(&d), UnitSystem::Imperial);
        assert_eq!(imperial[0], " Radii about mean point of impact (yd)");
        assert!(imperial[2].ends_with(&format!("{:.2}", d.rayleigh_r50 / 0.9144)));

        // 1000 shots support every percentile: no mark, no footnote.
        let x: Vec<f64> = (0..1000).map(|i| (i as f64 * 0.37).sin()).collect();
        let y: Vec<f64> = (0..1000).map(|i| (i as f64 * 0.73).cos()).collect();
        let d = crate::monte_carlo::radial_dispersion(&x, &y).unwrap();
        let rows = monte_carlo_dispersion_rows(Some(&d), UnitSystem::Imperial);
        assert!(rows.iter().all(|row| !row.contains('*')), "{rows:#?}");
        assert_eq!(monte_carlo_dispersion_footnote(Some(&d)), None);

        assert_eq!(
            monte_carlo_dispersion_rows(None, UnitSystem::Imperial),
            [" Radii about mean point of impact:  N/A"]
        );
        assert_eq!(monte_carlo_dispersion_footnote(None), None);
    }
}
