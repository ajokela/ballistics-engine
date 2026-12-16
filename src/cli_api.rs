// CLI API module - provides simplified interfaces for command-line tool
use crate::atmosphere::{
    AtmosphereError, KernelAtmosphere, PressureReferenceMode, RelativeHumidity, StationAir,
    StationAtmospherePresence, StationOrigin, StationPressureOrigin, DEFAULT_HUMIDITY_PERCENT,
};
use crate::cluster_bc::ClusterBCDegradation;
use crate::gravity::Gravity;
use crate::mc_stats::{wilson_interval, BernoulliConfidenceSequence, ConfidenceLevel, Welford};
use crate::pitch_damping::{calculate_pitch_damping_coefficient, PitchDampingCoefficients};
use crate::precession_nutation::{
    calculate_combined_angular_motion, projectile_moments_of_inertia, AngularState,
    PrecessionNutationParams,
};
use crate::trajectory_observation::{bracket_param, Bracket, TrajectoryTermination};
use crate::trajectory_sampling::{
    projected_sample_count, sample_trajectory_with_crossings, TrajectoryData, TrajectoryOutputs,
    TrajectorySample,
};
use crate::wind_shear::WindShearModel;
use crate::DragModel;
use nalgebra::{Vector3, Vector6};
use std::error::Error;
use std::fmt;

/// Unit system for CLI-style inputs and outputs.
///
/// The single crate-wide unit-system selector, shared by the CLI binary
/// (`--units`), the truing core ([`crate::truing`]) and the WEZ sweep core
/// ([`crate::wez`]). It only selects how user-facing quantities are
/// interpreted and displayed; the solver itself always works in SI.
///
/// Variant order (Metric first) is load-bearing for the CLI: clap lists
/// `--units` possible values in declaration order.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
pub enum UnitSystem {
    /// Metric units (velocity in m/s, mass in grams, distance in meters, diameter in mm, Celsius)
    Metric,
    /// Imperial units (velocity in fps, mass in grains, distance in yards, diameter in inches, Fahrenheit)
    Imperial,
}

// Output format for results
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OutputFormat {
    Table,
    Json,
    Csv,
}

/// Which standard atmosphere a ballistic coefficient's numeric value is referenced to
/// (MBA-1365).
///
/// A BC is not a pure property of the bullet — it also encodes an assumed reference air
/// density. This engine's retardation constant ([`crate::constants::CD_TO_RETARD`]) is
/// calibrated against the ICAO Standard Atmosphere's sea-level density
/// ([`crate::constants::ICAO_DENSITY_LB_FT3`]), which most modern published BCs already
/// assume. Some vendors (notably Sierra, Hornady, and Barnes for many bullets) instead
/// publish BCs referenced to the older, less dense Army Standard Metro atmosphere
/// ([`crate::constants::ASM_DENSITY_LB_FT3`]). Feeding an ASM-referenced BC into this
/// engine as if it were ICAO-referenced under-predicts drag by about 1.8% — declaring
/// `ArmyStandardMetro` here corrects for that exactly once, at input normalization (see
/// [`crate::constants::ASM_TO_ICAO_BC`] and `TrajectorySolver::new`).
///
/// Does not apply when a custom drag table (`BallisticInputs::custom_drag_table`) is flown as
/// the projectile's own curve: that path divides by sectional density, not a BC value, so no
/// BC reference conversion is physically meaningful there (see
/// `BallisticInputs::bc_reference_standard_inert_warning`). A table flown as a reference curve
/// (`BallisticInputs::custom_drag_reference`) divides by the BC exactly as a built-in model
/// does, so the conversion applies to it as it does to a G-model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
pub enum BcReferenceStandard {
    /// The ICAO Standard Atmosphere reference density — matches this engine's
    /// retardation constant. The default; byte-identical to pre-MBA-1365 behavior.
    #[default]
    Icao,
    /// The (older) Army Standard Metro reference density used by some vendor-published
    /// BCs (e.g. many Sierra/Hornady/Barnes bullets).
    ArmyStandardMetro,
}

/// Shared text for the MBA-1365 "`--bc-reference army-standard-metro` is inert" warning —
/// single source of truth for every surface that can trigger it (native CLI, WASM,
/// [`BallisticInputs::bc_reference_standard_inert_warning`]) so the wording can't drift.
pub const BC_REFERENCE_STANDARD_INERT_WARNING: &str =
    "warning: --bc-reference army-standard-metro has no effect together with a custom drag \
     table (--drag-table): the deck's Cd is divided by sectional density, not a BC value, so \
     no BC-reference conversion applies";

// Error type for CLI operations
#[derive(Debug)]
pub struct BallisticsError {
    message: String,
    atmosphere: Option<crate::atmosphere::AtmosphereError>,
    flight: Option<crate::atmosphere::FlightAboveAtmosphere>,
}

impl BallisticsError {
    /// The flight refusal behind this error, when a solve's flight left the atmosphere this
    /// engine models ([`crate::atmosphere::FlightAboveAtmosphere`]): its speeds are wrong, not its
    /// air. Up to 0.52.0 such a flight was refused as air that cannot exist aloft, on the
    /// temperature ([`Self::atmosphere_error`]).
    pub fn flight_above_atmosphere(&self) -> Option<&crate::atmosphere::FlightAboveAtmosphere> {
        self.flight.as_ref()
    }

    /// The atmosphere refusal behind this error, when a solve refused its air: today, air that
    /// cannot exist aloft ([`crate::AtmosphereErrorReason::AirAloftBelowAbsoluteZero`]), which a
    /// trajectory kernel finds only in flight. A surface that names its readings states it in its
    /// own words with [`crate::AtmosphereError::refusal_in`]; the message is its `Display`.
    pub fn atmosphere_error(&self) -> Option<&crate::atmosphere::AtmosphereError> {
        self.atmosphere.as_ref()
    }

    /// This error as a terminal (the native CLI, the browser terminal) states it, as it states
    /// every refusal of its air ([`AtmosphericConditions::air_refusal_named`]): a refusal of air
    /// that cannot exist aloft names the temperature by `temperature_label` (the flag, saved
    /// profile field or CSV column it came from), in the run's `units`, with the height in feet
    /// or metres:
    ///
    /// ```text
    /// --temperature = -441.67 °F: the air aloft would fall below absolute zero: from this
    /// temperature the standard lapse reaches 0 K at 5049 ft above mean sea level, which this
    /// flight reaches (check the temperature and its unit)
    /// ```
    ///
    /// Any other error, and one already stated in a terminal's words, is returned unchanged;
    /// [`Self::atmosphere_error`] still carries the refusal.
    pub fn in_terminal_words(mut self, units: UnitSystem, temperature_label: &str) -> Self {
        // A flight that left the atmosphere, in the run's units (fps, mph and feet imperial).
        if let Some(flight) = &self.flight {
            if self.message == flight.to_string() {
                self.message = flight.message_in(matches!(units, UnitSystem::Imperial));
            }
        }
        if let Some(error) = &self.atmosphere {
            if error.reason() == crate::AtmosphereErrorReason::AirAloftBelowAbsoluteZero
                && self.message == error.to_string()
            {
                self.message = format!(
                    "{temperature_label} = {}: {}",
                    terminal_temperature_text(error.value(), units),
                    error.explanation_in(terminal_altitude_unit(units))
                );
            }
        }
        self
    }
}

impl fmt::Display for BallisticsError {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl Error for BallisticsError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match (&self.atmosphere, &self.flight) {
            (Some(error), _) => Some(error as &(dyn Error + 'static)),
            (None, Some(flight)) => Some(flight as &(dyn Error + 'static)),
            (None, None) => None,
        }
    }
}

impl From<String> for BallisticsError {
    fn from(msg: String) -> Self {
        BallisticsError {
            message: msg,
            atmosphere: None,
            flight: None,
        }
    }
}

impl From<&str> for BallisticsError {
    fn from(msg: &str) -> Self {
        BallisticsError {
            message: msg.to_string(),
            atmosphere: None,
            flight: None,
        }
    }
}

impl From<crate::atmosphere::AtmosphereError> for BallisticsError {
    fn from(error: crate::atmosphere::AtmosphereError) -> Self {
        BallisticsError {
            message: error.to_string(),
            atmosphere: Some(error),
            flight: None,
        }
    }
}

impl From<crate::atmosphere::FlightAboveAtmosphere> for BallisticsError {
    fn from(flight: crate::atmosphere::FlightAboveAtmosphere) -> Self {
        BallisticsError {
            message: flight.to_string(),
            atmosphere: None,
            flight: Some(flight),
        }
    }
}

/// Which plane sampled drop values are referenced to (MBA-1403).
///
/// See [`BallisticInputs::drops_reference`]. This is an output-mode toggle for the
/// trajectory sampler, not new plane machinery: the solver implements incline as gravity
/// rotation into the shot frame, so sampled drop is already perpendicular to the LOS and
/// the JBM-equivalent "target" mode is a `1 / cos(shooting_angle)` reference transform
/// plus relabeling.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DropsReference {
    /// Drop measured perpendicular to the line of sight (the historical default).
    #[default]
    Los,
    /// Drop measured vertically in the target plane (JBM's "target plane" reference):
    /// the LOS-perpendicular drop scaled by `1 / cos(shooting_angle)`.
    Target,
}

// Ballistic input parameters - MBA-151 Reconciled Structure
// Unified structure used by both ballistics-engine and ballistics_rust
// Duplicates removed, all necessary fields included
#[derive(Debug, Clone)]
pub struct BallisticInputs {
    // Core ballistics parameters (using intuitive names)
    pub bc_value: f64,      // Ballistic coefficient (G1, G7, etc.)
    pub bc_type: DragModel, // Drag model (G1, G7, G8, etc.)
    /// Which standard atmosphere `bc_value`/`bc_segments`/`bc_segments_data` are
    /// referenced to (MBA-1365). `Icao` (the default) is a no-op; `ArmyStandardMetro`
    /// is converted to the ICAO reference exactly once, in `TrajectorySolver::new`,
    /// before any retardation math runs. See [`BcReferenceStandard`].
    pub bc_reference_standard: BcReferenceStandard,
    pub bullet_mass: f64,     // kg
    pub muzzle_velocity: f64, // m/s
    pub bullet_diameter: f64, // meters
    pub bullet_length: f64,   // meters
    /// Length of a plastic tip, meters, included in `bullet_length` (0.54.0). `0.0` (the
    /// default) is a bullet without one. A tip applies the Courtney & Miller (2012) correction
    /// to the Miller Sg (see [`crate::stability::compute_stability_coefficient`]), and through
    /// it to the reported stability, Litz spin drift, the aerodynamic jump and the Magnus yaw of
    /// repose. A solve refuses a negative or non-finite tip, and one not shorter than
    /// `bullet_length` ([`crate::stability::plastic_tip_length_refusal`]).
    pub plastic_tip_length: f64,

    // Targeting and positioning
    pub muzzle_angle: f64,    // radians (launch angle)
    pub target_distance: f64, // meters
    pub azimuth_angle: f64, // horizontal aiming angle in radians (small aim offset within the shot frame)
    /// Compass bearing the shot is fired ALONG, radians, 0 = North, π/2 = East.
    /// Used only by the Coriolis model (Earth-rotation depends on which way downrange
    /// points relative to true North). Distinct from `azimuth_angle`, which is the
    /// small horizontal *aiming* offset and rotates the launch velocity.
    pub shot_azimuth: f64,
    pub shooting_angle: f64, // uphill/downhill angle in radians
    /// Rifle cant angle in radians about the line of sight — positive = clockwise from the
    /// shooter's view (top of the scope tips right). Rotates the sight-frame aim offsets
    /// (`muzzle_angle`, `azimuth_angle`) about the LOS and swings the bore's sight-height
    /// offset laterally, producing the classic canted-rifle POI error (right-and-low for
    /// clockwise cant with an upward zero). Zeroing always solves un-canted ("zero level,
    /// fire canted"). NOTE: treats `muzzle_angle` as a sight-frame offset — the standard
    /// zero-then-fire usage; a raw gravity-frame launch angle would not rotate physically.
    /// 0.0 = level rifle (bit-identical to pre-cant behavior). (MBA-1286)
    pub cant_angle: f64,
    pub sight_height: f64, // meters above bore
    /// Lateral offset between the sight axis and the bore axis, meters (MBA-1396;
    /// offset-mounted optics): positive = the sight sits RIGHT of the bore, so the bore
    /// starts LEFT of the line of sight (initial lateral position `z -= offset`). When a
    /// zero is solved, a windage-zero convergence term of `offset / zero_distance` is
    /// added to `azimuth_angle` (see [`BallisticInputs::windage_zero_bias_rad`]) so the
    /// trajectory crosses the LOS laterally at the zero range — matching AB/JBM/Shooter,
    /// not a constant parallel offset. Without a zero solve (an explicit muzzle angle),
    /// only the physical displacement applies. Distinct from `zero_poi_horizontal_m`,
    /// which is an angular ZERO-STATE bias, not mount geometry. 0.0 (the default) is
    /// byte-identical to pre-MBA-1396 behavior.
    pub sight_offset_lateral_m: f64,
    pub muzzle_height: f64, // meters above ground
    pub target_height: f64, // meters above ground for zeroing
    /// Deliberate vertical point-of-impact offset AT THE ZERO RANGE, meters (MBA-1359;
    /// Kestrel "zero height" semantics): positive = the rifle is deliberately zeroed to
    /// impact HIGH by this much at the zero distance. Applied POST-solve by
    /// `calculate_and_set_zero_angle` as a constant angular bias of
    /// `zero_poi_vertical_m / zero_distance` on the solved elevation — the zero trials
    /// themselves always solve perfect convergence, and the small-angle addition is
    /// identical in both zero target frames. 0.0 (the default) is byte-identical to
    /// pre-MBA-1359 behavior.
    pub zero_poi_vertical_m: f64,
    /// Deliberate horizontal point-of-impact offset AT THE ZERO RANGE, meters (MBA-1359;
    /// Kestrel "zero offset" semantics): positive = impacts RIGHT by this much at the
    /// zero distance. Applied POST-solve as an azimuth bias of
    /// `zero_poi_horizontal_m / zero_distance` when a zero is solved — see
    /// [`BallisticInputs::windage_zero_bias_rad`]. 0.0 (the default) is neutral.
    pub zero_poi_horizontal_m: f64,
    pub ground_threshold: f64, // meters below which to stop

    // Environmental conditions
    pub altitude: f64,    // meters
    pub temperature: f64, // Celsius
    pub pressure: f64,    // millibars/hPa
    /// Relative humidity, PERCENT, `0..=100` (50.0 = 50 %): the unit of
    /// [`AtmosphericConditions::humidity`] and of every atmosphere function, so it passes
    /// between them unconverted. Default [`DEFAULT_HUMIDITY_PERCENT`]. A sensor reading within
    /// [`crate::HUMIDITY_SENSOR_TOLERANCE_PERCENT`] of the range flies as the end it reads as.
    ///
    /// A [`TrajectorySolver`] flies its [`AtmosphericConditions`] and sets this field from it.
    /// The entry points that take inputs alone (the `run_monte_carlo*` family and
    /// [`crate::monte_carlo::solve_trajectory_for_monte_carlo`]) fly this value.
    ///
    /// 0.50.0 renamed it from `humidity`, a 0-1 FRACTION. The `humidity_percent()` accessor
    /// that converted that fraction is kept for one release, deprecated, and returns this field.
    /// To migrate, write the percent, or convert a fraction with
    /// [`crate::RelativeHumidity::try_fraction`].
    pub humidity_percent: f64,
    pub latitude: Option<f64>, // degrees

    // Wind conditions
    pub wind_speed: f64, // m/s
    pub wind_angle: f64, // radians (0=headwind, PI/2=from right)

    // Bullet characteristics
    pub twist_rate: f64,               // inches per turn
    pub is_twist_right: bool,          // right-hand twist
    pub caliber_inches: f64,           // diameter in inches
    pub weight_grains: f64,            // mass in grains
    pub manufacturer: Option<String>,  // Bullet manufacturer
    pub bullet_model: Option<String>,  // Bullet model name
    pub bullet_id: Option<String>,     // Unique bullet identifier
    pub bullet_cluster: Option<usize>, // BC cluster ID for cluster_bc module

    // Integration method selection
    pub use_rk4: bool,           // Use RK4 integration instead of Euler
    pub use_adaptive_rk45: bool, // Use RK45 adaptive step size integration

    // Advanced effects flags
    pub enable_advanced_effects: bool,
    pub enable_magnus: bool,   // Magnus force (independent of Coriolis)
    pub enable_coriolis: bool, // Coriolis deflection (requires latitude)
    pub use_powder_sensitivity: bool,
    pub powder_temp_sensitivity: f64, // m/s per degree Celsius
    pub powder_temp: f64,             // Celsius
    /// Optional measured powder-temperature -> muzzle-velocity curve, as
    /// (temperature_celsius, muzzle_velocity_m_s) points sorted ascending by
    /// temperature. When present it supersedes the linear `powder_temp_sensitivity`
    /// model: the muzzle velocity is interpolated from this table at the ambient
    /// `temperature` (clamped to the endpoints — no extrapolation beyond measured
    /// data). This is the data-driven, non-linear alternative to the constant slope.
    pub powder_temp_curve: Option<Vec<(f64, f64)>>,
    /// Temperature (Celsius) at which to interpolate `powder_temp_curve` — the POWDER
    /// temperature, which may differ from the ambient `temperature` (air). `None` uses
    /// `temperature`. Decouples the velocity lookup from the air-density temperature.
    pub powder_curve_temp_c: Option<f64>,
    pub tipoff_yaw: f64,            // radians
    pub tipoff_decay_distance: f64, // meters
    /// Quadratic yaw-drag coefficient CD_delta2 (per rad^2, actual-Cd space) applied
    /// additively to the tip-off yaw: CD = CD0 + CD_delta2 * delta^2 (McCoy, Modern
    /// Exterior Ballistics). Literature values for spitzer rifle bullets run ~4-20
    /// per rad^2 (7.62 M80 ~= 9.6); the default 7.5 is a documented mid-range
    /// constant. Only active when `tipoff_yaw` is nonzero (MBA-1227).
    pub cd_delta2: f64,
    /// Enables velocity-keyed `bc_segments_data`. Explicit Mach-keyed `bc_segments` retain their
    /// legacy behavior and remain active when this flag is false.
    ///
    /// An empty `bc_segments_data` is the same as `None`. With the flag on and no velocity
    /// ladder, every solver flies a non-empty Mach `bc_segments` table. Without one, every
    /// solver path flies the ladder estimated from the bullet's BC, drag model, caliber and
    /// weight ([`Self::velocity_bc_schedule`]; MBA-955, opt-in) when `bc_segments` is `None`.
    /// Through 0.52.0 `TrajectorySolver` and `fast_trajectory::fast_integrate` flew the scalar
    /// BC there while the RK45 kernel estimated the ladder; [`Self::normalize_for_solve`]
    /// estimates it once for every path from 0.53.0.
    pub use_bc_segments: bool,
    pub bc_segments: Option<Vec<(f64, f64)>>, // Mach-BC pairs
    pub bc_segments_data: Option<Vec<crate::BCSegmentData>>, // Velocity-BC segments
    pub use_enhanced_spin_drift: bool,
    /// Legacy compatibility flag. Name-derived "form factors" are intentionally not multiplied
    /// into reference Cd when `bc_value` is already the retardation denominator (MBA-1184).
    pub use_form_factor: bool,
    pub enable_wind_shear: bool,
    /// The wind shear model, read only with `enable_wind_shear` set: `none`, `logarithmic`,
    /// `power_law`, `ekman_spiral` or `custom_layers`, or an alias
    /// ([`crate::wind_shear::WindShearModel::from_name`]). `ekman_spiral` needs `latitude`;
    /// `custom_layers` needs `wind_layers`. A solver refuses a name it does not know.
    pub wind_shear_model: String,
    /// The wind layers the `custom_layers` shear model flies (0.52.0): each a height above the
    /// ground, a speed and the direction the wind comes from (shot-relative, 0 = headwind, 90 =
    /// from the right), in any order. They are the wind, so `wind_speed` must be 0 and no range
    /// wind segments may be given; between layers the wind is interpolated linearly in vector
    /// components, and beyond them the end layers hold. Empty unless the model is
    /// `custom_layers`.
    pub wind_layers: Vec<crate::wind_shear::WindLayer>,
    pub enable_trajectory_sampling: bool,
    pub sample_interval: f64, // meters
    /// Which plane sampled drop values are referenced to (MBA-1403). The default
    /// [`DropsReference::Los`] keeps the historical behavior (drop perpendicular to the
    /// line of sight) byte-identical; [`DropsReference::Target`] reports drop as vertical
    /// in the target plane — the LOS-perpendicular drop scaled by
    /// `1 / cos(shooting_angle)` (JBM's "target plane" checkbox) — and, when a non-zero
    /// `target_height` is supplied, slopes the sampler's LOS datum toward it. This is an
    /// OUTPUT-mode toggle: the solved trajectory itself is unchanged, and zero-solve
    /// `target_height` semantics are untouched.
    pub drops_reference: DropsReference,
    pub enable_pitch_damping: bool,
    pub enable_precession_nutation: bool,
    // MBA-959: apply aerodynamic jump as a muzzle launch-angle perturbation: Litz's crosswind
    // estimator on the Miller Sg (crate::aerodynamic_jump). EXPERIMENTAL — a regression best
    // near Sg 1.75; default OFF.
    pub enable_aerodynamic_jump: bool,
    /// Correct the scalar BC for velocity with the bullet-cluster ladder
    /// ([`crate::cluster_bc`]). The ladder is fitted against G7, so it applies only to a G7
    /// `bc_value` with no BC segments and no custom drag table; otherwise the solver ignores
    /// it (the CLI's `--use-cluster-bc` refuses those loads instead).
    pub use_cluster_bc: bool,

    // Custom drag model support
    /// A caller-supplied Cd-vs-Mach curve that replaces the `bc_type` G-model curve at every
    /// drag site (MBA-940). It is used as-is: no transonic correction and no form factor is
    /// applied to it, and outside its Mach range the nearest end value is held. What the curve
    /// describes, and so what it is divided by, is decided by [`Self::custom_drag_reference`]:
    ///
    /// * `false` (the default): the projectile's OWN drag coefficient, divided by its
    ///   sectional density. `bc_value` and any BC segments are unused for drag. This is the
    ///   only reading the CLI's `--drag-table`, the WASM terminal, the array FFI and saved
    ///   profiles have, and solve-json v1's `kind: "projectile"`.
    /// * `true`: a REFERENCE curve, such as an airgun pellet law, that the BCs were measured
    ///   against, divided by the resolved BC exactly as a built-in model's curve is.
    ///
    /// See [`Self::custom_drag_denominator`].
    pub custom_drag_table: Option<crate::drag::DragTable>,
    /// Whole-curve multiplier applied to the custom deck's interpolated Cd (MBA-1356):
    /// `Cd_used = table.interpolate(mach) * cd_scale`. Meaningful only alongside
    /// `custom_drag_table` — it is read at the three custom-deck interpolation sites in
    /// cli_api.rs/derivatives.rs/fast_trajectory.rs and left untouched on the standard
    /// G-model/BC path (those users true their drag via `--bc-adjustment` instead; scaling
    /// a G-model's reference table too would double-count). It multiplies the curve before
    /// the division, under either reading of [`Self::custom_drag_reference`]. solve-json v1's
    /// `kind: "reference"` table without a BC ladder is installed as the own-curve path with
    /// `cd_scale = SD / BC`, which flies `Cd_ref / BC`; with a ladder it is installed with
    /// `custom_drag_reference` set and `cd_scale = 1.0` instead, since one whole-curve scale
    /// cannot carry a BC that changes from band to band. Default `1.0` is neutral
    /// (byte-identical to the pre-MBA-1356 behavior). Validated finite and > 0 by
    /// `validate_for_solve`.
    pub cd_scale: f64,
    /// Whether `custom_drag_table` is a REFERENCE curve that the BCs were measured against
    /// (`true`), rather than the projectile's own Cd (`false`, the default). Inert without a
    /// table.
    ///
    /// When set, the drag sites in cli_api.rs, derivatives.rs and fast_trajectory.rs divide the
    /// table's Cd (times `cd_scale`) by the BC each of them has already resolved for the current
    /// speed, exactly as they divide a built-in model's Cd: a velocity ladder's band BC
    /// (`bc_segments_data` under `use_bc_segments`, selected and smoothstep-blended by
    /// `velocity_segment_bc`), a Mach-keyed `bc_segments` BC, or the scalar `bc_value` in an
    /// interior gap or without a ladder. The BC matters again on this path, so
    /// `validate_for_solve` requires a finite positive `bc_value`, and an `ArmyStandardMetro`
    /// `bc_reference_standard` is converted exactly as it is for a built-in model.
    ///
    /// solve-json v1 sets it for a `kind: "reference"` `projectile.drag_table` sent with a
    /// `projectile.bc_segments` ladder; no other front end sets it. Every path that copies a
    /// table between input structs must carry it alongside `cd_scale`
    /// (`TrajectoryParams::custom_drag_reference`): dropped beside `cd_scale = 1.0`, it would fly
    /// the reference curve as the projectile's own Cd over sectional density, wrong by the
    /// projectile's whole form factor (the MBA-1356 dropped-field class).
    pub custom_drag_reference: bool,

    // Legacy field for compatibility
    pub bc_type_str: Option<String>,
}

impl BallisticInputs {
    /// The humidity as a percent: 0.49.0's accessor, which converted the 0-1 fraction field
    /// `humidity` to a percent. Since 0.50.0 the `humidity_percent` field is that percent, so
    /// this returns the field unchanged, and a caller that only read the accessor still compiles,
    /// for one release.
    ///
    /// 0.49.0's accessor also clamped into 0-100. 0.50.0 clamps a humidity nowhere: a value
    /// beyond the sensor band ([`crate::HUMIDITY_SENSOR_TOLERANCE_PERCENT`]) is returned as
    /// stored, and the solve refuses it. From 0 to 100 the two accessors return the same percent.
    #[deprecated(
        since = "0.50.0",
        note = "read the `humidity_percent` field, which is the percent itself since 0.50.0"
    )]
    pub fn humidity_percent(&self) -> f64 {
        self.humidity_percent
    }

    /// These inputs as a rifle's zero is solved from them: without the shot's Coriolis
    /// (`enable_coriolis` off, no `latitude`, `shot_azimuth` 0), everything else unchanged.
    ///
    /// A rifle is zeroed once and carried to every shot, so the Earth's rotation on a given
    /// shot belongs to that shot, not to the zero. The CLI's `trajectory --auto-zero` has
    /// always solved its zero this way (its zero inputs never carry Coriolis), and every engine
    /// zero search now does: the zero trials apply [`Self::clear_shot_coriolis`], so
    /// `solve-json`, the C ABI, the truing solves and the `calculate_zero_angle*` functions zero
    /// a Coriolis shot where the CLI does, and only the flight after the zero carries Coriolis.
    pub fn rifle_zero_inputs(&self) -> BallisticInputs {
        let mut inputs = self.clone();
        inputs.clear_shot_coriolis();
        inputs
    }

    /// Leaves out the shot's Coriolis in place: [`Self::rifle_zero_inputs`] without the copy.
    ///
    /// The latitude stays when `ekman_spiral` wind shear reads it (0.52.0): there it is the
    /// wind's, and Coriolis is off with `enable_coriolis` alone.
    pub fn clear_shot_coriolis(&mut self) {
        self.enable_coriolis = false;
        let ekman_reads_latitude = self.enable_wind_shear
            && crate::wind_shear::WindShearModel::from_name(&self.wind_shear_model)
                == Some(WindShearModel::EkmanSpiral);
        if !ekman_reads_latitude {
            self.latitude = None;
        }
        self.shot_azimuth = 0.0;
    }

    /// Azimuth bias (radians) a zero solved at `zero_distance_m` applies to the launch
    /// direction. Two independent terms share this one convergence point:
    /// * MBA-1359 — the deliberate horizontal POI offset at the zero range
    ///   (`zero_poi_horizontal_m`), an angular zero-state bias;
    /// * MBA-1396 — the lateral sight-mount offset (`sight_offset_lateral_m`): the bore
    ///   starts `offset` left of the LOS (see `initial_position`), so the windage zero
    ///   steers `offset / zero_distance` right to cross the LOS at the zero range.
    ///
    /// `calculate_and_set_zero_angle` applies this to its OWN solver's `azimuth_angle`;
    /// callers that copy a solved zero angle onto separate flight inputs (the CLI/WASM
    /// auto-zero paths) must add this to their flight `azimuth_angle` themselves — the
    /// returned elevation angle cannot carry it. Returns exactly `0.0` when both offsets
    /// are `0.0` or `zero_distance_m` is not positive, so default inputs stay
    /// byte-identical.
    pub fn windage_zero_bias_rad(&self, zero_distance_m: f64) -> f64 {
        if zero_distance_m > 0.0 {
            (self.zero_poi_horizontal_m + self.sight_offset_lateral_m) / zero_distance_m
        } else {
            0.0
        }
    }

    /// Sectional density in lb/in²: `weight_grains / 7000 / diameter_in²`.
    ///
    /// Derived from the imperial mirror fields (`weight_grains` / `caliber_inches`), falling
    /// back to the SI `bullet_mass` (kg) / `bullet_diameter` (meters) for SI-only callers
    /// (mirrors the fallbacks in derivatives.rs). `None` when neither source is usable.
    pub fn sectional_density_lb_in2(&self) -> Option<f64> {
        let weight_gr = if self.weight_grains > 0.0 {
            self.weight_grains
        } else {
            self.bullet_mass / crate::constants::GRAINS_TO_KG // kg -> grains
        };
        let diameter_in = if self.caliber_inches > 0.0 {
            self.caliber_inches
        } else {
            self.bullet_diameter / 0.0254 // meters -> inches
        };
        if weight_gr > 0.0 && diameter_in > 0.0 {
            Some(weight_gr / 7000.0 / (diameter_in * diameter_in))
        } else {
            None
        }
    }

    /// Retardation denominator to use when `custom_drag_table` is active.
    ///
    /// `resolved_bc` is the BC the calling drag site has already resolved for the current
    /// speed, by the same precedence it applies to a built-in model: a velocity ladder's band
    /// BC, else a Mach-segment BC, else the scalar `bc_value`.
    ///
    /// * **Reference curve** ([`Self::custom_drag_reference`]): returns `resolved_bc`, the very
    ///   denominator a built-in model divides by, so the table flies `Cd_ref / BC` and a BC
    ///   ladder's band BCs reach it.
    /// * **The projectile's own curve** (the default): the table supplies the projectile's
    ///   ACTUAL drag coefficient, so the point-mass retardation formula must divide it by the
    ///   projectile's SECTIONAL DENSITY (lb/in²), not by a ballistic coefficient: BC = SD / i
    ///   (form factor i vs the reference projectile), and with the projectile's own curve
    ///   i == 1, so Cd_own / SD == Cd_ref / BC. Dividing the curve's Cd by `bc_value` made
    ///   custom-table trajectories wrongly scale with whatever BC happened to be set. Falls back
    ///   to `resolved_bc` (with a one-time stderr warning) when mass/diameter are unavailable,
    ///   so degenerate inputs degrade to the old behavior instead of panicking.
    pub fn custom_drag_denominator(&self, resolved_bc: f64) -> f64 {
        if self.custom_drag_reference {
            return resolved_bc;
        }
        match self.sectional_density_lb_in2() {
            Some(sd) => sd,
            None => {
                static WARN_ONCE: std::sync::Once = std::sync::Once::new();
                WARN_ONCE.call_once(|| {
                    eprintln!(
                        "Warning: custom drag table active but bullet mass/diameter are \
                         unavailable; falling back to bc_value for the retardation denominator"
                    );
                });
                resolved_bc
            }
        }
    }

    /// Whether a declared `bc_reference_standard` is inert on this configuration
    /// (MBA-1365), and if so, the message explaining why.
    ///
    /// A custom drag table (`custom_drag_table`) flown as the projectile's own curve supplies
    /// its actual Cd and divides by sectional density, not by a BC value (see
    /// `custom_drag_denominator`), so an `ArmyStandardMetro` reference has no physical effect
    /// once such a table is active. A table flown as a reference curve
    /// (`custom_drag_reference`) divides by the BC like a built-in model, so the conversion
    /// is meaningful there and this returns `None`. Pure and side-effect-free — same shape as
    /// `main.rs`'s `adjustment_unit_noop_warning` (MBA-1414) — so each surface decides how to
    /// surface it: the native CLI prints it to stderr once per run, while the WASM browser
    /// terminal (no visible stderr) splices it into its table-output text instead.
    pub fn bc_reference_standard_inert_warning(&self) -> Option<&'static str> {
        if self.custom_drag_table.is_some()
            && !self.custom_drag_reference
            && matches!(
                self.bc_reference_standard,
                BcReferenceStandard::ArmyStandardMetro
            )
        {
            Some(BC_REFERENCE_STANDARD_INERT_WARNING)
        } else {
            None
        }
    }

    /// The velocity-keyed BC schedule these inputs fly, in fps bands: the explicit
    /// `bc_segments_data` when `use_bc_segments` is on and it is non-empty, else (with no Mach
    /// table) the schedule estimated from the bullet's BC, drag model, caliber and weight,
    /// else `None` (the scalar BC, or the Mach table, flies). Every solver path flies exactly
    /// this schedule (0.53.0); a caller can read it to label what flew.
    pub fn velocity_bc_schedule(&self) -> Option<Vec<crate::BCSegmentData>> {
        if !self.use_bc_segments {
            return None;
        }
        if let Some(segments) = self.bc_segments_data.as_ref().filter(|s| !s.is_empty()) {
            return Some(segments.clone());
        }
        if self.bc_segments.is_some() {
            return None;
        }
        let mut derived = self.clone();
        derived.caliber_inches = derived.bullet_diameter / 0.0254;
        derived.weight_grains = derived.bullet_mass / crate::constants::GRAINS_TO_KG;
        crate::derivatives::estimate_bc_segments_for(&derived, derived.bc_value)
    }

    /// Apply every input-conditioning step integration requires, exactly once (MBA-1415).
    ///
    /// **Every public entry point into integration must call this**, not just
    /// [`TrajectorySolver::new`]. `fast_trajectory::fast_integrate` and
    /// `fast_integrate_with_segments` are `pub` and are called directly by the Python
    /// binding, so conditioning that lives only in the solver constructor is invisible to
    /// those consumers: the caller sets a field, gets no error, and the value is silently
    /// ignored. That exact shape has already cost this project twice — MBA-1296 (a dropped
    /// field that zeroed Coriolis in production) and the MBA-1356 review catch
    /// (`cd_scale` dropped by the segmented fast path). Adding a step here rather than at a
    /// call site is what keeps the next one from repeating it.
    ///
    /// **Idempotent**, and it must stay that way: Monte Carlo builds a solver per sample, and
    /// the fast entry points may receive inputs that already passed through a solver. Each
    /// step below is either an absolute override (derived fields, powder-resolved velocity) or
    /// self-disarming (the BC conversion rewrites `bc_reference_standard` to the reference it
    /// just converted into, so a second call finds nothing to do). A step that scales a value
    /// in place without disarming itself would double-apply silently — do not add one.
    pub fn normalize_for_solve(&mut self) {
        // Derived imperial fields, recomputed from the canonical SI values. These are an
        // absolute override, NOT a fallback: a caller that sets only `caliber_inches` /
        // `weight_grains` and leaves the SI fields at their defaults has those imperial values
        // overwritten here. SI is authoritative on these inputs. First, because the schedule
        // estimate below reads them.
        self.caliber_inches = self.bullet_diameter / 0.0254;
        self.weight_grains = self.bullet_mass / crate::constants::GRAINS_TO_KG;

        // `use_bc_segments` with no velocity schedule and no Mach table flies the schedule
        // estimated from the bullet, on every solver path (0.53.0): the per-step derivative
        // path always estimated it, while this solver flew the scalar BC, so a caller's flight
        // depended on the path it took. Estimated from the declared BC before the reference
        // conversion below, which then converts the schedule with every other BC. Disarms
        // itself: the schedule it stores is a schedule.
        if self.use_bc_segments
            && self
                .bc_segments_data
                .as_ref()
                .is_none_or(|segments| segments.is_empty())
            && self.bc_segments.is_none()
        {
            if let Some(segments) = self.velocity_bc_schedule() {
                self.bc_segments_data = Some(segments);
            }
        }

        // MBA-1365: normalize a declared Army-Standard-Metro BC reference to the ICAO
        // reference this engine's retardation constant (CD_TO_RETARD) is calibrated against,
        // before any retardation math runs. Every BC representation on these inputs (the
        // scalar, explicit Mach segments, and velocity segments) is a real BC and gets the
        // same treatment. `Icao` (the default) takes this branch never, so callers that never
        // set the field are byte-identical to pre-MBA-1365 behavior. A custom drag table flown
        // as the projectile's own curve divides by sectional density rather than a BC, so the
        // conversion is physically inert there — see `bc_reference_standard_inert_warning`,
        // which callers surface at their own display sites (native stderr / WASM table text)
        // from their OWN copy of the inputs, before this runs. A table flown as a reference
        // curve (`custom_drag_reference`) divides by these same BCs, so it needs the conversion
        // exactly as a built-in model does.
        if matches!(
            self.bc_reference_standard,
            BcReferenceStandard::ArmyStandardMetro
        ) {
            self.bc_value *= crate::constants::ASM_TO_ICAO_BC;
            if let Some(segments) = self.bc_segments.as_mut() {
                for (_mach, bc) in segments.iter_mut() {
                    *bc *= crate::constants::ASM_TO_ICAO_BC;
                }
            }
            if let Some(segments) = self.bc_segments_data.as_mut() {
                for segment in segments.iter_mut() {
                    segment.bc_value *= crate::constants::ASM_TO_ICAO_BC;
                }
            }
            // Disarm: these BC values are now ICAO-referenced, which is simply true, and it
            // makes a second call a no-op instead of a silent second scaling.
            self.bc_reference_standard = BcReferenceStandard::Icao;
        }

        // Resolve the muzzle velocity for the ambient temperature before integration. A
        // measured powder-temperature -> velocity curve (data-driven, non-linear) takes
        // precedence when supplied; otherwise fall back to the linear powder-temperature-
        // sensitivity model (MBA-963). Both operate in canonical SI (Celsius, m/s), so every
        // solver built from these inputs — the main trajectory AND the zero-angle search —
        // sees the same temperature-resolved velocity. In particular, when a zero solve passes
        // the zero-day temperature, the curve automatically yields the zero-day velocity.
        // (The curve interpolates at the POWDER temperature — powder_curve_temp_c, falling
        // back to ambient. Air temperature still drives density separately; this only sets the
        // velocity. Absolute override, so applying it twice is a no-op.)
        self.muzzle_velocity = resolve_powder_adjusted_velocity(
            self.muzzle_velocity,
            self.temperature,
            self.use_powder_sensitivity,
            self.powder_temp_sensitivity,
            self.powder_temp,
            self.powder_temp_curve.as_deref(),
            self.powder_curve_temp_c,
        );
    }
}

impl Default for BallisticInputs {
    fn default() -> Self {
        let mass_kg = 0.01;
        let diameter_m = 0.00762;
        let bc = 0.5;
        let muzzle_angle_rad = 0.0;
        let bc_type = DragModel::G1;

        Self {
            // Core ballistics parameters
            bc_value: bc,
            bc_type,
            bc_reference_standard: BcReferenceStandard::Icao,
            bullet_mass: mass_kg,
            muzzle_velocity: 800.0,
            bullet_diameter: diameter_m,
            // MBA-1135: mass-based length estimate so the default is self-consistent with the
            // default mass/diameter (was a mass-blind 4.5-caliber literal). The twist default below
            // stays a fixed 1:12" per the ticket (a constant is a sensible velocity-agnostic default).
            bullet_length: crate::stability::estimate_bullet_length_m(diameter_m, mass_kg),
            plastic_tip_length: 0.0,

            // Targeting and positioning
            muzzle_angle: muzzle_angle_rad,
            target_distance: 100.0,
            azimuth_angle: 0.0,
            shot_azimuth: 0.0,
            shooting_angle: 0.0,
            cant_angle: 0.0,
            sight_height: 0.05,
            sight_offset_lateral_m: 0.0, // Sight directly above the bore (MBA-1396)
            muzzle_height: 0.0,          // Default 0 - height is in sight_height
            target_height: 0.0,          // Target at ground level by default
            zero_poi_vertical_m: 0.0,    // No deliberate POI offset at the zero range (MBA-1359)
            zero_poi_horizontal_m: 0.0,
            ground_threshold: -100.0, // Effectively disable ground detection (allow bullet to drop 100m below start)

            // Environmental conditions
            altitude: 0.0,
            temperature: 15.0,
            pressure: 1013.25, // Standard sea level pressure (millibars)
            humidity_percent: DEFAULT_HUMIDITY_PERCENT,
            latitude: None,

            // Wind conditions
            wind_speed: 0.0,
            wind_angle: 0.0,

            // Bullet characteristics
            twist_rate: 12.0, // 1:12" typical
            is_twist_right: true,
            caliber_inches: diameter_m / 0.0254, // Convert to inches
            weight_grains: mass_kg / crate::constants::GRAINS_TO_KG, // Convert to grains
            manufacturer: None,
            bullet_model: None,
            bullet_id: None,
            bullet_cluster: None,

            // Integration method selection
            use_rk4: true,           // Use Runge-Kutta methods by default
            use_adaptive_rk45: true, // Default to RK45 adaptive for best accuracy

            // Advanced effects (disabled by default)
            enable_advanced_effects: false,
            enable_magnus: false,
            enable_coriolis: false,
            use_powder_sensitivity: false,
            powder_temp_sensitivity: 0.0,
            powder_temp: 15.0,
            powder_temp_curve: None,
            powder_curve_temp_c: None,
            tipoff_yaw: 0.0,
            tipoff_decay_distance: 50.0,
            cd_delta2: 7.5,
            use_bc_segments: false,
            bc_segments: None,
            bc_segments_data: None,
            use_enhanced_spin_drift: false,
            use_form_factor: false,
            enable_wind_shear: false,
            wind_shear_model: "none".to_string(),
            wind_layers: Vec::new(),
            enable_trajectory_sampling: false,
            sample_interval: 10.0,                // Default 10 meter intervals
            drops_reference: DropsReference::Los, // historical LOS-perpendicular drops
            enable_pitch_damping: false,
            enable_precession_nutation: false,
            enable_aerodynamic_jump: false,
            use_cluster_bc: false, // Disabled by default for backward compatibility

            // Custom drag model support
            custom_drag_table: None,
            cd_scale: 1.0,
            custom_drag_reference: false,

            // Legacy field for compatibility
            bc_type_str: None,
        }
    }
}

/// Interpolate a muzzle velocity (m/s) from a measured powder-temperature curve at
/// `temp_c` (Celsius). `curve` is `(temperature_celsius, velocity_m_s)` points; it is
/// sorted ascending by temperature before use. Values below the first point or above
/// the last are CLAMPED to the endpoint velocity (no extrapolation beyond measured
/// data), and segments are linearly interpolated. A single point yields a constant.
pub fn interpolate_powder_temp_curve(curve: &[(f64, f64)], temp_c: f64) -> f64 {
    debug_assert!(!curve.is_empty());
    if curve.is_empty() {
        return 0.0;
    }
    // Defensive: accept unsorted input by sorting a local copy only when needed.
    // Callers (CLI/WASM parsers) already sort, so the common path is a no-op scan.
    let mut sorted;
    let pts: &[(f64, f64)] = if curve.windows(2).all(|w| w[0].0 <= w[1].0) {
        curve
    } else {
        sorted = curve.to_vec();
        sorted.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
        &sorted
    };
    let n = pts.len();
    if temp_c <= pts[0].0 {
        return pts[0].1; // clamp below the coldest measured point
    }
    if temp_c >= pts[n - 1].0 {
        return pts[n - 1].1; // clamp above the hottest measured point
    }
    for i in 1..n {
        let (t0, v0) = pts[i - 1];
        let (t1, v1) = pts[i];
        if temp_c <= t1 {
            let span = t1 - t0;
            if span.abs() < f64::EPSILON {
                return v1; // coincident temps: avoid divide-by-zero, take the upper
            }
            let f = (temp_c - t0) / span;
            return v0 + f * (v1 - v0);
        }
    }
    pts[n - 1].1
}

/// Parse a `--sweep START:END:STEP` temperature range (display units) for the
/// `powder` command — ONE parser shared by the native CLI and WASM so their
/// validation cannot drift. Returns the
/// inclusive row temperatures. Guarded: STEP must be positive, END >= START, and the
/// row count is capped so a typo can't emit an unbounded table.
pub fn parse_powder_sweep(s: &str) -> Result<Vec<f64>, String> {
    const MAX_SWEEP_ROWS: usize = 500;
    let parts: Vec<&str> = s.split(':').collect();
    if parts.len() != 3 {
        return Err(format!(
            "Invalid --sweep '{}': expected START:END:STEP (e.g. \"20:110:10\")",
            s
        ));
    }
    let parse = |p: &str, name: &str| -> Result<f64, String> {
        p.trim()
            .parse::<f64>()
            .map_err(|_| format!("Invalid --sweep {}: '{}' is not a number", name, p.trim()))
    };
    let start = parse(parts[0], "START")?;
    let end = parse(parts[1], "END")?;
    let step = parse(parts[2], "STEP")?;
    if !step.is_finite() || step <= 0.0 {
        return Err(format!("Invalid --sweep STEP {}: must be positive", step));
    }
    if !start.is_finite() || !end.is_finite() || end < start {
        return Err(format!(
            "Invalid --sweep range {}:{}: END must be >= START",
            start, end
        ));
    }
    // Row count computed and bounds-checked in f64 BEFORE the usize cast: a huge
    // range would saturate the cast and overflow the `+ 1` (panic under
    // overflow-checks, wrap-to-zero in release — silently bypassing this cap).
    // The epsilon keeps a fractional STEP whose quotient lands a hair below an
    // integer (e.g. 0:0.3:0.1 -> 2.9999999999999996) from dropping the END row.
    let n_f = ((end - start) / step + 1e-9).floor();
    if !n_f.is_finite() || n_f + 1.0 > MAX_SWEEP_ROWS as f64 {
        return Err(format!(
            "--sweep would produce more than {} rows; use a larger STEP",
            MAX_SWEEP_ROWS
        ));
    }
    let n = n_f as usize + 1;
    // Index-multiplied (not accumulated) so float drift can't drop the END row.
    Ok((0..n).map(|i| start + step * i as f64).collect())
}

/// Resolve the powder-temperature-adjusted muzzle velocity (m/s) — the velocity the
/// solver actually flies. A non-empty measured `powder_temp_curve` takes precedence
/// (interpolated at `powder_curve_temp_c`, falling back to the ambient
/// `ambient_temperature_c`; clamped at the endpoints) and REPLACES the nominal
/// velocity; otherwise, when `use_powder_sensitivity` is set, the linear model adds
/// `sensitivity x (ambient - reference)` to it. All inputs canonical SI (Celsius,
/// m/s). This is the single shared implementation behind the trajectory solve, the
/// `powder` CLI/WASM command (MBA-737), and anything else that must agree with them.
pub fn resolve_powder_adjusted_velocity(
    nominal_velocity_mps: f64,
    ambient_temperature_c: f64,
    use_powder_sensitivity: bool,
    powder_temp_sensitivity_mps_per_c: f64,
    powder_reference_temp_c: f64,
    powder_temp_curve: Option<&[(f64, f64)]>,
    powder_curve_temp_c: Option<f64>,
) -> f64 {
    if let Some(curve) = powder_temp_curve {
        if !curve.is_empty() {
            let lookup_c = powder_curve_temp_c.unwrap_or(ambient_temperature_c);
            return interpolate_powder_temp_curve(curve, lookup_c);
        }
        // A supplied-but-empty curve has always suppressed the linear fallback
        // (the historical `else if`); preserve that exactly.
        return nominal_velocity_mps;
    }
    if use_powder_sensitivity {
        let temp_delta_c = ambient_temperature_c - powder_reference_temp_c;
        return nominal_velocity_mps + powder_temp_sensitivity_mps_per_c * temp_delta_c;
    }
    nominal_velocity_mps
}

// Wind conditions
#[derive(Debug, Clone)]
pub struct WindConditions {
    pub speed: f64, // m/s
    // radians, wind-FROM convention: 0 = headwind, PI/2 = from the right,
    // PI = tailwind, 3*PI/2 = from the left (matches WindSock / the bindings).
    pub direction: f64,
    /// Vertical wind component, m/s. POSITIVE = UPDRAFT (raises POI downrange); negative =
    /// downdraft. Default 0.0. Enters the wind vector via [`crate::wind::wind_vector`]'s third
    /// argument (MBA-728). Boundary-layer shear scales horizontal wind only — vertical passes
    /// through unscaled wherever shear is applied on top of this. This scalar field (like
    /// [`WindConditions::speed`]/[`WindConditions::direction`]) is ignored once downrange wind
    /// segments are set on the solver — each [`crate::wind::WindSegment`] carries its own
    /// `vertical_mps` instead.
    pub vertical_speed: f64,
}

impl Default for WindConditions {
    fn default() -> Self {
        Self {
            speed: 0.0,
            direction: 0.0,
            vertical_speed: 0.0,
        }
    }
}

// Atmospheric conditions
#[derive(Debug, Clone)]
pub struct AtmosphericConditions {
    pub temperature: f64, // Celsius
    pub pressure: f64,    // hPa
    /// Relative humidity, PERCENT, `0..=100`, the same unit as
    /// [`BallisticInputs::humidity_percent`]. Default [`DEFAULT_HUMIDITY_PERCENT`]. A sensor
    /// reading within [`crate::HUMIDITY_SENSOR_TOLERANCE_PERCENT`] of the range (101.7 in fog)
    /// flies as the end it reads as; a value beyond that is refused by the solve.
    pub humidity: f64,
    pub altitude: f64, // meters
}

impl AtmosphericConditions {
    /// The station temperature (°C) and absolute pressure (hPa) a solve of these conditions
    /// flies, after the presence rule: a reading `presence` marks as supplied flies as given,
    /// an omitted default at a real altitude flies the ICAO standard value there.
    pub fn resolved_station(&self, presence: StationAtmospherePresence) -> (f64, f64) {
        crate::atmosphere::resolve_station_conditions_with_presence(
            self.temperature,
            self.pressure,
            self.altitude,
            PressureReferenceMode::Absolute,
            presence,
        )
    }

    /// The station air a solve of these conditions flies, built exactly as
    /// [`TrajectorySolver`] builds it: the humidity through [`RelativeHumidity::try_percent`],
    /// the temperature and pressure through [`Self::resolved_station`], the air through
    /// [`StationAir::new`].
    ///
    /// For a surface that refuses air up front, before any work, in its own words
    /// ([`AtmosphereError::refusal_in`]): whatever this refuses, every solve of these
    /// conditions refuses, and whatever it accepts, a solve flies.
    pub fn station_air(
        &self,
        presence: StationAtmospherePresence,
    ) -> Result<StationAir, AtmosphereError> {
        let humidity = RelativeHumidity::try_percent(self.humidity)?;
        let (temperature_c, pressure_hpa) = self.resolved_station(presence);
        StationAir::new(self.altitude, temperature_c, pressure_hpa, humidity)
    }

    /// Where the station pressure a solve of these conditions flies comes from, by the
    /// presence rule [`Self::resolved_station`] applies: the standard pressure at the altitude
    /// when `presence` marks the pressure omitted and it is the sea-level default at a real
    /// altitude, the reading otherwise ([`StationOrigin::resolving`]). These conditions hold a
    /// station pressure, never a QNH, and the temperature is a reading: a caller that reduced a
    /// QNH or flies a density altitude's station states its own origin to
    /// [`Self::air_refusal_from`].
    pub fn station_origin(&self, presence: StationAtmospherePresence) -> StationOrigin {
        StationOrigin::resolving(
            self.pressure,
            self.altitude,
            PressureReferenceMode::Absolute,
            presence,
        )
    }

    /// [`Self::air_refusal`] for a terminal (the native CLI, the browser terminal): every reading
    /// is named by its flag, which is also its path (`labels`: humidity, temperature, pressure,
    /// altitude, e.g. `["--humidity", "--temperature", "--pressure", "--altitude"]`, or where a
    /// reading came from: `--location CSV column TEMP`, `profile 'p' field pressure`), the
    /// humidity is the percent the command flies, and the station temperature, pressure and
    /// every altitude are stated in the run's `units` (°F, inHg and ft, or °C, hPa and m):
    /// `--humidity = 100 at 212 °F and 29.92 inHg: no such air exists: ...`,
    /// `profile 'p' field pressure = -1 inHg: pressure must be greater than 0`.
    pub fn air_refusal_named(
        &self,
        presence: StationAtmospherePresence,
        units: UnitSystem,
        labels: [&str; 4],
    ) -> Option<crate::atmosphere::AirRefusal> {
        self.air_refusal_named_from(presence, self.station_origin(presence), units, labels)
    }

    /// [`Self::air_refusal_named`] for a terminal that resolved the station itself (a QNH
    /// reduced, a density altitude's derived triple) and so knows where its readings came from
    /// better than `presence` can say: `origin`, which decides whether a station pressure outside
    /// the troposphere is blamed on the pressure, the altitude or a density altitude, carries the
    /// QNH as it was typed, and says whether a density altitude gave the temperature.
    pub fn air_refusal_named_from(
        &self,
        presence: StationAtmospherePresence,
        origin: StationOrigin,
        units: UnitSystem,
        labels: [&str; 4],
    ) -> Option<crate::atmosphere::AirRefusal> {
        self.air_refusal_from(
            presence,
            origin,
            labels.map(crate::atmosphere::AirField::named),
            self.humidity,
            terminal_air_units(units),
        )
    }

    /// The station a density altitude gives, as a terminal flies it, or its refusal in the
    /// terminal's words ([`crate::atmosphere::station_for_density_altitude`], the one rule):
    /// `--density-altitude = 200000 ft: no air has this density altitude: ...`.
    ///
    /// `labels` name the readings as [`Self::air_refusal_named`]'s do; a terminal that flies a
    /// density altitude names its altitude (and its pressure) by the density altitude's own
    /// label, and its temperature too unless one was given (`explicit_temperature_c`, °C, the
    /// temperature the density altitude is re-solved around). `humidity` is the percent the
    /// station flies; the result is checked as any station is afterwards.
    pub fn for_density_altitude_named(
        density_altitude_m: f64,
        explicit_temperature_c: Option<f64>,
        humidity: f64,
        units: UnitSystem,
        labels: [&str; 4],
    ) -> Result<Self, crate::atmosphere::AirRefusal> {
        match crate::atmosphere::station_for_density_altitude(
            density_altitude_m,
            explicit_temperature_c,
        ) {
            Ok((altitude, temperature, pressure)) => Ok(Self {
                temperature,
                pressure,
                humidity,
                altitude,
            }),
            Err(error) => {
                let units = terminal_air_units(units);
                let [humidity_field, temperature, pressure, altitude] =
                    labels.map(crate::atmosphere::AirField::named);
                let temperature_c = explicit_temperature_c.unwrap_or(f64::NAN);
                Err(error.refusal_in(
                    &crate::atmosphere::AirSpelling {
                        humidity: humidity_field,
                        temperature,
                        pressure,
                        altitude,
                        humidity_sent: humidity,
                        temperature_text: units.temperature.text(temperature_c),
                        temperature_unit: units.temperature,
                        temperature_origin: StationOrigin::density_altitude(
                            explicit_temperature_c.is_some(),
                        )
                        .temperature,
                        pressure_text: String::new(),
                        pressure_origin: StationPressureOrigin::DensityAltitude,
                        qnh_text: None,
                        altitude_unit: units.altitude,
                    },
                    density_altitude_m,
                    temperature_c,
                    f64::NAN,
                ))
            }
        }
    }

    /// [`Self::station_air`] refused in a surface's words, or `None` when the air flies: every
    /// reason a station is refused for (a humidity outside the sensor band, a temperature at or
    /// below absolute zero, a pressure at or below 0, a reading that is not finite, air that
    /// cannot exist), each at the reading to blame.
    ///
    /// `fields` name the surface's readings (humidity, temperature, pressure, altitude);
    /// `humidity_sent` is the humidity as it was given there; `units` are the units the surface
    /// states the resolved station temperature (°C), pressure (hPa) and every altitude in. Where
    /// the pressure came from is [`Self::station_origin`].
    pub fn air_refusal(
        &self,
        presence: StationAtmospherePresence,
        fields: [crate::atmosphere::AirField<'_>; 4],
        humidity_sent: f64,
        units: crate::atmosphere::AirUnits,
    ) -> Option<crate::atmosphere::AirRefusal> {
        self.air_refusal_from(
            presence,
            self.station_origin(presence),
            fields,
            humidity_sent,
            units,
        )
    }

    /// [`Self::air_refusal`] with the readings' `origin` stated by a caller that resolved the
    /// station itself (a QNH reduced, or a density altitude's station, before these conditions
    /// were built): a refusal names the QNH as it was given ([`StationOrigin::qnh_hpa`], in
    /// `units`), never the station pressure reduced from it as if it had been given, and a
    /// temperature a density altitude gave as that density altitude's.
    ///
    /// A QNH that is itself no pressure (not finite, or at or below 0) is refused as the
    /// reading it is, `pressure = -1 inHg: pressure must be greater than 0`, rather than as the
    /// NaN it reduces to.
    pub fn air_refusal_from(
        &self,
        presence: StationAtmospherePresence,
        origin: StationOrigin,
        fields: [crate::atmosphere::AirField<'_>; 4],
        humidity_sent: f64,
        units: crate::atmosphere::AirUnits,
    ) -> Option<crate::atmosphere::AirRefusal> {
        let error = self.station_air(presence).err()?;
        let (temperature_c, pressure_hpa) = self.resolved_station(presence);
        let [humidity, temperature, pressure, altitude] = fields;
        let spelling = crate::atmosphere::AirSpelling {
            humidity,
            temperature,
            pressure,
            altitude,
            humidity_sent,
            temperature_text: units.temperature.text(temperature_c),
            temperature_unit: units.temperature,
            temperature_origin: origin.temperature,
            pressure_text: units.pressure.text(pressure_hpa),
            pressure_origin: origin.pressure,
            qnh_text: origin.qnh_hpa.map(|qnh_hpa| units.pressure.text(qnh_hpa)),
            altitude_unit: units.altitude,
        };
        // The pressure the station refuses is the QNH's reduction: a QNH that is no pressure is
        // refused as the reading it is.
        if let (Some(qnh_hpa), "pressure_hpa") = (origin.qnh_hpa, error.field()) {
            if let Err(qnh_error) = crate::atmosphere::check_station_pressure_hpa(qnh_hpa) {
                return Some(qnh_error.refusal_in(
                    &crate::atmosphere::AirSpelling {
                        pressure_text: units.pressure.text(qnh_hpa),
                        pressure_origin: StationPressureOrigin::Reading,
                        qnh_text: None,
                        ..spelling
                    },
                    self.altitude,
                    temperature_c,
                    qnh_hpa,
                ));
            }
        }
        Some(error.refusal_in(&spelling, self.altitude, temperature_c, pressure_hpa))
    }
}

/// The units a terminal (the native CLI, the browser terminal) states its station air in, by
/// the run's `units`: °F, inHg and feet, or °C, hPa and metres.
fn terminal_air_units(units: UnitSystem) -> crate::atmosphere::AirUnits {
    match units {
        UnitSystem::Imperial => crate::atmosphere::AirUnits::IMPERIAL,
        UnitSystem::Metric => crate::atmosphere::AirUnits::METRIC,
    }
}

/// A station temperature, °C, as a terminal (the native CLI, the browser terminal) states it in
/// a refusal: in °F or °C by the run's `units`, `"-441.67 °F"`.
fn terminal_temperature_text(temperature_c: f64, units: UnitSystem) -> String {
    match units {
        UnitSystem::Imperial => {
            crate::atmosphere::reading_text(temperature_c * 9.0 / 5.0 + 32.0, "°F")
        }
        UnitSystem::Metric => crate::atmosphere::reading_text(temperature_c, "°C"),
    }
}

/// The unit a terminal states an altitude in, by the run's `units`: feet, or metres.
fn terminal_altitude_unit(units: UnitSystem) -> crate::atmosphere::AltitudeUnit {
    match units {
        UnitSystem::Imperial => crate::atmosphere::AltitudeUnit::Feet,
        UnitSystem::Metric => crate::atmosphere::AltitudeUnit::Meters,
    }
}

impl Default for AtmosphericConditions {
    fn default() -> Self {
        Self {
            temperature: 15.0,
            pressure: 1013.25,
            humidity: DEFAULT_HUMIDITY_PERCENT,
            altitude: 0.0,
        }
    }
}

// Trajectory point data
#[derive(Debug, Clone)]
pub struct TrajectoryPoint {
    pub time: f64,
    pub position: Vector3<f64>,
    pub velocity_magnitude: f64,
    pub kinetic_energy: f64,
    /// The projectile's own drag coefficient at this point (MBA-1423).
    ///
    /// Filled in one pass after integration finishes, not at the sites that build this struct,
    /// so a solver family added later cannot silently omit it. `None` when sectional density is
    /// unavailable — see [`TrajectorySolver::effective_drag_coefficient`] for the definition and
    /// why this is the projectile's Cd rather than the reference table's.
    pub drag_coefficient: Option<f64>,
}

impl TrajectoryPoint {
    /// The value `--with-drag-coefficient` emits for this point, or `None` when the JSON key
    /// must be ABSENT — flag off, or sectional density unknown (MBA-1427).
    ///
    /// Host-compilable on purpose. The browser terminal's emit site lives in `src/wasm.rs`,
    /// which is `cfg(target_arch = "wasm32")`-gated out of every native build — CI never
    /// executes a line of it. Keeping the gating rule here means a native test can pin the
    /// absent-not-null contract even though the surface that applies it only compiles for wasm.
    pub fn drag_coefficient_json_value(&self, with_drag_coefficient: bool) -> Option<f64> {
        if with_drag_coefficient {
            self.drag_coefficient
        } else {
            None
        }
    }
}

// Trajectory result
#[derive(Debug, Clone)]
pub struct TrajectoryResult {
    pub max_range: f64,
    pub max_height: f64,
    pub time_of_flight: f64,
    pub impact_velocity: f64,
    pub impact_energy: f64,
    /// Projectile mass used to derive full-state observation energy.
    pub projectile_mass_kg: f64,
    /// Height of the horizontal line of sight in the solver's ground-referenced frame.
    pub line_of_sight_height_m: f64,
    /// Station speed of sound used for Mach observations and transition flags.
    pub station_speed_of_sound_mps: f64,
    /// Explicit reason the integration stopped; consumers must not infer this from the endpoint.
    pub termination: TrajectoryTermination,
    pub points: Vec<TrajectoryPoint>,
    pub sampled_points: Option<Vec<TrajectorySample>>, // Trajectory samples at regular intervals
    /// With `enable_trajectory_sampling`: the exact downrange distances (m, ascending) where the
    /// path crosses the line of sight, found on the solver's dense trajectory (0.54.0). The
    /// sampled rows flag the sample nearest each; a coarse `sample_interval` can put two
    /// crossings between the same two samples, so these are the distances to quote. Empty
    /// without sampling and when the path never crosses the line.
    pub line_of_sight_crossings_m: Vec<f64>,
    /// The most negative (most damped) pitch-damping coefficient met in flight, with
    /// `enable_pitch_damping`. It says how strongly the flight was damped at best, not whether
    /// it stayed damped: see `max_pitch_damping` for that.
    pub min_pitch_damping: Option<f64>,
    /// The least negative (least damped) pitch-damping coefficient met in flight, with
    /// `enable_pitch_damping` (0.53.0). Positive means the flight crossed a band where pitch
    /// damping destabilizes the bullet, so this, not `min_pitch_damping`, is the one a
    /// stability verdict reads.
    pub max_pitch_damping: Option<f64>,
    pub transonic_mach: Option<f64>, // Mach number when entering transonic regime
    pub angular_state: Option<AngularState>, // Final angular state if precession/nutation enabled
    pub max_yaw_angle: Option<f64>,  // Maximum yaw angle during flight (radians)
    pub max_precession_angle: Option<f64>, // Maximum precession angle (radians)
    // MBA-959: aerodynamic-jump components applied at the muzzle (None unless
    // enable_aerodynamic_jump). EXPERIMENTAL.
    pub aerodynamic_jump: Option<crate::aerodynamic_jump::AerodynamicJumpComponents>,
    /// Downrange distance (m) of the downward Mach 1.2 crossing (station speed of sound),
    /// populated identically by all three solver paths (Euler/RK4/RK45). `None` if the
    /// trajectory never crosses 1.2 while descending (e.g. launched already below 1.2, or the
    /// solve terminates while still above it). MBA-1405: feeds `mv_calibration_window`.
    pub mach_1_2_distance_m: Option<f64>,
    /// Downrange distance (m) of the downward Mach 1.0 crossing. `None` if the trajectory
    /// never goes subsonic within the solve. MBA-1405: the far edge of the MV calibration
    /// window (`mv_calibration_window`) is this distance.
    pub mach_1_0_distance_m: Option<f64>,
    /// Downrange distance (m) of the downward Mach 0.9 crossing. `None` if the trajectory
    /// never crosses 0.9 while descending. MBA-1405: feeds `dsf_window_start`. NOTE: unlike
    /// the 1.2/1.0 crossings, this one is intentionally NOT reflected in the historical flat
    /// `transonic_distances` Vec threaded through
    /// [`crate::trajectory_sampling::TrajectoryData`] — existing consumers of that Vec
    /// interpret it strictly as `{1.2, 1.0}`, so this field is the only place the 0.9
    /// crossing is recorded.
    pub mach_0_9_distance_m: Option<f64>,
}

/// How far from the line of sight (metres) the zero search accepts a trial: its stop rule is
/// `|error| < ZERO_HEIGHT_TOLERANCE_M` (MBA-193, 0.1 mm). A flight that ends at the zero distance
/// ends within this of the line, on either side, so the crossing finders treat such an end point
/// as a crossing at its own distance.
pub(crate) const ZERO_HEIGHT_TOLERANCE_M: f64 = 0.0001;

const RK45_TOLERANCE: f64 = 1e-6;
const RK45_SAFETY_FACTOR: f64 = 0.9;
const RK45_MAX_DT: f64 = 0.01;
const RK45_MIN_DT: f64 = 1e-6;
pub(crate) const TRAJECTORY_TIME_LIMIT_S: f64 = 100.0;

/// Hard ceiling for points retained by a single [`TrajectorySolver`] result.
///
/// The cap applies across Euler, fixed RK4, and adaptive RK45, including the exact terminal
/// endpoint. Solves that would exceed it return [`BallisticsError`] instead of
/// truncating or growing their point buffer without bound.
pub const MAX_TRAJECTORY_POINTS: usize = 250_000;

/// Pack the CLI solver's split position/velocity vectors into the shared six-component RK45 norm.
fn cli_rk45_error_norm(
    position: &Vector3<f64>,
    velocity: &Vector3<f64>,
    fifth_position: &Vector3<f64>,
    fifth_velocity: &Vector3<f64>,
    fourth_position: &Vector3<f64>,
    fourth_velocity: &Vector3<f64>,
) -> f64 {
    let pack_state = |position: &Vector3<f64>, velocity: &Vector3<f64>| {
        Vector6::new(
            position.x, position.y, position.z, velocity.x, velocity.y, velocity.z,
        )
    };
    let state = pack_state(position, velocity);
    let fifth_order = pack_state(fifth_position, fifth_velocity);
    let fourth_order = pack_state(fourth_position, fourth_velocity);

    crate::trajectory_integration::rk45_error_norm(&state, &fifth_order, &fourth_order)
}

struct Rk45Trial {
    position: Vector3<f64>,
    velocity: Vector3<f64>,
    suggested_dt: f64,
    error: f64,
}

struct Rk45AcceptedStep {
    position: Vector3<f64>,
    velocity: Vector3<f64>,
    used_dt: f64,
    next_dt: f64,
    error: f64,
}

/// Tracks the downward (decelerating) Mach crossings of a solved trajectory.
///
/// `record_downward_crossings` is called once per integration step from all three solver
/// paths (Euler/RK4/RK45). It both (a) appends to the historical flat `distances` Vec — used
/// unchanged by [`crate::trajectory_sampling`] to flag sampled points — and (b) records each
/// threshold's exact crossing distance on `self`, for callers that want the labeled value
/// directly (MBA-1405) rather than positionally decoding the flat Vec.
///
/// IMPORTANT: only the historical 1.2/1.0 thresholds are appended to `distances`. The 0.9
/// threshold added for MBA-1405 is recorded ONLY on `self.mach_0_9_distance_m` — existing
/// consumers of the flat Vec interpret it strictly as `{mach_1_2, mach_1_0}` (in that order,
/// when present), so appending a third entry would silently corrupt their positional
/// assumptions.
#[derive(Default)]
struct MachTransitionTracker {
    previous_mach: Option<f64>,
    crossed_transonic: bool,
    crossed_subsonic: bool,
    crossed_narrow: bool,
    /// Downrange distance (m) of the downward Mach 1.2 crossing, once seen. Mirrors the first
    /// flat-Vec entry.
    mach_1_2_distance_m: Option<f64>,
    /// Downrange distance (m) of the downward Mach 1.0 crossing, once seen. Mirrors the second
    /// flat-Vec entry.
    mach_1_0_distance_m: Option<f64>,
    /// Downrange distance (m) of the downward Mach 0.9 crossing, once seen. NOT reflected in
    /// the flat Vec (see struct docs).
    mach_0_9_distance_m: Option<f64>,
}

impl MachTransitionTracker {
    fn record_downward_crossings(&mut self, mach: f64, downrange_m: f64, distances: &mut Vec<f64>) {
        if !mach.is_finite() {
            self.previous_mach = None;
            return;
        }

        if let Some(previous_mach) = self.previous_mach {
            if !self.crossed_transonic && previous_mach >= 1.2 && mach < 1.2 {
                self.crossed_transonic = true;
                distances.push(downrange_m);
                self.mach_1_2_distance_m = Some(downrange_m);
            }
            if !self.crossed_subsonic && previous_mach >= 1.0 && mach < 1.0 {
                self.crossed_subsonic = true;
                distances.push(downrange_m);
                self.mach_1_0_distance_m = Some(downrange_m);
            }
            if !self.crossed_narrow && previous_mach >= 0.9 && mach < 0.9 {
                self.crossed_narrow = true;
                // Intentionally NOT pushed to `distances` — see struct docs.
                self.mach_0_9_distance_m = Some(downrange_m);
            }
        }
        self.previous_mach = Some(mach);
    }
}

impl TrajectoryResult {
    /// Interpolate position at a given downrange distance (X coordinate, McCoy).
    /// Returns the interpolated (x, y, z) position at that range.
    /// If the target range exceeds the trajectory, returns the last point.
    pub fn position_at_range(&self, target_range: f64) -> Option<Vector3<f64>> {
        if self.points.is_empty() {
            return None;
        }

        // Find the two points that bracket the target range
        for i in 0..self.points.len() - 1 {
            let p1 = &self.points[i];
            let p2 = &self.points[i + 1];

            // Check if target range is between these two points (X is downrange)
            if p1.position.x <= target_range && p2.position.x >= target_range {
                // Linear interpolation factor
                let dx = p2.position.x - p1.position.x;
                if dx.abs() < 1e-10 {
                    return Some(p1.position);
                }
                let t = (target_range - p1.position.x) / dx;

                // Interpolate Y and Z, use exact target_range for X
                return Some(Vector3::new(
                    target_range,
                    p1.position.y + t * (p2.position.y - p1.position.y),
                    p1.position.z + t * (p2.position.z - p1.position.z),
                ));
            }
        }

        // Target range is beyond trajectory - return last point
        self.points.last().map(|p| p.position)
    }
}

// Trajectory solver
#[derive(Clone)]
pub struct TrajectorySolver {
    gravity: Gravity,
    inputs: BallisticInputs,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
    /// Which of `atmosphere`'s temperature and pressure the caller supplied (0.49.0). A field
    /// that is not supplied keeps the legacy default-sentinel rule; see
    /// [`crate::atmosphere::resolve_station_conditions_with_presence`].
    station_presence: StationAtmospherePresence,
    max_range: f64,
    time_step: f64,
    max_trajectory_points: usize,
    cluster_bc: Option<ClusterBCDegradation>,
    /// Geometry-derived `(longitudinal, transverse)` moments used by angular diagnostics.
    precession_nutation_inertias: (f64, f64),
    /// Optional downrange-segmented wind. When `Some`, the per-step wind vector is
    /// looked up by downrange distance from this `WindSock` and the scalar `wind`
    /// field is ignored. When `None`, the constant `wind` vector is used (default),
    /// so a non-segmented solve is numerically identical to pre-feature behavior.
    wind_sock: Option<crate::wind::WindSock>,
    /// Optional downrange-segmented atmosphere (MBA-1137). When `Some`, the per-substep local
    /// atmosphere recompute samples the base (station-referenced) temperature/pressure/humidity by
    /// downrange distance from this `AtmoSock`, then feeds them through the SAME altitude-lapse
    /// pipeline as a single-station solve — so the downrange zone and the vertical altitude lapse
    /// compose without double-counting. When `None` (default), the resolved single-station
    /// conditions are used.
    atmo_sock: Option<crate::atmosphere::AtmoSock>,
    /// The inputs' wind shear, resolved once at construction (0.52.0): what every step
    /// applies, or why [`Self::solve`] refuses it.
    wind_shear: Result<Option<crate::wind_shear::KernelShear>, crate::wind_shear::WindShearError>,
}

/// Which frame a zero solve's `target_height_m` lives in (MBA-1412).
///
/// `SightLine`: the classic zero contract — the height is sight geometry (typically the sight
/// height) and the rifle zeroes LEVEL, per the MBA-1286 doctrine that a zero is a property of a
/// level rifle; `shooting_angle` applies to the subsequent shot only. Used by
/// `calculate_zero_angle_with_conditions` and every legacy surface behind it (bindings, WASM,
/// FFI, CLI), and by solve-json v1 under `shot.zero_frame: "level"`, which is what an inclined
/// zero that omits `target_height_m` resolves to.
///
/// `WorldVertical`: solve-json v1's contract for a stated `target_height_m`
/// (docs/SOLVE_JSON_V1.md) — the height is an absolute world-vertical height above the ground
/// datum; inclined zeroing projects the shot-frame trajectory into the world frame (MBA-1302
/// behavior, unchanged). The two frames are one search on a level shot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ZeroTargetFrame {
    SightLine,
    WorldVertical,
}

/// Both line-of-sight crossings a single fixed bore angle can produce (Tier 2 whole-branch
/// review, C2): a rifle whose sight sits above its bore generally crosses a level line of
/// sight TWICE on a rising shot — an ascending "near zero" close to the muzzle, and a
/// descending "far zero" past the apex. The classic 25/300-yard battle-zero pairing is one
/// bore angle producing both. `TrajectorySolver`'s internal `find_zero_range` and the public
/// `calculate_zero_range_from_angle_*` functions return both rather than silently choosing
/// one, because `find_zero_angle`'s own choice of root depends on the target distance it was
/// asked to solve for — the forward and inverse solvers are NOT a single-valued pair.
///
/// Either field may be `None` when the solved envelope doesn't reach that crossing (e.g. a
/// short `--max-range` that stops before the far crossing, or a target height high enough
/// that the trajectory never rises to it at all). At least one is always `Some` on `Ok`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZeroCrossings {
    /// Downrange distance (meters) of the near, ascending crossing, if the solved envelope
    /// reaches it.
    pub near_m: Option<f64>,
    /// Downrange distance (meters) of the far, descending crossing -- what "sighted in at D
    /// yards" conventionally means -- if the solved envelope reaches it.
    pub far_m: Option<f64>,
}

impl TrajectorySolver {
    /// Construct a solver from a presence-blind [`AtmosphericConditions`].
    ///
    /// Presence-blind: a bare `f64` cannot say whether it was supplied, so at an altitude above
    /// 1 m a temperature within 0.1 °C of 15 °C or a pressure within 0.5 hPa of 1013.25 hPa is
    /// read as omitted and the ICAO standard value at that altitude is flown instead. A caller
    /// that knows which values were supplied uses [`Self::new_with_station_presence`]; this is
    /// that constructor with [`StationAtmospherePresence::NEITHER`].
    pub fn new(
        inputs: BallisticInputs,
        wind: WindConditions,
        atmosphere: AtmosphericConditions,
    ) -> Self {
        Self::new_with_station_presence(
            inputs,
            wind,
            atmosphere,
            StationAtmospherePresence::NEITHER,
        )
    }

    /// Construct a solver that knows which of `atmosphere`'s temperature and pressure the
    /// caller supplied (0.49.0).
    ///
    /// A supplied value flies as given, whatever its value: a typed 15 °C or 1013.25 hPa at
    /// altitude is a reading, not a default. An omitted value keeps the legacy rule of
    /// [`Self::new`], so [`StationAtmospherePresence::NEITHER`] is bit-identical to it and
    /// [`StationAtmospherePresence::BOTH`] to [`Self::new_with_resolved_station_atmosphere`].
    /// The pressure is absolute station pressure; reduce a QNH first, or resolve the pair with
    /// [`crate::atmosphere::resolve_station_conditions_with_presence`] in
    /// [`PressureReferenceMode::Qnh`] and pass the result with `BOTH`.
    pub fn new_with_station_presence(
        inputs: BallisticInputs,
        wind: WindConditions,
        atmosphere: AtmosphericConditions,
        station_presence: StationAtmospherePresence,
    ) -> Self {
        Self::new_with_station_presence_and_gravity(
            inputs,
            wind,
            atmosphere,
            station_presence,
            Gravity::EARTH,
        )
    }

    /// Construct a solver from station temperature and pressure that a presence-aware service
    /// has already resolved. Unlike [`Self::new`], exact sea-level standard values remain
    /// authoritative at nonzero altitude rather than acting as legacy omission sentinels.
    ///
    /// `pub` (MBA-1397; was `pub(crate)`): a QNH-aware caller (native CLI, WASM) that has
    /// already resolved the station air, for example with
    /// [`crate::atmosphere::resolve_station_conditions_with_presence`] (which reduces a declared
    /// altimeter setting to station pressure), needs this constructor too, and those callers
    /// live in a different crate (`src/main.rs` is a separate binary crate over the library).
    /// It is [`Self::new_with_station_presence`] with [`StationAtmospherePresence::BOTH`].
    pub fn new_with_resolved_station_atmosphere(
        inputs: BallisticInputs,
        wind: WindConditions,
        atmosphere: AtmosphericConditions,
    ) -> Self {
        Self::new_with_station_presence(inputs, wind, atmosphere, StationAtmospherePresence::BOTH)
    }

    fn new_with_station_presence_and_gravity(
        mut inputs: BallisticInputs,
        wind: WindConditions,
        atmosphere: AtmosphericConditions,
        station_presence: StationAtmospherePresence,
        gravity: Gravity,
    ) -> Self {
        // MBA-1415: every input-conditioning step lives in one shared, idempotent helper that
        // the fast_integrate* entry points call too. Keeping it out of this constructor is the
        // point: conditioning that lives only here is invisible to the external bindings that
        // call the fast path directly.
        inputs.normalize_for_solve();
        // The atmosphere is what a solve flies, so its humidity wins and the inputs then say
        // the same thing. Copied as given; an out-of-range value is the solve's to judge.
        inputs.humidity_percent = atmosphere.humidity;

        // Initialize cluster BC if enabled
        let cluster_bc = if inputs.use_cluster_bc {
            Some(ClusterBCDegradation::new())
        } else {
            None
        };
        let precession_nutation_inertias = projectile_moments_of_inertia(
            inputs.bullet_mass,
            inputs.bullet_diameter,
            inputs.bullet_length,
        );
        let wind_shear = crate::wind_shear::KernelShear::resolve(
            inputs.enable_wind_shear,
            &inputs.wind_shear_model,
            inputs.latitude,
            &inputs.wind_layers,
        );

        Self {
            gravity,
            inputs,
            wind,
            atmosphere,
            station_presence,
            max_range: 1000.0,
            time_step: 0.001,
            max_trajectory_points: MAX_TRAJECTORY_POINTS,
            cluster_bc,
            precession_nutation_inertias,
            wind_sock: None,
            atmo_sock: None,
            wind_shear,
        }
    }

    pub fn set_max_range(&mut self, range: f64) {
        self.max_range = range;
    }

    pub fn set_time_step(&mut self, step: f64) {
        self.time_step = step;
    }

    /// Calculate a level-rifle zero with this solver's configured atmosphere, wind (including
    /// downrange segments), effects, integration method, and time step, then install the resulting
    /// muzzle angle on this solver. The solver is mutated only after a zero has converged. The
    /// zero leaves out the shot's Coriolis ([`BallisticInputs::rifle_zero_inputs`]), aerodynamic
    /// jump and cant; the shot this solver then flies carries them.
    pub(crate) fn calculate_and_set_zero_angle(
        &mut self,
        target_distance_m: f64,
        target_height_m: f64,
        frame: ZeroTargetFrame,
    ) -> Result<f64, BallisticsError> {
        let angle = self.find_zero_angle(target_distance_m, target_height_m, frame)?;
        // MBA-1359: a deliberate POI offset at the zero range (Kestrel ZH/ZO) is an angular
        // bias ON the solved angle, applied post-solve so the zero trials above still solve
        // perfect convergence. The small-angle addition is frame-independent (identical in
        // SightLine and WorldVertical), and with both offsets at their 0.0 defaults the
        // additions below are exact no-ops (byte-identical). The returned angle carries the
        // vertical bias so auto-zero callers that copy it onto flight inputs inherit it; the
        // horizontal bias lands on THIS solver's azimuth_angle — separate flight inputs must
        // add `windage_zero_bias_rad` themselves.
        let angle = if target_distance_m > 0.0 {
            angle + self.inputs.zero_poi_vertical_m / target_distance_m
        } else {
            angle
        };
        self.inputs.muzzle_angle = angle;
        self.apply_windage_zero_bias(target_distance_m);
        Ok(angle)
    }

    /// Apply just the windage-zero convergence bias (see
    /// [`BallisticInputs::windage_zero_bias_rad`]) to this solver's azimuth, for a zero at
    /// `target_distance_m`, without searching for or installing an elevation.
    ///
    /// Used by [`Self::calculate_and_set_zero_angle`] above as part of a full zero search, and
    /// by solve_v1's round-trip re-solve path (0.33.0 decision-support Task 2) on its own: when
    /// an explicit `muzzle_angle_rad` already carries the correct elevation (round-tripped from
    /// a previous `resolved_request`, which bakes any `zero_poi_vertical_m` bias into that
    /// angle already), the elevation search does not run, but the windage term is a SEPARATE
    /// quantity that depends only on `zero_distance_m` -- not on whether the elevation was
    /// searched for or supplied directly -- so it must still be applied here or an
    /// offset-mounted sight / deliberate horizontal zero bias would silently stop converging
    /// once a request round-trips.
    pub(crate) fn apply_windage_zero_bias(&mut self, target_distance_m: f64) {
        self.inputs.azimuth_angle += self.inputs.windage_zero_bias_rad(target_distance_m);
    }

    fn find_zero_angle(
        &self,
        target_distance_m: f64,
        target_height_m: f64,
        frame: ZeroTargetFrame,
    ) -> Result<f64, BallisticsError> {
        // Binary search for the angle that hits the target. The bracket starts at [0, 0.2] rad
        // and widens downward for a target below where a level bore lands, or upward for one
        // beyond the initial top angle.
        let mut low_angle = 0.0;
        let mut high_angle = 0.2; // about 11 degrees
        let tolerance = 1e-7;
        let max_iterations = 60;

        // MBA-194: validate the initial bracket before starting the binary search.
        let low_height = self.zero_trial_height_at(low_angle, target_distance_m, frame)?;
        let high_height = self.zero_trial_height_at(high_angle, target_distance_m, frame)?;

        match (low_height, high_height) {
            (Some(low_height), Some(high_height)) => {
                let low_error = low_height - target_height_m;
                let high_error = high_height - target_height_m;

                if low_error > 0.0 && high_error > 0.0 {
                    // Both angles overshoot: the target sits below where a level bore lands
                    // (a shooter above the target), so the bore must point below horizontal.
                    // The search used to stop at 0 rad and fail. Lower the bottom of the
                    // bracket in the same steps the undershoot branch raises the top, down to
                    // 45 degrees. A trial that ends short of the target distance (the ground
                    // stop) is below the target too, exactly as the bisection below treats it.
                    //
                    // A trial that flies into air that cannot exist aloft ends the search with
                    // that refusal: no zero exists in air that exists that way, and "the target
                    // is below the trajectory" would name the wrong cause.
                    let mut expanded = false;
                    for multiplier in [1.0, 2.0, 3.0, 4.0] {
                        let new_low = (-0.2_f64 * multiplier).max(-0.785);
                        match self.zero_trial_height_at(new_low, target_distance_m, frame) {
                            Ok(Some(height)) if height - target_height_m > 0.0 => {}
                            Ok(_) => {
                                high_angle = low_angle;
                                low_angle = new_low;
                                expanded = true;
                                break;
                            }
                            Err(error) if error.atmosphere_error().is_some() => return Err(error),
                            Err(_) => {}
                        }
                    }
                    if !expanded {
                        return Err("Cannot find zero angle: target is below the trajectory even at the steepest downward angle".into());
                    }
                } else if low_error < 0.0 && high_error < 0.0 {
                    // Both angles undershoot. Preserve the historical expansion up to 45 degrees.
                    // A steeper trial that climbs into air that cannot exist aloft ends the
                    // search with that refusal, not "beyond effective range".
                    let mut expanded = false;
                    for multiplier in [2.0, 3.0, 4.0] {
                        let new_high = (high_angle * multiplier).min(0.785);
                        match self.zero_trial_height_at(new_high, target_distance_m, frame) {
                            Ok(Some(height)) if height - target_height_m > 0.0 => {
                                high_angle = new_high;
                                expanded = true;
                                break;
                            }
                            Err(error) if error.atmosphere_error().is_some() => return Err(error),
                            _ => {}
                        }
                        if new_high >= 0.785 {
                            break;
                        }
                    }
                    if !expanded {
                        return Err("Cannot find zero angle: target beyond effective range even at maximum angle".into());
                    }
                }
            }
            (None, Some(_)) => {
                // The low angle does not reach the target while the high angle does; the search
                // will raise the low end until it reaches a valid trajectory.
            }
            (Some(_), None) => {
                return Err(
                    "Cannot find zero angle: high angle trajectory doesn't reach target distance"
                        .into(),
                );
            }
            (None, None) => {
                return Err(
                    "Cannot find zero angle: trajectory cannot reach target distance at any angle"
                        .into(),
                );
            }
        }

        for _ in 0..max_iterations {
            let mid_angle = (low_angle + high_angle) / 2.0;
            match self.zero_trial_height_at(mid_angle, target_distance_m, frame)? {
                Some(height) => {
                    let error = height - target_height_m;
                    // MBA-193: height accuracy is the primary convergence criterion. At 0.1 mm,
                    // short-range zero-day atmosphere differences remain observable.
                    if error.abs() < ZERO_HEIGHT_TOLERANCE_M {
                        return Ok(mid_angle);
                    }

                    // Only use angle tolerance after precision is exhausted and the remaining
                    // height error is still practically acceptable.
                    if (high_angle - low_angle).abs() < tolerance {
                        if error.abs() < 0.01 {
                            return Ok(mid_angle);
                        }
                        return Err("Zero angle did not converge: residual height error too large (target not reachable / not bracketed)".into());
                    }

                    if error > 0.0 {
                        high_angle = mid_angle;
                    } else {
                        low_angle = mid_angle;
                    }
                }
                None => {
                    low_angle = mid_angle;
                    if (high_angle - low_angle).abs() < tolerance {
                        return Err("Trajectory cannot reach target distance - angle converged without valid solution".into());
                    }
                }
            }
        }

        Err("Failed to find zero angle".into())
    }

    /// Solve one zero-angle trial without losing any solver configuration. Only the trial clone's
    /// launch angle, level-rifle convention, and integration range differ from the final solve.
    fn zero_trial_height_at(
        &self,
        angle_rad: f64,
        target_distance_m: f64,
        frame: ZeroTargetFrame,
    ) -> Result<Option<f64>, BallisticsError> {
        let mut trial = self.clone();
        trial.inputs.muzzle_angle = angle_rad;
        // MBA-959: zero on the bare bore so aerodynamic jump remains an additive fire-time POI
        // shift rather than being silently absorbed by the zero search.
        trial.inputs.enable_aerodynamic_jump = false;
        // A zero belongs to the rifle, the Earth's rotation to the shot: the trials fly without
        // the shot's Coriolis, as the CLI's `trajectory --auto-zero` always has, and the flight
        // after the zero carries it.
        trial.inputs.clear_shot_coriolis();
        // MBA-1286: a zero is a property of a level rifle's sight geometry. Cant is applied only
        // to the subsequent shot.
        trial.inputs.cant_angle = 0.0;
        // MBA-1412: in the SightLine contract the incline is likewise a shot-time condition,
        // not sight geometry. MBA-1302 left it in the trial while shot_frame_altitude lifted
        // heights into the gravity frame, adding d*sin(shooting_angle) (~9 m at 5.71 deg /
        // 100 yd) against a sight-frame target height, so no inclined legacy caller could
        // bracket. Zero level; shoot inclined. solve-json v1's WorldVertical contract (a stated
        // `target_height_m`) keeps the MBA-1302 projection (its callers supply world-frame
        // heights).
        if frame == ZeroTargetFrame::SightLine {
            trial.inputs.shooting_angle = 0.0;
        }
        trial.set_max_range(target_distance_m * 2.0);
        let result = trial.solve()?;

        for (index, point) in result.points.iter().enumerate() {
            if point.position.x >= target_distance_m {
                let shot_y_m = if index == 0 {
                    point.position.y
                } else {
                    let previous = &result.points[index - 1];
                    let span = point.position.x - previous.position.x;
                    let fraction = (target_distance_m - previous.position.x) / span;
                    previous.position.y + fraction * (point.position.y - previous.position.y)
                };
                return Ok(Some(crate::atmosphere::shot_frame_altitude(
                    0.0,
                    target_distance_m,
                    shot_y_m,
                    trial.inputs.shooting_angle,
                )));
            }
        }
        Ok(None)
    }

    /// Inverse of [`Self::find_zero_angle`] (MBA-1402), corrected by the Tier 2 whole-branch
    /// review (C2): given a FIXED bore angle rather than searching for one, run that
    /// trajectory and locate the downrange distance(s) where it crosses `target_height_m` —
    /// the zero RANGE(S) a stored/portable bore angle implies under THESE conditions. Hornady
    /// and Kestrel 4DOF treat the zero angle as the portable quantity (captured once, then
    /// reusable independent of the day it was solved); this is what makes that value usable
    /// again.
    ///
    /// A rifle whose sight sits above the bore generally crosses a level line of sight TWICE
    /// on a rising shot: once ascending, close to the muzzle (the "near zero"), and once
    /// descending past the apex (the "far zero"). Both are equally real zero ranges for the
    /// SAME bore angle — this is the classic 25/300-yard battle-zero relationship: a rifle
    /// zeroed at 25 yd (the near crossing of its bore angle) is, for the same angle, ALSO
    /// zeroed again around 300 yd (the far crossing). [`Self::find_zero_angle`]'s own choice
    /// of root depends on which target distance it was asked to solve for, so this is not a
    /// single-valued inverse of that function — it is this function's job to report both
    /// roots it can find rather than silently pick one and call it "the" zero range.
    ///
    /// Returns [`ZeroCrossings`] with the near (first ascending, error negative → positive)
    /// and far (descending, error positive → negative) crossings independently, either of
    /// which may be absent if the solved envelope doesn't reach it (e.g. `--max-range` too
    /// short to reach the far crossing, or an angle so shallow / a target height so high that
    /// the near crossing never happens). Errors only when NEITHER crossing is found. Each
    /// crossing distance is linearly interpolated between its two bracketing sample points,
    /// mirroring `zero_trial_height_at`'s own height-at-a-known-distance interpolation in the
    /// other direction.
    fn find_zero_range(
        &self,
        angle_rad: f64,
        target_height_m: f64,
        frame: ZeroTargetFrame,
    ) -> Result<ZeroCrossings, BallisticsError> {
        let mut trial = self.clone();
        trial.inputs.muzzle_angle = angle_rad;
        // Mirrors zero_trial_height_at's trial setup exactly (MBA-959 / MBA-1286 / MBA-1412),
        // so both directions apply the same conventions.
        trial.inputs.enable_aerodynamic_jump = false;
        trial.inputs.cant_angle = 0.0;
        if frame == ZeroTargetFrame::SightLine {
            trial.inputs.shooting_angle = 0.0;
        }
        let result = trial.solve()?;

        // The height-above-target-height error is, for a normal flat-fire trajectory,
        // unimodal: it starts below the line of sight (bore below sight), rises through it
        // ONCE (ascending -- the near zero), continues to the apex, then falls back through
        // it ONCE more (descending -- the far zero) before diverging away for good. So at
        // most one ascending and one descending crossing exist; classify each sign change by
        // direction rather than by position (first/last) so a near-only trajectory (solved
        // range too short to reach the far crossing) is never mislabeled as "far".
        let mut near_crossing: Option<f64> = None;
        let mut far_crossing: Option<f64> = None;
        let mut previous: Option<(f64, f64)> = None; // (downrange_m, height_error_m)
        let mut prior_x: Option<f64> = None; // the point before `previous`
        let mut prior_error: Option<f64> = None;
        for point in &result.points {
            let height = crate::atmosphere::shot_frame_altitude(
                0.0,
                point.position.x,
                point.position.y,
                trial.inputs.shooting_angle,
            );
            let error = height - target_height_m;
            if let Some((prev_x, prev_error)) = previous {
                if prev_error == 0.0 {
                    // An exact touch is itself a crossing; assign it to whichever slot is
                    // still open (near first, since it can only occur before far).
                    if near_crossing.is_none() {
                        near_crossing = Some(prev_x);
                    } else {
                        far_crossing = Some(prev_x);
                    }
                }
                if prev_error * error < 0.0 {
                    let fraction = prev_error / (prev_error - error);
                    let crossing = prev_x + fraction * (point.position.x - prev_x);
                    if prev_error < 0.0 && error > 0.0 {
                        // Ascending: the near zero. Keep only the first one found.
                        if near_crossing.is_none() {
                            near_crossing = Some(crossing);
                        }
                    } else {
                        // Descending: the far zero.
                        far_crossing = Some(crossing);
                    }
                }
            }
            prior_x = previous.map(|(x, _)| x);
            prior_error = previous.map(|(_, e)| e);
            previous = Some((point.position.x, error));
        }
        // The loop above only resolves a point once a later point makes it `previous`; catch
        // the trajectory's very last point landing on the line too: exactly on it, or within the
        // zero search's own tolerance (a flight that ends at the zero distance ends within
        // `ZERO_HEIGHT_TOLERANCE_M` of the line on whichever side the search stopped, so a sign
        // change in the last interval is a coin flip). Not when that interval already crossed.
        if let Some((last_x, last_error)) = previous {
            let crossed_in_last_interval = prior_x.is_some_and(|x0| {
                [near_crossing, far_crossing]
                    .iter()
                    .flatten()
                    .any(|&c| c > x0 && c <= last_x)
            });
            if last_error == 0.0
                || (last_error.abs() <= ZERO_HEIGHT_TOLERANCE_M && !crossed_in_last_interval)
            {
                if near_crossing.is_none() && prior_error.is_none_or(|e| e < 0.0) {
                    near_crossing = Some(last_x);
                } else {
                    far_crossing = Some(last_x);
                }
            }
        }

        if near_crossing.is_none() && far_crossing.is_none() {
            return Err(BallisticsError::from(
                "Cannot find zero range: this angle never crosses the target height within the \
                 solved range (angle too shallow to reach it, or both crossings lie beyond \
                 the solver's max range)."
                    .to_string(),
            ));
        }

        Ok(ZeroCrossings {
            near_m: near_crossing,
            far_m: far_crossing,
        })
    }

    /// Equivalent horizontal range for an inclined shot (MBA-1395): the flat-fire range
    /// whose ANGULAR elevation correction — relative to the SAME dialed zero — equals the
    /// inclined solution's angular correction at `target_range_m`. This is the
    /// "shoot-to" range SIG BDX (AMR), Leica (EHR), and Gunwerks BR2 report so users of
    /// fixed BDC turrets/reticles can dial as if the shot were flat, computed by an
    /// inverse lookup over one flat re-solve (McDonald's Sierra inclined-fire treatment /
    /// Litz) rather than the rifleman's-rule cosine approximation, which matches LINEAR
    /// drop and accumulates error at long range.
    ///
    /// The solver's current state IS the inclined solution: `muzzle_angle` carries the
    /// solved zero and `shooting_angle` the look angle. The flat reference clones the
    /// solver and zeroes only `shooting_angle` (the WASM auto-zero flat-clone precedent),
    /// keeping the zero, wind, atmosphere, and integration configuration identical, so
    /// both angular corrections are measured against the same zero.
    ///
    /// Returns `None` where the inverse is ill-defined instead of guessing:
    /// - `target_range_m <= zero_distance_m` (inside the zero, no BDC correction exists);
    /// - the inclined correction at the target is not positive (bullet at/above the LOS);
    /// - either solve fails, or the flat solve cannot bracket the correction.
    ///
    /// Past the zero range the flat correction is monotone in range, so a plain bisection
    /// over the flat solve's interpolated corrections converges; the answer is refined to
    /// centimeter level, far below any display precision.
    pub fn equivalent_horizontal_range(
        &self,
        target_range_m: f64,
        zero_distance_m: f64,
    ) -> Option<f64> {
        if !target_range_m.is_finite() || !zero_distance_m.is_finite() {
            return None;
        }
        if target_range_m <= zero_distance_m || target_range_m <= 0.0 {
            return None;
        }

        // Height of the bullet path at a downrange distance, linearly interpolated
        // between integration points (mirrors zero_trial_height_at's interpolation).
        // In the shot frame the LOS is the x-axis, so drop below the LOS is
        // `los_height - y` for the inclined and flat solves alike.
        fn path_y_at(points: &[TrajectoryPoint], distance_m: f64) -> Option<f64> {
            match bracket_param(points.len(), |i| points[i].position.x, distance_m) {
                // Below the first point: clamp to it (mirrors zero_trial_height_at's
                // interpolation, which the doc comment above promises). Fewer than two points
                // is not a case a real solved trajectory reaches; treat it like Above (no
                // extrapolation) rather than guessing.
                Bracket::Below => Some(points[0].position.y),
                Bracket::Above | Bracket::Degenerate => None,
                Bracket::Inside { lo, t } => {
                    let hi = lo + 1;
                    Some(
                        points[lo].position.y + t * (points[hi].position.y - points[lo].position.y),
                    )
                }
            }
        }

        // Inclined solution's angular correction at the target (radians, small-angle:
        // drop below the LOS divided by range). Sampling is display-side only — turn it
        // off in both internal solves.
        let mut inclined = self.clone();
        inclined.inputs.enable_trajectory_sampling = false;
        let inclined_result = inclined.solve().ok()?;
        let los_height = inclined_result.line_of_sight_height_m;
        let inclined_drop = los_height - path_y_at(&inclined_result.points, target_range_m)?;
        let correction = inclined_drop / target_range_m;
        if correction <= 0.0 {
            return None;
        }

        // One flat re-solve against the same zero.
        let mut flat = self.clone();
        flat.inputs.enable_trajectory_sampling = false;
        flat.inputs.shooting_angle = 0.0;
        let flat_result = flat.solve().ok()?;
        let flat_correction_at = |range_m: f64| -> Option<f64> {
            Some((los_height - path_y_at(&flat_result.points, range_m)?) / range_m)
        };

        // Bracket, then bisect. Gravity's along-LOS component only shrinks under a look
        // angle, so the flat correction at the true range bounds the inclined one from
        // above and the equivalent range lies in (zero_distance, target_range]. The flat
        // clone can strike the ground SHORT of the inclined terminal (an uphill shot
        // stays airborne longer), so the upper bracket is additionally capped at the
        // flat solve's own terminal distance — the shoot-to range is shorter than the
        // true range, so the cap does not exclude the root.
        let flat_terminal_m = flat_result.points.last().map(|p| p.position.x)?;
        let mut low = zero_distance_m.max(1.0);
        let mut high = target_range_m.min(flat_terminal_m);
        if high <= low {
            return None;
        }
        if flat_correction_at(low)? - correction > 0.0 {
            return None; // no bracket below
        }
        if flat_correction_at(high)? - correction < 0.0 {
            return None; // no bracket above (correction not reachable flat)
        }
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            let error = flat_correction_at(mid)? - correction;
            if error.abs() == 0.0 {
                return Some(mid);
            }
            if error < 0.0 {
                low = mid;
            } else {
                high = mid;
            }
            if high - low < 0.01 {
                break;
            }
        }
        Some(0.5 * (low + high))
    }

    /// Reject malformed state before it reaches an integration loop.
    ///
    /// `new` resolves powder-temperature velocity overrides and refreshes the imperial mirror
    /// fields, so validation belongs here: it sees the effective muzzle velocity, covers values
    /// changed through solver setters, and applies uniformly to Euler, RK4, and RK45.
    fn validate_for_solve(&self) -> Result<(), BallisticsError> {
        // Shear that cannot be flown is refused, never flown as other shear or as none: an
        // unknown model, ekman_spiral without a usable latitude, custom_layers without valid
        // layers, or layers with another model. Custom layers are the wind, so an entered wind
        // (a speed or range segments) beside them is refused too.
        match &self.wind_shear {
            Err(error) => return Err(BallisticsError::from(error.to_string())),
            Ok(Some(crate::wind_shear::KernelShear::Layers(_)))
                if self.wind.speed != 0.0 || self.wind_sock.is_some() =>
            {
                return Err(BallisticsError::from(
                    crate::wind_shear::WindShearError::LayersWithEnteredWind.to_string(),
                ));
            }
            Ok(_) => {}
        }
        let require_finite = |name: &str, value: f64| {
            if value.is_finite() {
                Ok(())
            } else {
                Err(BallisticsError::from(format!("{name} must be finite")))
            }
        };
        let require_positive = |name: &str, value: f64| {
            if value.is_finite() && value > 0.0 {
                Ok(())
            } else {
                Err(BallisticsError::from(format!(
                    "{name} must be finite and greater than zero"
                )))
            }
        };

        // These four quantities are required by every point-mass solve. In particular, validate
        // muzzle_velocity after `new` has applied a measured curve or linear powder correction.
        // A custom drag table flown as the projectile's own curve supplies the actual Cd and
        // divides by sectional density, so bc_value is physically ignored there (see
        // custom_drag_denominator). A table flown as a reference curve (custom_drag_reference)
        // divides by the BC exactly as a G-model does, so bc_value is required in every case but
        // the own-curve one; mass + diameter are always required (they drive the SD denominator
        // when an own-curve table is set).
        if self.inputs.custom_drag_table.is_none() || self.inputs.custom_drag_reference {
            require_positive("bc_value", self.inputs.bc_value)?;
        }
        require_positive("bullet_mass", self.inputs.bullet_mass)?;
        require_positive("bullet_diameter", self.inputs.bullet_diameter)?;
        require_positive("muzzle_velocity", self.inputs.muzzle_velocity)?;
        // 0.54.0: a plastic tip is part of the bullet's length, so it must be shorter than it.
        if let Some(reason) = crate::stability::plastic_tip_length_refusal(
            self.inputs.plastic_tip_length,
            self.inputs.bullet_length,
        ) {
            return Err(BallisticsError::from(format!(
                "plastic_tip_length = {} m with bullet_length = {} m: {reason}",
                self.inputs.plastic_tip_length, self.inputs.bullet_length
            )));
        }
        // MBA-1356: cd_scale multiplies the custom-deck Cd; a non-finite or non-positive value
        // would zero/invert drag or poison integration with NaN. Required unconditionally (not
        // gated on custom_drag_table) since the default (1.0) is always valid and a caller could
        // set an invalid scale without ever setting a table. The [0.5, 2.0] "unusual" range is a
        // CLI-level warning (Task 2), not a hard engine rule.
        require_positive("cd_scale", self.inputs.cd_scale)?;

        require_finite("muzzle_angle", self.inputs.muzzle_angle)?;
        require_finite("azimuth_angle", self.inputs.azimuth_angle)?;
        require_finite("shooting_angle", self.inputs.shooting_angle)?;
        require_finite("cant_angle", self.inputs.cant_angle)?;
        require_finite("muzzle_height", self.inputs.muzzle_height)?;

        // MBA-1359: a deliberate zero POI offset is a small linear offset at the zero range
        // (fractions of an inch to a few inches). |1 m| is far beyond any plausible
        // deliberate offset and almost certainly a unit error (inches/cm passed as meters).
        for (name, value) in [
            ("zero_poi_vertical_m", self.inputs.zero_poi_vertical_m),
            ("zero_poi_horizontal_m", self.inputs.zero_poi_horizontal_m),
        ] {
            require_finite(name, value)?;
            if value.abs() >= 1.0 {
                return Err(BallisticsError::from(format!(
                    "{name} must be smaller than 1.0 m in magnitude (it is a linear POI \
                     offset at the zero range, in meters)"
                )));
            }
        }

        // MBA-1396: a lateral sight-mount offset is physically bounded by rail/mount
        // geometry (an inch or two). |0.5 m| is almost certainly a unit error
        // (inches/mm passed as meters).
        require_finite("sight_offset_lateral_m", self.inputs.sight_offset_lateral_m)?;
        if self.inputs.sight_offset_lateral_m.abs() >= 0.5 {
            return Err(BallisticsError::from(
                "sight_offset_lateral_m must be smaller than 0.5 m in magnitude (it is \
                 the lateral sight-to-bore mount offset, in meters)",
            ));
        }

        // Negative infinity is the documented ignore-ground sentinel. NaN and positive infinity
        // make the loop condition meaningless and are rejected.
        if !(self.inputs.ground_threshold.is_finite()
            || self.inputs.ground_threshold == f64::NEG_INFINITY)
        {
            return Err(BallisticsError::from(
                "ground_threshold must be finite or negative infinity",
            ));
        }

        match &self.wind_sock {
            Some(wind_sock) => wind_sock
                .validate_segments()
                .map_err(BallisticsError::from)?,
            None => {
                require_finite("wind.speed", self.wind.speed)?;
                require_finite("wind.direction", self.wind.direction)?;
                require_finite("wind.vertical_speed", self.wind.vertical_speed)?;
            }
        }

        require_finite("atmosphere.temperature", self.atmosphere.temperature)?;
        require_finite("atmosphere.pressure", self.atmosphere.pressure)?;
        require_finite("atmosphere.altitude", self.atmosphere.altitude)?;
        // One validator and one impossible-air rule. The station RH
        // goes through `RelativeHumidity` (a percent in [0, 100], a sensor reading within 5
        // points of it flown as the end it reads as, anything farther out refused and never
        // clamped),
        // the resolved station must be air that exists (`StationAir::new`, the predicate
        // `atmosphere.density_altitude` applies), and so must every downrange zone.
        self.station_air()?;
        if let Some(sock) = &self.atmo_sock {
            sock.validate()
                .map_err(|error| BallisticsError::from(error.to_string()))?;
        }

        require_positive("max_range", self.max_range)?;
        // Adaptive RK45 owns its step size; the caller-provided fixed step is used only by Euler
        // and fixed RK4.
        if !self.inputs.use_rk4 || !self.inputs.use_adaptive_rk45 {
            require_positive("time_step", self.time_step)?;
        }

        if self.inputs.enable_trajectory_sampling {
            require_finite("sight_height", self.inputs.sight_height)?;
            require_positive("sample_interval", self.inputs.sample_interval)?;
            projected_sample_count(self.max_range, self.inputs.sample_interval)?;
        }

        // MBA-1403: the target-plane drops reference divides sampled drop by
        // cos(shooting_angle); at or beyond 90 degrees the transform is undefined.
        // Gated on the non-default mode only, so LOS-mode validation is unchanged.
        if self.inputs.drops_reference == DropsReference::Target {
            require_finite("target_height", self.inputs.target_height)?;
            if self.inputs.shooting_angle.cos() <= 1e-9 {
                return Err(BallisticsError::from(
                    "drops reference 'target' is undefined for shooting angles at or beyond 90 degrees",
                ));
            }
        }

        if self.inputs.enable_coriolis {
            require_finite("shot_azimuth", self.inputs.shot_azimuth)?;
            if let Some(latitude) = self.inputs.latitude {
                require_finite("latitude", latitude)?;
            }
        }

        Ok(())
    }

    /// Public solve results must never report success with NaN or infinity, nor with values a
    /// physical trajectory cannot produce: a negative terminal downrange distance, time of
    /// flight, speed, or energy (MBA-1293 — a stiff-input integration explosion reported
    /// `Ok(max_range: -50.59)`). The input gate catches malformed scalar state; this
    /// postcondition also covers overflow and malformed optional tables/segments without
    /// imposing arbitrary upper bounds on otherwise finite inputs.
    fn validate_result_sanity(&self, result: &TrajectoryResult) -> Result<(), BallisticsError> {
        let require_finite = |name: &str, value: f64| {
            if value.is_finite() {
                Ok(())
            } else {
                Err(BallisticsError::from(format!(
                    "trajectory result contains non-finite {name}"
                )))
            }
        };
        let require_non_negative = |name: &str, value: f64| {
            if value >= 0.0 {
                Ok(())
            } else {
                Err(BallisticsError::from(format!(
                    "trajectory result contains non-physical negative {name} ({value})"
                )))
            }
        };
        let require_indexed_finite = |collection: &str, index: usize, field: &str, value: f64| {
            if value.is_finite() {
                Ok(())
            } else {
                Err(BallisticsError::from(format!(
                    "trajectory result contains non-finite {collection}[{index}].{field}"
                )))
            }
        };
        let require_indexed_non_negative = |collection: &str,
                                            index: usize,
                                            field: &str,
                                            value: f64| {
            if value >= 0.0 {
                Ok(())
            } else {
                Err(BallisticsError::from(format!(
                        "trajectory result contains non-physical negative {collection}[{index}].{field} ({value})"
                    )))
            }
        };

        require_finite("max_range", result.max_range)?;
        require_finite("max_height", result.max_height)?;
        require_finite("time_of_flight", result.time_of_flight)?;
        require_finite("impact_velocity", result.impact_velocity)?;
        require_finite("impact_energy", result.impact_energy)?;
        require_finite("projectile_mass_kg", result.projectile_mass_kg)?;
        require_finite("line_of_sight_height_m", result.line_of_sight_height_m)?;
        require_finite(
            "station_speed_of_sound_mps",
            result.station_speed_of_sound_mps,
        )?;

        // The solve starts at x = 0 and only ever fires downrange, so these scalars are
        // non-negative for every physically meaningful trajectory. (max_height is exempt:
        // points can legitimately sit below y = 0 with an elevated muzzle.)
        require_non_negative("max_range", result.max_range)?;
        require_non_negative("time_of_flight", result.time_of_flight)?;
        require_non_negative("impact_velocity", result.impact_velocity)?;
        require_non_negative("impact_energy", result.impact_energy)?;
        require_non_negative("projectile_mass_kg", result.projectile_mass_kg)?;
        require_non_negative(
            "station_speed_of_sound_mps",
            result.station_speed_of_sound_mps,
        )?;

        for (index, point) in result.points.iter().enumerate() {
            require_indexed_finite("points", index, "time", point.time)?;
            require_indexed_finite("points", index, "position.x", point.position.x)?;
            require_indexed_finite("points", index, "position.y", point.position.y)?;
            require_indexed_finite("points", index, "position.z", point.position.z)?;
            require_indexed_finite(
                "points",
                index,
                "velocity_magnitude",
                point.velocity_magnitude,
            )?;
            require_indexed_finite("points", index, "kinetic_energy", point.kinetic_energy)?;
            require_indexed_non_negative("points", index, "time", point.time)?;
            require_indexed_non_negative(
                "points",
                index,
                "velocity_magnitude",
                point.velocity_magnitude,
            )?;
            require_indexed_non_negative("points", index, "kinetic_energy", point.kinetic_energy)?;
        }

        if let Some(samples) = &result.sampled_points {
            for (index, sample) in samples.iter().enumerate() {
                require_indexed_finite("sampled_points", index, "distance_m", sample.distance_m)?;
                require_indexed_finite("sampled_points", index, "drop_m", sample.drop_m)?;
                require_indexed_finite(
                    "sampled_points",
                    index,
                    "wind_drift_m",
                    sample.wind_drift_m,
                )?;
                require_indexed_finite(
                    "sampled_points",
                    index,
                    "velocity_mps",
                    sample.velocity_mps,
                )?;
                require_indexed_finite("sampled_points", index, "energy_j", sample.energy_j)?;
                require_indexed_finite("sampled_points", index, "time_s", sample.time_s)?;
            }
        }

        for (name, value) in [
            ("min_pitch_damping", result.min_pitch_damping),
            ("max_pitch_damping", result.max_pitch_damping),
            ("transonic_mach", result.transonic_mach),
            ("max_yaw_angle", result.max_yaw_angle),
            ("max_precession_angle", result.max_precession_angle),
        ] {
            if let Some(value) = value {
                require_finite(name, value)?;
            }
        }

        if let Some(state) = result.angular_state {
            for (name, value) in [
                ("angular_state.pitch_angle", state.pitch_angle),
                ("angular_state.yaw_angle", state.yaw_angle),
                ("angular_state.pitch_rate", state.pitch_rate),
                ("angular_state.yaw_rate", state.yaw_rate),
                ("angular_state.precession_angle", state.precession_angle),
                ("angular_state.nutation_phase", state.nutation_phase),
            ] {
                require_finite(name, value)?;
            }
        }

        if let Some(jump) = result.aerodynamic_jump {
            for (name, value) in [
                ("aerodynamic_jump.vertical_jump_moa", jump.vertical_jump_moa),
                (
                    "aerodynamic_jump.horizontal_jump_moa",
                    jump.horizontal_jump_moa,
                ),
                ("aerodynamic_jump.jump_angle_rad", jump.jump_angle_rad),
                (
                    "aerodynamic_jump.magnus_component_moa",
                    jump.magnus_component_moa,
                ),
                ("aerodynamic_jump.yaw_component_moa", jump.yaw_component_moa),
                (
                    "aerodynamic_jump.stabilization_factor",
                    jump.stabilization_factor,
                ),
            ] {
                require_finite(name, value)?;
            }
        }

        Ok(())
    }

    /// Integration methods store the pre-step state in `points`. Validate each newly accepted
    /// state as well, otherwise a poisoned final step could terminate the loop and leave only the
    /// previous finite point in an apparently successful result.
    ///
    /// Beyond finiteness, an accepted state must respect the physical speed budget: drag is
    /// dissipative (it drives the projectile toward the wind frame, never past it), Magnus and
    /// Coriolis act perpendicular to the velocity and do no work, and gravity adds at most g*t.
    /// Ground-frame speed therefore cannot legitimately exceed muzzle speed + strongest wind +
    /// g*t. Exceeding that budget means the integrator itself diverged — for stiff inputs the
    /// minimum-step RK45 acceptance can multiply speed by orders of magnitude in one step
    /// (MBA-1293: 13x and a sign reversal in a single 1 microsecond step) — so the solve must
    /// fail rather than report the garbage as `Ok`.
    fn validate_integration_state(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        time: f64,
    ) -> Result<(), BallisticsError> {
        if !(position.iter().all(|value| value.is_finite())
            && velocity.iter().all(|value| value.is_finite())
            && time.is_finite())
        {
            return Err(BallisticsError::from(
                "trajectory integration produced a non-finite state (often from physically \
                 extreme inputs — e.g. an absurd bore/muzzle height placing the launch far \
                 from sea level, or a degenerate atmosphere; check those inputs, or set \
                 --altitude explicitly)",
            ));
        }

        let speed = velocity.magnitude();
        let budget = self.speed_budget(time);
        if speed > budget {
            return Err(BallisticsError::from(format!(
                "trajectory integration diverged: speed {speed:.3e} m/s at t={time:.6}s exceeds \
                 the physical budget of {budget:.3e} m/s"
            )));
        }
        Ok(())
    }

    /// The refusal of a step that failed to a non-finite state because it flew into air that
    /// cannot exist: from the station's (or the covering zone's) temperature the lapse reaches
    /// absolute zero within the step's reach of `step_start`, where there is no air at all
    /// ([`crate::atmosphere::air_aloft_refusal`]). Any other failure is `error`, unchanged.
    ///
    /// The step's reach is `step_s` at the speed budget ([`Self::speed_budget`] at `end_time`),
    /// at least twice any speed the flight can have, so it covers every stage the step
    /// evaluated. Called only once a step has failed: a flight that stays below that height flies
    /// exactly as it did.
    #[allow(clippy::too_many_arguments)]
    fn refusal_of_failed_step(
        &self,
        error: BallisticsError,
        station: &StationAir,
        step_start: &Vector3<f64>,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        step_s: f64,
        end_time: f64,
    ) -> BallisticsError {
        if position
            .iter()
            .chain(velocity.iter())
            .all(|value| value.is_finite())
        {
            return error;
        }
        let altitude_m = crate::atmosphere::shot_frame_altitude(
            self.atmosphere.altitude,
            step_start.x,
            step_start.y,
            self.inputs.shooting_angle,
        );
        match crate::atmosphere::air_aloft_refusal(
            &KernelAtmosphere::Station(*station),
            self.atmo_sock.as_ref(),
            step_start.x,
            altitude_m,
            step_s * self.speed_budget(end_time),
            self.inputs.muzzle_velocity,
            self.wind_speed_bound(),
        ) {
            Some(crate::atmosphere::AloftRefusal::Air(refusal)) => BallisticsError::from(refusal),
            Some(crate::atmosphere::AloftRefusal::Flight(flight)) => BallisticsError::from(flight),
            None => error,
        }
    }

    /// The largest wind speed this flight can meet, m/s: the scalar wind's horizontal and
    /// vertical speeds together, or a segmented wind's fastest segment.
    fn wind_speed_bound(&self) -> f64 {
        let scalar_wind = self.wind.speed.abs() + self.wind.vertical_speed.abs();
        match &self.wind_sock {
            Some(sock) => scalar_wind.max(sock.max_speed_mps()),
            None => scalar_wind,
        }
    }

    /// Ceiling on ground-frame speed a physical trajectory can reach by time `t` (see
    /// [`Self::validate_integration_state`]). The factor-2 slack absorbs boundary-layer
    /// wind-shear amplification and integrator transients; genuine divergence clears the
    /// budget by orders of magnitude.
    fn speed_budget(&self, time: f64) -> f64 {
        2.0 * (self.inputs.muzzle_velocity + self.wind_speed_bound() + 10.0)
            + self.gravity.magnitude() * time
    }

    /// Store one public trajectory point, collapsing a downrange stall, without exceeding the
    /// per-solve resource budget. `collapsed_steps` is the solve's own count of earlier calls that
    /// replaced the previous point instead of storing a new one.
    fn push_trajectory_point(
        &self,
        points: &mut Vec<TrajectoryPoint>,
        point: TrajectoryPoint,
        collapsed_steps: &mut usize,
    ) -> Result<(), BallisticsError> {
        // The budget counts calls, not stored points. Every earlier call either stored a point or
        // collapsed one, so points.len() + collapsed_steps is the number of earlier calls, which
        // is what points.len() was when every call stored a point. The limit therefore fires at
        // the same step, with the same message, whether or not the flight stalled (MBA-1599).
        if points.len() + *collapsed_steps >= self.max_trajectory_points {
            return Err(BallisticsError::from(format!(
                "trajectory point limit of {} exceeded",
                self.max_trajectory_points
            )));
        }
        // MBA-1599: the public trajectory is indexed by downrange distance, so stored x must
        // strictly increase. A drag-dominated flight (the bottom of the BC range, a slow
        // bc_segments band, or a long fall to a deep ground_threshold) can shed so much downrange
        // speed that a whole step moves x by less than half a ULP: x + vx*dt == x while y keeps
        // falling. Two states cannot both be kept at one representable range, so the newer state
        // wins, the same rule append_terminal_endpoint applies to the terminal point. The
        // collapsed step is still counted against max_trajectory_points above, so a stall that
        // outlasts the budget fails at the step where it always did; only the stored points
        // shrink. A strict DECREASE is deliberately still pushed: that is a reversal, which the
        // checked observation API reports.
        if let Some(last) = points.last_mut() {
            if point.position.x == last.position.x {
                *last = point;
                *collapsed_steps += 1;
                return Ok(());
            }
        }
        points.push(point);
        Ok(())
    }

    /// Supply downrange-segmented wind. Each segment is `(speed_kmh, angle_deg,
    /// until_distance_m)`; the wind for a given downrange distance is the first
    /// segment whose `until_distance_m` exceeds it (a step function), and wind is
    /// zero beyond the last segment. An empty list clears segmented wind (reverts
    /// to the scalar `wind`). The angle convention matches `WindConditions`
    /// (0 = headwind, 90 = from the right).
    pub fn set_wind_segments(&mut self, segments: Vec<crate::wind::WindSegment>) {
        self.wind_sock = if segments.is_empty() {
            None
        } else {
            Some(crate::wind::WindSock::new(segments))
        };
    }

    /// Supply downrange-segmented atmosphere (MBA-1137). Each segment is
    /// `(temp_c, pressure_hpa, humidity_percent, until_distance_m)`, defined at the shooter base
    /// altitude; the per-substep local-atmosphere recompute selects the active zone by downrange
    /// distance (first zone whose `until_distance_m` exceeds it; the last zone is held beyond the
    /// final threshold). The zone's base conditions, its humidity included, are composed with the
    /// vertical altitude lapse by [`crate::atmosphere::air_at`], so a steeply-arcing shot still
    /// sees the y-lapse on top of the zone base. An empty list clears segmented atmosphere
    /// (reverts to the resolved single-station conditions).
    pub fn set_atmo_segments(&mut self, segments: Vec<crate::atmosphere::AtmoSegment>) {
        self.atmo_sock = if segments.is_empty() {
            None
        } else {
            Some(crate::atmosphere::AtmoSock::new(segments))
        };
    }

    /// Effective initial launch direction `(elevation, azimuth)` in radians, including
    /// the aerodynamic-jump muzzle perturbation when `enable_aerodynamic_jump` is set.
    ///
    /// Aerodynamic jump is the fixed angular departure imparted as the projectile
    /// transitions from the constrained bore to free flight; applying it as an initial
    /// launch-angle offset is the physically correct integration point. Returns the bare
    /// `(muzzle_angle, azimuth_angle)` when the flag is off, so a default solve is
    /// numerically identical to pre-feature behavior. (MBA-959)
    fn launch_angles_from(
        &self,
        aj: Option<&crate::aerodynamic_jump::AerodynamicJumpComponents>,
    ) -> (f64, f64) {
        let (mut elev, mut azim) = (self.inputs.muzzle_angle, self.inputs.azimuth_angle);
        // MBA-1286: cant rotates the sight-frame aim offsets about the line of sight.
        // Positive = clockwise from the shooter: the upward zero correction leaks right
        // (+z) and shrinks by cos(cant) -> POI right and low. Exactly-0.0 skips all float
        // ops so un-canted solves stay bit-identical. Aerodynamic jump is added AFTER the
        // rotation: it arises at bore exit from crosswind/spin in the ground frame, not
        // from the rifle's sight geometry.
        if self.inputs.cant_angle != 0.0 {
            let (sin_c, cos_c) = self.inputs.cant_angle.sin_cos();
            let (e0, a0) = (elev, azim);
            elev = e0 * cos_c - a0 * sin_c;
            azim = a0 * cos_c + e0 * sin_c;
        }
        match aj {
            Some(c) => {
                // vertical_/horizontal_jump_moa ARE the jump angles expressed in MOA.
                const MOA_PER_RAD: f64 = 3437.7467707849;
                (
                    elev + c.vertical_jump_moa / MOA_PER_RAD,
                    azim + c.horizontal_jump_moa / MOA_PER_RAD,
                )
            }
            None => (elev, azim),
        }
    }

    /// Compute the aerodynamic-jump components for the current inputs, or `None` when the
    /// feature is disabled / inputs are degenerate.
    ///
    /// Uses Bryan Litz's crosswind aerodynamic-jump estimator
    /// (`Y = 0.01*Sg - 0.0024*L + 0.032` MOA/mph) fed by the engine's own Miller Sg.
    /// Aerodynamic jump is a vertical effect, so only the elevation is perturbed.
    /// The estimator is a regression best near Sg ~ 1.75 — see MBA-959.
    fn aerodynamic_jump_components(
        &self,
    ) -> Option<crate::aerodynamic_jump::AerodynamicJumpComponents> {
        if !self.inputs.enable_aerodynamic_jump {
            return None;
        }
        // Reject degenerate/non-finite inputs before they can reach the launch angle.
        // A bare `<= 0.0` test lets NaN through (NaN comparisons are always false), and a
        // NaN/Inf here would poison the muzzle angle and collapse the whole trajectory.
        let diameter_m = self.inputs.bullet_diameter;
        if !(self.inputs.twist_rate.is_finite()
            && self.inputs.twist_rate != 0.0
            && diameter_m.is_finite()
            && diameter_m > 0.0
            && self.inputs.bullet_length.is_finite()
            && self.inputs.bullet_length > 0.0
            && self.inputs.muzzle_velocity.is_finite())
        {
            return None;
        }

        // Engine's own gyroscopic (Miller) stability factor — same Sg shown elsewhere.
        let (temp_c, pressure_hpa) = self.resolved_station_conditions();
        let sg = crate::stability::compute_stability_coefficient(
            &self.inputs,
            (self.atmosphere.altitude, temp_c, pressure_hpa, 0.0),
        );
        if !(sg.is_finite() && sg > 0.0) {
            return None;
        }
        let length_calibers = self.inputs.bullet_length / diameter_m;

        // Crosswind-from-the-right (mph) for Litz's estimator. Wind direction uses the
        // wind-FROM convention (0 = headwind, +90deg = from the right), matching the
        // fast-integrate path (fast_trajectory::aerodynamic_jump_launch_offset_rad) and
        // the lateral windage sign, so a from-the-right wind on a right-twist barrel
        // jumps the impact UP and drifts it left.
        let crosswind_from_right_mps = if let Some(sock) = &self.wind_sock {
            -sock.vector_for_range_stateless(0.0)[2]
        } else {
            self.wind.speed * self.wind.direction.sin()
        };
        let crosswind_from_right_mph = crosswind_from_right_mps * crate::constants::MPH_PER_MPS;

        // The components the public `aerodynamic_jump` helpers return for the same bullet.
        crate::aerodynamic_jump::litz_jump_components(
            sg,
            length_calibers,
            crosswind_from_right_mph,
            self.inputs.is_twist_right,
        )
    }

    /// Station temperature (°C) and absolute pressure (hPa) after presence resolution.
    fn resolved_station_conditions(&self) -> (f64, f64) {
        // NEITHER is the old legacy-sentinel arm exactly, BOTH the old authoritative arm.
        self.atmosphere.resolved_station(self.station_presence)
    }

    /// The station air this solve flies: built once per solve, it seeds every per-step
    /// [`crate::atmosphere::air_at_with_gravity`] lookup and is the reference for station Mach.
    ///
    /// Its density and sound speed are `calculate_atmosphere` at the resolved station, as they
    /// always were, through [`StationAir::new`]: so an RH within
    /// [`crate::HUMIDITY_SENSOR_TOLERANCE_PERCENT`] (5 points) of [0, 100] is a sensor reading
    /// that flies exactly as 100 or 0, an RH beyond that band (or not finite) is refused, never
    /// clamped, and so is air that cannot exist or a resolved station pressure at or below 0.
    /// `validate_for_solve` runs this before any integration. It is
    /// [`AtmosphericConditions::station_air`] at this solver's presence, and its refusal is
    /// stated in the `atmosphere.*` fields' words: air that cannot exist names the humidity
    /// with the RESOLVED station temperature (°C) and pressure (hPa) it is impossible in.
    fn station_air(&self) -> Result<StationAir, BallisticsError> {
        self.atmosphere
            .station_air(self.station_presence)
            .map_err(|_| {
                let refusal = self
                    .atmosphere
                    .air_refusal(
                        self.station_presence,
                        [
                            crate::atmosphere::AirField::named("atmosphere.humidity"),
                            crate::atmosphere::AirField::named("atmosphere.temperature"),
                            crate::atmosphere::AirField::named("atmosphere.pressure"),
                            crate::atmosphere::AirField::named("atmosphere.altitude"),
                        ],
                        self.atmosphere.humidity,
                        crate::atmosphere::AirUnits::METRIC,
                    )
                    .expect("the station refused this air");
                BallisticsError::from(refusal.message().to_string())
            })
    }

    /// `(density, speed_of_sound, temp_c, pressure_hpa)` of [`Self::station_air`], the shape the
    /// tests were written against.
    #[cfg(test)]
    fn resolved_atmosphere(&self) -> (f64, f64, f64, f64) {
        let station = self.station_air().expect("test atmospheres are valid");
        (
            station.density_kg_m3(),
            station.speed_of_sound_mps(),
            station.temperature_c(),
            station.pressure_hpa(),
        )
    }

    fn precession_nutation_params(
        &self,
        velocity_mps: f64,
        air_density_kg_m3: f64,
        speed_of_sound_mps: f64,
    ) -> PrecessionNutationParams {
        let (spin_inertia, transverse_inertia) = self.precession_nutation_inertias;
        let spin_rate_rad_s = if self.inputs.twist_rate > 0.0 {
            let velocity_fps = velocity_mps * crate::constants::MPS_TO_FPS;
            let twist_rate_ft = self.inputs.twist_rate / 12.0;
            (velocity_fps / twist_rate_ft) * 2.0 * std::f64::consts::PI
        } else {
            0.0
        };

        PrecessionNutationParams {
            mass_kg: self.inputs.bullet_mass,
            caliber_m: self.inputs.bullet_diameter,
            length_m: self.inputs.bullet_length,
            spin_rate_rad_s,
            spin_inertia,
            transverse_inertia,
            velocity_mps,
            air_density_kg_m3,
            mach: velocity_mps / speed_of_sound_mps,
            pitch_damping_coeff: PitchDampingCoefficients::default().subsonic,
            nutation_damping_factor: 0.05,
        }
    }

    /// Append the exact state at the earliest boundary crossed by the final integration step.
    ///
    /// Each solver stores its pre-step state. Keeping only that point makes early ground and time
    /// exits indistinguishable from ordinary integration knots, and historically left the
    /// reported endpoint one step short. Interpolating all supported boundaries here gives every
    /// solver one explicit terminal point and one authoritative termination reason.
    /// `collapsed_steps` is the solve's running count from push_trajectory_point, so a stored
    /// terminal point is checked against the same budget as every integration step.
    fn append_terminal_endpoint(
        &self,
        points: &mut Vec<TrajectoryPoint>,
        post_position: Vector3<f64>,
        post_velocity: Vector3<f64>,
        post_time: f64,
        max_height: &mut f64,
        collapsed_steps: &mut usize,
    ) -> Result<TrajectoryTermination, BallisticsError> {
        let previous = points
            .last()
            .cloned()
            .ok_or_else(|| BallisticsError::from("No trajectory points generated"))?;

        let mut crossings = Vec::with_capacity(3);
        if previous.position.x < self.max_range && post_position.x >= self.max_range {
            let span = post_position.x - previous.position.x;
            if span.is_finite() && span > 0.0 {
                crossings.push((
                    (self.max_range - previous.position.x) / span,
                    TrajectoryTermination::MaxRange,
                ));
            }
        }
        if self.inputs.ground_threshold.is_finite()
            && previous.position.y > self.inputs.ground_threshold
            && post_position.y <= self.inputs.ground_threshold
        {
            let span = post_position.y - previous.position.y;
            if span.is_finite() && span < 0.0 {
                crossings.push((
                    (self.inputs.ground_threshold - previous.position.y) / span,
                    TrajectoryTermination::GroundThreshold,
                ));
            }
        }
        if previous.time < TRAJECTORY_TIME_LIMIT_S && post_time >= TRAJECTORY_TIME_LIMIT_S {
            let span = post_time - previous.time;
            if span.is_finite() && span > 0.0 {
                crossings.push((
                    (TRAJECTORY_TIME_LIMIT_S - previous.time) / span,
                    TrajectoryTermination::TimeLimit,
                ));
            }
        }

        let (fraction, termination) = crossings
            .into_iter()
            .filter(|(fraction, _)| fraction.is_finite() && (0.0..=1.0).contains(fraction))
            .min_by(|left, right| {
                let priority = |termination: TrajectoryTermination| match termination {
                    TrajectoryTermination::GroundThreshold => 0,
                    TrajectoryTermination::MaxRange => 1,
                    TrajectoryTermination::TimeLimit => 2,
                    TrajectoryTermination::VelocityFloor => 3,
                };
                left.0
                    .total_cmp(&right.0)
                    .then_with(|| priority(left.1).cmp(&priority(right.1)))
            })
            .ok_or_else(|| {
                BallisticsError::from(
                    "trajectory integration stopped without crossing a supported boundary",
                )
            })?;

        let mut position = previous.position + (post_position - previous.position) * fraction;
        match termination {
            TrajectoryTermination::MaxRange => position.x = self.max_range,
            TrajectoryTermination::GroundThreshold => {
                position.y = self.inputs.ground_threshold;
            }
            TrajectoryTermination::TimeLimit | TrajectoryTermination::VelocityFloor => {}
        }
        let velocity_magnitude = previous.velocity_magnitude
            + (post_velocity.magnitude() - previous.velocity_magnitude) * fraction;
        let mut time = previous.time + (post_time - previous.time) * fraction;
        if termination == TrajectoryTermination::TimeLimit {
            time = TRAJECTORY_TIME_LIMIT_S;
        }
        let kinetic_energy =
            0.5 * self.inputs.bullet_mass * velocity_magnitude * velocity_magnitude;

        if position.y > *max_height {
            *max_height = position.y;
        }
        let terminal_point = TrajectoryPoint {
            time,
            position,
            velocity_magnitude,
            kinetic_energy,
            drag_coefficient: None,
        };
        if terminal_point.position.x < previous.position.x {
            return Err(BallisticsError::from(
                "trajectory terminal state reversed downrange before the crossed boundary",
            ));
        }
        if terminal_point.position.x == previous.position.x {
            // A very early ground/time crossing can be distinct in time but less than one ULP
            // downrange. There is no representable range at which to retain both states, so make
            // the terminal state authoritative instead of creating a duplicate-X trajectory that
            // the checked observation API must reject (see push_trajectory_point).
            let last = points.last_mut().ok_or_else(|| {
                BallisticsError::from("trajectory points disappeared during terminal finalization")
            })?;
            *last = terminal_point;
        } else {
            self.push_trajectory_point(points, terminal_point, collapsed_steps)?;
        }
        Ok(termination)
    }

    fn gravity_acceleration(&self) -> Vector3<f64> {
        self.gravity.in_frame(self.inputs.shooting_angle)
    }

    /// The wind shear this solver applies, or `None` when shear is off: the flag is clear, or
    /// the model is `none`. Shear that cannot be flown is `None` here and refused by
    /// [`Self::validate_for_solve`] before any step.
    ///
    /// Names are read by [`crate::wind_shear::WindShearModel::from_name`]. Through 0.51 an
    /// unrecognized name fell back to the power law; from 0.52.0 it is refused.
    fn kernel_wind_shear(&self) -> Option<&crate::wind_shear::KernelShear> {
        self.wind_shear.as_ref().ok().and_then(Option::as_ref)
    }

    fn get_wind_at_altitude(&self, height_agl_m: f64, model: WindShearModel) -> Vector3<f64> {
        // Scale the operative surface wind by the boundary-layer multiplier. `height_agl_m` is
        // the bullet's height above the GROUND, from wind_shear::shear_height_agl_m: its
        // shot-frame y (measured perpendicular to the line of sight from the level
        // `muzzle_height` is measured from), plus 0 when `muzzle_height` is set or the assumed
        // 1.5 m bore height when it is left at 0. The ground is the one the ground_threshold
        // check uses, parallel to the line of sight, so an inclined shot's ground follows its
        // slope. The multiplier is floored at 1.0, so flat-fire trajectories keep ~full wind and
        // only high-arcing shots see increased wind.
        //
        // We build the vector with THIS solver's non-shear sign convention (X=-cos, Z=-sin; see
        // the `wind_vector` used in solve_rk4/solve_euler, matching WindSock) and scale it, so that
        // "shear on" equals "shear off" * ratio (ratio == 1.0 for flat fire). An earlier revision
        // attenuated the wind near the line of sight and flipped its sign relative to the non-shear
        // path; this keeps them sign-consistent.
        let speed_ratio = crate::wind_shear::boundary_layer_speed_ratio_agl(height_agl_m, model);

        // 0deg = headwind, 90deg = from the right (McCoy wind-FROM convention, matching
        // WindConditions / WindSock); wind enters drag via velocity - wind.
        //
        // MBA-728: the horizontal vector is built with vertical=0.0 and scaled by speed_ratio,
        // then wind.vertical_speed is added back UNSCALED — boundary-layer shear scales
        // horizontal wind only, vertical passes through as-is.
        crate::wind::wind_vector(self.wind.speed, self.wind.direction, 0.0) * speed_ratio
            + Vector3::new(0.0, self.wind.vertical_speed, 0.0)
    }

    pub fn solve(&self) -> Result<TrajectoryResult, BallisticsError> {
        self.validate_for_solve()?;
        let mut result = if self.inputs.use_rk4 {
            if self.inputs.use_adaptive_rk45 {
                self.solve_rk45()?
            } else {
                self.solve_rk4()?
            }
        } else {
            self.solve_euler()?
        };
        self.apply_spin_drift(&mut result);
        self.validate_result_sanity(&result)?;
        Ok(result)
    }

    /// Gyroscopic spin drift via the empirical Litz model, applied in the engine
    /// (not the WASM formatter) so it covers Euler/RK4/RK45 and all consumers.
    /// Uses the canonical SI fields and converts to grains/inches correctly,
    /// avoiding the kg/m-vs-grains/in unit bug in `calculate_enhanced_spin_drift`.
    /// Frame (McCoy): Z = lateral (windage), so drift adds to `position.z`.
    fn apply_spin_drift(&self, result: &mut TrajectoryResult) {
        if !self.inputs.use_enhanced_spin_drift {
            return;
        }
        let d_in = self.inputs.bullet_diameter / 0.0254; // m -> in
        let m_gr = self.inputs.bullet_mass / crate::constants::GRAINS_TO_KG; // kg -> grains
        let twist_in = self.inputs.twist_rate; // inches/turn
        if d_in <= 0.0 || m_gr <= 0.0 || twist_in <= 0.0 {
            return;
        }

        // MBA-1134 (rank 31): single source of truth for the muzzle Sg —
        // stability::compute_stability_coefficient via spin_drift::effective_sg_from_inputs. This
        // ADDS the (v/2800)^(1/3) muzzle-velocity term the bare miller_stability() lacked, so the
        // spin-drift Sg now matches the reported SG and the aerodynamic-jump Sg. The linear Miller
        // density correction ((T/T0)*(P0/P), a no-op at sea-level standard) and the 4.5-caliber
        // length fallback are handled inside effective_sg_from_inputs.
        let sg = self.effective_spin_drift_sg();

        for p in result.points.iter_mut() {
            if p.time <= 0.0 {
                continue;
            }
            // Canonical Litz drift, shared with the fast / Monte-Carlo path (spin_drift::litz_*).
            p.position.z +=
                crate::spin_drift::litz_drift_meters(sg, p.time, self.inputs.is_twist_right);
        }

        // sampled_points are snapshotted from the PRE-drift trajectory inside each solver, so the
        // sampled wind_drift_m column would omit the spin drift that result.points carry. Apply
        // the same canonical Litz drift to keep the two user-facing outputs consistent.
        if let Some(samples) = result.sampled_points.as_mut() {
            for s in samples.iter_mut() {
                if s.time_s <= 0.0 {
                    continue;
                }
                s.wind_drift_m +=
                    crate::spin_drift::litz_drift_meters(sg, s.time_s, self.inputs.is_twist_right);
            }
        }
    }

    /// Muzzle gyroscopic stability Sg used by the empirical Litz spin-drift post-process
    /// (MBA-1134). Extracted so the exact value is unit-testable and provably identical to the Sg
    /// the fast / Monte-Carlo path uses — both go through
    /// [`crate::spin_drift::effective_sg_from_inputs`] with the resolved muzzle atmosphere.
    fn effective_spin_drift_sg(&self) -> f64 {
        let (temp_c, press_hpa) = self.resolved_station_conditions();
        crate::spin_drift::effective_sg_from_inputs(&self.inputs, temp_c, press_hpa)
    }

    /// Bore muzzle position at t=0 (bore-origin frame, `muzzle_height` above ground).
    /// With cant the rifle rotates about the LINE OF SIGHT, so the bore — sight_height
    /// below the sight — swings laterally by `-sight_height*sin(cant)` (left of the aim
    /// plane for clockwise cant) and rises by `sight_height*(1-cos(cant))` toward the
    /// pivot. (MBA-1286)
    ///
    /// A lateral sight-mount offset (MBA-1396) additionally displaces the bore
    /// `sight_offset_lateral_m` from the LOS (a sight mounted right of the bore puts the
    /// bore left of the sight line). Cant rotates the WHOLE bore-to-sight displacement
    /// vector rigidly about the LOS, so the vertical drop `-sight_height` and the lateral
    /// offset `-sight_offset_lateral_m` couple: rotating `(u, w) = (-sh, -off)` by the
    /// cant angle gives `y += sh*(1-cos) + off*sin` and `z = -sh*sin - off*cos`. Both the
    /// cant-only case (off = 0) and the offset-only case (cos = 1, sin = 0) collapse to
    /// the historical terms, so only a simultaneously canted AND offset rifle sees the
    /// coupling. The windage-zero convergence that makes the trajectory cross the LOS at
    /// the zero range lives in `windage_zero_bias_rad`, not here. Exactly-0.0 cant AND
    /// offset return the historical position (bit-identical).
    fn initial_position(&self) -> Vector3<f64> {
        if self.inputs.cant_angle == 0.0 && self.inputs.sight_offset_lateral_m == 0.0 {
            return Vector3::new(0.0, self.inputs.muzzle_height, 0.0);
        }
        let (sin_c, cos_c) = self.inputs.cant_angle.sin_cos();
        let sh = self.inputs.sight_height;
        let off = self.inputs.sight_offset_lateral_m;
        Vector3::new(
            0.0,
            self.inputs.muzzle_height + sh * (1.0 - cos_c) + off * sin_c,
            -sh * sin_c - off * cos_c,
        )
    }

    /// Shared post-integration sampling used by all three integrators (MBA-1403).
    ///
    /// Builds the `TrajectoryData`/`TrajectoryOutputs` pair and runs
    /// [`sample_trajectory_with_crossings`] when `enable_trajectory_sampling` is set. This is the
    /// single place the sampler's LOS datum (`target_vertical_height_m`) is chosen,
    /// replacing three per-integrator copies that had to be edited in parallel.
    fn build_sampled_points(
        &self,
        points: &[TrajectoryPoint],
        max_height: f64,
        transonic_distances: Vec<f64>,
        mach_transitions: &MachTransitionTracker,
    ) -> Result<(Option<Vec<TrajectorySample>>, Vec<f64>), BallisticsError> {
        if !self.inputs.enable_trajectory_sampling {
            return Ok((None, Vec::new()));
        }

        let last_point = points.last().ok_or("No trajectory points generated")?;
        let trajectory_data = TrajectoryData {
            times: points.iter().map(|p| p.time).collect(),
            positions: points.iter().map(|p| p.position).collect(),
            velocities: points
                .iter()
                .map(|p| {
                    // Reconstruct velocity vectors from magnitude (approximate)
                    Vector3::new(0.0, 0.0, p.velocity_magnitude)
                })
                .collect(),
            transonic_distances, // populated by the integrator at each Mach-threshold crossing
            mach_1_2_distance_m: mach_transitions.mach_1_2_distance_m,
            mach_1_0_distance_m: mach_transitions.mach_1_0_distance_m,
            mach_0_9_distance_m: mach_transitions.mach_0_9_distance_m,
        };

        // For LOS calculation in ground-referenced coordinates:
        // sight_position_m is the sight's actual y-position above ground
        // (muzzle_height + sight_height, not just sight_height)
        // For flat shots, target is at same height as the sight (horizontal LOS)
        let sight_position_m = self.inputs.muzzle_height + self.inputs.sight_height;
        let target_reference = self.inputs.drops_reference == DropsReference::Target;
        // MBA-1403: only the (new, non-default) target mode reads `target_height` here,
        // and only when a real (non-zero) height was supplied — the sampler's LOS then
        // slopes toward the actual target instead of staying at the sight height. LOS
        // mode keeps the historical datum byte-identically, and zero-solve
        // `target_height` semantics (an explicit function argument, never this field)
        // are untouched.
        let target_vertical_height_m = if target_reference && self.inputs.target_height != 0.0 {
            self.inputs.target_height
        } else {
            sight_position_m
        };
        let outputs = TrajectoryOutputs {
            target_distance_horiz_m: last_point.position.x, // X is downrange
            target_vertical_height_m,
            time_of_flight_s: last_point.time,
            max_ord_dist_horiz_m: max_height,
            sight_height_m: sight_position_m,
        };

        // Sample at specified intervals
        let (mut samples, crossings) = sample_trajectory_with_crossings(
            &trajectory_data,
            &outputs,
            self.inputs.sample_interval,
            self.inputs.bullet_mass,
        )?;

        // MBA-1403 target-plane reference: scale the LOS-perpendicular drop to vertical
        // in the target plane. Scaling by the positive constant 1/cos preserves signs
        // and ordering, so the sampler's zero-crossing/apex flags are unaffected.
        // validate_for_solve rejects target mode at |shooting_angle| >= 90 degrees, so
        // cos_theta is strictly positive here. Downstream mil/moa conversions derive
        // from drop_m, so they inherit the transform without further edits.
        if target_reference {
            let cos_theta = self.inputs.shooting_angle.cos();
            for sample in &mut samples {
                sample.drop_m /= cos_theta;
            }
        }
        Ok((Some(samples), crossings))
    }

    fn solve_euler(&self) -> Result<TrajectoryResult, BallisticsError> {
        // Simple trajectory integration using Euler method
        let mut time = 0.0;
        // Bullet starts at the BORE position, which is muzzle_height above ground
        // The sight is sight_height ABOVE the bore, so we don't add sight_height here
        // cant-adjusted via initial_position (MBA-1286)
        let mut position = self.initial_position();
        // Calculate initial velocity components with both elevation and azimuth
        // McCoy coordinate system: X=downrange, Y=vertical, Z=lateral (right)
        // Launch direction includes the aerodynamic-jump muzzle perturbation when enabled
        // (a no-op returning the bare muzzle/azimuth angles otherwise). MBA-959. Computed
        // once here and reused for the result so it isn't evaluated twice per solve.
        let aj_components = self.aerodynamic_jump_components();
        let (launch_elev, launch_azim) = self.launch_angles_from(aj_components.as_ref());
        let horizontal_velocity = self.inputs.muzzle_velocity * launch_elev.cos();
        let mut velocity = Vector3::new(
            horizontal_velocity * launch_azim.cos(), // X: downrange (forward)
            self.inputs.muzzle_velocity * launch_elev.sin(), // Y: vertical component
            horizontal_velocity * launch_azim.sin(), // Z: lateral (side deviation)
        );

        let mut points = Vec::new();
        // Steps push_trajectory_point collapsed onto the previous point; they still count
        // against the point budget (MBA-1599).
        let mut collapsed_steps = 0;
        let mut max_height = position.y;
        let mut min_pitch_damping = f64::INFINITY; // Track minimum pitch damping coefficient
        let mut max_pitch_damping = f64::NEG_INFINITY; // ...and the least damped point
        let mut transonic_mach = None; // Track when we enter transonic
                                       // Downrange distances where the projectile crosses Mach 1.2 (transonic) then Mach 1.0
                                       // (subsonic), so the sampled trajectory output can flag those transitions
                                       // (trajectory_sampling::add_trajectory_flags consumes this).
        let mut transonic_distances: Vec<f64> = Vec::new();
        let mut mach_transitions = MachTransitionTracker::default();

        // Initialize angular state for precession/nutation tracking
        let mut angular_state = if self.inputs.enable_precession_nutation {
            Some(AngularState {
                pitch_angle: 0.001, // Small initial disturbance
                yaw_angle: 0.001,
                pitch_rate: 0.0,
                yaw_rate: 0.0,
                precession_angle: 0.0,
                nutation_phase: 0.0,
            })
        } else {
            None
        };
        let mut max_yaw_angle = 0.0;
        let mut max_precession_angle = 0.0;

        // Calculate air density
        // The station air, resolved once per solve. It seeds the per-substep local-altitude
        // air lookup inside calculate_acceleration (MBA-1136), and its frozen density and sound
        // speed below are the station values the Mach-transition, pitch-damping and
        // precession/nutation diagnostics are intentionally referenced to (station Mach).
        let station = self.station_air()?;
        let air_density = station.density_kg_m3();
        let speed_of_sound = station.speed_of_sound_mps();

        // Wind vector (McCoy): X=downrange (head/tail wind), Y=0, Z=lateral (crosswind)
        // 0deg = headwind, 90deg = from the right (McCoy wind-FROM convention, matching
        // WindSock); wind enters drag via velocity - wind. Used when no segmented wind.
        // MBA-728: no shear/no segments here, so vertical_speed passes straight through
        // (there is no horizontal-only scaling step on this path).
        let wind_vector = crate::wind::wind_vector(
            self.wind.speed,
            self.wind.direction,
            self.wind.vertical_speed,
        );

        // Pitch-damping coefficients depend only on the (constant) bullet_model; compute once
        // instead of re-deriving them (with a to_lowercase alloc) every integration step.
        let pitch_coeffs = PitchDampingCoefficients::from_bullet_type(
            self.inputs.bullet_model.as_deref().unwrap_or("default"),
        );

        // Main integration loop (X is downrange)
        while position.x < self.max_range
            && position.y > self.inputs.ground_threshold
            && time < TRAJECTORY_TIME_LIMIT_S
        {
            // Store trajectory point
            let velocity_magnitude = velocity.magnitude();
            let kinetic_energy =
                0.5 * self.inputs.bullet_mass * velocity_magnitude * velocity_magnitude;

            self.push_trajectory_point(
                &mut points,
                TrajectoryPoint {
                    time,
                    position,
                    velocity_magnitude,
                    kinetic_energy,
                    drag_coefficient: None,
                },
                &mut collapsed_steps,
            )?;

            // Record Mach-transition distances (constant sea-level speed of sound, matching the
            // transonic_mach tracking). Each threshold is recorded once, in descending order.
            {
                let mach_here = if speed_of_sound > 0.0 {
                    velocity_magnitude / speed_of_sound
                } else {
                    0.0
                };
                mach_transitions.record_downward_crossings(
                    mach_here,
                    position.x,
                    &mut transonic_distances,
                );
            }

            // Track max height
            if position.y > max_height {
                max_height = position.y;
            }

            // Calculate pitch damping if enabled
            if self.inputs.enable_pitch_damping {
                let mach = velocity_magnitude / speed_of_sound;

                // Track when we enter transonic
                if transonic_mach.is_none() && mach < 1.2 && mach > 0.8 {
                    transonic_mach = Some(mach);
                }

                // Calculate pitch damping coefficient
                let pitch_damping = calculate_pitch_damping_coefficient(mach, &pitch_coeffs);

                // Track the most and the least damped points: the least damped one (the
                // maximum) is what a stability verdict reads.
                min_pitch_damping = min_pitch_damping.min(pitch_damping);
                max_pitch_damping = max_pitch_damping.max(pitch_damping);
            }

            // Calculate precession/nutation if enabled
            if self.inputs.enable_precession_nutation {
                if let Some(ref mut state) = angular_state {
                    let velocity_magnitude = velocity.magnitude();
                    let params = self.precession_nutation_params(
                        velocity_magnitude,
                        air_density,
                        speed_of_sound,
                    );

                    // Update angular state
                    *state = calculate_combined_angular_motion(
                        &params,
                        state,
                        time,
                        self.time_step,
                        0.001, // Initial disturbance
                    );

                    // Track maximums
                    if state.yaw_angle.abs() > max_yaw_angle {
                        max_yaw_angle = state.yaw_angle.abs();
                    }
                    if state.precession_angle.abs() > max_precession_angle {
                        max_precession_angle = state.precession_angle.abs();
                    }
                }
            }

            // Use the same acceleration kernel as RK4/RK45 so all three solvers share ONE drag
            // model. solve_euler previously used a bespoke frontal-area drag (0.5*rho*Cd*A*v^2/m)
            // that IGNORED the ballistic coefficient entirely (diverging up to ~2.3x from the
            // BC-retardation RK4/RK45 path), and also omitted the Magnus/Coriolis terms.
            // calculate_acceleration applies BC-retardation drag, gravity, Coriolis, Magnus, wind
            // shear, and the zero-relative-velocity gravity-only guard.
            let acceleration =
                self.calculate_acceleration(&position, &velocity, &wind_vector, &station);

            // Update state
            let step_start = position;
            velocity += acceleration * self.time_step;
            position += velocity * self.time_step;
            time += self.time_step;
            self.validate_integration_state(&position, &velocity, time)
                .map_err(|error| {
                    self.refusal_of_failed_step(
                        error,
                        &station,
                        &step_start,
                        &position,
                        &velocity,
                        self.time_step,
                        time,
                    )
                })?;
        }

        let termination = self.append_terminal_endpoint(
            &mut points,
            position,
            velocity,
            time,
            &mut max_height,
            &mut collapsed_steps,
        )?;

        // Get final values
        // MBA-1423: fill the per-point Cd here, once, rather than inside each integrator loop.
        // Every solver family reaches this line, so none can leave the field empty while the
        // others populate it. Must precede the `last_point` borrow below.
        self.annotate_drag_coefficients(&mut points, speed_of_sound);

        let last_point = points.last().ok_or("No trajectory points generated")?;

        // Create trajectory sampling data if enabled (shared helper, MBA-1403)
        let (sampled_points, line_of_sight_crossings_m) =
            self.build_sampled_points(&points, max_height, transonic_distances, &mach_transitions)?;

        Ok(TrajectoryResult {
            max_range: last_point.position.x, // X is downrange
            max_height,
            time_of_flight: last_point.time,
            impact_velocity: last_point.velocity_magnitude,
            impact_energy: last_point.kinetic_energy,
            projectile_mass_kg: self.inputs.bullet_mass,
            line_of_sight_height_m: self.inputs.muzzle_height + self.inputs.sight_height,
            station_speed_of_sound_mps: speed_of_sound,
            termination,
            points,
            sampled_points,
            line_of_sight_crossings_m,
            min_pitch_damping: if self.inputs.enable_pitch_damping {
                Some(min_pitch_damping)
            } else {
                None
            },
            max_pitch_damping: if self.inputs.enable_pitch_damping {
                Some(max_pitch_damping)
            } else {
                None
            },
            transonic_mach,
            angular_state,
            max_yaw_angle: if self.inputs.enable_precession_nutation {
                Some(max_yaw_angle)
            } else {
                None
            },
            max_precession_angle: if self.inputs.enable_precession_nutation {
                Some(max_precession_angle)
            } else {
                None
            },
            aerodynamic_jump: aj_components,
            mach_1_2_distance_m: mach_transitions.mach_1_2_distance_m,
            mach_1_0_distance_m: mach_transitions.mach_1_0_distance_m,
            mach_0_9_distance_m: mach_transitions.mach_0_9_distance_m,
        })
    }

    fn solve_rk4(&self) -> Result<TrajectoryResult, BallisticsError> {
        // RK4 trajectory integration for better accuracy
        let mut time = 0.0;
        // Bullet starts at the BORE position, which is muzzle_height above ground
        // The sight is sight_height ABOVE the bore, so we don't add sight_height here
        // The sight_height affects the LOS calculation and zero angle, not the starting position
        // cant-adjusted via initial_position (MBA-1286)
        let mut position = self.initial_position();

        // Calculate initial velocity components with both elevation and azimuth
        // McCoy coordinate system: X=downrange, Y=vertical, Z=lateral (right)
        // Launch direction includes the aerodynamic-jump muzzle perturbation when enabled
        // (a no-op returning the bare muzzle/azimuth angles otherwise). MBA-959. Computed
        // once here and reused for the result so it isn't evaluated twice per solve.
        let aj_components = self.aerodynamic_jump_components();
        let (launch_elev, launch_azim) = self.launch_angles_from(aj_components.as_ref());
        let horizontal_velocity = self.inputs.muzzle_velocity * launch_elev.cos();
        let mut velocity = Vector3::new(
            horizontal_velocity * launch_azim.cos(), // X: downrange (forward)
            self.inputs.muzzle_velocity * launch_elev.sin(), // Y: vertical component
            horizontal_velocity * launch_azim.sin(), // Z: lateral (side deviation)
        );

        let mut points = Vec::new();
        // Steps push_trajectory_point collapsed onto the previous point; they still count
        // against the point budget (MBA-1599).
        let mut collapsed_steps = 0;
        let mut max_height = position.y;
        let mut min_pitch_damping = f64::INFINITY; // Track minimum pitch damping coefficient
        let mut max_pitch_damping = f64::NEG_INFINITY; // ...and the least damped point
        let mut transonic_mach = None; // Track when we enter transonic
                                       // Downrange distances where the projectile crosses Mach 1.2 (transonic) then Mach 1.0
                                       // (subsonic), so the sampled trajectory output can flag those transitions
                                       // (trajectory_sampling::add_trajectory_flags consumes this).
        let mut transonic_distances: Vec<f64> = Vec::new();
        let mut mach_transitions = MachTransitionTracker::default();

        // Initialize angular state for precession/nutation tracking
        let mut angular_state = if self.inputs.enable_precession_nutation {
            Some(AngularState {
                pitch_angle: 0.001, // Small initial disturbance
                yaw_angle: 0.001,
                pitch_rate: 0.0,
                yaw_rate: 0.0,
                precession_angle: 0.0,
                nutation_phase: 0.0,
            })
        } else {
            None
        };
        let mut max_yaw_angle = 0.0;
        let mut max_precession_angle = 0.0;

        // Calculate air density
        // The station air, resolved once per solve. It seeds the per-substep local-altitude
        // air lookup inside calculate_acceleration (MBA-1136), and its frozen density and sound
        // speed below are the station values the Mach-transition, pitch-damping and
        // precession/nutation diagnostics are intentionally referenced to (station Mach).
        let station = self.station_air()?;
        let air_density = station.density_kg_m3();
        let speed_of_sound = station.speed_of_sound_mps();

        // Wind vector (McCoy): X=downrange (head/tail wind), Y=0, Z=lateral (crosswind)
        // 0deg = headwind, 90deg = from the right (McCoy wind-FROM convention, matching
        // WindSock); wind enters drag via velocity - wind. Used when no segmented wind.
        // MBA-728: no shear/no segments here, so vertical_speed passes straight through
        // (there is no horizontal-only scaling step on this path).
        let wind_vector = crate::wind::wind_vector(
            self.wind.speed,
            self.wind.direction,
            self.wind.vertical_speed,
        );

        // Pitch-damping coefficients depend only on the (constant) bullet_model; compute once
        // instead of re-deriving them (with a to_lowercase alloc) every integration step.
        let pitch_coeffs = PitchDampingCoefficients::from_bullet_type(
            self.inputs.bullet_model.as_deref().unwrap_or("default"),
        );

        // Main RK4 integration loop (X is downrange)
        while position.x < self.max_range
            && position.y > self.inputs.ground_threshold
            && time < TRAJECTORY_TIME_LIMIT_S
        {
            // Store trajectory point
            let velocity_magnitude = velocity.magnitude();
            let kinetic_energy =
                0.5 * self.inputs.bullet_mass * velocity_magnitude * velocity_magnitude;

            self.push_trajectory_point(
                &mut points,
                TrajectoryPoint {
                    time,
                    position,
                    velocity_magnitude,
                    kinetic_energy,
                    drag_coefficient: None,
                },
                &mut collapsed_steps,
            )?;

            // Record Mach-transition distances (constant sea-level speed of sound, matching the
            // transonic_mach tracking). Each threshold is recorded once, in descending order.
            {
                let mach_here = if speed_of_sound > 0.0 {
                    velocity_magnitude / speed_of_sound
                } else {
                    0.0
                };
                mach_transitions.record_downward_crossings(
                    mach_here,
                    position.x,
                    &mut transonic_distances,
                );
            }

            if position.y > max_height {
                max_height = position.y;
            }

            // Calculate pitch damping if enabled (RK4 solver)
            if self.inputs.enable_pitch_damping {
                let mach = velocity_magnitude / speed_of_sound;

                // Track when we enter transonic
                if transonic_mach.is_none() && mach < 1.2 && mach > 0.8 {
                    transonic_mach = Some(mach);
                }

                // Calculate pitch damping coefficient
                let pitch_damping = calculate_pitch_damping_coefficient(mach, &pitch_coeffs);

                // Track the most and the least damped points: the least damped one (the
                // maximum) is what a stability verdict reads.
                min_pitch_damping = min_pitch_damping.min(pitch_damping);
                max_pitch_damping = max_pitch_damping.max(pitch_damping);
            }

            // Calculate precession/nutation if enabled (RK4 solver)
            if self.inputs.enable_precession_nutation {
                if let Some(ref mut state) = angular_state {
                    let velocity_magnitude = velocity.magnitude();
                    let params = self.precession_nutation_params(
                        velocity_magnitude,
                        air_density,
                        speed_of_sound,
                    );

                    // Update angular state
                    *state = calculate_combined_angular_motion(
                        &params,
                        state,
                        time,
                        self.time_step,
                        0.001, // Initial disturbance
                    );

                    // Track maximums
                    if state.yaw_angle.abs() > max_yaw_angle {
                        max_yaw_angle = state.yaw_angle.abs();
                    }
                    if state.precession_angle.abs() > max_precession_angle {
                        max_precession_angle = state.precession_angle.abs();
                    }
                }
            }

            // RK4 method
            let dt = self.time_step;

            // k1
            let acc1 = self.calculate_acceleration(&position, &velocity, &wind_vector, &station);

            // k2
            let pos2 = position + velocity * (dt * 0.5);
            let vel2 = velocity + acc1 * (dt * 0.5);
            let acc2 = self.calculate_acceleration(&pos2, &vel2, &wind_vector, &station);

            // k3
            let pos3 = position + vel2 * (dt * 0.5);
            let vel3 = velocity + acc2 * (dt * 0.5);
            let acc3 = self.calculate_acceleration(&pos3, &vel3, &wind_vector, &station);

            // k4
            let pos4 = position + vel3 * dt;
            let vel4 = velocity + acc3 * dt;
            let acc4 = self.calculate_acceleration(&pos4, &vel4, &wind_vector, &station);

            // Update position and velocity
            let step_start = position;
            position += (velocity + vel2 * 2.0 + vel3 * 2.0 + vel4) * (dt / 6.0);
            velocity += (acc1 + acc2 * 2.0 + acc3 * 2.0 + acc4) * (dt / 6.0);
            time += dt;
            self.validate_integration_state(&position, &velocity, time)
                .map_err(|error| {
                    self.refusal_of_failed_step(
                        error,
                        &station,
                        &step_start,
                        &position,
                        &velocity,
                        dt,
                        time,
                    )
                })?;
        }

        let termination = self.append_terminal_endpoint(
            &mut points,
            position,
            velocity,
            time,
            &mut max_height,
            &mut collapsed_steps,
        )?;

        // Get final values
        // MBA-1423: fill the per-point Cd here, once, rather than inside each integrator loop.
        // Every solver family reaches this line, so none can leave the field empty while the
        // others populate it. Must precede the `last_point` borrow below.
        self.annotate_drag_coefficients(&mut points, speed_of_sound);

        let last_point = points.last().ok_or("No trajectory points generated")?;

        // Create trajectory sampling data if enabled (shared helper, MBA-1403)
        let (sampled_points, line_of_sight_crossings_m) =
            self.build_sampled_points(&points, max_height, transonic_distances, &mach_transitions)?;

        Ok(TrajectoryResult {
            max_range: last_point.position.x, // X is downrange
            max_height,
            time_of_flight: last_point.time,
            impact_velocity: last_point.velocity_magnitude,
            impact_energy: last_point.kinetic_energy,
            projectile_mass_kg: self.inputs.bullet_mass,
            line_of_sight_height_m: self.inputs.muzzle_height + self.inputs.sight_height,
            station_speed_of_sound_mps: speed_of_sound,
            termination,
            points,
            sampled_points,
            line_of_sight_crossings_m,
            min_pitch_damping: if self.inputs.enable_pitch_damping {
                Some(min_pitch_damping)
            } else {
                None
            },
            max_pitch_damping: if self.inputs.enable_pitch_damping {
                Some(max_pitch_damping)
            } else {
                None
            },
            transonic_mach,
            angular_state,
            max_yaw_angle: if self.inputs.enable_precession_nutation {
                Some(max_yaw_angle)
            } else {
                None
            },
            max_precession_angle: if self.inputs.enable_precession_nutation {
                Some(max_precession_angle)
            } else {
                None
            },
            aerodynamic_jump: aj_components,
            mach_1_2_distance_m: mach_transitions.mach_1_2_distance_m,
            mach_1_0_distance_m: mach_transitions.mach_1_0_distance_m,
            mach_0_9_distance_m: mach_transitions.mach_0_9_distance_m,
        })
    }

    fn solve_rk45(&self) -> Result<TrajectoryResult, BallisticsError> {
        // RK45 adaptive step size integration (Dormand-Prince method)
        let mut time = 0.0;
        // Bullet starts at the BORE position, which is muzzle_height above ground
        // The sight is sight_height ABOVE the bore, so we don't add sight_height here
        // cant-adjusted via initial_position (MBA-1286)
        let mut position = self.initial_position();

        // Calculate initial velocity components
        // McCoy coordinate system: X=downrange, Y=vertical, Z=lateral (right)
        // Launch direction includes the aerodynamic-jump muzzle perturbation when enabled
        // (a no-op returning the bare muzzle/azimuth angles otherwise). MBA-959. Computed
        // once here and reused for the result so it isn't evaluated twice per solve.
        let aj_components = self.aerodynamic_jump_components();
        let (launch_elev, launch_azim) = self.launch_angles_from(aj_components.as_ref());
        let horizontal_velocity = self.inputs.muzzle_velocity * launch_elev.cos();
        let mut velocity = Vector3::new(
            horizontal_velocity * launch_azim.cos(), // X: downrange (forward)
            self.inputs.muzzle_velocity * launch_elev.sin(), // Y: vertical component
            horizontal_velocity * launch_azim.sin(), // Z: lateral (side deviation)
        );

        let mut points = Vec::new();
        // Steps push_trajectory_point collapsed onto the previous point; they still count
        // against the point budget (MBA-1599).
        let mut collapsed_steps = 0;
        let mut max_height = position.y;
        let mut dt = 0.001; // Initial step size

        // Air density and wind are constant for the whole solve (self.atmosphere / self.wind
        // are immutable); compute once instead of every iteration (mirrors solve_rk4).
        // The station air, resolved once per solve. It seeds the per-substep local-altitude
        // air lookup inside calculate_acceleration (MBA-1136), and its frozen density and sound
        // speed below are the station values the Mach-transition, pitch-damping and
        // precession/nutation diagnostics are intentionally referenced to (station Mach).
        let station = self.station_air()?;
        let air_density = station.density_kg_m3();
        let speed_of_sound = station.speed_of_sound_mps();
        // 0deg = headwind, 90deg = from the right (McCoy wind-FROM convention, matching
        // WindSock); wind enters drag via velocity - wind. Used when no segmented wind.
        // MBA-728: no shear/no segments here, so vertical_speed passes straight through
        // (there is no horizontal-only scaling step on this path).
        let wind_vector = crate::wind::wind_vector(
            self.wind.speed,
            self.wind.direction,
            self.wind.vertical_speed,
        );

        // Mach-transition distances for the sampled-output flags (see solve_euler/solve_rk4).
        let mut transonic_distances: Vec<f64> = Vec::new();
        let mut mach_transitions = MachTransitionTracker::default();

        // Pitch-damping / precession diagnostics (MBA-966). Previously only the
        // Euler and fixed-RK4 solvers tracked these, so the default adaptive
        // RK45 path always reported null even with --enable-pitch-damping /
        // --enable-precession set. Mirror the RK4 tracking here.
        let mut min_pitch_damping = f64::INFINITY;
        let mut max_pitch_damping = f64::NEG_INFINITY;
        let mut transonic_mach: Option<f64> = None;
        let pitch_coeffs = PitchDampingCoefficients::from_bullet_type(
            self.inputs.bullet_model.as_deref().unwrap_or("default"),
        );
        let mut angular_state = if self.inputs.enable_precession_nutation {
            Some(AngularState {
                pitch_angle: 0.001,
                yaw_angle: 0.001,
                pitch_rate: 0.0,
                yaw_rate: 0.0,
                precession_angle: 0.0,
                nutation_phase: 0.0,
            })
        } else {
            None
        };
        let mut max_yaw_angle = 0.0;
        let mut max_precession_angle = 0.0;

        while position.x < self.max_range
            && position.y > self.inputs.ground_threshold
            && time < TRAJECTORY_TIME_LIMIT_S
        {
            // Store current point
            let velocity_magnitude = velocity.magnitude();
            let kinetic_energy = 0.5 * self.inputs.bullet_mass * velocity_magnitude.powi(2);

            self.push_trajectory_point(
                &mut points,
                TrajectoryPoint {
                    time,
                    position,
                    velocity_magnitude,
                    kinetic_energy,
                    drag_coefficient: None,
                },
                &mut collapsed_steps,
            )?;

            // Record Mach-transition distances (constant sea-level speed of sound, matching the
            // transonic_mach tracking). Each threshold is recorded once, in descending order.
            {
                let mach_here = if speed_of_sound > 0.0 {
                    velocity_magnitude / speed_of_sound
                } else {
                    0.0
                };
                mach_transitions.record_downward_crossings(
                    mach_here,
                    position.x,
                    &mut transonic_distances,
                );
            }

            if position.y > max_height {
                max_height = position.y;
            }

            // Pitch damping (RK45 solver) — track the minimum coefficient and the
            // Mach at which the projectile enters the transonic band (MBA-966).
            if self.inputs.enable_pitch_damping {
                let mach = velocity_magnitude / speed_of_sound;
                if transonic_mach.is_none() && mach < 1.2 && mach > 0.8 {
                    transonic_mach = Some(mach);
                }
                let pitch_damping = calculate_pitch_damping_coefficient(mach, &pitch_coeffs);
                min_pitch_damping = min_pitch_damping.min(pitch_damping);
                max_pitch_damping = max_pitch_damping.max(pitch_damping);
            }

            // Retry the same state until the embedded error estimate accepts the
            // candidate. No trajectory or angular state advances on rejection.
            let accepted_step =
                self.adaptive_rk45_step(&position, &velocity, dt, &wind_vector, &station);
            debug_assert!(
                accepted_step.error <= RK45_TOLERANCE || accepted_step.used_dt <= RK45_MIN_DT
            );

            // Precession / nutation advances only after the translational step
            // is accepted, using that accepted interval rather than a rejected
            // trial's dt.
            if self.inputs.enable_precession_nutation {
                if let Some(ref mut state) = angular_state {
                    let params = self.precession_nutation_params(
                        velocity_magnitude,
                        air_density,
                        speed_of_sound,
                    );

                    *state = calculate_combined_angular_motion(
                        &params,
                        state,
                        time,
                        accepted_step.used_dt,
                        0.001,
                    );

                    if state.yaw_angle.abs() > max_yaw_angle {
                        max_yaw_angle = state.yaw_angle.abs();
                    }
                    if state.precession_angle.abs() > max_precession_angle {
                        max_precession_angle = state.precession_angle.abs();
                    }
                }
            }

            let step_start = position;
            position = accepted_step.position;
            velocity = accepted_step.velocity;
            time += accepted_step.used_dt;
            self.validate_integration_state(&position, &velocity, time)
                .map_err(|error| {
                    self.refusal_of_failed_step(
                        error,
                        &station,
                        &step_start,
                        &position,
                        &velocity,
                        accepted_step.used_dt,
                        time,
                    )
                })?;

            // Adapt the step size for the NEXT iteration.
            dt = accepted_step.next_dt;
        }

        // Ensure we have at least one point
        if points.is_empty() {
            return Err(BallisticsError::from("No trajectory points calculated"));
        }

        // Shared MBA-968/MBA-1218 range-crossing interpolation for all solver modes.
        let termination = self.append_terminal_endpoint(
            &mut points,
            position,
            velocity,
            time,
            &mut max_height,
            &mut collapsed_steps,
        )?;

        // MBA-1423: see the sibling solvers — fill the per-point Cd before the borrow below.
        self.annotate_drag_coefficients(&mut points, speed_of_sound);

        let last_point = points.last().unwrap();

        // Generate sampled trajectory points if enabled (shared helper, MBA-1403)
        let (sampled_points, line_of_sight_crossings_m) =
            self.build_sampled_points(&points, max_height, transonic_distances, &mach_transitions)?;

        Ok(TrajectoryResult {
            max_range: last_point.position.x, // X is downrange
            max_height,
            time_of_flight: last_point.time,
            impact_velocity: last_point.velocity_magnitude,
            impact_energy: last_point.kinetic_energy,
            projectile_mass_kg: self.inputs.bullet_mass,
            line_of_sight_height_m: self.inputs.muzzle_height + self.inputs.sight_height,
            station_speed_of_sound_mps: speed_of_sound,
            termination,
            points,
            sampled_points,
            line_of_sight_crossings_m,
            min_pitch_damping: if self.inputs.enable_pitch_damping {
                Some(min_pitch_damping)
            } else {
                None
            },
            max_pitch_damping: if self.inputs.enable_pitch_damping {
                Some(max_pitch_damping)
            } else {
                None
            },
            transonic_mach,
            angular_state,
            max_yaw_angle: if self.inputs.enable_precession_nutation {
                Some(max_yaw_angle)
            } else {
                None
            },
            max_precession_angle: if self.inputs.enable_precession_nutation {
                Some(max_precession_angle)
            } else {
                None
            },
            aerodynamic_jump: aj_components,
            mach_1_2_distance_m: mach_transitions.mach_1_2_distance_m,
            mach_1_0_distance_m: mach_transitions.mach_1_0_distance_m,
            mach_0_9_distance_m: mach_transitions.mach_0_9_distance_m,
        })
    }

    fn adaptive_rk45_step(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        initial_dt: f64,
        wind_vector: &Vector3<f64>,
        station: &StationAir,
    ) -> Rk45AcceptedStep {
        let mut trial_dt = initial_dt;

        loop {
            let trial = self.rk45_step(
                position,
                velocity,
                trial_dt,
                wind_vector,
                RK45_TOLERANCE,
                station,
            );
            // A finite-but-extreme input or malformed optional curve can overflow an embedded
            // trial. Do not let a NaN suggested step poison `trial_dt` and retry forever: shrink
            // to the minimum step, return the non-finite trial there, and let the immediate
            // integration-state check turn it into a clean Err.
            let next_dt = if trial.suggested_dt.is_finite() {
                (RK45_SAFETY_FACTOR * trial.suggested_dt).clamp(RK45_MIN_DT, RK45_MAX_DT)
            } else {
                RK45_MIN_DT
            };

            if trial.error <= RK45_TOLERANCE || trial_dt <= RK45_MIN_DT {
                return Rk45AcceptedStep {
                    position: trial.position,
                    velocity: trial.velocity,
                    used_dt: trial_dt,
                    next_dt,
                    error: trial.error,
                };
            }

            trial_dt = next_dt;
        }
    }

    fn rk45_step(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        dt: f64,
        wind_vector: &Vector3<f64>,
        tolerance: f64,
        station: &StationAir,
    ) -> Rk45Trial {
        // Dormand-Prince coefficients
        const A21: f64 = 1.0 / 5.0;
        const A31: f64 = 3.0 / 40.0;
        const A32: f64 = 9.0 / 40.0;
        const A41: f64 = 44.0 / 45.0;
        const A42: f64 = -56.0 / 15.0;
        const A43: f64 = 32.0 / 9.0;
        const A51: f64 = 19372.0 / 6561.0;
        const A52: f64 = -25360.0 / 2187.0;
        const A53: f64 = 64448.0 / 6561.0;
        const A54: f64 = -212.0 / 729.0;
        const A61: f64 = 9017.0 / 3168.0;
        const A62: f64 = -355.0 / 33.0;
        const A63: f64 = 46732.0 / 5247.0;
        const A64: f64 = 49.0 / 176.0;
        const A65: f64 = -5103.0 / 18656.0;
        const A71: f64 = 35.0 / 384.0;
        const A73: f64 = 500.0 / 1113.0;
        const A74: f64 = 125.0 / 192.0;
        const A75: f64 = -2187.0 / 6784.0;
        const A76: f64 = 11.0 / 84.0;

        // 5th order coefficients
        const B1: f64 = 35.0 / 384.0;
        const B3: f64 = 500.0 / 1113.0;
        const B4: f64 = 125.0 / 192.0;
        const B5: f64 = -2187.0 / 6784.0;
        const B6: f64 = 11.0 / 84.0;

        // 4th order coefficients for error estimation
        const B1_ERR: f64 = 5179.0 / 57600.0;
        const B3_ERR: f64 = 7571.0 / 16695.0;
        const B4_ERR: f64 = 393.0 / 640.0;
        const B5_ERR: f64 = -92097.0 / 339200.0;
        const B6_ERR: f64 = 187.0 / 2100.0;
        const B7_ERR: f64 = 1.0 / 40.0;

        // Compute RK45 stages
        let k1_v = self.calculate_acceleration(position, velocity, wind_vector, station);
        let k1_p = *velocity;

        let p2 = position + dt * A21 * k1_p;
        let v2 = velocity + dt * A21 * k1_v;
        let k2_v = self.calculate_acceleration(&p2, &v2, wind_vector, station);
        let k2_p = v2;

        let p3 = position + dt * (A31 * k1_p + A32 * k2_p);
        let v3 = velocity + dt * (A31 * k1_v + A32 * k2_v);
        let k3_v = self.calculate_acceleration(&p3, &v3, wind_vector, station);
        let k3_p = v3;

        let p4 = position + dt * (A41 * k1_p + A42 * k2_p + A43 * k3_p);
        let v4 = velocity + dt * (A41 * k1_v + A42 * k2_v + A43 * k3_v);
        let k4_v = self.calculate_acceleration(&p4, &v4, wind_vector, station);
        let k4_p = v4;

        let p5 = position + dt * (A51 * k1_p + A52 * k2_p + A53 * k3_p + A54 * k4_p);
        let v5 = velocity + dt * (A51 * k1_v + A52 * k2_v + A53 * k3_v + A54 * k4_v);
        let k5_v = self.calculate_acceleration(&p5, &v5, wind_vector, station);
        let k5_p = v5;

        let p6 = position + dt * (A61 * k1_p + A62 * k2_p + A63 * k3_p + A64 * k4_p + A65 * k5_p);
        let v6 = velocity + dt * (A61 * k1_v + A62 * k2_v + A63 * k3_v + A64 * k4_v + A65 * k5_v);
        let k6_v = self.calculate_acceleration(&p6, &v6, wind_vector, station);
        let k6_p = v6;

        let p7 = position + dt * (A71 * k1_p + A73 * k3_p + A74 * k4_p + A75 * k5_p + A76 * k6_p);
        let v7 = velocity + dt * (A71 * k1_v + A73 * k3_v + A74 * k4_v + A75 * k5_v + A76 * k6_v);
        let k7_v = self.calculate_acceleration(&p7, &v7, wind_vector, station);
        let k7_p = v7;

        // 5th order solution
        let new_pos = position + dt * (B1 * k1_p + B3 * k3_p + B4 * k4_p + B5 * k5_p + B6 * k6_p);
        let new_vel = velocity + dt * (B1 * k1_v + B3 * k3_v + B4 * k4_v + B5 * k5_v + B6 * k6_v);

        // 4th order solution for error estimate
        let pos_err = position
            + dt * (B1_ERR * k1_p
                + B3_ERR * k3_p
                + B4_ERR * k4_p
                + B5_ERR * k5_p
                + B6_ERR * k6_p
                + B7_ERR * k7_p);
        let vel_err = velocity
            + dt * (B1_ERR * k1_v
                + B3_ERR * k3_v
                + B4_ERR * k4_v
                + B5_ERR * k5_v
                + B6_ERR * k6_v
                + B7_ERR * k7_v);

        // Estimate error
        let error = cli_rk45_error_norm(position, velocity, &new_pos, &new_vel, &pos_err, &vel_err);

        // Calculate new step size
        let dt_new = if error < tolerance {
            dt * (tolerance / error).powf(0.2).min(2.0)
        } else {
            dt * (tolerance / error).powf(0.25).max(0.1)
        };

        Rk45Trial {
            position: new_pos,
            velocity: new_vel,
            suggested_dt: dt_new,
            error,
        }
    }

    fn apply_cluster_bc_correction(&self, base_bc: f64, velocity_fps: f64) -> f64 {
        if let Some(ref cluster_bc) = self.cluster_bc {
            cluster_bc.apply_correction_for_drag_model(
                base_bc,
                self.inputs.caliber_inches,
                self.inputs.weight_grains,
                velocity_fps,
                self.inputs.bc_type,
            )
        } else {
            base_bc
        }
    }

    fn calculate_acceleration(
        &self,
        position: &Vector3<f64>,
        velocity: &Vector3<f64>,
        wind_vector: &Vector3<f64>,
        station: &StationAir,
    ) -> Vector3<f64> {
        // Resolve the wind at this point: the downrange-segmented wind (when supplied), sampled
        // by downrange distance (position.x) per step, or the constant wind; then the shear (if
        // enabled) at the height above the ground, applied to that local wind as the RK45 and
        // fast kernels apply it to theirs. The CLI, WASM and solve-json front ends refuse
        // segments with shear; through 0.51 this solver dropped the shear when given both.
        // Custom layers are the wind (validate_for_solve refuses an entered wind beside them).
        let shear_height_agl =
            || crate::wind_shear::shear_height_agl_m(position.y, self.inputs.muzzle_height);
        let actual_wind = match (self.kernel_wind_shear(), &self.wind_sock) {
            (None, Some(sock)) => sock.vector_for_range_stateless(position.x),
            (None, None) => *wind_vector,
            (Some(shear), Some(sock)) => shear.apply(
                sock.vector_for_range_stateless(position.x),
                shear_height_agl(),
            ),
            (Some(crate::wind_shear::KernelShear::Scale(model)), None) => {
                self.get_wind_at_altitude(shear_height_agl(), *model)
            }
            (Some(shear), None) => shear.apply(
                crate::wind::wind_vector(
                    self.wind.speed,
                    self.wind.direction,
                    self.wind.vertical_speed,
                ),
                shear_height_agl(),
            ),
        };
        let actual_wind =
            crate::derivatives::level_vector_to_shot_frame(actual_wind, self.inputs.shooting_angle);

        let relative_velocity = velocity - actual_wind;
        let velocity_magnitude = relative_velocity.magnitude();

        if velocity_magnitude < 0.001 {
            return self.gravity_acceleration();
        }

        // MBA-1136 (rank 30): the air at the LOCAL substep altitude, not the frozen station
        // scalars, so density AND speed of sound vary with altitude (matters on elevated /
        // long-range shots; a no-op at the shooter altitude, where the ratio-based density
        // recovers the station value exactly). `station` was resolved once per solve by
        // station_air().
        //
        // MBA-1137: with downrange-segmented atmosphere, the zone selected by downrange distance
        // (position.x) replaces the station as the BASE (its T/P/RH, and a CIPM density ratio at
        // its RH), and the world-vertical altitude lapse multiplies on top of it, so the two
        // compose without double-counting. Magnus dynamic stability consumes the resulting local
        // density rather than freezing a launch-density correction.
        //
        // air_at_with_gravity is the engine's ONE per-step air lookup; every kernel family
        // (compute_derivatives, fast_integrate, the lean Monte Carlo) calls it too.
        let local_alt = crate::atmosphere::shot_frame_altitude(
            self.atmosphere.altitude,
            position.x,
            position.y,
            self.inputs.shooting_angle,
        );
        let local_air = crate::atmosphere::air_at_with_gravity(
            &KernelAtmosphere::Station(*station),
            self.atmo_sock.as_ref(),
            position.x,
            local_alt,
            self.gravity,
        );
        let (air_density, speed_of_sound) = (local_air.density_kg_m3, local_air.speed_of_sound_mps);
        // The Mach `drag_terms` looks the Cd up at (`calculate_drag_coefficient`'s
        // `velocity / speed_of_sound`), from the values passed to it below.
        #[cfg(test)]
        crate::atmosphere::air_trace::record_consumed(
            air_density,
            velocity_magnitude,
            velocity_magnitude / speed_of_sound,
        );

        // Resolve the Cd and the retardation denominator through the shared resolver. MBA-1423's
        // per-point Cd goes through this same resolver (annotate_drag_coefficients), so the two
        // cannot drift apart; it is evaluated at the station speed of sound the result reports
        // Mach against, not at this step's local sound speed.
        let (cd, retard_denom) = self.drag_terms(velocity_magnitude, speed_of_sound);

        // Convert velocity to fps (still used below outside the BC lookup).
        let velocity_fps = velocity_magnitude * crate::constants::MPS_TO_FPS;

        // Use proper ballistics retardation formula
        // This matches the proven formula from fast_trajectory.rs
        // The standard retardation factor converts Cd to drag deceleration
        // Note: velocity_fps already calculated above for BC segment lookup
        let cd_to_retard = crate::constants::CD_TO_RETARD;
        let standard_factor = cd * cd_to_retard;
        let density_scale = air_density / 1.225; // Scale relative to standard air (1.225 kg/m³)

        // Drag acceleration in ft/s² then convert to m/s²
        let a_drag_ft_s2 =
            (velocity_fps * velocity_fps) * standard_factor * density_scale / retard_denom;
        let a_drag_m_s2 = a_drag_ft_s2 * 0.3048; // ft/s² to m/s²

        // Apply drag opposite to velocity direction
        let drag_acceleration = -a_drag_m_s2 * (relative_velocity / velocity_magnitude);

        // Total acceleration = drag + gravity. `shooting_angle` rotates gravity into the shot
        // frame for inclined fire; at 0 deg this is the normal vertical-only gravity vector.
        let mut accel = drag_acceleration + self.gravity_acceleration();

        // Coriolis (Earth rotation). McCoy frame: X=downrange, Y=vertical, Z=lateral,
        // azimuth 0 = North. McCoy frame: X=downrange, Y=vertical, Z=lateral.
        if self.inputs.enable_coriolis {
            if let Some(lat_deg) = self.inputs.latitude {
                let omega_earth = 7.2921159e-5_f64; // rad/s
                let lat = lat_deg.to_radians();
                let az = self.inputs.shot_azimuth; // compass bearing (0=N), NOT the aiming offset
                                                   // Earth's angular velocity in level downrange/up/lateral axes.
                                                   // Projecting Omega=(0, Ω cosφ, Ω sinφ) [local E,N,U] by azimuth gives
                                                   // a NEGATIVE lateral component:
                                                   // lateral = downrange × up points East for a North shot, and
                                                   // Omega·East = -Ω cosφ sin(az). The previous code dropped that sign.
                let omega = Vector3::new(
                    omega_earth * lat.cos() * az.cos(),  // X: downrange
                    omega_earth * lat.sin(),             // Y: vertical
                    -omega_earth * lat.cos() * az.sin(), // Z: lateral (MBA-938: corrected sign)
                );
                let omega = crate::derivatives::level_vector_to_shot_frame(
                    omega,
                    self.inputs.shooting_angle,
                );
                // Coriolis acceleration is the physical -2 Ω×v (MBA-938). The old +2 with
                // an "output-preserving relabel" justification produced left-ward drift for
                // a North shot in the Northern hemisphere; first principles (and the +Eötvös
                // lift for East shots) require -2 with the corrected omega above.
                accel += -2.0 * omega.cross(velocity);
            }
        }

        // Magnus force (spinning projectile). SI units in this solver.
        // MBA-1134 (rank 35): the canonical empirical Litz spin-drift post-process
        // (apply_spin_drift) already captures the gyroscopic yaw-of-repose lateral, so the
        // explicit Magnus side force must NOT be added on top of it — otherwise the two lateral
        // models stack and double-count the drift. Suppress Magnus whenever Litz spin drift is
        // active. (The inverse is intentionally NOT done: Litz is not suppressed when Magnus is on.)
        if self.inputs.enable_magnus
            && !self.inputs.use_enhanced_spin_drift
            && self.inputs.bullet_diameter > 0.0
            && self.inputs.twist_rate > 0.0
        {
            let diameter_m = self.inputs.bullet_diameter;
            let (spin_rad_s, spin_param) = crate::spin_drift::calculate_magnus_spin_state(
                self.inputs.muzzle_velocity,
                velocity_magnitude,
                self.inputs.twist_rate,
                diameter_m,
            );
            // Mach and dynamic stability both use the LOCAL atmosphere recomputed above.
            let mach = velocity_magnitude / speed_of_sound;

            // Imperial conversions for the stability / yaw-of-repose helpers.
            let d_in = self.inputs.bullet_diameter / 0.0254;
            let m_gr = self.inputs.bullet_mass / crate::constants::GRAINS_TO_KG;
            let l_in = if self.inputs.bullet_length > 0.0 {
                self.inputs.bullet_length / 0.0254
            } else {
                // MBA-1135: mass-based length estimate (was a mass-blind 4.5-caliber default).
                let est_m = crate::stability::estimate_bullet_length_m(
                    self.inputs.bullet_diameter,
                    self.inputs.bullet_mass,
                );
                if est_m > 0.0 {
                    est_m / 0.0254
                } else {
                    4.5 * d_in
                }
            };
            // Use current-flight Sg with the muzzle-set spin. The helper back-calculates the
            // effective twist from fixed spin and current airspeed, so Sg and yaw of repose grow
            // downrange instead of remaining tied to launch conditions.
            let sg = crate::spin_drift::calculate_dynamic_stability(
                m_gr,
                velocity_magnitude,
                spin_rad_s,
                d_in,
                l_in,
                air_density,
            ) * crate::stability::plastic_tip_stability_factor(
                &self.inputs,
                self.inputs.bullet_length,
            );

            // Yaw of repose (radians); zero for unstable bullets (Sg <= 1).
            let (yaw_rad, _) = crate::spin_drift::calculate_yaw_of_repose_with_gravity(
                sg,
                velocity_magnitude,
                spin_rad_s,
                0.0, // crosswind handled elsewhere
                0.0, // pitch rate not tracked
                air_density,
                d_in,
                l_in,
                m_gr,
                mach,
                "match",
                false,
                self.gravity,
            );

            // Proper McCoy Magnus FORCE: F = q S C_Npa (pd/2V) sin(alpha_R).
            let c_np = crate::derivatives::calculate_magnus_moment_coefficient(mach);
            let area = std::f64::consts::PI * (diameter_m / 2.0).powi(2);
            let magnus_force = 0.5
                * air_density
                * velocity_magnitude.powi(2)
                * area
                * c_np
                * spin_param
                * yaw_rad.sin();

            // The yaw of repose is lateral, so its Magnus force follows gravity projected normal
            // to flight (down for right-hand twist). Lateral yaw lift belongs to the separate Litz
            // spin-drift model and must not be synthesized from this Magnus magnitude.
            if magnus_force.abs() > 1e-12 {
                if let Some(dir) = crate::derivatives::yaw_of_repose_magnus_direction(
                    relative_velocity,
                    self.gravity_acceleration(),
                    self.inputs.is_twist_right,
                ) {
                    accel += (magnus_force / self.inputs.bullet_mass) * dir;
                }
            }
        }

        accel
    }

    /// The reference drag coefficient and the retardation denominator this solver divides by,
    /// at one speed.
    ///
    /// This is the single place the two are resolved. `calculate_acceleration` divides one by
    /// the other to produce drag; [`Self::effective_drag_coefficient`] recombines them into the
    /// projectile's own Cd for reporting (MBA-1423). Keeping both callers on one resolver is
    /// deliberate: a second copy of the BC-precedence ladder below is exactly the kind of
    /// duplicate that drifts silently once someone edits one of them.
    ///
    /// The denominator is a BC (lb/in²) for a G-model and for a custom table flown as a
    /// reference curve (`custom_drag_reference`), and the sectional density for a custom table
    /// flown as the projectile's own curve, because that table already supplies the
    /// projectile's actual Cd (see [`BallisticInputs::custom_drag_denominator`]).
    fn drag_terms(&self, velocity_magnitude: f64, speed_of_sound: f64) -> (f64, f64) {
        let cd = self.calculate_drag_coefficient(velocity_magnitude, speed_of_sound);

        let velocity_fps = velocity_magnitude * crate::constants::MPS_TO_FPS;

        // Match the other solver families' BC precedence: enabled velocity-keyed segments first,
        // then legacy Mach-keyed segments, then the scalar BC. `use_bc_segments` gates velocity
        // tables, while explicit Mach segments remain active when it is false; derivatives.rs and
        // the fast solver preserve that legacy contract for callers that provide a Mach table.
        let (base_bc, bc_from_segments) = if let Some(segments) = self
            .inputs
            .bc_segments_data
            .as_ref()
            .filter(|segments| self.inputs.use_bc_segments && !segments.is_empty())
        {
            // Find matching segment for current velocity.
            (
                crate::bc_estimation::velocity_segment_bc(
                    velocity_fps,
                    segments,
                    self.inputs.bc_value,
                ),
                true,
            )
        } else if let Some(segments) = self
            .inputs
            .bc_segments
            .as_ref()
            .filter(|segments| !segments.is_empty())
        {
            (
                crate::derivatives::interpolated_bc(
                    velocity_magnitude / speed_of_sound,
                    segments,
                    Some(&self.inputs),
                ),
                true,
            )
        } else {
            (self.inputs.bc_value, false)
        };

        // Segment tables already own the velocity-dependent BC shape. Stacking the empirical
        // cluster ladder on top would apply that shape twice (MBA-1175). Cluster correction is
        // therefore only a fallback for a scalar BC, regardless of which explicit segment
        // representation supplied the active value.
        let effective_bc = if bc_from_segments {
            base_bc
        } else {
            self.apply_cluster_bc_correction(base_bc, velocity_fps)
        };
        // The scalar BC is validated at the solve boundary. Retain a small denominator floor for
        // explicit segment tables, whose interpolated values are independent caller data.
        let effective_bc = effective_bc.max(1e-6);

        // When a custom drag table is active, calculate_drag_coefficient returned the table's
        // Cd. For the projectile's own curve the retardation denominator must be the sectional
        // density (lb/in²), not a BC: Cd_own / SD == Cd_ref / BC. A reference curve divides by
        // the BC resolved above instead, band and all, exactly as a G-model does
        // (see BallisticInputs::custom_drag_denominator).
        let retard_denom = if self.inputs.custom_drag_table.is_some() {
            self.inputs.custom_drag_denominator(effective_bc)
        } else {
            effective_bc
        };

        (cd, retard_denom)
    }

    /// The projectile's own drag coefficient at one speed — the curve a shooter would compare
    /// against a measured CDM trace, not the reference-table Cd (MBA-1423).
    ///
    /// A G-model Cd describes the *standard* projectile, so reporting it directly would hand a
    /// consumer the same G7 curve no matter which bullet was flown. Scaling by the form factor
    /// `SD / BC` converts it to this projectile's actual Cd, from the identity that both
    /// descriptions must produce the same retardation:
    ///
    /// ```text
    /// Cd_own / SD == Cd_ref / BC   =>   Cd_own == Cd_ref * SD / BC
    /// ```
    ///
    /// Because the denominator comes from the same internal resolver the integrator divides by,
    /// a velocity- or Mach-segmented BC
    /// carries into the result and its band steps appear in the reported curve. The same
    /// expression is correct for both readings of a custom drag table: for the projectile's own
    /// curve the denominator *is* the sectional density and the scale factor collapses to 1,
    /// and for a reference curve (`custom_drag_reference`) the denominator is the resolved BC,
    /// exactly as for a G-model.
    ///
    /// Returns `None` when the projectile's mass or diameter is unavailable, since sectional
    /// density — and therefore the projectile's own Cd — is undefined without both.
    pub fn effective_drag_coefficient(
        &self,
        velocity_magnitude: f64,
        speed_of_sound: f64,
    ) -> Option<f64> {
        if !velocity_magnitude.is_finite() || speed_of_sound <= 1e-9 {
            return None;
        }
        let sectional_density = self.inputs.sectional_density_lb_in2()?;
        let (cd, retard_denom) = self.drag_terms(velocity_magnitude, speed_of_sound);
        if retard_denom <= 0.0 {
            return None;
        }
        let effective = cd * sectional_density / retard_denom;
        effective.is_finite().then_some(effective)
    }

    /// Fill every point's [`TrajectoryPoint::drag_coefficient`] in one pass (MBA-1423).
    ///
    /// Deliberately a pass over the finished vector rather than a value set where points are
    /// built: this solver constructs them in several places — terminal interpolation plus one
    /// loop per integrator family — and a pass covers a site added later for free.
    ///
    /// `speed_of_sound` must be the station value the result reports Mach against, so that a
    /// consumer plotting Cd against Mach gets a self-consistent pair. Feeding each step's local
    /// speed of sound instead would attribute a Cd to a Mach the document never shows.
    fn annotate_drag_coefficients(&self, points: &mut [TrajectoryPoint], speed_of_sound: f64) {
        for point in points.iter_mut() {
            point.drag_coefficient =
                self.effective_drag_coefficient(point.velocity_magnitude, speed_of_sound);
        }
    }

    fn calculate_drag_coefficient(&self, velocity: f64, speed_of_sound: f64) -> f64 {
        let mach = velocity / speed_of_sound;

        // MBA-940: a user-supplied custom drag table is the final Cd, used as-is — no G-model
        // lookup, no transonic shape correction, no form factor. The supplied curve already
        // encodes the projectile's true drag, so applying those would distort/double-count it.
        if let Some(ref table) = self.inputs.custom_drag_table {
            // MBA-1357: cd_scale is a single whole-curve drag multiplier applied here, at the
            // Cd lookup site. The Mach-keyed DSF table (truing_dsf.rs) is a SEPARATE, drop-only
            // post-processing correction applied to a solved TrajectoryResult's points after
            // integration finishes — it never touches this Cd/drag-force computation.
            return table.interpolate(mach) * self.inputs.cd_scale;
        }

        // A published/measured BC already contains the projectile form factor (BC = SD / i).
        // Multiplying reference Cd by a second name-derived factor double-counts shape.
        crate::drag::get_drag_coefficient(mach, &self.inputs.bc_type)
    }
}

// Monte Carlo parameters
#[derive(Debug, Clone)]
pub struct MonteCarloParams {
    pub num_simulations: usize,
    pub velocity_std_dev: f64,
    pub angle_std_dev: f64,
    pub bc_std_dev: f64,
    pub wind_speed_std_dev: f64,
    pub target_distance: Option<f64>,
    pub base_wind_speed: f64,
    pub base_wind_direction: f64,
    pub azimuth_std_dev: f64, // Horizontal aiming variation in radians
}

impl Default for MonteCarloParams {
    fn default() -> Self {
        Self {
            num_simulations: 1000,
            velocity_std_dev: 1.0,
            angle_std_dev: 0.001,
            bc_std_dev: 0.01,
            wind_speed_std_dev: 1.0,
            target_distance: None,
            base_wind_speed: 0.0,
            base_wind_direction: 0.0,
            azimuth_std_dev: 0.001, // Default horizontal spread ~0.057 degrees
        }
    }
}

// Monte Carlo results
#[derive(Debug, Clone)]
pub struct MonteCarloResults {
    pub ranges: Vec<f64>,
    pub impact_velocities: Vec<f64>,
    /// Deviations from the baseline point of aim at the target plane.
    ///
    /// A sample that falls short of the plane is encoded as
    /// `(0, TARGET_NOT_REACHED_SENTINEL_M, 0)` so it remains aligned with
    /// `ranges` and `impact_velocities` and still counts as a miss.
    pub impact_positions: Vec<Vector3<f64>>,
}

/// Default hit-zone radius (meters) around the point of aim at the target plane — a 30 cm
/// circle. Shared by the CLI, FFI, and WASM so "hit probability" means the same thing everywhere.
pub const DEFAULT_HIT_RADIUS_M: f64 = 0.3;

/// Vertical-position marker for a Monte Carlo sample that never reached the target plane.
///
/// The marker preserves the equal-length result-vector and C-ABI contract. Exclude marked
/// positions from target-plane dispersion statistics, but keep them in the denominator for hit
/// probability because they are definite misses.
pub const TARGET_NOT_REACHED_SENTINEL_M: f64 = -1.0e9;

impl MonteCarloResults {
    /// Whether an encoded impact position represents a finite arrival at the target plane.
    pub fn position_reached_target(position: &Vector3<f64>) -> bool {
        position.iter().all(|component| component.is_finite())
            && position.y != TARGET_NOT_REACHED_SENTINEL_M
    }

    /// Number of recorded simulations that reached the target plane.
    pub fn target_arrival_count(&self) -> usize {
        self.impact_positions
            .iter()
            .filter(|position| Self::position_reached_target(position))
            .count()
    }

    /// Fraction of recorded simulations that fell short of (or otherwise failed to produce a
    /// finite position at) the target plane.
    pub fn target_shortfall_fraction(&self) -> f64 {
        if self.impact_positions.is_empty() {
            return 0.0;
        }
        (self.impact_positions.len() - self.target_arrival_count()) as f64
            / self.impact_positions.len() as f64
    }

    /// Upper-median radial miss among samples that reached the target plane.
    ///
    /// This preserves the CLI's historical radial-to-baseline "CEP (approx)" convention while
    /// preventing the finite target-shortfall marker from becoming the median (MBA-1159).
    /// Returns `None` when no recorded simulation reached the target plane.
    pub fn target_plane_cep(&self) -> Option<f64> {
        let mut radial_misses: Vec<f64> = self
            .impact_positions
            .iter()
            .filter(|position| Self::position_reached_target(position))
            .map(Vector3::norm)
            .filter(|miss| miss.is_finite())
            .collect();
        radial_misses.sort_by(f64::total_cmp);
        if radial_misses.is_empty() {
            None
        } else {
            Some(radial_misses[radial_misses.len() / 2])
        }
    }

    /// Miss-radius statistics of the samples that reached the target plane, about their own
    /// mean point of impact: [`crate::monte_carlo::radial_dispersion`] with x the lateral
    /// deviation (`impact_positions[i].z`, positive right) and y the vertical one
    /// (`impact_positions[i].y`, positive up), both meters from the unperturbed shot at the
    /// target plane.
    ///
    /// Unlike [`target_plane_cep`](Self::target_plane_cep), which measures each miss from the
    /// unperturbed shot, these radii are measured from the group's center, as a group on paper
    /// is. Its `n` counts the arrivals only: a sample that fell short adds nothing. `None` when
    /// fewer than 2 samples reached the plane.
    pub fn target_plane_dispersion(&self) -> Option<crate::monte_carlo::RadialDispersion> {
        let (lateral, vertical): (Vec<f64>, Vec<f64>) = self
            .impact_positions
            .iter()
            .filter(|position| Self::position_reached_target(position))
            .map(|position| (position.z, position.y))
            .unzip();
        crate::monte_carlo::radial_dispersion(&lateral, &vertical)
    }

    /// Fraction of simulations whose impact at the target plane lands within `hit_radius_m`
    /// of the point of aim. `impact_positions` are deviations from the baseline at the target
    /// plane (the downrange component is 0), so the vector norm is the radial miss distance.
    /// Samples that fall short of the target remain in the denominator and count as misses.
    /// Returns 0.0 when there are no samples.
    ///
    /// Single source of truth for hit probability — previously the CLI used a range-precision
    /// notion and the FFI a position notion with a redundant clause, so they disagreed.
    pub fn hit_probability(&self, hit_radius_m: f64) -> f64 {
        if self.impact_positions.is_empty() {
            return 0.0;
        }
        let hits = self
            .impact_positions
            .iter()
            .filter(|position| Self::position_is_hit(position, hit_radius_m))
            .count();
        hits as f64 / self.impact_positions.len() as f64
    }

    /// Whether one encoded impact position is a hit inside `hit_radius_m` of the point of aim.
    ///
    /// The single source of truth for the hit predicate itself, as
    /// [`hit_probability`](Self::hit_probability) is for the ratio. Both that method and the
    /// adaptive driver ([`run_monte_carlo_adaptive_seeded`]) call this, so "hit" means the
    /// same thing whether it was counted over a retained result vector or streamed one trial
    /// at a time and then discarded.
    ///
    /// A sample that never reached the target plane is a definite miss, never a hit: the
    /// shortfall marker's norm is enormous, but the marker is excluded explicitly rather than
    /// left to depend on that.
    pub fn position_is_hit(position: &Vector3<f64>, hit_radius_m: f64) -> bool {
        Self::position_reached_target(position) && position.norm() < hit_radius_m
    }

    /// Fixed-`n` Wilson companion to [`hit_probability`](Self::hit_probability): the same point
    /// estimate, plus a confidence interval for it and the `n` behind it.
    ///
    /// Returns `(p_hat, (ci_low, ci_high), n)`. This is a *composition* of two existing
    /// functions, not a second derivation of either: `p_hat` is
    /// [`hit_probability`](Self::hit_probability) called directly, and the bounds are
    /// [`wilson_interval`] over the hit count and `impact_positions.len()`. The denominator is
    /// therefore identical -- samples that fell short of the target plane are counted as
    /// misses in `n`, exactly as `hit_probability` counts them -- and the two can never drift
    /// apart under maintenance.
    ///
    /// # When this is the wrong interval
    ///
    /// A fixed-`n` interval is only valid if `n` was fixed *before* the data was seen. Use
    /// this for a run of a pre-declared `num_simulations`. If the sample count was instead
    /// chosen by watching the results -- stopping once the interval looked tight enough --
    /// this interval has no coverage guarantee at all; use [`run_monte_carlo_adaptive_seeded`],
    /// whose interval is anytime-valid, for that.
    ///
    /// With no samples the result is `(0.0, (0.0, 1.0), 0)`: the `0.0` that `hit_probability`
    /// reports, alongside the total-ignorance interval `wilson_interval` reports at `n == 0`.
    pub fn hit_probability_wilson(
        &self,
        hit_radius_m: f64,
        level: ConfidenceLevel,
    ) -> (f64, (f64, f64), u64) {
        let trials = self.impact_positions.len() as u64;
        let hits = self
            .impact_positions
            .iter()
            .filter(|position| Self::position_is_hit(position, hit_radius_m))
            .count() as u64;
        (
            self.hit_probability(hit_radius_m),
            wilson_interval(hits, trials, level),
            trials,
        )
    }

    /// Fraction of simulations whose impact at the target plane lands within the axis-aligned
    /// rectangle `width_m` (lateral, Z) x `height_m` (vertical, Y) centered on the point of aim
    /// — i.e. within `width_m / 2` of center laterally AND `height_m / 2` of center vertically.
    ///
    /// This is the WEZ (Weapon Employment Zone, MBA-1317) counterpart of [`hit_probability`]'s
    /// circular radius for rectangular target sizes (e.g. an 18"x30" steel plate). Samples that
    /// fall short of the target plane remain in the denominator and count as misses, matching
    /// `hit_probability`'s convention. Returns 0.0 when there are no samples or when either
    /// dimension is non-positive.
    ///
    /// [`hit_probability`]: Self::hit_probability
    pub fn rect_hit_probability(&self, width_m: f64, height_m: f64) -> f64 {
        let dimensions_invalid =
            width_m.is_nan() || width_m <= 0.0 || height_m.is_nan() || height_m <= 0.0;
        if self.impact_positions.is_empty() || dimensions_invalid {
            return 0.0;
        }
        let half_width = width_m / 2.0;
        let half_height = height_m / 2.0;
        let hits = self
            .impact_positions
            .iter()
            .filter(|position| {
                Self::position_reached_target(position)
                    && position.z.abs() <= half_width
                    && position.y.abs() <= half_height
            })
            .count();
        hits as f64 / self.impact_positions.len() as f64
    }
}

fn wind_from_signed_speed_sample(
    signed_speed: f64,
    sampled_direction: f64,
    vertical_speed: f64,
) -> WindConditions {
    // The base wind's vertical component rides along un-dispersed: vertical wind is a
    // systematic input (MBA-728), not a sampled dispersion source. Dropping it here
    // would make every per-sample solve disagree with the baseline solve by the whole
    // vertical deflection — a phantom bias in the MC statistics.
    if signed_speed < 0.0 {
        WindConditions {
            speed: -signed_speed,
            direction: sampled_direction + std::f64::consts::PI,
            vertical_speed,
        }
    } else {
        WindConditions {
            speed: signed_speed,
            direction: sampled_direction,
            vertical_speed,
        }
    }
}

struct MonteCarloWindSampler {
    speed: rand_distr::Normal<f64>,
    direction: rand_distr::Normal<f64>,
    /// Base wind's vertical component, carried into every sample un-dispersed.
    vertical_speed: f64,
}

impl MonteCarloWindSampler {
    fn new(
        base_wind: &WindConditions,
        wind_speed_std_dev: f64,
        wind_direction_std_dev: f64,
    ) -> Result<Self, BallisticsError> {
        use rand_distr::Normal;

        if !wind_direction_std_dev.is_finite() || wind_direction_std_dev < 0.0 {
            return Err("Wind direction standard deviation must be finite and non-negative".into());
        }

        let speed = Normal::new(base_wind.speed, wind_speed_std_dev)
            .map_err(|e| format!("Invalid wind speed distribution: {e}"))?;
        let direction = Normal::new(base_wind.direction, wind_direction_std_dev)
            .map_err(|e| format!("Invalid wind direction distribution: {e}"))?;
        Ok(Self {
            speed,
            direction,
            vertical_speed: base_wind.vertical_speed,
        })
    }

    fn sample<R: rand::Rng + ?Sized>(&self, rng: &mut R) -> WindConditions {
        use rand_distr::Distribution;

        wind_from_signed_speed_sample(
            self.speed.sample(rng),
            self.direction.sample(rng),
            self.vertical_speed,
        )
    }
}

/// One Monte Carlo trial's recorded outcome: the three quantities the legacy result vectors
/// hold, for one sample.
#[derive(Debug, Clone, Copy)]
struct TrialOutcome {
    /// Ground-impact range (m), recorded for every sample regardless of the target plane
    /// (MBA-967).
    range: f64,
    /// Ground-impact velocity (m/s), likewise recorded for every sample.
    impact_velocity: f64,
    /// Deviation from the baseline point of aim at the target plane, or
    /// `(0, TARGET_NOT_REACHED_SENTINEL_M, 0)` when this sample fell short of it.
    impact_position: Vector3<f64>,
}

/// The per-trial context of a Monte Carlo run: the baseline solve, the resolved target plane
/// and the five input distributions, all built once and reused by every trial.
///
/// Extracted verbatim from the body of
/// [`run_monte_carlo_with_wind_and_direction_std_dev_using_rng`] so the adaptive driver
/// ([`run_monte_carlo_adaptive_seeded`]) runs the *identical* trial rather than a second copy
/// of it that could drift out of agreement.
///
/// # The draw order is a compatibility contract
///
/// [`Self::sample_one_trial`] consumes exactly six draws from the caller's RNG, in this order:
/// muzzle-velocity delta, muzzle angle, ballistic coefficient, azimuth, wind speed, wind
/// direction. Changing the count or the order shifts every subsequent sample of an
/// already-seeded run, so `monte_carlo_seeded_tests::legacy_seeded_estimates_are_pinned_bit_for_bit`
/// pins a committed seed's output bit-for-bit as the check on it.
///
/// The distributions are also *constructed* in the order the original inline code constructed
/// them. That is not cosmetic: construction is where an invalid standard deviation is
/// rejected, so the order decides which malformed parameter a caller is told about first.
struct MonteCarloTrialSampler {
    base_inputs: BallisticInputs,
    atmosphere: AtmosphericConditions,
    /// Which of `atmosphere`'s temperature and pressure were supplied; every solve uses it.
    station_presence: StationAtmospherePresence,
    solver_max_range: f64,
    /// Resolved target plane: `params.target_distance` when the caller gave one, else the
    /// baseline solve's own max range.
    target_distance: f64,
    /// Baseline (undispersed) position at `target_distance`. Every trial's impact position is
    /// a deviation from this point.
    baseline_at_target: Vector3<f64>,
    velocity_delta_dist: rand_distr::Normal<f64>,
    angle_dist: rand_distr::Normal<f64>,
    bc_dist: rand_distr::Normal<f64>,
    wind_sampler: MonteCarloWindSampler,
    azimuth_dist: rand_distr::Normal<f64>,
}

impl MonteCarloTrialSampler {
    /// Solves the baseline trajectory and builds the input distributions.
    ///
    /// Consumes no randomness -- every RNG draw happens in [`Self::sample_one_trial`].
    fn new(
        base_inputs: BallisticInputs,
        base_wind: &WindConditions,
        params: &MonteCarloParams,
        wind_direction_std_dev: f64,
        station_presence: StationAtmospherePresence,
    ) -> Result<Self, BallisticsError> {
        use rand_distr::Normal;

        let atmosphere = AtmosphericConditions {
            temperature: base_inputs.temperature,
            pressure: base_inputs.pressure,
            humidity: base_inputs.humidity_percent,
            altitude: base_inputs.altitude,
        };
        // Custom layers are the wind, so there is no entered wind for the trials to vary.
        let custom_layers = base_inputs.enable_wind_shear
            && crate::wind_shear::WindShearModel::from_name(&base_inputs.wind_shear_model)
                == Some(WindShearModel::CustomLayers);
        if custom_layers && (params.wind_speed_std_dev != 0.0 || wind_direction_std_dev != 0.0) {
            return Err(BallisticsError::from(
                "custom wind layers are the wind: Monte Carlo varies the entered wind's speed \
                 and direction, which the layers replace; set the wind speed and direction \
                 spreads to 0"
                    .to_string(),
            ));
        }
        let target_hint = params
            .target_distance
            .unwrap_or(base_inputs.target_distance);
        let solver_max_range = target_hint.max(1000.0) * 2.0;

        // First, calculate baseline trajectory with no variations
        let mut baseline_solver = TrajectorySolver::new_with_station_presence(
            base_inputs.clone(),
            base_wind.clone(),
            atmosphere.clone(),
            station_presence,
        );
        baseline_solver.set_max_range(solver_max_range);
        let baseline_result = baseline_solver.solve()?;

        // Determine target distance: use explicit target or baseline max range
        let target_distance = params.target_distance.unwrap_or(baseline_result.max_range);

        // Get baseline position at target distance (interpolated)
        let baseline_at_target = baseline_result
            .position_at_range(target_distance)
            .ok_or("Could not interpolate baseline at target distance")?;

        // Create normal distributions for variations
        // Sample muzzle velocity as a DELTA and apply it after TrajectorySolver::new resolves the
        // powder-temperature model. Sampling an absolute value here let a powder curve overwrite
        // every draw in the constructor, collapsing the requested dispersion to zero (MBA-1176).
        let velocity_delta_dist = Normal::new(0.0, params.velocity_std_dev)
            .map_err(|e| format!("Invalid velocity distribution: {}", e))?;
        let angle_dist = Normal::new(base_inputs.muzzle_angle, params.angle_std_dev)
            .map_err(|e| format!("Invalid angle distribution: {}", e))?;
        let bc_dist = Normal::new(base_inputs.bc_value, params.bc_std_dev)
            .map_err(|e| format!("Invalid BC distribution: {}", e))?;
        // Direction uncertainty is an independent angular quantity in radians. Do not derive it from
        // wind-speed uncertainty: meters/second cannot supply an angular standard deviation.
        let wind_sampler = MonteCarloWindSampler::new(
            base_wind,
            params.wind_speed_std_dev,
            wind_direction_std_dev,
        )?;
        let azimuth_dist = Normal::new(base_inputs.azimuth_angle, params.azimuth_std_dev)
            .map_err(|e| format!("Invalid azimuth distribution: {}", e))?;

        Ok(Self {
            base_inputs,
            atmosphere,
            station_presence,
            solver_max_range,
            target_distance,
            baseline_at_target,
            velocity_delta_dist,
            angle_dist,
            bc_dist,
            wind_sampler,
            azimuth_dist,
        })
    }

    /// Draws one trial: six RNG draws, one trajectory solve, one recorded outcome.
    ///
    /// `None` means the trial produced nothing to record -- either the solve failed, or it
    /// succeeded but the target plane could not be interpolated despite being within range (a
    /// defensive branch). Both were a bare `continue` in the original loop, i.e. the trial was
    /// dropped rather than counted as a miss, and callers must preserve that.
    ///
    /// All six draws happen *before* the solve, so a dropped trial still consumes exactly six
    /// draws and the RNG stream stays aligned with a run in which it succeeded.
    fn sample_one_trial<R: rand::Rng + ?Sized>(&self, rng: &mut R) -> Option<TrialOutcome> {
        use rand_distr::Distribution;

        // Create varied inputs
        let mut inputs = self.base_inputs.clone();
        let muzzle_velocity_delta = self.velocity_delta_dist.sample(&mut *rng);
        inputs.muzzle_angle = self.angle_dist.sample(&mut *rng);
        inputs.bc_value = self.bc_dist.sample(&mut *rng).max(0.01);
        inputs.azimuth_angle = self.azimuth_dist.sample(&mut *rng); // Add horizontal variation

        // Create varied wind (now based on base wind conditions)
        let wind = self.wind_sampler.sample(&mut *rng);

        // Run trajectory. The sampled velocity delta is applied to the SOLVER's inputs, after
        // TrajectorySolver::new has resolved any powder-temperature model -- see the MBA-1176
        // note on `velocity_delta_dist` above.
        let mut solver = TrajectorySolver::new_with_station_presence(
            inputs,
            wind,
            self.atmosphere.clone(),
            self.station_presence,
        );
        solver.inputs.muzzle_velocity =
            (solver.inputs.muzzle_velocity + muzzle_velocity_delta).max(0.0);
        solver.set_max_range(self.solver_max_range);
        // Skip failed simulations
        let result = solver.solve().ok()?;

        // MBA-967: do NOT skip samples that fall short of the target. range/velocity are
        // recorded at GROUND IMPACT for EVERY sample, so "Mean Range" is the ground-impact
        // distribution — independent of target_distance and consistent with `trajectory`.
        // All three result vectors still grow together per sample, so the equal-length FFI
        // ABI (exposed under one count) is preserved.
        let impact_position = if result.max_range < self.target_distance {
            // This sample never reached the target plane -> definite miss. Keep the
            // encoded miss finite but far outside any practical target radius.
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0)
        } else {
            // defensive: drop the whole sample (keeps the result vectors aligned)
            let pos_at_target = result.position_at_range(self.target_distance)?;
            // Deviation from baseline at the SAME target distance (McCoy): X = downrange
            // (0 here), Y = vertical (elevation), Z = lateral (windage). Muzzle-angle
            // sampling already models vertical pointing dispersion, so do not add a
            // second independent vertical pointing draw here.
            Vector3::new(
                0.0,
                pos_at_target.y - self.baseline_at_target.y,
                pos_at_target.z - self.baseline_at_target.z,
            )
        };

        Some(TrialOutcome {
            range: result.max_range,
            impact_velocity: result.impact_velocity,
            impact_position,
        })
    }
}

/// Run a Monte Carlo simulation (backwards compatibility).
///
/// Presence-blind: `base_inputs`' temperature and pressure go through the legacy
/// default-sentinel rule (see [`TrajectorySolver::new`]). See
/// [`run_monte_carlo_with_station_presence`].
pub fn run_monte_carlo(
    base_inputs: BallisticInputs,
    params: MonteCarloParams,
) -> Result<MonteCarloResults, BallisticsError> {
    run_monte_carlo_with_direction_std_dev(base_inputs, params, 0.0)
}

/// Run Monte Carlo with an independent wind-direction standard deviation in radians.
///
/// The older [`run_monte_carlo`] entry point remains source compatible and delegates here with
/// zero direction uncertainty.
///
/// Presence-blind; see [`run_monte_carlo_with_station_presence`].
pub fn run_monte_carlo_with_direction_std_dev(
    base_inputs: BallisticInputs,
    params: MonteCarloParams,
    wind_direction_std_dev: f64,
) -> Result<MonteCarloResults, BallisticsError> {
    let base_wind = WindConditions {
        speed: params.base_wind_speed,
        direction: params.base_wind_direction,
        vertical_speed: 0.0,
    };
    run_monte_carlo_with_wind_and_direction_std_dev(
        base_inputs,
        base_wind,
        params,
        wind_direction_std_dev,
    )
}

/// Run a Monte Carlo simulation with an explicit base wind.
///
/// Presence-blind; see [`run_monte_carlo_with_station_presence`].
pub fn run_monte_carlo_with_wind(
    base_inputs: BallisticInputs,
    base_wind: WindConditions,
    params: MonteCarloParams,
) -> Result<MonteCarloResults, BallisticsError> {
    run_monte_carlo_with_wind_and_direction_std_dev(base_inputs, base_wind, params, 0.0)
}

/// Run Monte Carlo with explicit base wind and independent direction uncertainty in radians.
///
/// The older [`run_monte_carlo_with_wind`] entry point delegates here with zero direction
/// uncertainty, preserving its API while removing the former speed-to-angle unit conflation.
///
/// Presence-blind; see [`run_monte_carlo_with_station_presence`].
pub fn run_monte_carlo_with_wind_and_direction_std_dev(
    base_inputs: BallisticInputs,
    base_wind: WindConditions,
    params: MonteCarloParams,
    wind_direction_std_dev: f64,
) -> Result<MonteCarloResults, BallisticsError> {
    run_monte_carlo_with_station_presence(
        base_inputs,
        base_wind,
        params,
        wind_direction_std_dev,
        None,
        StationAtmospherePresence::NEITHER,
    )
}

/// Run Monte Carlo knowing which of `base_inputs`' temperature and pressure the caller
/// supplied (0.49.0).
///
/// `seed: None` draws from the process-global RNG, as
/// [`run_monte_carlo_with_wind_and_direction_std_dev`] does; `Some(seed)` seeds a `StdRng`,
/// as [`run_monte_carlo_with_wind_and_direction_std_dev_seeded`] does. Every trial and the
/// baseline solve resolve the station air with `station_presence` (see
/// [`TrajectorySolver::new_with_station_presence`]): a supplied temperature or pressure flies
/// as given, an omitted one keeps the legacy default-sentinel rule. With
/// [`StationAtmospherePresence::NEITHER`] this is bit-identical to those two functions.
pub fn run_monte_carlo_with_station_presence(
    base_inputs: BallisticInputs,
    base_wind: WindConditions,
    params: MonteCarloParams,
    wind_direction_std_dev: f64,
    seed: Option<u64>,
    station_presence: StationAtmospherePresence,
) -> Result<MonteCarloResults, BallisticsError> {
    match seed {
        None => {
            let mut rng = rand::rng();
            run_monte_carlo_with_wind_and_direction_std_dev_using_rng(
                base_inputs,
                base_wind,
                params,
                wind_direction_std_dev,
                station_presence,
                &mut rng,
            )
        }
        Some(seed) => {
            use rand::{rngs::StdRng, SeedableRng};
            let mut rng = StdRng::seed_from_u64(seed);
            run_monte_carlo_with_wind_and_direction_std_dev_using_rng(
                base_inputs,
                base_wind,
                params,
                wind_direction_std_dev,
                station_presence,
                &mut rng,
            )
        }
    }
}

/// Run Monte Carlo with an explicit PRNG seed, for deterministic/reproducible output.
///
/// Otherwise identical to [`run_monte_carlo_with_wind_and_direction_std_dev`], which draws
/// from the process-global RNG instead. Intended for callers that need repeatable results
/// across runs — e.g. tests, or a WEZ (Weapon Employment Zone, MBA-1317) sweep that a caller
/// wants to reproduce exactly while tuning target size or wind-call error.
///
/// Presence-blind; see [`run_monte_carlo_with_station_presence`].
pub fn run_monte_carlo_with_wind_and_direction_std_dev_seeded(
    base_inputs: BallisticInputs,
    base_wind: WindConditions,
    params: MonteCarloParams,
    wind_direction_std_dev: f64,
    seed: u64,
) -> Result<MonteCarloResults, BallisticsError> {
    run_monte_carlo_with_station_presence(
        base_inputs,
        base_wind,
        params,
        wind_direction_std_dev,
        Some(seed),
        StationAtmospherePresence::NEITHER,
    )
}

fn run_monte_carlo_with_wind_and_direction_std_dev_using_rng<R: rand::Rng + ?Sized>(
    base_inputs: BallisticInputs,
    base_wind: WindConditions,
    params: MonteCarloParams,
    wind_direction_std_dev: f64,
    station_presence: StationAtmospherePresence,
    rng: &mut R,
) -> Result<MonteCarloResults, BallisticsError> {
    let mut ranges = Vec::new();
    let mut impact_velocities = Vec::new();
    let mut impact_positions = Vec::new();

    let sampler = MonteCarloTrialSampler::new(
        base_inputs,
        &base_wind,
        &params,
        wind_direction_std_dev,
        station_presence,
    )?;

    for _ in 0..params.num_simulations {
        // A dropped trial pushes nothing at all, exactly as the original `continue` arms did,
        // so all three vectors stay equal-length (the FFI exposes them under one count) --
        // they are simply shorter than `num_simulations`.
        if let Some(outcome) = sampler.sample_one_trial(rng) {
            ranges.push(outcome.range);
            impact_velocities.push(outcome.impact_velocity);
            impact_positions.push(outcome.impact_position);
        }
    }

    if ranges.is_empty() {
        return Err("No successful simulations".into());
    }

    Ok(MonteCarloResults {
        ranges,
        impact_velocities,
        impact_positions,
    })
}

/// Schema version of [`AdaptiveMcReportV1`]'s JSON wire form.
pub const MC_ADAPTIVE_SCHEMA_VERSION_V1: u32 = 1;

/// The value [`AdaptiveMcReportV1::method`] always carries: Robbins' beta-binomial mixture
/// confidence sequence, revision 1.
///
/// Named so a consumer can branch on the estimator rather than on the schema version -- the
/// schema can gain fields without the statistics changing, and the statistics could be
/// replaced without the field set changing.
pub const MC_ADAPTIVE_METHOD_V1: &str = "anytime_beta_binomial_mixture_cs_v1";

/// The four disclosures every [`AdaptiveMcReportV1`] carries, in order.
///
/// These are stated in the payload itself rather than only in this crate's documentation,
/// because the payload is what travels: a consumer that renders a hit probability and an
/// interval has everything it needs to over-claim, and these four sentences are what stop it.
/// In order they disclose (0) that the interval covers sampling error only, not model error;
/// (1) that stopping early is legitimate here specifically because the sequence is
/// anytime-valid; (2) that the input dispersions are independent normals with no modeled
/// correlation; and (3) how the continuous statistics were accumulated and which denominator
/// the hit probability uses.
///
/// Pinned per-index, full-string, by
/// `monte_carlo_seeded_tests::adaptive_report_carries_schema_method_and_all_four_assumptions`.
pub const MC_ADAPTIVE_ASSUMPTIONS_V1: [&str; 4] = [
    "Sampling uncertainty only: intervals cover Monte Carlo sampling error, not model error in the trajectory solver or its inputs.",
    "Anytime-valid stopping: the beta-binomial mixture confidence sequence keeps its coverage guarantee despite stopping the moment the target half-width is met.",
    "Input dispersions are the independent normal distributions declared in MonteCarloParams; correlations between inputs are not modeled.",
    "Continuous statistics are streaming Welford moments over trials that reached the target plane, reported with sample (n-1) standard deviations; hit probability's denominator includes all trials.",
];

/// How precise the hit probability has to get, and how much sampling may be spent getting
/// there.
///
/// [`Default`] reproduces the legacy fixed-count run's sample size as the *floor*
/// (`min_samples: 1_000`, which is [`MonteCarloParams::default`]'s `num_simulations`) and then
/// keeps going, in batches, until the interval is tight enough or the ceiling is hit.
#[derive(Debug, Clone)]
pub struct McConvergence {
    /// Confidence level of the reported interval.
    pub level: ConfidenceLevel,
    /// Stop once the confidence sequence's half-width is at or below this, in probability
    /// units. `0.02` means "the hit probability is known to about +-2 percentage points".
    pub target_half_width: f64,
    /// Never stop before this many trials, even if the interval is already tight. Guards
    /// against an early run of all-hits or all-misses producing a narrow interval off a
    /// handful of trials.
    pub min_samples: u64,
    /// Never run more than this many trials, even if the interval is still wide. This is what
    /// bounds the wall time of an unreachable `target_half_width`.
    pub max_samples: u64,
    /// How many trials to run between convergence checks. Larger batches check less often (a
    /// `bounds()` call is two 200-step bisections); smaller batches can stop sooner.
    pub batch_size: u64,
}

impl Default for McConvergence {
    fn default() -> Self {
        Self {
            level: ConfidenceLevel::P95,
            target_half_width: 0.02,
            min_samples: 1_000,
            max_samples: 100_000,
            batch_size: 500,
        }
    }
}

impl McConvergence {
    /// Rejects a configuration that cannot produce a meaningful run, naming the offending
    /// field.
    ///
    /// Checked once up front rather than defended against inside the loop: a zero
    /// `batch_size` would spin forever making no progress, and a non-positive or `NaN`
    /// `target_half_width` can never be met, so both would surface as a hang or a silent
    /// max-samples cap instead of an error the caller can read. `NaN` is caught by the
    /// `is_finite` test -- `NaN <= 0.0` is `false`, so a bare comparison would let it through.
    pub fn validate(&self) -> Result<(), String> {
        if !self.target_half_width.is_finite() || self.target_half_width <= 0.0 {
            return Err(format!(
                "McConvergence.target_half_width must be a finite value greater than zero (got {})",
                self.target_half_width
            ));
        }
        if self.batch_size == 0 {
            return Err("McConvergence.batch_size must be greater than zero".to_string());
        }
        if self.max_samples == 0 {
            return Err("McConvergence.max_samples must be greater than zero".to_string());
        }
        if self.max_samples < self.min_samples {
            return Err(format!(
                "McConvergence.max_samples ({}) must be at least McConvergence.min_samples ({})",
                self.max_samples, self.min_samples
            ));
        }
        Ok(())
    }
}

/// Why an adaptive run stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum McStopReason {
    /// The confidence sequence reached [`McConvergence::target_half_width`]. The reported
    /// precision is the requested precision.
    TargetHalfWidthMet,
    /// [`McConvergence::max_samples`] was exhausted first. The interval is whatever that many
    /// trials bought -- read `ci_low`/`ci_high`, not just `hit_probability`.
    MaxSamplesReached,
}

/// The result of a confidence-controlled Monte Carlo run.
///
/// Produced by [`run_monte_carlo_adaptive_seeded`]. Unlike [`MonteCarloResults`] this retains
/// no per-trial data at all: the continuous quantities arrive as streaming [`Welford`] moments
/// and the hit/miss counts as a running confidence sequence, so a 100,000-trial run costs the
/// same memory as a 1,000-trial one.
#[derive(Debug, Clone, serde::Serialize)]
pub struct AdaptiveMcReportV1 {
    /// Always [`MC_ADAPTIVE_SCHEMA_VERSION_V1`].
    pub schema_version: u32,
    /// Always [`MC_ADAPTIVE_METHOD_V1`].
    pub method: String,
    /// Always the four sentences of [`MC_ADAPTIVE_ASSUMPTIONS_V1`], in order.
    pub assumptions: Vec<String>,
    /// Confidence level of `ci_low`/`ci_high`, as a whole-number percentage.
    pub confidence_percent: u32,
    /// Point estimate `S / n`: hits over all trials, including trials that never reached the
    /// target plane.
    pub hit_probability: f64,
    /// Lower bound of the anytime-valid interval.
    pub ci_low: f64,
    /// Upper bound of the anytime-valid interval.
    pub ci_high: f64,
    /// Trials actually folded into the statistics (`n`).
    pub samples: u64,
    /// Trials *drawn*, including any the solver could not complete.
    ///
    /// `attempts - samples` is the drop count. It is normally zero, and equals `samples`
    /// whenever it is -- but without this field a run with a 40% solver-failure rate is
    /// indistinguishable in the payload from a clean one at the same `samples`, which is the
    /// one thing `samples` alone cannot tell you. `attempts` is also what
    /// [`McConvergence::max_samples`] caps, so [`McStopReason::MaxSamplesReached`] always has
    /// `attempts == max_samples` -- but the reverse does not hold: a
    /// [`McStopReason::TargetHalfWidthMet`] stop on the very last batch can reach the same
    /// equality, so `attempts == max_samples` alone does not identify the stop reason.
    pub attempts: u64,
    /// Trials that reached the target plane -- the population behind the three at-target
    /// statistics below, and the `n` in their `n-1` standard deviations.
    ///
    /// This is the magnitude behind the asymmetry `assumptions[3]` discloses qualitatively:
    /// `mean_drop_at_target_m`, `mean_wind_drift_at_target_m` and `mean_impact_velocity_mps`
    /// describe these `arrivals` trials, while `hit_probability` is over all `samples` (a
    /// trial that fell short is a definite miss, so it is in that denominator but has no
    /// measured position to contribute). With `arrivals` well below `samples`, the at-target
    /// statistics describe only part of the run and this field is what says so.
    ///
    /// The fixed-count path exposes the same information as
    /// [`MonteCarloResults::target_arrival_count`] and
    /// [`MonteCarloResults::target_shortfall_fraction`]; `samples - arrivals` is the shortfall
    /// count and `1 - arrivals / samples` the shortfall fraction.
    pub arrivals: u64,
    /// Why the run stopped. Serializes as `"target_half_width_met"` / `"max_samples_reached"`.
    pub stop_reason: McStopReason,
    /// Hit-zone radius the probability was computed against.
    pub hit_radius_m: f64,
    /// Resolved target plane: `params.target_distance` if given, else the baseline's max range.
    pub target_distance_m: f64,
    /// Mean ground-impact velocity over trials that reached the target plane.
    ///
    /// The velocity is the one the legacy path records: speed at *ground impact*, not at the
    /// target plane (MBA-967). Only the conditioning is on reaching the plane.
    pub mean_impact_velocity_mps: f64,
    /// Sample (`n-1`) standard deviation of the above. `0.0` for fewer than two such trials.
    pub std_impact_velocity_mps: f64,
    /// Mean *vertical deviation from the baseline point of aim* at the target plane, in
    /// meters, positive high.
    ///
    /// Named "drop" for continuity with the rest of the API, but it is a deviation from the
    /// undispersed baseline, not a drop from the bore line: with symmetric input dispersions
    /// its expectation is near zero and the informative number is
    /// [`std_drop_at_target_m`](Self::std_drop_at_target_m).
    pub mean_drop_at_target_m: f64,
    /// Sample (`n-1`) standard deviation of the vertical deviation -- the run's vertical
    /// dispersion at the target.
    pub std_drop_at_target_m: f64,
    /// Mean lateral deviation from the baseline point of aim at the target plane, in meters.
    /// The same "deviation, not absolute" caveat as `mean_drop_at_target_m` applies.
    pub mean_wind_drift_at_target_m: f64,
    /// Sample (`n-1`) standard deviation of the lateral deviation -- the run's horizontal
    /// dispersion at the target.
    pub std_wind_drift_at_target_m: f64,
}

/// Runs a Monte Carlo hit-probability estimate that decides its own sample size, from an
/// explicit seed.
///
/// # What this buys over the fixed-count path
///
/// [`run_monte_carlo_with_wind_and_direction_std_dev_seeded`] runs exactly
/// `params.num_simulations` trials and reports a point estimate; whether that count was enough
/// is left to the caller to guess. This instead runs until the answer is as precise as the
/// caller asked for, and reports the achieved precision either way. **`params.num_simulations`
/// is ignored here** -- the sample count comes from `convergence`, and
/// [`McConvergence::min_samples`] defaults to the same `1_000` so the floor matches the legacy
/// default.
///
/// # Why the interval is anytime-valid
///
/// Stopping when the interval looks tight enough is optional stopping, and a fixed-`n`
/// interval (Wilson, Wald, anything) checked repeatedly that way has no coverage guarantee:
/// the error rate grows with the number of peeks. [`BernoulliConfidenceSequence`] is instead
/// valid at every `n` simultaneously, so a data-dependent stopping rule is legitimate. The
/// price is a strictly wider interval at any given `n` than the fixed-`n`
/// [`MonteCarloResults::hit_probability_wilson`] would report on the same counts. Paying it is
/// the point.
///
/// # The trial is the same trial
///
/// Each trial is `MonteCarloTrialSampler::sample_one_trial` (crate-internal), the same body
/// and the same six-draw sequence the legacy loop runs, and the hit test is
/// [`MonteCarloResults::position_is_hit`], the same predicate
/// [`MonteCarloResults::hit_probability`] counts with. A trial that never reached the target
/// plane is a definite miss and stays in the denominator, exactly as it does there. Wind
/// direction is not dispersed: [`MonteCarloParams`] has no direction-sigma field, so this
/// passes `0.0`, matching [`run_monte_carlo_with_wind`].
///
/// # Sample accounting
///
/// Trials are run in batches of [`McConvergence::batch_size`] (the last batch truncated so the
/// ceiling is never overshot), and the stopping rule is evaluated after each batch: stop with
/// [`McStopReason::TargetHalfWidthMet`] once at least `min_samples` trials are in *and* the
/// half-width is at or below `target_half_width`; stop with
/// [`McStopReason::MaxSamplesReached`] once `max_samples` trials have been attempted.
///
/// The report carries three cardinalities, and they are three different numbers:
///
/// * `attempts` -- trials drawn. This is what `max_samples` caps.
/// * `samples` -- trials that produced an outcome, i.e. the `n` behind `hit_probability` and
///   the confidence interval.
/// * `arrivals` -- trials that reached the target plane, i.e. the `n` behind the three
///   at-target statistics.
///
/// `attempts >= samples >= arrivals` always. A trial whose solve fails is dropped rather than
/// counted as a miss -- the legacy loop's behaviour, preserved so the two paths cannot
/// disagree about what a solver failure means -- but it still consumes an attempt, so it
/// shows up as `attempts > samples`. With no dropped trials the two are equal, which is the
/// normal case; when they differ, `samples` can finish below `min_samples`, and the honest
/// report of that is `MaxSamplesReached` with the smaller `n` and the correspondingly wider
/// interval. A trial that solved but fell short of the target plane is a definite miss: it is
/// a sample (in `hit_probability`'s denominator) but not an arrival, so it shows up as
/// `samples > arrivals`. A run in which *every* trial was dropped is an error, not a report.
///
/// # `hit_radius_m` is not validated
///
/// Every [`McConvergence`] field is `Err`-checked up front, but `hit_radius_m` itself is not:
/// a `NaN` or negative radius makes [`MonteCarloResults::position_is_hit`] false for every
/// trial, yielding `p = 0.0` with a tight interval and (usually) a
/// [`McStopReason::TargetHalfWidthMet`] stop rather than an error. This is deliberate, not an
/// oversight -- it matches [`MonteCarloResults::hit_probability`]'s equally lenient legacy
/// posture on the same input, so this path cannot diverge from the fixed-count one over how a
/// bad radius is treated.
///
/// # Errors
///
/// Returns `Err` if `convergence` is not usable ([`McConvergence::validate`], which names the
/// offending field), if the baseline solve or an input distribution is invalid, or if no trial
/// at all produced an outcome.
///
/// Presence-blind: `base_inputs`' temperature and pressure go through the legacy
/// default-sentinel rule. See [`run_monte_carlo_adaptive_seeded_with_station_presence`].
pub fn run_monte_carlo_adaptive_seeded(
    base_inputs: &BallisticInputs,
    base_wind: &WindConditions,
    params: &MonteCarloParams,
    convergence: &McConvergence,
    hit_radius_m: f64,
    seed: u64,
) -> Result<AdaptiveMcReportV1, String> {
    run_monte_carlo_adaptive_seeded_with_station_presence(
        base_inputs,
        base_wind,
        params,
        convergence,
        hit_radius_m,
        seed,
        StationAtmospherePresence::NEITHER,
    )
}

/// [`run_monte_carlo_adaptive_seeded`] knowing which of `base_inputs`' temperature and
/// pressure the caller supplied (0.49.0). A supplied value flies as given, an omitted one keeps
/// the legacy default-sentinel rule; [`StationAtmospherePresence::NEITHER`] is bit-identical to
/// [`run_monte_carlo_adaptive_seeded`].
pub fn run_monte_carlo_adaptive_seeded_with_station_presence(
    base_inputs: &BallisticInputs,
    base_wind: &WindConditions,
    params: &MonteCarloParams,
    convergence: &McConvergence,
    hit_radius_m: f64,
    seed: u64,
    station_presence: StationAtmospherePresence,
) -> Result<AdaptiveMcReportV1, String> {
    use rand::{rngs::StdRng, SeedableRng};

    convergence.validate()?;

    // `wind_direction_std_dev = 0.0`: MonteCarloParams carries no direction sigma, so this
    // matches `run_monte_carlo_with_wind`'s treatment rather than inventing one.
    let sampler = MonteCarloTrialSampler::new(
        base_inputs.clone(),
        base_wind,
        params,
        0.0,
        station_presence,
    )
    .map_err(|e| e.to_string())?;

    let mut rng = StdRng::seed_from_u64(seed);
    let mut hits_cs = BernoulliConfidenceSequence::new(convergence.level);
    let mut impact_velocity = Welford::new();
    let mut drop_at_target = Welford::new();
    let mut drift_at_target = Welford::new();

    let mut attempts: u64 = 0;
    let mut stop_reason = McStopReason::MaxSamplesReached;

    while attempts < convergence.max_samples {
        // Truncate the final batch so `max_samples` is a ceiling on attempts, not a threshold
        // the last batch may overshoot.
        let batch = convergence
            .batch_size
            .min(convergence.max_samples - attempts);
        let mut batch_hits: u64 = 0;
        let mut batch_trials: u64 = 0;

        for _ in 0..batch {
            attempts += 1;
            let Some(outcome) = sampler.sample_one_trial(&mut rng) else {
                continue; // dropped trial: not a miss, not a sample (see the legacy loop)
            };
            batch_trials += 1;
            if MonteCarloResults::position_is_hit(&outcome.impact_position, hit_radius_m) {
                batch_hits += 1;
            }
            // Continuous statistics are conditioned on arrival: a shortfall marker is a
            // placeholder, not a measured position, and folding it in would drag the moments
            // toward TARGET_NOT_REACHED_SENTINEL_M. It still counts as a miss above.
            if MonteCarloResults::position_reached_target(&outcome.impact_position) {
                impact_velocity.push(outcome.impact_velocity);
                drop_at_target.push(outcome.impact_position.y);
                drift_at_target.push(outcome.impact_position.z);
            }
        }

        hits_cs.update_batch(batch_hits, batch_trials);

        if hits_cs.trials() >= convergence.min_samples
            && hits_cs.half_width() <= convergence.target_half_width
        {
            stop_reason = McStopReason::TargetHalfWidthMet;
            break;
        }
    }

    let samples = hits_cs.trials();
    if samples == 0 {
        return Err("No successful simulations".to_string());
    }
    let (ci_low, ci_high) = hits_cs.bounds();

    Ok(AdaptiveMcReportV1 {
        schema_version: MC_ADAPTIVE_SCHEMA_VERSION_V1,
        method: MC_ADAPTIVE_METHOD_V1.to_string(),
        assumptions: MC_ADAPTIVE_ASSUMPTIONS_V1
            .iter()
            .map(|s| s.to_string())
            .collect(),
        confidence_percent: convergence.level.as_percent(),
        hit_probability: hits_cs.successes() as f64 / samples as f64,
        ci_low,
        ci_high,
        samples,
        attempts,
        // All three at-target accumulators are fed under one guard, in one block, so their
        // counts are equal by construction; reading the population off one of them binds this
        // field to the actual Welford `n` rather than to a parallel counter that could drift.
        arrivals: drop_at_target.count(),
        stop_reason,
        hit_radius_m,
        target_distance_m: sampler.target_distance,
        mean_impact_velocity_mps: impact_velocity.mean(),
        std_impact_velocity_mps: impact_velocity.sample_std(),
        mean_drop_at_target_m: drop_at_target.mean(),
        std_drop_at_target_m: drop_at_target.sample_std(),
        mean_wind_drift_at_target_m: drift_at_target.mean(),
        std_wind_drift_at_target_m: drift_at_target.sample_std(),
    })
}

/// Calculate the zero angle for a target. Like every zero in this crate it leaves out the shot's
/// Coriolis ([`BallisticInputs::rifle_zero_inputs`]): the inputs' `enable_coriolis`, `latitude`
/// and `shot_azimuth` do not change it.
pub fn calculate_zero_angle(
    inputs: BallisticInputs,
    target_distance: f64,
    target_height: f64,
) -> Result<f64, BallisticsError> {
    calculate_zero_angle_with_conditions(
        inputs,
        target_distance,
        target_height,
        WindConditions::default(),
        AtmosphericConditions::default(),
    )
}

/// Solve the bore angle that crosses the line of sight at `target_distance`.
///
/// Presence-blind: `atmosphere` goes through the legacy default-sentinel rule (see
/// [`TrajectorySolver::new`]). See [`calculate_zero_angle_with_station_presence`].
pub fn calculate_zero_angle_with_conditions(
    inputs: BallisticInputs,
    target_distance: f64,
    target_height: f64,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
) -> Result<f64, BallisticsError> {
    calculate_zero_angle_with_station_presence(
        inputs,
        target_distance,
        target_height,
        wind,
        atmosphere,
        StationAtmospherePresence::NEITHER,
    )
}

/// [`calculate_zero_angle_with_conditions`] knowing which of `atmosphere`'s temperature and
/// pressure the caller supplied (0.49.0); see [`TrajectorySolver::new_with_station_presence`].
/// [`StationAtmospherePresence::NEITHER`] is bit-identical to the presence-blind function, and
/// [`StationAtmospherePresence::BOTH`] to [`calculate_zero_angle_with_resolved_conditions`].
pub fn calculate_zero_angle_with_station_presence(
    inputs: BallisticInputs,
    target_distance: f64,
    target_height: f64,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
    station_presence: StationAtmospherePresence,
) -> Result<f64, BallisticsError> {
    let mut solver =
        TrajectorySolver::new_with_station_presence(inputs, wind, atmosphere, station_presence);
    solver.calculate_and_set_zero_angle(target_distance, target_height, ZeroTargetFrame::SightLine)
}

/// [`calculate_zero_angle_with_conditions`] for a presence-aware caller that has already
/// resolved station temperature/pressure (MBA-1397; e.g. reduced a declared QNH via
/// [`crate::atmosphere::resolve_station_conditions_with_presence`]). Unlike the base
/// function, `atmosphere`'s temperature/pressure are trusted as-is and never re-interpreted
/// through the legacy default-sentinel heuristic.
pub fn calculate_zero_angle_with_resolved_conditions(
    inputs: BallisticInputs,
    target_distance: f64,
    target_height: f64,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
) -> Result<f64, BallisticsError> {
    let mut solver =
        TrajectorySolver::new_with_resolved_station_atmosphere(inputs, wind, atmosphere);
    solver.calculate_and_set_zero_angle(target_distance, target_height, ZeroTargetFrame::SightLine)
}

/// Generous solve envelope for [`calculate_zero_range_from_angle_with_conditions`] /
/// [`calculate_zero_range_from_angle_with_resolved_conditions`] (MBA-1402): a "zero" bore angle
/// is a near-horizontal shot, so its far line-of-sight crossing sits well inside this even at
/// extended small-arms ranges. Double the engine's own default 1000 m solve envelope
/// ([`TrajectorySolver::new`]) rather than something scaled to an (unknown, being solved for)
/// target distance; `solve()` still stops at ground impact well before this in the typical
/// case, so the larger envelope costs effectively nothing.
pub const ZERO_RANGE_FROM_ANGLE_MAX_RANGE_M: f64 = 2000.0;

/// Solve the zero RANGE(S) that a fixed bore angle produces. Runs the trajectory at
/// `zero_angle_rad` and returns BOTH line-of-sight crossings it finds, as
/// [`ZeroCrossings`] — a rifle sighted above the bore generally crosses a level line of
/// sight twice on a rising shot (near, ascending, close to the muzzle; far, descending past
/// the apex).
///
/// **This is NOT the exact inverse of [`calculate_zero_angle_with_conditions`].** A single
/// bore angle generally implies two valid zero distances (the classic 25/300-yard
/// battle-zero relationship is exactly this: one angle, two zeros), and
/// [`calculate_zero_angle_with_conditions`]'s own choice of root depends on which target
/// distance it was asked to solve for. Round-tripping a solved angle back through this
/// function recovers the ORIGINAL distance as one of the two returned crossings, not
/// necessarily as `far_m` specifically — for short/flat zeros the forward solver's answer is
/// often the NEAR crossing.
///
/// Presence-blind: `atmosphere` goes through the legacy default-sentinel rule. See
/// [`calculate_zero_range_from_angle_with_station_presence`].
pub fn calculate_zero_range_from_angle_with_conditions(
    inputs: BallisticInputs,
    zero_angle_rad: f64,
    target_height: f64,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
) -> Result<ZeroCrossings, BallisticsError> {
    calculate_zero_range_from_angle_with_station_presence(
        inputs,
        zero_angle_rad,
        target_height,
        wind,
        atmosphere,
        StationAtmospherePresence::NEITHER,
    )
}

/// [`calculate_zero_range_from_angle_with_conditions`] knowing which of `atmosphere`'s
/// temperature and pressure the caller supplied (0.49.0); see
/// [`TrajectorySolver::new_with_station_presence`]. [`StationAtmospherePresence::NEITHER`] is
/// bit-identical to the presence-blind function.
pub fn calculate_zero_range_from_angle_with_station_presence(
    inputs: BallisticInputs,
    zero_angle_rad: f64,
    target_height: f64,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
    station_presence: StationAtmospherePresence,
) -> Result<ZeroCrossings, BallisticsError> {
    let mut solver =
        TrajectorySolver::new_with_station_presence(inputs, wind, atmosphere, station_presence);
    solver.set_max_range(ZERO_RANGE_FROM_ANGLE_MAX_RANGE_M);
    solver.find_zero_range(zero_angle_rad, target_height, ZeroTargetFrame::SightLine)
}

/// [`calculate_zero_range_from_angle_with_conditions`] for a presence-aware caller that has
/// already resolved station temperature/pressure — same relationship as
/// [`calculate_zero_angle_with_resolved_conditions`] has to
/// [`calculate_zero_angle_with_conditions`] (MBA-1397 pattern). See that function's doc
/// comment for why this returns both crossings rather than a single "the" zero range.
pub fn calculate_zero_range_from_angle_with_resolved_conditions(
    inputs: BallisticInputs,
    zero_angle_rad: f64,
    target_height: f64,
    wind: WindConditions,
    atmosphere: AtmosphericConditions,
) -> Result<ZeroCrossings, BallisticsError> {
    let mut solver =
        TrajectorySolver::new_with_resolved_station_atmosphere(inputs, wind, atmosphere);
    solver.set_max_range(ZERO_RANGE_FROM_ANGLE_MAX_RANGE_M);
    solver.find_zero_range(zero_angle_rad, target_height, ZeroTargetFrame::SightLine)
}

/// What a BC estimate is fit against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BcFitMode {
    /// Data points are `(distance_m, drop_m)` — the classic drop-curve fit.
    Drop,
    /// Data points are `(distance_m, velocity_mps)` — a velocity-retention fit,
    /// which is immune to zero / sight-height / launch-angle error.
    Velocity,
}

/// The result of a single BC fit (one drag model, one fit basis).
#[derive(Debug, Clone, Copy)]
pub struct BcEstimate {
    /// The estimated ballistic coefficient.
    pub bc: f64,
    /// RMS residual across the data points, in fit units (meters of drop, or m/s of speed).
    pub rms_error: f64,
    /// Which standard drag model this BC is referenced to.
    pub drag_model: DragModel,
    /// Whether the fit was against drop or velocity data.
    pub mode: BcFitMode,
    /// True if the best fit landed at the edge of the physical BC search range — i.e. the
    /// data did not pin down an interior optimum (too sparse/short-range, or wrong units /
    /// atmosphere / zero). The reported `bc` is then a floor/ceiling, not a real estimate.
    pub at_bound: bool,
}

/// Interpolate the fitted quantity (drop in meters, or speed in m/s) at a downrange
/// distance from a solved trajectory. `None` if the trajectory never reaches `target_dist`.
///
/// `drop_offset` is subtracted-from convention: for `Drop` the returned value is
/// `drop_offset - y`. With `drop_offset = 0` this is bore-referenced drop (flat fire);
/// with `drop_offset = sight_height` and a zeroed trajectory it is drop below the
/// (horizontal) line of sight — i.e. dope-card drop.
fn fit_value_at(
    points: &[TrajectoryPoint],
    target_dist: f64,
    mode: BcFitMode,
    drop_offset: f64,
) -> Option<f64> {
    let val = |p: &TrajectoryPoint| match mode {
        BcFitMode::Drop => drop_offset - p.position.y,
        BcFitMode::Velocity => p.velocity_magnitude,
    };
    for i in 0..points.len() {
        if points[i].position.x >= target_dist {
            if i == 0 {
                return Some(val(&points[0]));
            }
            let p1 = &points[i - 1];
            let p2 = &points[i];
            let dx = p2.position.x - p1.position.x;
            if dx.abs() < 1e-9 {
                return Some(val(p2));
            }
            let t = (target_dist - p1.position.x) / dx;
            return Some(val(p1) + t * (val(p2) - val(p1)));
        }
    }
    None
}

fn fit_residual_sse(
    trajectory: &[TrajectoryPoint],
    observations: &[(f64, f64)],
    mode: BcFitMode,
    drop_offset: f64,
) -> Option<f64> {
    if observations.is_empty() {
        return None;
    }
    let mut total = 0.0;
    for (target_dist, target_val) in observations {
        // Scores are comparable only when every candidate contains every residual term.
        // Reject a trajectory that terminates before even one observation (MBA-1178).
        let value = fit_value_at(trajectory, *target_dist, mode, drop_offset)?;
        let error = value - target_val;
        total += error * error;
    }
    Some(total)
}

/// Estimate a BC by fitting a simulated trajectory to measured data, for a chosen drag
/// model (G1, G7, …) and fit basis (drop or velocity). Uses a coarse 0.01 sweep over
/// plausible BCs followed by a 0.001 local refine around the coarse best.
///
/// `points` are `(distance_m, value_m_or_mps)` where the second element is drop in meters
/// (`BcFitMode::Drop`) or remaining speed in m/s (`BcFitMode::Velocity`).
///
/// The fit runs under `atmosphere` — BC is only meaningful relative to the air density the
/// data was measured at, so this must match the conditions the drop/velocity came from
/// (pass ICAO standard for a standard-atmosphere dope card).
///
/// `zero_range` selects the drop reference frame (ignored for velocity fits):
/// - `None` → **bore-referenced**: flat 0° fire, drop below the extended bore axis.
/// - `Some(range_m)` → **sight/dope-card-referenced**: the trajectory is zeroed at
///   `range_m` (using `sight_height`), and drop is measured below the horizontal line of
///   sight — i.e. exactly what a dope card zeroed at that range prints.
///
/// Presence-blind: `atmosphere` goes through the legacy default-sentinel rule. See
/// [`estimate_bc_fit_with_station_presence`].
#[allow(clippy::too_many_arguments)] // Public compatibility API; grouping would be breaking.
pub fn estimate_bc_fit(
    velocity: f64,
    mass: f64,
    diameter: f64,
    points: &[(f64, f64)],
    drag_model: DragModel,
    mode: BcFitMode,
    atmosphere: AtmosphericConditions,
    zero_range: Option<f64>,
    sight_height: f64,
) -> Result<BcEstimate, BallisticsError> {
    estimate_bc_fit_with_station_presence(
        velocity,
        mass,
        diameter,
        points,
        drag_model,
        mode,
        atmosphere,
        zero_range,
        sight_height,
        StationAtmospherePresence::NEITHER,
    )
}

/// [`estimate_bc_fit`] knowing which of `atmosphere`'s temperature and pressure the caller
/// supplied (0.49.0): a supplied value is the air the data was shot in, whatever its value.
/// [`StationAtmospherePresence::NEITHER`] is bit-identical to [`estimate_bc_fit`].
///
/// An out-of-range humidity, or air that cannot exist, is refused before the search with the
/// solver's own field-named error (0.50.0), not reported as data no BC fits.
#[allow(clippy::too_many_arguments)] // Mirrors estimate_bc_fit plus the presence.
pub fn estimate_bc_fit_with_station_presence(
    velocity: f64,
    mass: f64,
    diameter: f64,
    points: &[(f64, f64)],
    drag_model: DragModel,
    mode: BcFitMode,
    atmosphere: AtmosphericConditions,
    zero_range: Option<f64>,
    sight_height: f64,
    station_presence: StationAtmospherePresence,
) -> Result<BcEstimate, BallisticsError> {
    if points.is_empty() {
        return Err(BallisticsError::from(
            "No data points provided for BC estimation.".to_string(),
        ));
    }
    // The fit's air goes through the solver's own station check once, up front. The sweep below
    // drops every trial that fails, so without this an out-of-range
    // humidity or air that cannot exist would come back as "Unable to estimate BC from provided
    // data", which blames the data for the air.
    TrajectorySolver::new_with_station_presence(
        BallisticInputs::default(),
        WindConditions::default(),
        atmosphere.clone(),
        station_presence,
    )
    .station_air()?;
    let max_dist = points.iter().map(|(d, _)| *d).fold(0.0_f64, f64::max);
    // For a zeroed drop fit, drop is below the horizontal LOS which sits `sight_height`
    // above the bore at the muzzle: drop = sight_height - y. Bore-referenced fits use 0.
    let drop_offset = if zero_range.is_some() {
        sight_height
    } else {
        0.0
    };

    // Sum of squared residuals for a trial BC; None unless the solve reaches ALL data points.
    let sse = |bc_value: f64| -> Result<Option<f64>, BallisticsError> {
        let mut inputs = BallisticInputs {
            muzzle_velocity: velocity,
            bc_value,
            bc_type: drag_model,
            bullet_mass: mass,
            bullet_diameter: diameter,
            sight_height,
            ..Default::default()
        };
        // Zeroed fit: tilt the bore so the bullet crosses LOS at the zero range, so the
        // downrange drops match a dope card zeroed there. Bore fit leaves muzzle_angle = 0.
        if let Some(zr) = zero_range {
            // MBA-1130: zero to the LINE OF SIGHT (y = sight_height) at the zero range,
            // not the bore line (y = 0). Drop is measured as `drop_offset - y` with
            // drop_offset = sight_height, so a bore-referenced zero left drop != 0 at the
            // zero range and the drop-fit no longer round-tripped to the true BC. This
            // matches how range-table / come-up / dope-card generation zero.
            let za = calculate_zero_angle_with_station_presence(
                inputs.clone(),
                zr,
                sight_height,
                WindConditions::default(),
                atmosphere.clone(),
                station_presence,
            )?;
            inputs.muzzle_angle = za;
        }
        let mut solver = TrajectorySolver::new_with_station_presence(
            inputs,
            WindConditions::default(),
            atmosphere.clone(),
            station_presence,
        );
        solver.set_max_range(max_dist * 1.5);
        let result = solver.solve()?;
        Ok(fit_residual_sse(&result.points, points, mode, drop_offset))
    };

    // Physical BC search range, per drag model. Real G7 BCs top out well under 0.5 (0.7 is
    // a generous ceiling); G1 BCs run higher. Keeping G7 out of G1 territory means a fit
    // that runs to the ceiling reports a sane bound, not a nonsensical 1.2.
    let (bc_min, bc_max) = match drag_model {
        DragModel::G7 => (0.05, 0.70),
        _ => (0.10, 1.20),
    };

    // Coarse sweep across the physical range.
    let mut best_bc = f64::NAN;
    let mut best_sse = f64::MAX;
    let mut air_refusal = None;
    let mut bc = bc_min;
    while bc <= bc_max + 1e-9 {
        match sse(bc) {
            Ok(Some(s)) if s < best_sse => {
                best_sse = s;
                best_bc = bc;
            }
            Err(error) if error.atmosphere_error().is_some() => {
                air_refusal.get_or_insert(error);
            }
            _ => {}
        }
        bc += 0.01;
    }
    if !best_bc.is_finite() {
        // A failed trial does not disqualify a successful fit. If none succeeded, keep the
        // actual air refusal so the caller can name the station reading it supplied.
        if let Some(error) = air_refusal {
            return Err(error);
        }
        return Err(BallisticsError::from(
            "Unable to estimate BC from provided data. Check that the values and units are correct."
                .to_string(),
        ));
    }

    // Local refine at 0.001 resolution around the coarse best (kept within the range).
    let lo = (best_bc - 0.01).max(bc_min);
    let hi = (best_bc + 0.01).min(bc_max);
    let mut bc = lo;
    while bc <= hi + 1e-9 {
        if let Ok(Some(s)) = sse(bc) {
            if s < best_sse {
                best_sse = s;
                best_bc = bc;
            }
        }
        bc += 0.001;
    }

    // A solution sitting on the search boundary means the data didn't determine an interior
    // optimum — the fit ran to the floor/ceiling. Flag it so callers don't trust the number.
    let at_bound = best_bc <= bc_min + 0.011 || best_bc >= bc_max - 0.011;
    // fit_residual_sse rejects partial trajectories, so best_sse contains exactly one residual
    // per input point and this denominator is also the honest matched-point count.
    let rms_error = (best_sse / points.len() as f64).sqrt();
    Ok(BcEstimate {
        bc: best_bc,
        rms_error,
        drag_model,
        mode,
        at_bound,
    })
}

/// Estimate a G1 BC from a drop curve. Back-compatible wrapper over [`estimate_bc_fit`];
/// `points` are `(distance_m, drop_m)`.
pub fn estimate_bc_from_trajectory(
    velocity: f64,
    mass: f64,
    diameter: f64,
    points: &[(f64, f64)], // (distance, drop) pairs
) -> Result<f64, BallisticsError> {
    estimate_bc_fit(
        velocity,
        mass,
        diameter,
        points,
        DragModel::G1,
        BcFitMode::Drop,
        AtmosphericConditions::default(),
        None,
        0.05,
    )
    .map(|e| e.bc)
}

// Add rand dependencies for Monte Carlo
use rand;
use rand_distr;

#[cfg(test)]
mod mba737_powder_resolution_tests {
    use super::*;

    #[test]
    fn linear_model_cold_powder_subtracts() {
        // 0.5486 m/s per degC (1 fps/degF), shot day 10 C below the 21.1 C reference.
        let v = resolve_powder_adjusted_velocity(823.0, 11.1, true, 0.5486, 21.1, None, None);
        assert!((v - (823.0 + 0.5486 * (11.1 - 21.1))).abs() < 1e-12);
        assert!(v < 823.0);
    }

    #[test]
    fn linear_model_hot_powder_adds() {
        let v = resolve_powder_adjusted_velocity(823.0, 31.1, true, 0.5486, 21.1, None, None);
        assert!((v - (823.0 + 0.5486 * 10.0)).abs() < 1e-12);
    }

    #[test]
    fn disabled_flag_is_passthrough() {
        let v = resolve_powder_adjusted_velocity(823.0, 40.0, false, 0.5486, 21.1, None, None);
        assert_eq!(v, 823.0);
    }

    #[test]
    fn curve_overrides_linear_and_interpolates_at_powder_temp() {
        let curve = [(4.4, 798.6), (21.1, 823.0), (37.8, 841.2)];
        // Explicit powder temp decouples from ambient: interpolate at 4.4 C, not 30 C.
        let v = resolve_powder_adjusted_velocity(
            823.0,
            30.0,
            true,
            99.0,
            21.1,
            Some(&curve),
            Some(4.4),
        );
        assert!((v - 798.6).abs() < 1e-9);
    }

    #[test]
    fn curve_falls_back_to_ambient_and_clamps() {
        let curve = [(4.4, 798.6), (37.8, 841.2)];
        // Ambient far below the coldest measured point: clamp, no extrapolation.
        let v = resolve_powder_adjusted_velocity(823.0, -40.0, true, 1.0, 21.1, Some(&curve), None);
        assert!((v - 798.6).abs() < 1e-9);
        let v_hot =
            resolve_powder_adjusted_velocity(823.0, 60.0, true, 1.0, 21.1, Some(&curve), None);
        assert!((v_hot - 841.2).abs() < 1e-9);
    }

    #[test]
    fn empty_curve_suppresses_linear_fallback() {
        // Historical `else if` semantics: Some-but-empty curve means NO adjustment.
        let v = resolve_powder_adjusted_velocity(823.0, 40.0, true, 0.5486, 21.1, Some(&[]), None);
        assert_eq!(v, 823.0);
    }

    #[test]
    fn sweep_huge_range_errors_instead_of_overflowing() {
        // Review finding: the old count math saturated the usize cast and the +1
        // panicked (debug) or wrapped to zero rows (release), bypassing the cap.
        assert!(parse_powder_sweep("0:1e20:1").is_err());
        assert!(parse_powder_sweep("0:1e308:1e-3").is_err());
    }

    #[test]
    fn sweep_fractional_step_keeps_end_row() {
        // 0.3/0.1 floats to 2.9999999999999996; the END row must survive the floor.
        let rows = parse_powder_sweep("0:0.3:0.1").unwrap();
        assert_eq!(rows.len(), 4);
        assert!((rows[3] - 0.3).abs() < 1e-9);
    }

    #[test]
    fn solver_and_helper_agree_on_linear_model() {
        // The solve() seam must fly exactly what the helper reports (MBA-737 contract).
        let inputs = BallisticInputs {
            use_powder_sensitivity: true,
            powder_temp_sensitivity: 0.5486,
            powder_temp: 21.1,
            temperature: 4.4,
            ..Default::default()
        };
        let expected = resolve_powder_adjusted_velocity(
            inputs.muzzle_velocity,
            inputs.temperature,
            true,
            0.5486,
            21.1,
            None,
            None,
        );
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        assert!((solver.inputs.muzzle_velocity - expected).abs() < 1e-12);
    }
}

#[cfg(test)]
mod mba1302_solver_seam_tests {
    use super::*;
    use crate::wind::WindSegment;

    #[test]
    fn authoritative_station_atmosphere_preserves_explicit_standard_values_at_altitude() {
        let atmosphere = AtmosphericConditions {
            temperature: 15.0,
            pressure: 1013.25,
            humidity: 50.0,
            altitude: 2_000.0,
        };
        let legacy = TrajectorySolver::new(
            BallisticInputs::default(),
            WindConditions::default(),
            atmosphere.clone(),
        );
        let authoritative = TrajectorySolver::new_with_resolved_station_atmosphere(
            BallisticInputs::default(),
            WindConditions::default(),
            atmosphere,
        );

        let (legacy_density, _, legacy_temp_c, legacy_pressure_hpa) = legacy.resolved_atmosphere();
        let (authoritative_density, _, authoritative_temp_c, authoritative_pressure_hpa) =
            authoritative.resolved_atmosphere();
        let (icao_temp_k, icao_pressure_pa) =
            crate::atmosphere::calculate_icao_standard_atmosphere(2_000.0);
        let (expected_authoritative_density, _) =
            crate::atmosphere::calculate_atmosphere(2_000.0, Some(15.0), Some(1013.25), 50.0);

        assert!((legacy_temp_c - (icao_temp_k - 273.15)).abs() < 1e-12);
        assert!((legacy_pressure_hpa - icao_pressure_pa / 100.0).abs() < 1e-12);
        assert_eq!(authoritative_temp_c.to_bits(), 15.0_f64.to_bits());
        assert_eq!(authoritative_pressure_hpa.to_bits(), 1013.25_f64.to_bits());
        assert_eq!(
            authoritative_density.to_bits(),
            expected_authoritative_density.to_bits()
        );
        assert!(
            (authoritative_density - legacy_density).abs() > 0.1,
            "explicit standard values at altitude must differ from ICAO-at-altitude: explicit={authoritative_density}, ICAO={legacy_density}"
        );
    }

    /// MBA-1397: the CLI/WASM `--pressure-type` mechanism precomputes station conditions via
    /// `atmosphere::resolve_station_conditions_with_pressure_mode` and constructs the solver
    /// with `new_with_resolved_station_atmosphere` UNCONDITIONALLY (not only for `Qnh`), to
    /// avoid re-deriving through the legacy sentinel a second time. This must be bit-for-bit
    /// equivalent to the historical `TrajectorySolver::new` (LegacyDefaultSentinels) path for
    /// every NON-ambiguous input -- i.e. for `PressureReferenceMode::Absolute`, precomputing
    /// and using the Authoritative constructor must reproduce `TrajectorySolver::new` exactly,
    /// which is the bit-level guarantee the CLI/WASM byte-identical-output tests rely on.
    #[test]
    fn precomputed_absolute_resolution_via_authoritative_matches_legacy_new() {
        for (temperature, pressure, altitude) in [
            (15.0, 1013.25, 0.0),    // sea-level default
            (15.0, 1013.25, 2000.0), // sentinel: omitted-pressure-at-altitude
            (-5.0, 850.0, 2000.0),   // explicit non-default station values
            (22.0, 950.0, 500.0),
        ] {
            let atmosphere = AtmosphericConditions {
                temperature,
                pressure,
                humidity: 50.0,
                altitude,
            };
            let legacy = TrajectorySolver::new(
                BallisticInputs::default(),
                WindConditions::default(),
                atmosphere.clone(),
            );

            let (resolved_temp_c, resolved_pressure_hpa) =
                crate::atmosphere::resolve_station_conditions_with_pressure_mode(
                    temperature,
                    pressure,
                    altitude,
                    crate::atmosphere::PressureReferenceMode::Absolute,
                );
            let precomputed_atmosphere = AtmosphericConditions {
                temperature: resolved_temp_c,
                pressure: resolved_pressure_hpa,
                humidity: 50.0,
                altitude,
            };
            let precomputed = TrajectorySolver::new_with_resolved_station_atmosphere(
                BallisticInputs::default(),
                WindConditions::default(),
                precomputed_atmosphere,
            );

            let (legacy_density, legacy_sos, legacy_temp_c, legacy_pressure_hpa) =
                legacy.resolved_atmosphere();
            let (pre_density, pre_sos, pre_temp_c, pre_pressure_hpa) =
                precomputed.resolved_atmosphere();

            assert_eq!(
                legacy_temp_c.to_bits(),
                pre_temp_c.to_bits(),
                "temperature=({temperature}, {pressure}, {altitude})"
            );
            assert_eq!(
                legacy_pressure_hpa.to_bits(),
                pre_pressure_hpa.to_bits(),
                "pressure=({temperature}, {pressure}, {altitude})"
            );
            assert_eq!(legacy_density.to_bits(), pre_density.to_bits());
            assert_eq!(legacy_sos.to_bits(), pre_sos.to_bits());
        }

        // In-band rows (0.49.0): 15.05 C / 1013.0 hPa sit inside both sentinel bands at a real
        // altitude. The presence-blind constructor and NEITHER must reproduce what ab4eb0c
        // resolved (ICAO air at the altitude), and BOTH must fly the pair as given, exactly
        // like the authoritative constructor.
        for (altitude, pinned) in [
            (
                150.0,
                // captured at ab4eb0c: (density, speed of sound, temperature, pressure)
                [
                    f64::from_bits(0x3ff344d9d9fd1ea1),
                    f64::from_bits(0x40754269eee53ba5),
                    f64::from_bits(0x402c0ccfd0c49b20),
                    f64::from_bits(0x408f1ae13f434f1f),
                ],
            ),
            (
                1500.0,
                // captured at ab4eb0c
                [
                    f64::from_bits(0x3ff0e75c08c70bc0),
                    f64::from_bits(0x4074ec457a661d16),
                    f64::from_bits(0x4015025af8d136c0),
                    f64::from_bits(0x408a6cc6358cefbd),
                ],
            ),
        ] {
            let atmosphere = AtmosphericConditions {
                temperature: 15.05,
                pressure: 1013.0,
                humidity: 50.0,
                altitude,
            };
            let bits = |r: (f64, f64, f64, f64)| [r.0, r.1, r.2, r.3].map(f64::to_bits);
            let pinned = pinned.map(f64::to_bits);
            let legacy = TrajectorySolver::new(
                BallisticInputs::default(),
                WindConditions::default(),
                atmosphere.clone(),
            );
            assert_eq!(
                bits(legacy.resolved_atmosphere()),
                pinned,
                "new at {altitude} m"
            );
            let neither = TrajectorySolver::new_with_station_presence(
                BallisticInputs::default(),
                WindConditions::default(),
                atmosphere.clone(),
                StationAtmospherePresence::NEITHER,
            );
            assert_eq!(
                bits(neither.resolved_atmosphere()),
                pinned,
                "NEITHER at {altitude} m"
            );

            let both = TrajectorySolver::new_with_station_presence(
                BallisticInputs::default(),
                WindConditions::default(),
                atmosphere.clone(),
                StationAtmospherePresence::BOTH,
            );
            let authoritative = TrajectorySolver::new_with_resolved_station_atmosphere(
                BallisticInputs::default(),
                WindConditions::default(),
                atmosphere,
            );
            let both_resolved = both.resolved_atmosphere();
            assert_eq!(
                bits(both_resolved),
                bits(authoritative.resolved_atmosphere())
            );
            assert_eq!(both_resolved.2.to_bits(), 15.05_f64.to_bits());
            assert_eq!(both_resolved.3.to_bits(), 1013.0_f64.to_bits());
            assert_ne!(
                bits(both_resolved),
                pinned,
                "BOTH must not swap at {altitude} m"
            );
        }
    }

    fn configured_euler_zero(vertical_wind_mps: f64, time_step_s: f64) -> TrajectorySolver {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            bullet_length: 0.0309,
            sight_height: 0.05,
            ground_threshold: -100.0,
            use_rk4: false,
            use_adaptive_rk45: false,
            ..BallisticInputs::default()
        };
        let mut solver = TrajectorySolver::new_with_resolved_station_atmosphere(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(300.0);
        solver.set_time_step(time_step_s);
        if vertical_wind_mps != 0.0 {
            solver.set_wind_segments(vec![WindSegment {
                speed_kmh: 0.0,
                angle_deg: 0.0,
                until_m: 400.0,
                vertical_mps: vertical_wind_mps,
            }]);
        }
        solver
    }

    #[test]
    fn inclined_shot_zeroes_like_a_level_rifle() {
        // MBA-1412: since MBA-1302, zero_trial_height_at converted trial heights into the
        // gravity frame (shot_frame_altitude adds d*sin(shooting_angle) ~ 9 m at 5.71deg /
        // 100 yd) while find_zero_angle compared against a sight-frame target height, so ANY
        // inclined shot failed to bracket. A zero is a property of a level rifle's sight
        // geometry (same doctrine as MBA-1286's cant handling): the trial must solve level.
        const ZERO_DISTANCE_M: f64 = 91.44; // 100 yd
        const SIGHT_HEIGHT_M: f64 = 0.0381; // 1.5 in

        let inputs = BallisticInputs {
            bc_value: 0.5,
            bullet_mass: 150.0 * 0.06479891 / 1000.0,
            muzzle_velocity: 2700.0 * 0.3048,
            sight_height: SIGHT_HEIGHT_M,
            ..Default::default()
        };

        let mut level = inputs.clone();
        level.shooting_angle = 0.0;
        let level_angle = TrajectorySolver::new(level, Default::default(), Default::default())
            .find_zero_angle(ZERO_DISTANCE_M, SIGHT_HEIGHT_M, ZeroTargetFrame::SightLine)
            .expect("level zero must solve");

        let mut inclined = inputs;
        inclined.shooting_angle = 5.71_f64.to_radians();
        let inclined_angle =
            TrajectorySolver::new(inclined, Default::default(), Default::default())
                .find_zero_angle(ZERO_DISTANCE_M, SIGHT_HEIGHT_M, ZeroTargetFrame::SightLine)
                .expect("MBA-1412: a 5.71 deg incline at a 100 yd zero must be solvable");

        assert!(
            (inclined_angle - level_angle).abs() < 1e-9,
            "zeroing is level-rifle sight geometry; incline must not move the solved zero: \
             level={level_angle}, inclined={inclined_angle}"
        );
    }

    #[test]
    fn target_below_the_level_bore_impact_zeroes_with_a_downward_bore() {
        // A target lower than where a level bore lands needs the bore pointed below
        // horizontal. The search used to start at 0 rad, so every such target collapsed onto
        // 0 rad and failed with "residual height error too large".
        const TARGET_DISTANCE_M: f64 = 457.2; // 500 yd
        let inputs = BallisticInputs {
            bc_value: 0.462,
            bullet_mass: 168.0 * 0.06479891 / 1000.0,
            bullet_diameter: 0.308 * 0.0254,
            muzzle_velocity: 2700.0 * 0.3048,
            sight_height: 0.05,
            ..Default::default()
        };
        let solver = TrajectorySolver::new(inputs, Default::default(), Default::default());
        let level_impact_m = solver
            .zero_trial_height_at(0.0, TARGET_DISTANCE_M, ZeroTargetFrame::SightLine)
            .expect("level trial")
            .expect("level trial reaches the target distance");

        // From just below the level impact down to a 30-degree depression (still above the
        // default -100 m ground threshold).
        for depth_m in [0.005, 1.0, 4.572, 91.44] {
            let target_m = level_impact_m - depth_m;
            let angle = solver
                .find_zero_angle(TARGET_DISTANCE_M, target_m, ZeroTargetFrame::SightLine)
                .unwrap_or_else(|e| panic!("target {depth_m} m below the level impact: {e}"));
            assert!(
                angle < 0.0,
                "a target below the level impact needs a downward bore: depth={depth_m} m angle={angle}"
            );
            let hit_m = solver
                .zero_trial_height_at(angle, TARGET_DISTANCE_M, ZeroTargetFrame::SightLine)
                .expect("verify trial")
                .expect("zeroed trial reaches the target distance");
            assert!(
                (hit_m - target_m).abs() < 0.0001,
                "zero missed a target {depth_m} m below the level impact: hit={hit_m} target={target_m}"
            );
        }
    }

    #[test]
    fn configured_zero_keeps_segments_method_and_time_step_then_sets_base_angle() {
        const TARGET_DISTANCE_M: f64 = 150.0;
        const TARGET_HEIGHT_M: f64 = 0.05;

        // A deliberately coarse Euler step makes an accidental reset to the historical 1 ms
        // zeroing step observable, while remaining stable and physically meaningful.
        let mut segmented = configured_euler_zero(-10.0, 0.02);
        let coarse_height = segmented
            .zero_trial_height_at(0.0, TARGET_DISTANCE_M, ZeroTargetFrame::SightLine)
            .expect("coarse configured trial")
            .expect("coarse trial reaches target");
        let mut fine = segmented.clone();
        fine.set_time_step(0.001);
        let fine_height = fine
            .zero_trial_height_at(0.0, TARGET_DISTANCE_M, ZeroTargetFrame::SightLine)
            .expect("fine configured trial")
            .expect("fine trial reaches target");
        assert!(
            (coarse_height - fine_height).abs() > 1e-5,
            "configured Euler step must affect zero trials: coarse={coarse_height}, fine={fine_height}"
        );

        let segmented_angle = segmented
            .calculate_and_set_zero_angle(
                TARGET_DISTANCE_M,
                TARGET_HEIGHT_M,
                ZeroTargetFrame::SightLine,
            )
            .expect("segmented zero");
        assert_eq!(
            segmented.inputs.muzzle_angle.to_bits(),
            segmented_angle.to_bits(),
            "successful zero must install its angle on the configured solver"
        );
        assert_eq!(segmented.time_step.to_bits(), 0.02_f64.to_bits());
        assert_eq!(segmented.max_range.to_bits(), 300.0_f64.to_bits());
        assert!(segmented.wind_sock.is_some());
        assert_eq!(segmented.station_presence, StationAtmospherePresence::BOTH);
        let zero_height = segmented
            .zero_trial_height_at(
                segmented_angle,
                TARGET_DISTANCE_M,
                ZeroTargetFrame::SightLine,
            )
            .expect("verify segmented zero")
            .expect("zeroed trial reaches target");
        assert!(
            (zero_height - TARGET_HEIGHT_M).abs() < 0.0001,
            "configured zero missed target: height={zero_height}"
        );

        let mut calm = configured_euler_zero(0.0, 0.02);
        let calm_angle = calm
            .calculate_and_set_zero_angle(
                TARGET_DISTANCE_M,
                TARGET_HEIGHT_M,
                ZeroTargetFrame::SightLine,
            )
            .expect("calm zero");
        assert!(
            (segmented_angle - calm_angle).abs() > 1e-5,
            "segmented vertical wind must participate in zero trials: segmented={segmented_angle}, calm={calm_angle}"
        );
    }
}

#[cfg(test)]
mod uniform_gravity_tests {
    use super::*;

    #[test]
    fn uniform_gravity_is_per_solver_and_survives_cloning() {
        for (use_rk4, use_adaptive_rk45) in [(false, false), (true, false), (true, true)] {
            // A ball with negligible drag provides an independent constant-acceleration oracle.
            let inputs = BallisticInputs {
                bullet_mass: 0.0459,
                bullet_diameter: 0.0427,
                bullet_length: 0.0427,
                muzzle_velocity: 10.0,
                muzzle_height: 10.0,
                muzzle_angle: 0.0,
                bc_type: DragModel::GS,
                custom_drag_table: Some(crate::drag::DragTable::new(
                    vec![0.0, 5.0],
                    vec![1e-20, 1e-20],
                )),
                use_rk4,
                use_adaptive_rk45,
                ..BallisticInputs::default()
            };
            let public = TrajectorySolver::new(
                inputs.clone(),
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            for magnitude in [0.0, 1.62, 9.80665, 20.0] {
                let mut solver = TrajectorySolver::new_with_station_presence_and_gravity(
                    inputs.clone(),
                    WindConditions::default(),
                    AtmosphericConditions::default(),
                    StationAtmospherePresence::NEITHER,
                    Gravity::new(magnitude).unwrap(),
                )
                .clone();
                solver.set_max_range(10.0);
                let result = solver.solve().unwrap();
                let end = result.points.last().unwrap();
                assert!((end.time - 1.0).abs() < 1e-8);
                // The endpoint is linearly interpolated across the final step: a parabola's
                // interpolation error is bounded by g*dt²/8. Euler also has O(dt) error.
                let step = if use_adaptive_rk45 {
                    RK45_MAX_DT
                } else {
                    solver.time_step
                };
                let tolerance = magnitude * step * step / 8.0
                    + if use_rk4 { 0.0 } else { magnitude * step / 2.0 }
                    + 1e-8;
                assert!(
                    (end.position.y - (10.0 - 0.5 * magnitude)).abs() < tolerance,
                    "g={magnitude}, rk4={use_rk4}, adaptive={use_adaptive_rk45}, y={}, time={}",
                    end.position.y,
                    end.time
                );
                assert!(
                    (solver.speed_budget(1.0) - solver.speed_budget(0.0) - magnitude).abs() < 1e-12
                );
                assert_eq!(public.gravity, Gravity::EARTH);
                if magnitude == 9.80665 {
                    let mut earth = public.clone();
                    earth.set_max_range(10.0);
                    let reference = earth.solve().unwrap();
                    assert_eq!(result.points.len(), reference.points.len());
                    for (actual, expected) in result.points.iter().zip(&reference.points) {
                        assert_eq!(actual.time.to_bits(), expected.time.to_bits());
                        assert_eq!(actual.position, expected.position);
                        assert_eq!(
                            actual.velocity_magnitude.to_bits(),
                            expected.velocity_magnitude.to_bits()
                        );
                    }
                }
            }
        }
    }

    fn match_308_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 800.0,
            bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.308 * 0.0254,
            bullet_length: 1.215 * 0.0254,
            twist_rate: 10.0,
            ..BallisticInputs::default()
        }
    }

    fn station_1000_m() -> AtmosphericConditions {
        AtmosphericConditions {
            temperature: 15.0,
            pressure: 1013.25,
            humidity: 0.0,
            altitude: 1000.0,
        }
    }

    /// The solver's acceleration under `gravity`, minus the shot-frame gravity it adds: what is
    /// left is drag and Magnus, the parts that read gravity through the atmosphere and the yaw
    /// of repose.
    fn aerodynamic_acceleration_with_gravity(
        inputs: &BallisticInputs,
        gravity: Gravity,
        position: Vector3<f64>,
        velocity: Vector3<f64>,
    ) -> Vector3<f64> {
        let solver = TrajectorySolver::new_with_station_presence_and_gravity(
            inputs.clone(),
            WindConditions::default(),
            station_1000_m(),
            StationAtmospherePresence::BOTH,
            gravity,
        );
        let station = solver.station_air().unwrap();
        solver.calculate_acceleration(&position, &velocity, &Vector3::zeros(), &station)
            - solver.gravity_acceleration()
    }

    #[test]
    fn local_atmosphere_uses_the_simulation_gravity() {
        let inputs = match_308_inputs(); // Magnus off
        let velocity = Vector3::new(600.0, 0.0, 0.0);
        let low_gravity = Gravity::new(3.71).unwrap();
        let aerodynamic = |position, gravity| {
            aerodynamic_acceleration_with_gravity(&inputs, gravity, position, velocity)
        };

        // Control: at the station there is no air column to integrate, so gravity cannot reach
        // the density.
        let earth = aerodynamic(Vector3::zeros(), Gravity::EARTH);
        let low = aerodynamic(Vector3::zeros(), low_gravity);
        assert!(
            (earth - low).norm() < 1e-12,
            "station-altitude drag must not depend on gravity: earth={earth:?}, low={low:?}"
        );

        // 2000 m above the station, pressure falls more slowly under weaker gravity, so the air is
        // denser and drag is stronger.
        let aloft = Vector3::new(0.0, 2_000.0, 0.0);
        let earth = aerodynamic(aloft, Gravity::EARTH);
        let low = aerodynamic(aloft, low_gravity);
        let ratio = low.x / earth.x;
        assert!(earth.x < 0.0, "drag must oppose flight: {earth:?}");
        assert!(
            (ratio - 1.162_702).abs() < 1e-4,
            "drag aloft must follow the simulation's hydrostatic density: low/earth={ratio}, \
             expected 1.162702 (standard lapse rate, 1000 m station, 2000 m above it)"
        );
    }

    #[test]
    fn magnus_yaw_of_repose_uses_the_simulation_gravity() {
        let velocity = Vector3::new(800.0, 0.0, 0.0);
        let low_gravity = Gravity::new(3.71).unwrap();
        // At the station, so the density cannot depend on gravity.
        let aerodynamic = |enable_magnus, gravity| {
            let inputs = BallisticInputs {
                enable_magnus,
                ..match_308_inputs()
            };
            aerodynamic_acceleration_with_gravity(&inputs, gravity, Vector3::zeros(), velocity)
        };

        // Control: without Magnus the aerodynamic acceleration is the same under both gravities.
        let earth = aerodynamic(false, Gravity::EARTH);
        let low = aerodynamic(false, low_gravity);
        assert!(
            (earth - low).norm() < 1e-12,
            "Magnus-off drag must not depend on gravity: earth={earth:?}, low={low:?}"
        );

        // Yaw of repose is proportional to g, and the Magnus force to the sine of that small yaw.
        let earth = aerodynamic(true, Gravity::EARTH) - earth;
        let low = aerodynamic(true, low_gravity) - low;
        let ratio = low.y / earth.y;
        let expected = low_gravity.magnitude() / Gravity::EARTH.magnitude();
        assert!(
            earth.y < 0.0,
            "right-hand Magnus must point down: {earth:?}"
        );
        assert!(
            (ratio - expected).abs() < 1e-6,
            "Magnus must scale with the simulation's gravity: low/earth={ratio}, expected={expected}"
        );
    }
}

#[cfg(test)]
mod result_sanity_tests {
    use super::*;

    fn default_solver() -> TrajectorySolver {
        TrajectorySolver::new(
            BallisticInputs::default(),
            WindConditions::default(),
            AtmosphericConditions::default(),
        )
    }

    fn minimal_result() -> TrajectoryResult {
        TrajectoryResult {
            max_range: 100.0,
            max_height: 1.0,
            time_of_flight: 0.5,
            impact_velocity: 700.0,
            impact_energy: 2450.0,
            projectile_mass_kg: 0.01,
            line_of_sight_height_m: 1.5,
            station_speed_of_sound_mps: 340.0,
            termination: TrajectoryTermination::MaxRange,
            points: vec![],
            sampled_points: None,
            line_of_sight_crossings_m: Vec::new(),
            min_pitch_damping: None,
            max_pitch_damping: None,
            transonic_mach: None,
            angular_state: None,
            max_yaw_angle: None,
            max_precession_angle: None,
            aerodynamic_jump: None,
            mach_1_2_distance_m: None,
            mach_1_0_distance_m: None,
            mach_0_9_distance_m: None,
        }
    }

    #[test]
    fn mba1293_negative_scalars_fail_the_result_postcondition() {
        let solver = default_solver();
        solver
            .validate_result_sanity(&minimal_result())
            .expect("a sane result must pass");

        for (name, mutate) in [
            (
                "max_range",
                (|r| r.max_range = -50.588) as fn(&mut TrajectoryResult),
            ),
            ("time_of_flight", |r| r.time_of_flight = -1.0),
            ("impact_velocity", |r| r.impact_velocity = -700.0),
            ("impact_energy", |r| r.impact_energy = -1.0),
        ] {
            let mut result = minimal_result();
            mutate(&mut result);
            let error = solver
                .validate_result_sanity(&result)
                .expect_err("negative scalar must fail");
            assert!(
                error.to_string().contains(name),
                "error for {name} did not name the field: {error}"
            );
        }
    }

    #[test]
    fn mba1293_speed_budget_bounds_legitimate_states_and_rejects_divergence() {
        let solver = default_solver();
        let mv = solver.inputs.muzzle_velocity;

        // A state at muzzle speed is always inside the budget.
        let position = Vector3::new(10.0, 0.0, 0.0);
        solver
            .validate_integration_state(&position, &Vector3::new(mv, 0.0, 0.0), 0.01)
            .expect("muzzle-speed state must pass");

        // The MBA-1293 explosion (13x the muzzle speed) must be rejected as divergence.
        let error = solver
            .validate_integration_state(&position, &Vector3::new(-13.0 * mv, 0.0, 0.0), 0.01)
            .expect_err("13x muzzle speed must fail the budget");
        assert!(error.to_string().contains("diverged"), "{error}");

        // The budget grows with gravity's g*t so long lobbed arcs never trip it.
        let after_fall = mv + crate::constants::G_ACCEL_MPS2 * 60.0;
        solver
            .validate_integration_state(&position, &Vector3::new(0.0, -after_fall, 0.0), 60.0)
            .expect("gravity-accelerated speed within g*t must pass");
    }
}

#[cfg(test)]
mod trajectory_point_budget_tests {
    use super::*;
    use crate::MAX_TRAJECTORY_SAMPLES;

    fn solver_with_budget(
        use_rk4: bool,
        use_adaptive_rk45: bool,
        point_budget: usize,
        max_range: f64,
    ) -> TrajectorySolver {
        let inputs = BallisticInputs {
            use_rk4,
            use_adaptive_rk45,
            ground_threshold: f64::NEG_INFINITY,
            ..BallisticInputs::default()
        };
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.max_trajectory_points = point_budget;
        solver.set_max_range(max_range);
        solver.set_time_step(0.001);
        solver
    }

    #[test]
    fn mba1283_every_solver_errors_instead_of_exceeding_point_budget() {
        for (mode, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let error = solver_with_budget(use_rk4, use_adaptive_rk45, 3, 10.0)
                .solve()
                .expect_err("a solve requiring more than three points must fail");
            assert!(
                error.to_string().contains("point limit of 3"),
                "unexpected {mode} point-budget error: {error}"
            );
        }
    }

    #[test]
    fn mba1283_interpolated_endpoint_counts_toward_point_budget() {
        for (mode, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let result = solver_with_budget(use_rk4, use_adaptive_rk45, 2, 0.1)
                .solve()
                .expect("the initial point plus exact endpoint fit a two-point budget");
            assert_eq!(result.points.len(), 2, "unexpected {mode} point count");

            let error = solver_with_budget(use_rk4, use_adaptive_rk45, 1, 0.1)
                .solve()
                .expect_err("the exact endpoint must not exceed a one-point budget");
            assert!(
                error.to_string().contains("point limit of 1"),
                "unexpected {mode} endpoint-budget error: {error}"
            );
        }
    }

    /// MBA-1599: a stalled flight stores one point per downrange distance, but every step it
    /// collapses still counts against the point budget. The budget here is one more than the
    /// points the flight stores, so the stored points alone can never reach it and only the
    /// collapsed steps can. It is still far smaller than the steps the flight took, so the solve
    /// fails at the budget as it did when every step was stored, instead of running on to the
    /// ground threshold. (A budget of exactly the stored points would fail on the first collapse
    /// after the last stored point whether or not collapsed steps were counted.)
    #[test]
    fn mba1599_collapsed_stall_steps_count_toward_point_budget() {
        for (mode, use_rk4, use_adaptive_rk45, bc_value) in [
            ("Euler", false, false, 2.0e-4),
            ("RK4", true, false, 1.0e-4),
            ("RK45", true, true, 1.0e-4),
        ] {
            let stalled = |point_budget: usize| {
                let inputs = BallisticInputs {
                    bc_value,
                    bc_type: DragModel::G7,
                    bullet_mass: 0.01134,
                    bullet_diameter: 0.00782,
                    muzzle_velocity: 823.0,
                    use_rk4,
                    use_adaptive_rk45,
                    ground_threshold: -100.0,
                    ..BallisticInputs::default()
                };
                let mut solver = TrajectorySolver::new(
                    inputs,
                    WindConditions::default(),
                    AtmosphericConditions::default(),
                );
                solver.max_trajectory_points = point_budget;
                solver.set_max_range(300.0);
                solver.set_time_step(0.001);
                solver.solve()
            };

            let flown = stalled(MAX_TRAJECTORY_POINTS)
                .unwrap_or_else(|error| panic!("{mode}: the stall ends inside the cap: {error}"));
            assert_eq!(
                flown.termination,
                TrajectoryTermination::GroundThreshold,
                "{mode}"
            );
            let stored = flown.points.len();
            let budget = stored + 1;
            let Err(error) = stalled(budget) else {
                panic!("{mode}: the flight fit a {budget}-point budget with {stored} stored points, so the collapsed steps were not counted");
            };
            assert!(
                error
                    .to_string()
                    .contains(&format!("trajectory point limit of {budget} exceeded")),
                "unexpected {mode} stall-budget error: {error}"
            );
        }
    }

    /// MBA-1599: the budget counts calls, stored or collapsed, so the call that fails is call
    /// budget + 1 however many earlier calls collapsed. That is the call that failed when every
    /// call stored a point. The stored terminal point is held to the same count.
    #[test]
    fn mba1599_point_budget_fails_on_the_same_call_with_or_without_collapsing() {
        let solver = solver_with_budget(true, false, 4, 10.0);
        let point = |x: f64| TrajectoryPoint {
            time: x,
            position: Vector3::new(x, 0.0, 0.0),
            velocity_magnitude: 1.0,
            kinetic_energy: 0.0,
            drag_coefficient: None,
        };
        let assert_over_budget = |error: BallisticsError| {
            assert!(
                error
                    .to_string()
                    .contains("trajectory point limit of 4 exceeded"),
                "unexpected point-budget error: {error}"
            );
        };
        for distances in [
            [0.0, 1.0, 2.0, 3.0],
            [0.0, 1.0, 1.0, 2.0],
            [0.0, 0.0, 0.0, 0.0],
        ] {
            let mut points = Vec::new();
            let mut collapsed_steps = 0;
            for x in distances {
                solver
                    .push_trajectory_point(&mut points, point(x), &mut collapsed_steps)
                    .expect("four calls fit a four-point budget");
            }
            assert_eq!(points.len() + collapsed_steps, 4, "{distances:?}");

            // A fifth call fails whether it would collapse or store a point.
            for x in [distances[3], 5.0] {
                let error = solver
                    .push_trajectory_point(
                        &mut points.clone(),
                        point(x),
                        &mut collapsed_steps.clone(),
                    )
                    .expect_err("a fifth call exceeds a four-point budget");
                assert_over_budget(error);
            }
            // So does a terminal point stored after four integration steps.
            let error = solver
                .append_terminal_endpoint(
                    &mut points.clone(),
                    Vector3::new(20.0, 0.0, 0.0),
                    Vector3::new(1.0, 0.0, 0.0),
                    10.0,
                    &mut 0.0,
                    &mut collapsed_steps.clone(),
                )
                .expect_err("the terminal point is a fifth call");
            assert_over_budget(error);
        }
    }

    #[test]
    fn mba1299_every_solver_preflights_the_sample_budget() {
        for (mode, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let inputs = BallisticInputs {
                use_rk4,
                use_adaptive_rk45,
                enable_trajectory_sampling: true,
                sample_interval: 1.0,
                ground_threshold: f64::NEG_INFINITY,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(MAX_TRAJECTORY_SAMPLES as f64);
            // If validation does not reject the sample grid before dispatch, the first attempted
            // integration point produces a distinct point-budget error.
            solver.max_trajectory_points = 0;

            let error = solver
                .solve()
                .expect_err("an over-limit sample grid must fail before integration");
            assert!(
                error
                    .to_string()
                    .contains("trajectory sample limit of 250000 exceeded"),
                "unexpected {mode} sample-budget error: {error}"
            );
        }
    }

    #[test]
    fn mba1299_normal_sampling_does_not_change_solver_results() {
        for (mode, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let solve = |enable_trajectory_sampling| {
                let inputs = BallisticInputs {
                    use_rk4,
                    use_adaptive_rk45,
                    enable_trajectory_sampling,
                    sample_interval: 0.5,
                    ground_threshold: f64::NEG_INFINITY,
                    ..BallisticInputs::default()
                };
                let mut solver = TrajectorySolver::new(
                    inputs,
                    WindConditions::default(),
                    AtmosphericConditions::default(),
                );
                solver.set_max_range(2.0);
                solver.solve().expect("normal short-range solve")
            };

            let baseline = solve(false);
            let sampled = solve(true);
            for (field, left, right) in [
                ("max_range", baseline.max_range, sampled.max_range),
                ("max_height", baseline.max_height, sampled.max_height),
                (
                    "time_of_flight",
                    baseline.time_of_flight,
                    sampled.time_of_flight,
                ),
                (
                    "impact_velocity",
                    baseline.impact_velocity,
                    sampled.impact_velocity,
                ),
                (
                    "impact_energy",
                    baseline.impact_energy,
                    sampled.impact_energy,
                ),
            ] {
                assert_eq!(
                    left.to_bits(),
                    right.to_bits(),
                    "{mode} sampling changed {field}"
                );
            }
            assert_eq!(baseline.points.len(), sampled.points.len());
            for (index, (left, right)) in baseline.points.iter().zip(&sampled.points).enumerate() {
                assert_eq!(
                    left.time.to_bits(),
                    right.time.to_bits(),
                    "{mode} point {index}"
                );
                assert_eq!(
                    left.position.map(f64::to_bits),
                    right.position.map(f64::to_bits),
                    "{mode} point {index} position"
                );
                assert_eq!(
                    left.velocity_magnitude.to_bits(),
                    right.velocity_magnitude.to_bits(),
                    "{mode} point {index} velocity"
                );
                assert_eq!(
                    left.kinetic_energy.to_bits(),
                    right.kinetic_energy.to_bits(),
                    "{mode} point {index} energy"
                );
            }
            assert!(baseline.sampled_points.is_none());
            let samples = sampled
                .sampled_points
                .expect("sampling-enabled solve should return observations");
            assert_eq!(
                samples
                    .iter()
                    .map(|sample| sample.distance_m)
                    .collect::<Vec<_>>(),
                vec![0.0, 0.5, 1.0, 1.5, 2.0],
                "{mode} normal sampling grid changed"
            );
        }
    }
}

#[cfg(test)]
mod monte_carlo_result_tests {
    use super::*;

    fn make_results(impact_positions: Vec<Vector3<f64>>) -> MonteCarloResults {
        let count = impact_positions.len();
        MonteCarloResults {
            ranges: vec![500.0; count],
            impact_velocities: vec![300.0; count],
            impact_positions,
        }
    }

    #[test]
    fn target_plane_cep_excludes_shortfall_markers() {
        let mut positions: Vec<Vector3<f64>> = (1..=5)
            .map(|radius| Vector3::new(0.0, radius as f64, 0.0))
            .collect();
        positions.extend((0..5).map(|_| Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0)));
        let results = make_results(positions);

        assert_eq!(results.target_arrival_count(), 5);
        assert_eq!(results.target_shortfall_fraction(), 0.5);
        assert_eq!(results.target_plane_cep(), Some(3.0));

        let one_shortfall = make_results(vec![
            Vector3::new(0.0, 1.0, 0.0),
            Vector3::new(0.0, 2.0, 0.0),
            Vector3::new(0.0, 3.0, 0.0),
            Vector3::new(0.0, 4.0, 0.0),
            Vector3::new(0.0, 5.0, 0.0),
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0),
        ]);
        assert_eq!(one_shortfall.target_plane_cep(), Some(3.0));
    }

    #[test]
    fn all_shortfalls_have_no_cep_but_still_count_as_misses() {
        let all_shortfalls = make_results(vec![
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0),
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0),
        ]);
        assert_eq!(all_shortfalls.target_arrival_count(), 0);
        assert_eq!(all_shortfalls.target_shortfall_fraction(), 1.0);
        assert_eq!(all_shortfalls.target_plane_cep(), None);
        assert_eq!(all_shortfalls.hit_probability(0.3), 0.0);

        let one_hit_one_shortfall = make_results(vec![
            Vector3::new(0.0, 0.1, 0.0),
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0),
        ]);
        assert_eq!(one_hit_one_shortfall.hit_probability(0.3), 0.5);
    }

    /// The dispersion counts arrivals only, reads z as x (lateral) and y as y (vertical), and
    /// measures from the arrivals' own center.
    #[test]
    fn target_plane_dispersion_is_about_the_arrivals_center() {
        let lateral = [0.10, 0.30, 0.20, 0.25, 0.15];
        let vertical = [-0.40, -0.20, -0.35, -0.30, -0.25];
        let mut positions: Vec<Vector3<f64>> = lateral
            .iter()
            .zip(vertical)
            .map(|(z, y)| Vector3::new(0.0, y, *z))
            .collect();
        positions.insert(2, Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0));
        let results = make_results(positions);

        let d = results.target_plane_dispersion().unwrap();
        assert_eq!(
            Some(d),
            crate::monte_carlo::radial_dispersion(&lateral, &vertical)
        );
        assert_eq!(d.n, 5);
        assert!((d.center_x - 0.2).abs() < 1e-15);
        assert!((d.center_y + 0.3).abs() < 1e-15);

        let one_arrival = make_results(vec![
            Vector3::new(0.0, 0.1, 0.2),
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0),
        ]);
        assert_eq!(one_arrival.target_plane_dispersion(), None);
    }

    // MBA-1317: WEZ rectangular hit probability.
    #[test]
    fn rect_hit_probability_checks_independent_axis_halves() {
        let results = make_results(vec![
            // Inside a 0.4 (lateral) x 0.6 (vertical) box: half-width 0.2, half-height 0.3.
            Vector3::new(0.0, 0.1, 0.1),
            // On the lateral edge (exactly half-width) -> counts as a hit ("<=").
            Vector3::new(0.0, 0.0, 0.2),
            // Outside laterally (just past half-width).
            Vector3::new(0.0, 0.0, 0.201),
            // Outside vertically (just past half-height).
            Vector3::new(0.0, 0.301, 0.0),
            // Shortfall marker: stays in the denominator, never a hit.
            Vector3::new(0.0, TARGET_NOT_REACHED_SENTINEL_M, 0.0),
        ]);
        // 2 hits out of 5 samples.
        assert!((results.rect_hit_probability(0.4, 0.6) - 0.4).abs() < 1e-12);
    }

    #[test]
    fn rect_hit_probability_matches_circular_hit_probability_for_a_centered_hit() {
        let results = make_results(vec![Vector3::new(0.0, 0.0, 0.0)]);
        assert_eq!(results.rect_hit_probability(0.5, 0.5), 1.0);
        assert_eq!(results.hit_probability(0.3), 1.0);
    }

    #[test]
    fn rect_hit_probability_is_zero_for_empty_or_nonpositive_dimensions() {
        let empty = make_results(vec![]);
        assert_eq!(empty.rect_hit_probability(1.0, 1.0), 0.0);

        let results = make_results(vec![Vector3::new(0.0, 0.0, 0.0)]);
        assert_eq!(results.rect_hit_probability(0.0, 1.0), 0.0);
        assert_eq!(results.rect_hit_probability(1.0, 0.0), 0.0);
        assert_eq!(results.rect_hit_probability(-1.0, 1.0), 0.0);
    }
}

/// 0.49.0: the `*_with_station_presence` twins. Every NEITHER assertion is against a value
/// pinned at ab4eb0c, never against the legacy name alone: the legacy names now delegate to
/// the twins, so a twin-against-legacy comparison would move with a broken twin.
#[cfg(test)]
mod station_presence_twin_tests {
    use super::*;

    fn rifle() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 823.0,
            bc_value: 0.475,
            bc_type: DragModel::G1,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            sight_height: 0.0381,
            ..Default::default()
        }
    }

    fn air(temperature: f64, pressure: f64, altitude: f64) -> AtmosphericConditions {
        AtmosphericConditions {
            temperature,
            pressure,
            humidity: 50.0,
            altitude,
        }
    }

    #[test]
    fn zero_twins_reproduce_ab4eb0c_with_neither_and_fly_a_supplied_reading() {
        // (temperature, pressure, altitude, zero angle, near crossing, far crossing for a
        // 0.002 rad bore angle), all captured at ab4eb0c.
        // Re-captured in 0.50.0 (the default 50 % RH aloft now holds the
        // station's water-vapour mole fraction, with a virtual-temperature lapse), old -> new: the
        // zero angles did not move (the bisection's 1e-7 rad step hides it); the crossings near
        // 20.667807586483896 -> 20.66780758664646 m (+7.9e-12) and far 224.33240698998765 ->
        // 224.33240545071135 m (-6.9e-9) at 150 m, and near 20.665489730827762 -> 20.66548973089652
        // m (+3.3e-12) and far 227.33514089305447 -> 227.33514021685897 m (-3.0e-9) at 1500 m.
        // Re-captured in 0.53.0 (the drag kernels convert m/s to fps with the exact 1 / 0.3048,
        // not the rounded 3.280 84), old -> new: the zero angles did not move; near
        // 20.66780758664646 -> 20.667807585268996 m and far 224.33240545071135 ->
        // 224.3324071964236 m at 150 m, near 20.66548973089652 -> 20.665489729668966 m and far
        // 227.33514021685897 -> 227.33514182203456 m at 1500 m (-1.4e-9 to +1.8e-6 m).
        let cases = [
            (
                20.0,
                1013.0,
                150.0,
                f64::from_bits(0x3f65f73333333333),
                f64::from_bits(0x4034aaf5701ac046),
                f64::from_bits(0x406c0aa3146ab305),
            ),
            (
                15.0,
                850.0,
                1500.0,
                f64::from_bits(0x3f6594ccccccccce),
                f64::from_bits(0x4034aa5d88f0c089),
                f64::from_bits(0x406c6ab97b57a521),
            ),
        ];
        for (t, p, alt, zero, near, far) in cases {
            let calm = WindConditions::default;
            let legacy = calculate_zero_angle_with_conditions(
                rifle(),
                300.0,
                0.0381,
                calm(),
                air(t, p, alt),
            )
            .unwrap();
            let neither = calculate_zero_angle_with_station_presence(
                rifle(),
                300.0,
                0.0381,
                calm(),
                air(t, p, alt),
                StationAtmospherePresence::NEITHER,
            )
            .unwrap();
            assert_eq!(
                legacy.to_bits(),
                zero.to_bits(),
                "legacy zero ({t}, {p}, {alt})"
            );
            assert_eq!(
                neither.to_bits(),
                zero.to_bits(),
                "NEITHER zero ({t}, {p}, {alt})"
            );

            let legacy_range = calculate_zero_range_from_angle_with_conditions(
                rifle(),
                0.002,
                0.0381,
                calm(),
                air(t, p, alt),
            )
            .unwrap();
            let neither_range = calculate_zero_range_from_angle_with_station_presence(
                rifle(),
                0.002,
                0.0381,
                calm(),
                air(t, p, alt),
                StationAtmospherePresence::NEITHER,
            )
            .unwrap();
            for crossings in [legacy_range, neither_range] {
                assert_eq!(crossings.near_m.unwrap().to_bits(), near.to_bits());
                assert_eq!(crossings.far_m.unwrap().to_bits(), far.to_bits());
            }

            // BOTH flies the pair as given: it equals the authoritative path that existed at
            // ab4eb0c, and differs from the swapped NEITHER result.
            let both = calculate_zero_angle_with_station_presence(
                rifle(),
                300.0,
                0.0381,
                calm(),
                air(t, p, alt),
                StationAtmospherePresence::BOTH,
            )
            .unwrap();
            let authoritative = calculate_zero_angle_with_resolved_conditions(
                rifle(),
                300.0,
                0.0381,
                calm(),
                air(t, p, alt),
            )
            .unwrap();
            assert_eq!(both.to_bits(), authoritative.to_bits());
            assert_ne!(
                both.to_bits(),
                zero.to_bits(),
                "BOTH must not swap ({t}, {p}, {alt})"
            );

            let both_range = calculate_zero_range_from_angle_with_station_presence(
                rifle(),
                0.002,
                0.0381,
                calm(),
                air(t, p, alt),
                StationAtmospherePresence::BOTH,
            )
            .unwrap();
            let authoritative_range = calculate_zero_range_from_angle_with_resolved_conditions(
                rifle(),
                0.002,
                0.0381,
                calm(),
                air(t, p, alt),
            )
            .unwrap();
            assert_eq!(both_range, authoritative_range);
            assert_ne!(both_range.far_m.unwrap().to_bits(), far.to_bits());
        }
    }

    #[test]
    fn solver_twin_with_both_lies_between_out_of_band_neighbours() {
        let impact = |p: f64, presence| {
            let mut solver = TrajectorySolver::new_with_station_presence(
                rifle(),
                WindConditions::default(),
                air(20.0, p, 150.0),
                presence,
            );
            solver.set_max_range(600.0);
            solver.solve().unwrap().impact_velocity
        };
        let low = impact(1012.0, StationAtmospherePresence::NEITHER);
        let high = impact(1014.0, StationAtmospherePresence::NEITHER);
        let both = impact(1013.0, StationAtmospherePresence::BOTH);
        let neither = impact(1013.0, StationAtmospherePresence::NEITHER);
        // Denser air slows the bullet more: velocity falls as pressure rises.
        assert!(high < both && both < low, "{high} < {both} < {low}");
        assert_ne!(both.to_bits(), neither.to_bits());

        let temperature = |t: f64, presence| {
            let mut solver = TrajectorySolver::new_with_station_presence(
                rifle(),
                WindConditions::default(),
                air(t, 850.0, 1500.0),
                presence,
            );
            solver.set_max_range(600.0);
            solver.solve().unwrap().impact_velocity
        };
        let cold = temperature(14.8, StationAtmospherePresence::NEITHER);
        let warm = temperature(15.2, StationAtmospherePresence::NEITHER);
        let both = temperature(15.0, StationAtmospherePresence::BOTH);
        // Warmer air is thinner: velocity rises with temperature.
        assert!(cold < both && both < warm, "{cold} < {both} < {warm}");
        assert_ne!(
            both.to_bits(),
            temperature(15.0, StationAtmospherePresence::NEITHER).to_bits()
        );
    }

    /// The `legacy_seeded_estimates_are_pinned_bit_for_bit` fixture through the twin.
    #[test]
    fn monte_carlo_twin_with_neither_reproduces_the_legacy_seeded_pins() {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            ..BallisticInputs::default()
        };
        let params = MonteCarloParams {
            num_simulations: 200,
            target_distance: Some(500.0),
            ..MonteCarloParams::default()
        };
        let results = run_monte_carlo_with_station_presence(
            inputs,
            WindConditions::default(),
            params,
            0.01,
            Some(0x1352_5EED),
            StationAtmospherePresence::NEITHER,
        )
        .unwrap();
        assert_eq!(results.ranges.len(), 200);
        assert_eq!(
            results.hit_probability(DEFAULT_HIT_RADIUS_M).to_bits(),
            0.14_f64.to_bits()
        );
        // The legacy seeded pins of `monte_carlo_seeded_tests`, re-captured with them for the
        // aloft change and again for 0.53.0's exact m/s-to-fps factor.
        let expected_ranges: [f64; 3] = [1907.971675254514, 1936.4071761355535, 1912.8138856641388];
        let expected_velocities: [f64; 3] =
            [238.61799882917347, 239.91852440302557, 243.14025785167132];
        let expected_positions: [(f64, f64); 3] = [
            (-0.0643555891027261, 0.7344970251940016),
            (0.5769422288757002, 0.272272017857722),
            (-0.7440424902936682, 0.1541804454119371),
        ];
        for i in 0..3 {
            assert_eq!(results.ranges[i].to_bits(), expected_ranges[i].to_bits());
            assert_eq!(
                results.impact_velocities[i].to_bits(),
                expected_velocities[i].to_bits()
            );
            assert_eq!(
                results.impact_positions[i].y.to_bits(),
                expected_positions[i].0.to_bits()
            );
            assert_eq!(
                results.impact_positions[i].z.to_bits(),
                expected_positions[i].1.to_bits()
            );
        }
    }

    fn in_band_mc_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 800.0,
            temperature: 20.0,
            pressure: 1013.0,
            altitude: 150.0,
            ..BallisticInputs::default()
        }
    }

    #[test]
    fn monte_carlo_in_band_seeded_case_is_pinned_and_both_differs() {
        let params = MonteCarloParams {
            num_simulations: 50,
            target_distance: Some(500.0),
            ..MonteCarloParams::default()
        };
        // captured at ab4eb0c: (range, impact velocity) of the first three trials
        // Re-captured in 0.50.0 (the default 50 % RH aloft now holds the
        // station's water-vapour mole fraction, with a virtual-temperature lapse), old -> new:
        // ranges 1933.7023025926699 -> 1933.7006673718802, 1962.5974312446554 -> 1962.5957266568341
        // and 1938.055244658578 -> 1938.0537040308395 m (-8.0e-7 to -8.7e-7); velocities
        // 243.03343313165846 -> 243.0324000563029, 244.31973944033203 -> 244.3187166797008 and
        // 247.59724147726604 -> 247.596028157198 m/s (-4.2e-6 to -4.9e-6).
        // Re-captured in 0.53.0 (the drag kernels convert m/s to fps with the exact 1 / 0.3048,
        // not the rounded 3.280 84), old -> new: ranges 1933.7006673718802 -> 1933.7007095995816,
        // 1962.5957266568341 -> 1962.5957696498547 and 1938.0537040308395 -> 1938.0537457187465 m
        // (+4.2e-5 to +4.3e-5); velocities 243.0324000563029 -> 243.03240572734092,
        // 244.3187166797008 -> 244.31872232338907 and 247.596028157198 -> 247.59603386549796 m/s
        // (+5.6e-6 to +5.7e-6).
        let pinned = [
            (
                f64::from_bits(0x409e36cd86d138c9),
                f64::from_bits(0x406e610977bc643c),
            ),
            (
                f64::from_bits(0x409eaa621170684d),
                f64::from_bits(0x406e8a32f9286ec2),
            ),
            (
                f64::from_bits(0x409e4837091e2144),
                f64::from_bits(0x406ef312b59cf3e9),
            ),
        ];
        let seeded = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            in_band_mc_inputs(),
            WindConditions::default(),
            params.clone(),
            0.01,
            0x1352_5EED,
        )
        .unwrap();
        let neither = run_monte_carlo_with_station_presence(
            in_band_mc_inputs(),
            WindConditions::default(),
            params.clone(),
            0.01,
            Some(0x1352_5EED),
            StationAtmospherePresence::NEITHER,
        )
        .unwrap();
        for results in [&seeded, &neither] {
            assert_eq!(results.ranges.len(), 50);
            for (i, (range, velocity)) in pinned.iter().enumerate() {
                assert_eq!(results.ranges[i].to_bits(), range.to_bits(), "range[{i}]");
                assert_eq!(
                    results.impact_velocities[i].to_bits(),
                    velocity.to_bits(),
                    "velocity[{i}]"
                );
            }
        }
        let both = run_monte_carlo_with_station_presence(
            in_band_mc_inputs(),
            WindConditions::default(),
            params,
            0.01,
            Some(0x1352_5EED),
            StationAtmospherePresence::BOTH,
        )
        .unwrap();
        assert_ne!(both.ranges[0].to_bits(), pinned[0].0.to_bits());
        // 1013 hPa is denser than the ICAO 995 hPa it used to be swapped for: shorter flights.
        assert!(both.ranges[0] < pinned[0].0);
    }

    #[test]
    fn adaptive_monte_carlo_twin_is_pinned_and_both_differs() {
        let params = MonteCarloParams {
            num_simulations: 1,
            velocity_std_dev: 3.0,
            angle_std_dev: 3.5e-4,
            bc_std_dev: 0.01,
            wind_speed_std_dev: 1.0,
            target_distance: Some(300.0),
            base_wind_speed: 0.0,
            base_wind_direction: 0.0,
            azimuth_std_dev: 3.5e-4,
        };
        let convergence = McConvergence {
            min_samples: 40,
            max_samples: 80,
            batch_size: 40,
            ..McConvergence::default()
        };
        let legacy = run_monte_carlo_adaptive_seeded(
            &in_band_mc_inputs(),
            &WindConditions::default(),
            &params,
            &convergence,
            DEFAULT_HIT_RADIUS_M,
            7,
        )
        .unwrap();
        let neither = run_monte_carlo_adaptive_seeded_with_station_presence(
            &in_band_mc_inputs(),
            &WindConditions::default(),
            &params,
            &convergence,
            DEFAULT_HIT_RADIUS_M,
            7,
            StationAtmospherePresence::NEITHER,
        )
        .unwrap();
        for report in [&legacy, &neither] {
            assert_eq!(report.samples, 80);
            assert_eq!(report.attempts, 80);
            // captured at ab4eb0c
            // Re-captured in 0.50.0 (the default 50 % RH aloft now holds the
            // station's water-vapour mole fraction, with a virtual-temperature lapse), old -> new:
            // the hit probability did not move; the mean impact velocity 244.8044668331616 ->
            // 244.80335002519013 m/s (-4.6e-6) and the mean drop at the target 0.00242533056417438
            // -> 0.002425330711117544 m (+6.1e-8).
            // Re-captured in 0.53.0 (the drag kernels convert m/s to fps with the exact
            // 1 / 0.3048, not the rounded 3.280 84), old -> new: the hit probability did not
            // move; the mean impact velocity 244.80335002519013 -> 244.80335570200975 m/s
            // (+5.7e-6) and the mean drop 0.002425330711117544 -> 0.0024253308971163247 m
            // (+1.9e-10).
            assert_eq!(
                report.hit_probability.to_bits(),
                f64::from_bits(0x3fef99999999999a).to_bits()
            );
            assert_eq!(
                report.mean_impact_velocity_mps.to_bits(),
                0x406e99b5170465fc
            );
            assert_eq!(report.mean_drop_at_target_m.to_bits(), 0x3f63de499c52ae76);
        }
        let both = run_monte_carlo_adaptive_seeded_with_station_presence(
            &in_band_mc_inputs(),
            &WindConditions::default(),
            &params,
            &convergence,
            DEFAULT_HIT_RADIUS_M,
            7,
            StationAtmospherePresence::BOTH,
        )
        .unwrap();
        assert_ne!(both.mean_impact_velocity_mps.to_bits(), 0x406e99b5170465fc);
    }

    /// Every trial's impact position is its deviation from the baseline solve, so the baseline
    /// must fly the trials' air. With no dispersion each trial is the baseline itself, so the
    /// deviation is exactly zero under every presence, in-band readings included.
    #[test]
    fn monte_carlo_baseline_flies_the_trials_air() {
        let params = MonteCarloParams {
            num_simulations: 3,
            velocity_std_dev: 0.0,
            angle_std_dev: 0.0,
            bc_std_dev: 0.0,
            wind_speed_std_dev: 0.0,
            target_distance: Some(500.0),
            base_wind_speed: 0.0,
            base_wind_direction: 0.0,
            azimuth_std_dev: 0.0,
        };
        let inputs = BallisticInputs {
            temperature: 15.0,
            ..in_band_mc_inputs()
        };
        for presence in [
            StationAtmospherePresence::NEITHER,
            StationAtmospherePresence::new(true, false),
            StationAtmospherePresence::new(false, true),
            StationAtmospherePresence::BOTH,
        ] {
            let results = run_monte_carlo_with_station_presence(
                inputs.clone(),
                WindConditions::default(),
                params.clone(),
                0.0,
                Some(7),
                presence,
            )
            .unwrap();
            assert_eq!(results.impact_positions.len(), 3);
            for position in &results.impact_positions {
                assert_eq!(position.y.to_bits(), 0.0_f64.to_bits(), "{presence:?}");
                assert_eq!(position.z.to_bits(), 0.0_f64.to_bits(), "{presence:?}");
            }
        }
    }

    /// A zeroed drop fit zeroes in the air it flies: drops generated from a solve zeroed at
    /// 100 m in a typed in-band air fit back with no residual. A zero left on the old rule
    /// (ICAO air) under a flight in the typed air leaves one at every candidate BC.
    #[test]
    fn estimate_bc_fit_twin_zeroes_in_the_supplied_air() {
        let atmosphere = air(15.0, 1013.0, 150.0);
        let presence = StationAtmospherePresence::BOTH;
        let mut inputs = BallisticInputs {
            muzzle_velocity: 823.0,
            bc_value: 0.475,
            bc_type: DragModel::G1,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            sight_height: 0.0381,
            ..Default::default()
        };
        inputs.muzzle_angle = calculate_zero_angle_with_station_presence(
            inputs.clone(),
            100.0,
            0.0381,
            WindConditions::default(),
            atmosphere.clone(),
            presence,
        )
        .unwrap();
        let mut solver = TrajectorySolver::new_with_station_presence(
            inputs,
            WindConditions::default(),
            atmosphere.clone(),
            presence,
        );
        solver.set_max_range(750.0);
        let flight = solver.solve().unwrap();
        let points: Vec<(f64, f64)> = [300.0, 500.0]
            .iter()
            .map(|&d| {
                (
                    d,
                    fit_value_at(&flight.points, d, BcFitMode::Drop, 0.0381).unwrap(),
                )
            })
            .collect();
        let fit = estimate_bc_fit_with_station_presence(
            823.0,
            0.0109,
            0.00782,
            &points,
            DragModel::G1,
            BcFitMode::Drop,
            atmosphere,
            Some(100.0),
            0.0381,
            presence,
        )
        .unwrap();
        assert!((fit.bc - 0.475).abs() < 1e-9, "{fit:?}");
        assert!(fit.rms_error < 1e-9, "{fit:?}");
    }

    #[test]
    fn estimate_bc_fit_twin_is_pinned_and_both_fits_the_supplied_air() {
        let points = [(300.0, 650.0), (500.0, 560.0)];
        let fit = |p: f64, presence| {
            estimate_bc_fit_with_station_presence(
                823.0,
                0.0109,
                0.00782,
                &points,
                DragModel::G1,
                BcFitMode::Velocity,
                air(20.0, p, 150.0),
                None,
                0.0381,
                presence,
            )
            .unwrap()
            .bc
        };
        let legacy = estimate_bc_fit(
            823.0,
            0.0109,
            0.00782,
            &points,
            DragModel::G1,
            BcFitMode::Velocity,
            air(20.0, 1013.0, 150.0),
            None,
            0.0381,
        )
        .unwrap()
        .bc;
        // captured at ab4eb0c: 1013.0 hPa at 150 m was fitted in ICAO 995 hPa air.
        let pinned = f64::from_bits(0x3fe0000000000003);
        assert_eq!(legacy.to_bits(), pinned.to_bits());
        assert_eq!(
            fit(1013.0, StationAtmospherePresence::NEITHER).to_bits(),
            pinned.to_bits()
        );
        // The fit searches a 0.001 BC grid and 1 hPa moves the answer by about 0.0005, so the
        // out-of-band neighbours are 3 hPa away on each side to make "strictly between"
        // resolvable. They are flown as typed by every rule.
        let low = fit(1010.0, StationAtmospherePresence::NEITHER);
        let high = fit(1016.0, StationAtmospherePresence::NEITHER);
        let both = fit(1013.0, StationAtmospherePresence::BOTH);
        assert!(low < both && both < high, "{low} < {both} < {high}");
    }

    #[test]
    fn monte_carlo_kernel_twin_is_pinned_and_both_lies_between_neighbours() {
        let kernel_inputs = |p: f64| BallisticInputs {
            muzzle_velocity: 823.0,
            bc_value: 0.475,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            target_distance: 500.0,
            temperature: 20.0,
            pressure: p,
            altitude: 150.0,
            ..Default::default()
        };
        let solve = |p: f64, presence| {
            crate::monte_carlo::solve_trajectory_for_monte_carlo_with_station_presence(
                &kernel_inputs(p),
                presence,
            )
            .unwrap()
        };
        let legacy =
            crate::monte_carlo::solve_trajectory_for_monte_carlo(&kernel_inputs(1013.0)).unwrap();
        let neither = solve(1013.0, StationAtmospherePresence::NEITHER);
        for output in [&legacy, &neither] {
            // Captured at ab4eb0c (drop 0x40039eddd41bdb44, velocity 0x4080fe7009642434) when
            // this kernel flew the default 50 % RH in its density but 0 % in its sound speed.
            // Re-captured in 0.50.0, where it flies 50 % in both, exactly
            // as TrajectorySolver does: the drop is 0.61 mm longer and the speed
            // 0.19 m/s lower at 500 m.
            // Re-captured again with the aloft change (the aloft air now holds the station's
            // water-vapour mole fraction, with a virtual-temperature lapse): drop 2.453183461133607
            // -> 2.4531833213074137 m (-0.14 um), velocity 543.6188052770763 -> 543.6189355048916
            // m/s (+0.13 mm/s).
            // Re-captured in 0.53.0 (the drag kernels convert m/s to fps with the exact
            // 1 / 0.3048, not the rounded 3.280 84): drop 2.4531833213074137 -> 2.453183272328355
            // m (-0.05 um), velocity 543.6189355048916 -> 543.6189511573488 m/s (+0.016 mm/s).
            assert_eq!(output.drop.to_bits(), 0x4003a01e8d2df4d5);
            assert_eq!(output.velocity.to_bits(), 0x4080fcf39caa1513);
        }
        let low = solve(1012.0, StationAtmospherePresence::NEITHER).velocity;
        let high = solve(1014.0, StationAtmospherePresence::NEITHER).velocity;
        let both = solve(1013.0, StationAtmospherePresence::BOTH).velocity;
        assert!(high < both && both < low, "{high} < {both} < {low}");
    }
}

#[cfg(test)]
mod monte_carlo_seeded_tests {
    use super::*;

    /// Shared fixture for the seeded Monte Carlo tests: the crate defaults at an explicit
    /// 800 m/s muzzle velocity in still air.
    ///
    /// The brief for this task assumed the module already had such a helper; it did not (every
    /// test above restated the same two literals inline), so it is introduced here and the
    /// adaptive-driver tests below share it. The existing tests keep their own inline fixtures
    /// deliberately: rewriting them to call this helper would change nothing about what they
    /// assert but would put unrelated churn in the same commit as a bit-for-bit pin.
    fn seeded_test_fixture() -> (BallisticInputs, WindConditions) {
        (
            BallisticInputs {
                muzzle_velocity: 800.0,
                ..BallisticInputs::default()
            },
            WindConditions::default(),
        )
    }

    /// Dispersions for the adaptive-driver tests: a 300 m shot with small pointing and wind
    /// error, so almost every trial lands inside `DEFAULT_HIT_RADIUS_M` of the baseline.
    ///
    /// Tuned for *test wall time*, deliberately. A confidence sequence's half-width scales
    /// with `sqrt(p(1-p) * log(n) / n)`, so a hit probability near `1` reaches the default
    /// `0.02` target inside `min_samples` (1000 trials) while a `p` near `0.5` would need
    /// roughly 4-5x as many -- and every trial is a full trajectory solve, run unoptimised
    /// under `cargo test`. It stays a little short of a degenerate `p == 1`: a handful of
    /// misses in 1000 keeps the hit *counting* under test rather than trivially saturated.
    fn loose_params() -> MonteCarloParams {
        MonteCarloParams {
            num_simulations: 1, // deliberately absurd: the adaptive driver must ignore it
            velocity_std_dev: 3.0,
            angle_std_dev: 3.5e-4,
            bc_std_dev: 0.01,
            wind_speed_std_dev: 1.0,
            target_distance: Some(300.0),
            base_wind_speed: 0.0,
            base_wind_direction: 0.0,
            azimuth_std_dev: 3.5e-4,
        }
    }

    /// Params whose target plane sits *inside* the ground-impact scatter, so some trials
    /// arrive at it and some fall short.
    ///
    /// The pin fixture records ground impact between 1907 m and 1936 m for this projectile, so
    /// a 1920 m plane splits the run. That split is the point: with `loose_params()` every
    /// trial arrives, which makes `arrivals`, `samples` and `attempts` numerically identical
    /// and therefore useless for catching a report that populates one of them from another.
    fn mixed_arrival_params() -> MonteCarloParams {
        MonteCarloParams {
            num_simulations: 1,
            target_distance: Some(1920.0),
            ..MonteCarloParams::default()
        }
    }

    /// THE bit-for-bit compatibility contract for the legacy seeded Monte Carlo path
    /// (Plan C spec 9.5).
    ///
    /// Every literal below was captured by running this exact fixture against the tree at
    /// commit 5a421bf ("fix(decision-support): close the last three Plan B branch-review
    /// gaps"), i.e. the last commit before any Plan C change touched `src/cli_api.rs`, and
    /// printed with `{:?}` (shortest round-tripping form, so the pasted literal reproduces the
    /// captured `f64` to the bit).
    ///
    /// It exists to be run BEFORE and AFTER the per-trial body is extracted into
    /// [`MonteCarloTrialSampler::sample_one_trial`]. The extraction is only legitimate if the
    /// sequence and count of RNG draws per trial is unchanged, and that is not something the
    /// type system can check: a reordered or added draw shifts every subsequent sample and
    /// shows up here as a mismatch. If this test fails after a refactor of the trial loop, the
    /// refactor is wrong -- do not re-capture the literals.
    #[test]
    fn legacy_seeded_estimates_are_pinned_bit_for_bit() {
        let (inputs, wind) = seeded_test_fixture();
        let params = MonteCarloParams {
            num_simulations: 200,
            target_distance: Some(500.0),
            ..MonteCarloParams::default()
        };

        let results = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            inputs,
            wind,
            params,
            0.01,
            0x1352_5EED,
        )
        .expect("seeded legacy run");

        // Every trial is recorded: no solve failed and no target-plane interpolation was
        // skipped, so the three vectors are all 200 long. This is asserted, not assumed --
        // an extraction that started dropping trials would otherwise shorten the vectors
        // while the first three entries below still matched.
        assert_eq!(results.ranges.len(), 200, "ranges length");
        assert_eq!(
            results.impact_velocities.len(),
            200,
            "impact_velocities length"
        );
        assert_eq!(
            results.impact_positions.len(),
            200,
            "impact_positions length"
        );

        // 28 hits in 200 trials.
        assert_eq!(
            results.hit_probability(DEFAULT_HIT_RADIUS_M).to_bits(),
            0.14_f64.to_bits(),
            "hit_probability = {:?}",
            results.hit_probability(DEFAULT_HIT_RADIUS_M)
        );

        // Re-captured in 0.50.0 (the default 50 % RH aloft now holds the
        // station's water-vapour mole fraction, with a virtual-temperature lapse), old -> new:
        // ranges 1907.972891143359 -> 1907.9716332174821, 1936.408435469319 -> 1936.4071333440454
        // and 1912.8150447617645 -> 1912.81384414182 m (-6.3e-7 to -6.7e-7); velocities
        // 238.6187151542299 -> 238.6179931921287, 239.91923651600106 -> 239.9185187950357 and
        // 243.14112455427164 -> 243.14025219104838 m/s (-3.0e-6 to -3.6e-6); the impact positions
        // by at most 0.12 um (-0.0643556039548101 -> -0.06435559190712015, 0.7344970252014579 ->
        // 0.7344970251956466, 0.5769422971539162 -> 0.5769422272471794, 0.27227201756386726 ->
        // 0.2722720177468328, -0.7440425792472842 -> -0.7440424901848259, 0.1541804446282822 ->
        // 0.15418044529361857). The hit count did not move.
        // Re-captured in 0.53.0 (the drag kernels convert m/s to fps with the exact 1 / 0.3048,
        // not the rounded 3.280 84), old -> new: ranges 1907.9716332174821 -> 1907.971675254514,
        // 1936.4071333440454 -> 1936.4071761355535 and 1912.81384414182 -> 1912.8138856641388 m
        // (+4.1e-5 to +4.3e-5); velocities 238.6179931921287 -> 238.61799882917347,
        // 239.9185187950357 -> 239.91852440302557 and 243.14025219104838 -> 243.14025785167132
        // m/s (+5.6e-6 to +5.7e-6); the impact positions by at most 0.003 um
        // (-0.06435559190712015 -> -0.0643555891027261, 0.7344970251956466 ->
        // 0.7344970251940016, 0.5769422272471794 -> 0.5769422288757002, 0.2722720177468328 ->
        // 0.272272017857722, -0.7440424901848259 -> -0.7440424902936682, 0.15418044529361857 ->
        // 0.1541804454119371). The hit count did not move.

        let expected_ranges: [f64; 3] = [1907.971675254514, 1936.4071761355535, 1912.8138856641388];
        let expected_velocities: [f64; 3] =
            [238.61799882917347, 239.91852440302557, 243.14025785167132];
        let expected_positions: [(f64, f64, f64); 3] = [
            (0.0, -0.0643555891027261, 0.7344970251940016),
            (0.0, 0.5769422288757002, 0.272272017857722),
            (0.0, -0.7440424902936682, 0.1541804454119371),
        ];

        for (i, expected) in expected_ranges.iter().enumerate() {
            assert_eq!(
                results.ranges[i].to_bits(),
                expected.to_bits(),
                "ranges[{i}] = {:?}, pinned {expected:?}",
                results.ranges[i]
            );
        }
        for (i, expected) in expected_velocities.iter().enumerate() {
            assert_eq!(
                results.impact_velocities[i].to_bits(),
                expected.to_bits(),
                "impact_velocities[{i}] = {:?}, pinned {expected:?}",
                results.impact_velocities[i]
            );
        }
        for (i, (x, y, z)) in expected_positions.iter().enumerate() {
            let actual = results.impact_positions[i];
            assert_eq!(
                actual.x.to_bits(),
                x.to_bits(),
                "impact_positions[{i}].x = {:?}",
                actual.x
            );
            assert_eq!(
                actual.y.to_bits(),
                y.to_bits(),
                "impact_positions[{i}].y = {:?}",
                actual.y
            );
            assert_eq!(
                actual.z.to_bits(),
                z.to_bits(),
                "impact_positions[{i}].z = {:?}",
                actual.z
            );
        }
    }

    #[test]
    fn seeded_runs_are_deterministic_and_match_the_using_rng_path() {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            ..BallisticInputs::default()
        };
        let params = MonteCarloParams {
            num_simulations: 64,
            target_distance: Some(200.0),
            ..MonteCarloParams::default()
        };

        let a = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            inputs.clone(),
            WindConditions::default(),
            params.clone(),
            0.01,
            42,
        )
        .expect("seeded run a");
        let b = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            inputs,
            WindConditions::default(),
            params,
            0.01,
            42,
        )
        .expect("seeded run b");

        assert_eq!(a.ranges.len(), b.ranges.len());
        for (ra, rb) in a.ranges.iter().zip(b.ranges.iter()) {
            assert_eq!(ra.to_bits(), rb.to_bits());
        }
        for (pa, pb) in a.impact_positions.iter().zip(b.impact_positions.iter()) {
            assert_eq!(pa.x.to_bits(), pb.x.to_bits());
            assert_eq!(pa.y.to_bits(), pb.y.to_bits());
            assert_eq!(pa.z.to_bits(), pb.z.to_bits());
        }
    }

    #[test]
    fn different_seeds_generally_produce_different_draws() {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            ..BallisticInputs::default()
        };
        let params = MonteCarloParams {
            num_simulations: 32,
            velocity_std_dev: 5.0,
            target_distance: Some(200.0),
            ..MonteCarloParams::default()
        };

        let a = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            inputs.clone(),
            WindConditions::default(),
            params.clone(),
            0.0,
            1,
        )
        .expect("seeded run a");
        let b = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            inputs,
            WindConditions::default(),
            params,
            0.0,
            2,
        )
        .expect("seeded run b");

        assert_ne!(a.impact_velocities, b.impact_velocities);
    }

    #[test]
    fn adaptive_stops_at_target_half_width_on_an_easy_case() {
        let (inputs, wind) = seeded_test_fixture();
        let conv = McConvergence {
            target_half_width: 0.05,
            ..Default::default()
        };
        let r = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &loose_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            0x1352_ADA9,
        )
        .unwrap();

        assert_eq!(r.stop_reason, McStopReason::TargetHalfWidthMet);
        assert!(
            (r.ci_high - r.ci_low) / 2.0 <= 0.05 + 1e-12,
            "half-width {} exceeds the requested 0.05",
            (r.ci_high - r.ci_low) / 2.0
        );
        assert!(r.samples >= conv.min_samples, "stopped below min_samples");
        assert!(r.samples < conv.max_samples, "did not actually stop early");
        assert!(r.samples.is_multiple_of(conv.batch_size) || r.samples == conv.min_samples);
        assert!(r.ci_low <= r.hit_probability && r.hit_probability <= r.ci_high);

        // The report must describe the run it actually did, not the params it ignored.
        assert_eq!(r.hit_radius_m, DEFAULT_HIT_RADIUS_M);
        assert_eq!(r.target_distance_m, 300.0);
        assert_eq!(r.confidence_percent, 95);
        // `num_simulations` is 1 in `loose_params`; if it were honoured we would see 1 sample.
        assert!(
            r.samples > 1,
            "params.num_simulations must be ignored by the adaptive driver"
        );
        // The streaming moments ran over trials that reached the plane: a 300 m shot at
        // 800 m/s is still supersonic, and the dispersions are nonzero, so both must be too.
        assert!(
            r.mean_impact_velocity_mps > 0.0,
            "no impact velocity accumulated"
        );
        assert!(
            r.std_drop_at_target_m > 0.0 && r.std_wind_drift_at_target_m > 0.0,
            "dispersion collapsed: drop sd {} drift sd {}",
            r.std_drop_at_target_m,
            r.std_wind_drift_at_target_m
        );
    }

    #[test]
    fn adaptive_caps_at_max_samples_on_an_impossible_target() {
        let (inputs, wind) = seeded_test_fixture();
        let conv = McConvergence {
            target_half_width: 1e-6,
            max_samples: 3_000,
            batch_size: 500,
            min_samples: 1_000,
            level: ConfidenceLevel::P95,
        };
        let r = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &loose_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            7,
        )
        .unwrap();

        assert_eq!(r.stop_reason, McStopReason::MaxSamplesReached);
        assert_eq!(r.samples, 3_000);
    }

    /// The adaptive middle: a stop that is decided by the DATA, not by either bound.
    ///
    /// Every other stopping test lands on a boundary -- the easy case and the determinism case
    /// both stop at exactly `min_samples`, and the impossible case runs to `max_samples`. None
    /// of them would notice if the half-width check were, say, only consulted on the first
    /// batch. Here `min_samples` is 0 and `max_samples` is far away, so the sample count is
    /// whatever the confidence sequence decides it is, and the assertions pin that it landed
    /// strictly inside both bounds after more than one batch.
    #[test]
    fn adaptive_stops_between_the_floor_and_the_ceiling() {
        let (inputs, wind) = seeded_test_fixture();
        let conv = McConvergence {
            level: ConfidenceLevel::P95,
            target_half_width: 0.03,
            min_samples: 0,
            max_samples: 10_000,
            batch_size: 100,
        };
        let r = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &loose_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            0x1352_5A1D,
        )
        .unwrap();

        assert_eq!(r.stop_reason, McStopReason::TargetHalfWidthMet);
        assert!(r.samples > 0);
        assert!(
            r.samples.is_multiple_of(conv.batch_size),
            "samples {} is not a whole number of batches",
            r.samples
        );
        assert!(
            r.samples > conv.min_samples,
            "stopped on the floor, not on the data"
        );
        assert!(
            r.samples < conv.max_samples,
            "ran to the ceiling, so nothing adaptive was exercised"
        );
        assert!(
            r.samples > conv.batch_size,
            "stopped on the very first look ({} samples); the multi-batch path is untested",
            r.samples
        );
        assert!((r.ci_high - r.ci_low) / 2.0 <= 0.03 + 1e-12);
        assert!(r.ci_low <= r.hit_probability && r.hit_probability <= r.ci_high);
        assert_eq!(r.attempts, r.samples, "no trial should have been dropped");
    }

    /// The final batch is truncated so `max_samples` is a hard ceiling, not a threshold the
    /// last batch overshoots.
    ///
    /// `750 = 500 + 250`, so the second batch must run short. With a `max_samples` that is a
    /// whole multiple of `batch_size` -- as in every other test here -- the
    /// `batch_size.min(max_samples - attempts)` clamp never actually clamps, and a driver that
    /// ignored it entirely would pass. This one would report 1000.
    #[test]
    fn adaptive_runs_a_truncated_final_batch_up_to_max_samples() {
        let (inputs, wind) = seeded_test_fixture();
        let conv = McConvergence {
            level: ConfidenceLevel::P95,
            target_half_width: 1e-6,
            min_samples: 0,
            max_samples: 750,
            batch_size: 500,
        };
        let r = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &loose_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            0x1352_7B10,
        )
        .unwrap();

        assert_eq!(r.stop_reason, McStopReason::MaxSamplesReached);
        assert_eq!(
            r.samples, 750,
            "the 250-trial final batch did not run, or was not truncated"
        );
        assert_eq!(r.attempts, 750);
        assert!(!r.samples.is_multiple_of(conv.batch_size));
    }

    #[test]
    fn adaptive_is_deterministic_for_a_seed() {
        let (inputs, wind) = seeded_test_fixture();
        let conv = McConvergence::default();
        let a = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &loose_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            99,
        )
        .unwrap();
        let b = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &loose_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            99,
        )
        .unwrap();

        assert_eq!(a.hit_probability.to_bits(), b.hit_probability.to_bits());
        assert_eq!(a.samples, b.samples);
        assert_eq!(a.ci_low.to_bits(), b.ci_low.to_bits());
        assert_eq!(a.ci_high.to_bits(), b.ci_high.to_bits());
        // The streaming moments have to be reproducible too, not just the hit counts: they
        // are the part that would drift if the trial body consumed draws inconsistently.
        assert_eq!(
            a.mean_impact_velocity_mps.to_bits(),
            b.mean_impact_velocity_mps.to_bits()
        );
        assert_eq!(
            a.std_drop_at_target_m.to_bits(),
            b.std_drop_at_target_m.to_bits()
        );
    }

    #[test]
    fn adaptive_report_carries_schema_method_and_all_four_assumptions() {
        let (inputs, wind) = seeded_test_fixture();
        // Nothing here depends on the statistics converging, so keep it to one batch. The
        // fixture is the mixed-arrival one so the three cardinalities come out DISTINCT --
        // see the assertions below.
        let conv = McConvergence {
            min_samples: 0,
            max_samples: 50,
            batch_size: 50,
            target_half_width: 1.0,
            level: ConfidenceLevel::P90,
        };
        let r = run_monte_carlo_adaptive_seeded(
            &inputs,
            &wind,
            &mixed_arrival_params(),
            &conv,
            DEFAULT_HIT_RADIUS_M,
            0x1352_D0C5,
        )
        .unwrap();

        assert_eq!(r.schema_version, MC_ADAPTIVE_SCHEMA_VERSION_V1);
        assert_eq!(r.schema_version, 1);
        assert_eq!(r.method, "anytime_beta_binomial_mixture_cs_v1");
        assert_eq!(r.confidence_percent, 90);

        // The three cardinalities, pinned against each other rather than each against 50.
        // `attempts` and `samples` are both 50 here (nothing was dropped), but `arrivals` is
        // strictly smaller because the 1920 m plane sits inside the ground-impact scatter --
        // so a report that populated `arrivals` from `samples` (or vice versa) fails here,
        // which it could not if all three were the same number.
        assert_eq!(r.attempts, 50, "one full batch was drawn");
        assert_eq!(r.samples, 50, "no trial was dropped by the solver");
        assert!(
            r.arrivals > 0 && r.arrivals < r.samples,
            "fixture must split the run: arrivals {} of samples {}",
            r.arrivals,
            r.samples
        );
        // ...and the at-target statistics really are the `arrivals` population: two or more
        // arrivals is what makes a Bessel-corrected standard deviation defined at all.
        assert!(
            r.arrivals >= 2,
            "arrivals {} too few for a sample sd",
            r.arrivals
        );
        assert!(r.std_drop_at_target_m > 0.0 && r.std_impact_velocity_mps > 0.0);
        // The ordering invariant the doc comments promise.
        assert!(r.attempts >= r.samples && r.samples >= r.arrivals);

        // Length AND per-index full-string equality against literals restated here character
        // for character. Deliberately NOT compared against MC_ADAPTIVE_ASSUMPTIONS_V1: that
        // would be circular, passing for any edit to the constant. `contains()` is likewise
        // not a pin -- a substring probe survives a sentence being reworded, truncated, or
        // having its meaning inverted around the matched word.
        assert_eq!(r.assumptions.len(), 4, "exactly four assumptions expected");
        assert_eq!(
            r.assumptions[0],
            "Sampling uncertainty only: intervals cover Monte Carlo sampling error, not model error in the trajectory solver or its inputs."
        );
        assert_eq!(
            r.assumptions[1],
            "Anytime-valid stopping: the beta-binomial mixture confidence sequence keeps its coverage guarantee despite stopping the moment the target half-width is met."
        );
        assert_eq!(
            r.assumptions[2],
            "Input dispersions are the independent normal distributions declared in MonteCarloParams; correlations between inputs are not modeled."
        );
        assert_eq!(
            r.assumptions[3],
            "Continuous statistics are streaming Welford moments over trials that reached the target plane, reported with sample (n-1) standard deviations; hit probability's denominator includes all trials."
        );

        // The stop reason is a snake_case string on the wire, not a variant name or an index.
        assert_eq!(
            serde_json::to_string(&McStopReason::TargetHalfWidthMet).unwrap(),
            "\"target_half_width_met\""
        );
        assert_eq!(
            serde_json::to_string(&McStopReason::MaxSamplesReached).unwrap(),
            "\"max_samples_reached\""
        );
    }

    #[test]
    fn adaptive_rejects_nonsense_convergence() {
        let (inputs, wind) = seeded_test_fixture();
        let run = |conv: McConvergence| {
            run_monte_carlo_adaptive_seeded(
                &inputs,
                &wind,
                &loose_params(),
                &conv,
                DEFAULT_HIT_RADIUS_M,
                1,
            )
            .unwrap_err()
        };

        for bad_width in [0.0, -0.01, f64::NAN] {
            let err = run(McConvergence {
                target_half_width: bad_width,
                ..Default::default()
            });
            assert!(
                err.contains("target_half_width"),
                "error must name the field, got: {err}"
            );
        }

        let err = run(McConvergence {
            batch_size: 0,
            ..Default::default()
        });
        assert!(err.contains("batch_size"), "got: {err}");

        let err = run(McConvergence {
            min_samples: 5_000,
            max_samples: 1_000,
            ..Default::default()
        });
        assert!(err.contains("max_samples"), "got: {err}");
        assert!(err.contains("min_samples"), "got: {err}");

        let err = run(McConvergence {
            max_samples: 0,
            min_samples: 0,
            ..Default::default()
        });
        assert!(err.contains("max_samples"), "got: {err}");

        // Validation happens before any trajectory work: a rejected config costs no solves.
        let err = McConvergence {
            batch_size: 0,
            ..Default::default()
        }
        .validate()
        .unwrap_err();
        assert!(err.contains("batch_size"));
    }

    #[test]
    fn wilson_companion_matches_hit_probability_and_wilson_interval() {
        let (inputs, wind) = seeded_test_fixture();
        let params = MonteCarloParams {
            num_simulations: 128,
            target_distance: Some(500.0),
            ..MonteCarloParams::default()
        };
        let results = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            inputs,
            wind,
            params,
            0.01,
            0x1352_C0DE,
        )
        .expect("seeded legacy run");

        for level in [
            ConfidenceLevel::P90,
            ConfidenceLevel::P95,
            ConfidenceLevel::P99,
        ] {
            let (p_hat, (lo, hi), n) = results.hit_probability_wilson(DEFAULT_HIT_RADIUS_M, level);

            // The companion is a composition, not a re-derivation: p_hat must be the very
            // number `hit_probability` returns, bit for bit.
            assert_eq!(
                p_hat.to_bits(),
                results.hit_probability(DEFAULT_HIT_RADIUS_M).to_bits()
            );
            assert_eq!(n, results.impact_positions.len() as u64);

            // ...and the bounds must be `wilson_interval` over the same counts. The hit count
            // is recomputed here from the shared predicate rather than taken from the
            // companion, so a wrong denominator (e.g. excluding target shortfalls) fails.
            let hits = results
                .impact_positions
                .iter()
                .filter(|p| MonteCarloResults::position_is_hit(p, DEFAULT_HIT_RADIUS_M))
                .count() as u64;
            let (want_lo, want_hi) = wilson_interval(hits, n, level);
            assert_eq!(lo.to_bits(), want_lo.to_bits());
            assert_eq!(hi.to_bits(), want_hi.to_bits());
            assert!(lo <= p_hat && p_hat <= hi, "interval excludes p_hat");
        }

        // Empty results: hit_probability's 0.0 alongside wilson_interval's n == 0 ignorance.
        let empty = MonteCarloResults {
            ranges: Vec::new(),
            impact_velocities: Vec::new(),
            impact_positions: Vec::new(),
        };
        assert_eq!(
            empty.hit_probability_wilson(DEFAULT_HIT_RADIUS_M, ConfidenceLevel::P95),
            (0.0, (0.0, 1.0), 0)
        );
    }
}

#[cfg(test)]
mod monte_carlo_powder_curve_tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn powder_curve_preserves_sampled_muzzle_velocity_dispersion() {
        let inputs = BallisticInputs {
            muzzle_velocity: 700.0,
            powder_temp_curve: Some(vec![(15.0, 800.0)]),
            powder_curve_temp_c: Some(15.0),
            ..BallisticInputs::default()
        };
        let params = MonteCarloParams {
            num_simulations: 16,
            velocity_std_dev: 20.0,
            angle_std_dev: 1e-12,
            bc_std_dev: 1e-12,
            wind_speed_std_dev: 1e-12,
            target_distance: Some(100.0),
            azimuth_std_dev: 1e-12,
            ..MonteCarloParams::default()
        };

        let mut rng = StdRng::seed_from_u64(0x5EED_1176);
        let results = run_monte_carlo_with_wind_and_direction_std_dev_using_rng(
            inputs,
            WindConditions::default(),
            params,
            0.0,
            StationAtmospherePresence::NEITHER,
            &mut rng,
        )
        .expect("Monte Carlo solve");
        let min_velocity = results
            .impact_velocities
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let max_velocity = results
            .impact_velocities
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);

        assert!(
            max_velocity - min_velocity > 1.0,
            "20 m/s muzzle spread collapsed after curve resolution: impact-velocity span={} m/s",
            max_velocity - min_velocity
        );
    }
}

#[cfg(test)]
mod monte_carlo_wind_sampling_tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn wind_speed_sigma_does_not_change_seeded_direction_draws() {
        let base_wind = WindConditions {
            speed: 100.0,
            direction: 0.37,
            vertical_speed: 0.0,
        };
        let narrow_speed = MonteCarloWindSampler::new(&base_wind, 0.5, 0.2).unwrap();
        let wide_speed = MonteCarloWindSampler::new(&base_wind, 4.0, 0.2).unwrap();
        let mut narrow_rng = StdRng::seed_from_u64(0x5EED_1223);
        let mut wide_rng = StdRng::seed_from_u64(0x5EED_1223);
        let mut speed_changed = false;

        for _ in 0..32 {
            let narrow = narrow_speed.sample(&mut narrow_rng);
            let wide = wide_speed.sample(&mut wide_rng);
            assert!(narrow.speed > 0.0 && wide.speed > 0.0);
            assert_eq!(narrow.direction.to_bits(), wide.direction.to_bits());
            speed_changed |= narrow.speed.to_bits() != wide.speed.to_bits();
        }
        assert!(
            speed_changed,
            "different speed sigmas must still vary speed draws"
        );
    }

    #[test]
    fn zero_direction_sigma_has_no_angular_jitter() {
        let base_wind = WindConditions {
            speed: 100.0,
            direction: 0.37,
            vertical_speed: 0.0,
        };
        let sampler = MonteCarloWindSampler::new(&base_wind, 4.0, 0.0).unwrap();
        let mut rng = StdRng::seed_from_u64(0x5EED_1223);
        let mut speed_changed = false;

        for _ in 0..32 {
            let wind = sampler.sample(&mut rng);
            speed_changed |= wind.speed.to_bits() != base_wind.speed.to_bits();
            assert_eq!(wind.direction.to_bits(), base_wind.direction.to_bits());
        }
        assert!(speed_changed, "speed uncertainty should remain active");
    }

    #[test]
    fn direction_sigma_controls_seeded_angular_spread_in_radians() {
        let base_wind = WindConditions {
            speed: 100.0,
            direction: 0.37,
            vertical_speed: 0.0,
        };
        let narrow = MonteCarloWindSampler::new(&base_wind, 4.0, 0.1).unwrap();
        let wide = MonteCarloWindSampler::new(&base_wind, 4.0, 0.2).unwrap();
        let mut narrow_rng = StdRng::seed_from_u64(0x5EED_1223);
        let mut wide_rng = StdRng::seed_from_u64(0x5EED_1223);
        let mut nonzero_direction_draw = false;

        for _ in 0..32 {
            let narrow_wind = narrow.sample(&mut narrow_rng);
            let wide_wind = wide.sample(&mut wide_rng);
            assert_eq!(narrow_wind.speed.to_bits(), wide_wind.speed.to_bits());

            let narrow_delta = narrow_wind.direction - base_wind.direction;
            let wide_delta = wide_wind.direction - base_wind.direction;
            assert!((wide_delta - 2.0 * narrow_delta).abs() < 1e-12);
            nonzero_direction_draw |= narrow_delta.abs() > 1e-6;
        }
        assert!(
            nonzero_direction_draw,
            "positive radians sigma must vary direction"
        );
    }

    #[test]
    fn direction_sigma_rejects_negative_or_nonfinite_values() {
        let base_wind = WindConditions::default();
        for sigma in [-0.1, f64::NAN, f64::INFINITY] {
            assert!(MonteCarloWindSampler::new(&base_wind, 1.0, sigma).is_err());
        }
    }

    #[test]
    fn base_vertical_wind_rides_into_every_mc_sample() {
        // MBA-728: vertical wind is a systematic input, not a dispersion source —
        // every sampled wind must carry the base vertical un-dispersed. (Before
        // this fix, samples dropped it, biasing the whole MC cloud vs the baseline.)
        use rand::SeedableRng;
        let base_wind = WindConditions {
            vertical_speed: 4.2,
            ..Default::default()
        };
        let sampler = MonteCarloWindSampler::new(&base_wind, 1.0, 0.2).unwrap();
        let mut rng = rand::rngs::StdRng::seed_from_u64(7);
        for _ in 0..32 {
            let w = sampler.sample(&mut rng);
            assert_eq!(w.vertical_speed, 4.2);
        }
    }

    #[test]
    fn negative_speed_sample_reverses_wind_direction() {
        let direction = 0.25;
        let signed_speed = -2.5;
        let wind = wind_from_signed_speed_sample(signed_speed, direction, 0.0);
        let positive_wind = wind_from_signed_speed_sample(2.5, direction, 0.0);

        assert_eq!(wind.speed, 2.5);
        assert!(
            (wind.direction - (direction + std::f64::consts::PI)).abs() < f64::EPSILON,
            "negative speed must reverse direction by pi: got {}",
            wind.direction
        );
        assert_eq!(positive_wind.speed, 2.5);
        assert_eq!(positive_wind.direction, direction);

        let normalized_x = -wind.speed * wind.direction.cos();
        let normalized_z = -wind.speed * wind.direction.sin();
        let signed_x = -signed_speed * direction.cos();
        let signed_z = -signed_speed * direction.sin();
        assert!((normalized_x - signed_x).abs() < 1e-12);
        assert!((normalized_z - signed_z).abs() < 1e-12);
    }
}

#[cfg(test)]
mod bc_fit_objective_tests {
    use super::*;

    #[test]
    fn all_trials_refused_in_flight_preserve_the_atmosphere_cause() {
        let temperature = -273.1435;
        let error = estimate_bc_fit_with_station_presence(
            823.0,
            0.0109,
            0.00782,
            &[(800.0, 0.1), (900.0, 0.3)],
            DragModel::G7,
            BcFitMode::Drop,
            AtmosphericConditions {
                temperature,
                pressure: 0.0187,
                humidity: 0.0,
                ..Default::default()
            },
            Some(600.0),
            0.05,
            StationAtmospherePresence::BOTH,
        )
        .unwrap_err();
        let cause = error
            .atmosphere_error()
            .expect("the refused flight's cause");
        assert_eq!(cause.field(), "temperature_c");
        assert_eq!(cause.value().to_bits(), temperature.to_bits());
        assert_eq!(
            cause.reason(),
            crate::AtmosphereErrorReason::AirAloftBelowAbsoluteZero
        );
    }

    fn velocity_point(range_m: f64, velocity_mps: f64) -> TrajectoryPoint {
        TrajectoryPoint {
            time: 0.0,
            position: Vector3::new(range_m, 0.0, 0.0),
            velocity_magnitude: velocity_mps,
            kinetic_energy: 0.0,
            drag_coefficient: None,
        }
    }

    #[test]
    fn candidate_that_misses_an_observation_has_no_score() {
        let trajectory = vec![velocity_point(0.0, 800.0), velocity_point(100.0, 700.0)];
        let observations = vec![(50.0, 750.0), (150.0, 600.0)];

        assert!(
            fit_residual_sse(&trajectory, &observations, BcFitMode::Velocity, 0.0).is_none(),
            "a candidate that reaches only one of two observations must not compete on partial SSE"
        );

        let complete_observations = vec![(50.0, 740.0), (100.0, 680.0)];
        assert_eq!(
            fit_residual_sse(
                &trajectory,
                &complete_observations,
                BcFitMode::Velocity,
                0.0,
            ),
            Some(500.0)
        );
    }
}

#[cfg(test)]
mod cluster_bc_reference_space_tests {
    use super::*;

    fn acceleration_at_1100_fps(inputs: BallisticInputs) -> Vector3<f64> {
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let position = Vector3::zeros();
        let velocity = Vector3::new(1100.0 / crate::constants::MPS_TO_FPS, 0.0, 0.0);
        let station = solver.station_air().unwrap();
        solver.calculate_acceleration(&position, &velocity, &Vector3::zeros(), &station)
    }

    #[test]
    fn solver_passes_g7_reference_model_to_cluster_classifier() {
        let inputs = BallisticInputs {
            bc_value: 0.190,
            bc_type: DragModel::G7,
            bullet_mass: 77.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.224 * 0.0254,
            use_cluster_bc: true,
            ..BallisticInputs::default()
        };

        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let corrected = solver.apply_cluster_bc_correction(0.190, 2800.0);

        assert!(
            (corrected / 0.190 - 1.004).abs() < 1e-12,
            "solver selected the wrong G7 cluster multiplier: {}",
            corrected / 0.190
        );
    }

    /// `use_bc_segments` with no schedule flies the schedule estimated from the bullet on
    /// `TrajectorySolver`, as the per-step derivative path always did (0.53.0; through 0.52.0
    /// the solver flew the scalar BC there, so a library caller's flight depended on the path).
    #[test]
    fn use_bc_segments_without_a_schedule_flies_the_estimated_schedule() {
        let base = BallisticInputs {
            muzzle_velocity: 2710.0 * 0.3048,
            bc_value: 0.326,
            bc_type: DragModel::G7,
            bullet_mass: 140.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.264 * 0.0254,
            target_distance: 500.0 * 0.9144,
            use_rk4: true,
            ..BallisticInputs::default()
        };
        let impact_fps = |inputs: BallisticInputs| {
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(500.0 * 0.9144);
            solver.solve().expect("solves").impact_velocity / 0.3048
        };
        let scalar = impact_fps(base.clone());
        let flagged = BallisticInputs {
            use_bc_segments: true,
            ..base.clone()
        };
        let estimate = crate::bc_estimation::BCSegmentEstimator::estimate_bc_segments(
            0.326,
            0.264,
            140.0,
            "140gr bullet",
            "G7",
        );
        let explicit = BallisticInputs {
            bc_segments_data: Some(estimate.clone()),
            ..flagged.clone()
        };
        let (flag_only, with_schedule) = (impact_fps(flagged.clone()), impact_fps(explicit));
        eprintln!("scalar {scalar} fps, flag only {flag_only} fps, explicit {with_schedule} fps");
        assert_eq!(flag_only.to_bits(), with_schedule.to_bits());
        assert!(
            (flag_only - scalar).abs() > 1.0,
            "{flag_only} vs scalar {scalar}"
        );
    }

    #[test]
    fn velocity_bc_segments_are_not_cluster_corrected_twice() {
        let segmented_clustered = BallisticInputs {
            bc_value: 0.5,
            bc_type: DragModel::G7,
            use_bc_segments: true,
            bc_segments_data: Some(vec![
                crate::BCSegmentData {
                    velocity_min: 0.0,
                    velocity_max: 1_600.0,
                    bc_value: 0.4,
                },
                crate::BCSegmentData {
                    velocity_min: 1_600.0,
                    velocity_max: 5_000.0,
                    bc_value: 0.45,
                },
            ]),
            use_cluster_bc: true,
            ..BallisticInputs::default()
        };
        let mut segmented_only = segmented_clustered.clone();
        segmented_only.use_cluster_bc = false;
        let mut constant_clustered = segmented_clustered.clone();
        constant_clustered.bc_value = 0.4;
        constant_clustered.bc_segments_data = None;

        let stacked = acceleration_at_1100_fps(segmented_clustered);
        let segment_only = acceleration_at_1100_fps(segmented_only);
        let cluster_only = acceleration_at_1100_fps(constant_clustered);

        assert!(
            (stacked.x - segment_only.x).abs() < 1e-12,
            "segment BC already owns the velocity shape: stacked ax={} segment-only ax={}",
            stacked.x,
            segment_only.x
        );
        assert!(
            (cluster_only.x - segment_only.x).abs() > 1e-6,
            "cluster correction must remain active for a constant BC"
        );
    }

    #[test]
    fn mach_bc_segments_are_not_cluster_corrected_twice() {
        let mach_segmented_clustered = BallisticInputs {
            bc_value: 0.5,
            bc_type: DragModel::G7,
            use_bc_segments: false,
            bc_segments: Some(vec![(0.5, 0.3), (1.5, 0.5)]),
            use_cluster_bc: true,
            ..BallisticInputs::default()
        };
        let mut mach_segmented_only = mach_segmented_clustered.clone();
        mach_segmented_only.use_cluster_bc = false;

        let stacked = acceleration_at_1100_fps(mach_segmented_clustered);
        let segment_only = acceleration_at_1100_fps(mach_segmented_only);

        assert!(
            (stacked.x - segment_only.x).abs() < 1e-12,
            "Mach segment BC already owns the velocity shape: stacked ax={} segment-only ax={}",
            stacked.x,
            segment_only.x
        );
    }
}

#[cfg(test)]
mod velocity_bc_flag_tests {
    use super::*;

    fn acceleration_at_600_mps(inputs: BallisticInputs) -> Vector3<f64> {
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let station = solver.station_air().unwrap();
        solver.calculate_acceleration(
            &Vector3::zeros(),
            &Vector3::new(600.0, 0.0, 0.0),
            &Vector3::zeros(),
            &station,
        )
    }

    #[test]
    fn velocity_bc_data_requires_opt_in_in_trajectory_solver() {
        let scalar_inputs = BallisticInputs {
            bc_value: 0.5,
            bc_type: DragModel::G7,
            ..BallisticInputs::default()
        };
        let mut disabled_inputs = scalar_inputs.clone();
        disabled_inputs.bc_segments_data = Some(vec![crate::BCSegmentData {
            velocity_min: 0.0,
            velocity_max: 4_000.0,
            bc_value: 0.46,
        }]);
        disabled_inputs.use_bc_segments = false;
        let mut enabled_inputs = disabled_inputs.clone();
        enabled_inputs.use_bc_segments = true;
        let mut mach_only_inputs = scalar_inputs.clone();
        mach_only_inputs.bc_segments = Some(vec![(0.0, 0.4), (3.0, 0.4)]);
        let mut disabled_with_both = mach_only_inputs.clone();
        disabled_with_both.bc_segments_data = disabled_inputs.bc_segments_data.clone();

        let scalar = acceleration_at_600_mps(scalar_inputs);
        let disabled = acceleration_at_600_mps(disabled_inputs);
        let enabled = acceleration_at_600_mps(enabled_inputs);
        let mach_only = acceleration_at_600_mps(mach_only_inputs);
        let disabled_with_both = acceleration_at_600_mps(disabled_with_both);

        assert_eq!(
            disabled.x.to_bits(),
            scalar.x.to_bits(),
            "a populated velocity table must not change drag while use_bc_segments is false"
        );
        assert!(
            enabled.x < disabled.x - 1.0,
            "enabling the lower BC table must increase drag: disabled ax={} enabled ax={}",
            disabled.x,
            enabled.x
        );
        assert_eq!(
            disabled_with_both.x.to_bits(),
            mach_only.x.to_bits(),
            "disabling velocity data must fall through to an explicit Mach table"
        );
    }
}

#[cfg(test)]
mod mach_bc_segment_tests {
    use super::*;

    #[test]
    fn trajectory_solver_interpolates_explicit_mach_bc_segments() {
        let segmented_inputs = BallisticInputs {
            bc_value: 0.8,
            use_bc_segments: false,
            bc_segments: Some(vec![(1.0, 0.2), (2.0, 0.4)]),
            bc_segments_data: None,
            ..BallisticInputs::default()
        };

        let mut expected_inputs = segmented_inputs.clone();
        expected_inputs.bc_value = 0.3;
        expected_inputs.bc_segments = None;

        let atmosphere = AtmosphericConditions::default();
        let segmented_solver = TrajectorySolver::new(
            segmented_inputs,
            WindConditions::default(),
            atmosphere.clone(),
        );
        let expected_solver =
            TrajectorySolver::new(expected_inputs, WindConditions::default(), atmosphere);
        let position = Vector3::zeros();
        let (density, _, temp_c, pressure_hpa) = segmented_solver.resolved_atmosphere();
        let (_, local_speed_of_sound) = crate::atmosphere::get_local_atmosphere_humid(
            segmented_solver.atmosphere.altitude,
            segmented_solver.atmosphere.altitude,
            temp_c,
            pressure_hpa,
            density / 1.225,
            segmented_solver.atmosphere.humidity,
        );
        let velocity = Vector3::new(1.5 * local_speed_of_sound, 0.0, 0.0);
        // Both solvers fly the same default atmosphere, so they share one station.
        let station = segmented_solver.station_air().unwrap();

        let segmented_acceleration = segmented_solver.calculate_acceleration(
            &position,
            &velocity,
            &Vector3::zeros(),
            &station,
        );
        let expected_acceleration = expected_solver.calculate_acceleration(
            &position,
            &velocity,
            &Vector3::zeros(),
            &station,
        );

        assert!(
            (segmented_acceleration.x - expected_acceleration.x).abs() < 1e-12,
            "Mach 1.5 must interpolate BC 0.3: segmented ax={} expected ax={}",
            segmented_acceleration.x,
            expected_acceleration.x
        );
    }
}

#[cfg(test)]
mod custom_drag_table_validation_tests {
    use super::*;

    #[test]
    fn solve_accepts_zero_bc_when_custom_table_present() {
        let inputs = BallisticInputs {
            bc_value: 0.0, // ignored when a table is set
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            custom_drag_table: Some(crate::drag::DragTable::new(
                vec![0.5, 1.0, 2.0, 3.0],
                vec![0.23, 0.40, 0.30, 0.26],
            )),
            ..BallisticInputs::default()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        // Must not error on the bc_value gate.
        assert!(solver.solve().is_ok());
    }

    #[test]
    fn solve_still_requires_bc_without_table() {
        let inputs = BallisticInputs {
            bc_value: 0.0,
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            ..BallisticInputs::default()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        assert!(solver.solve().is_err());
    }
}

/// MBA-1356: cd_scale — a whole-curve multiplier on the custom-deck Cd.
#[cfg(test)]
mod cd_scale_tests {
    use super::*;

    fn deck() -> crate::drag::DragTable {
        crate::drag::DragTable::new(vec![0.5, 1.0, 2.0, 3.0], vec![0.23, 0.40, 0.30, 0.26])
    }

    fn deck_inputs(cd_scale: f64) -> BallisticInputs {
        BallisticInputs {
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            custom_drag_table: Some(deck()),
            cd_scale,
            ..BallisticInputs::default()
        }
    }

    #[test]
    fn default_cd_scale_is_one() {
        assert_eq!(BallisticInputs::default().cd_scale, 1.0);
    }

    /// (a) Default invariance: omitting `cd_scale` (picked up from `..Default::default()`)
    /// must be byte-identical to explicitly setting `1.0`, on the custom-deck Cd itself.
    #[test]
    fn cd_scale_absent_is_byte_identical_to_explicit_one() {
        let omitted = BallisticInputs {
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            custom_drag_table: Some(deck()),
            ..BallisticInputs::default()
        };
        let explicit = BallisticInputs {
            cd_scale: 1.0,
            ..omitted.clone()
        };

        let solver_omitted = TrajectorySolver::new(
            omitted,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let solver_explicit = TrajectorySolver::new(
            explicit,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );

        let cd_omitted = solver_omitted.calculate_drag_coefficient(700.0, 340.0);
        let cd_explicit = solver_explicit.calculate_drag_coefficient(700.0, 340.0);
        assert_eq!(
            cd_omitted.to_bits(),
            cd_explicit.to_bits(),
            "default cd_scale must be bit-identical to an explicit 1.0"
        );

        // And a full custom-deck solve (the existing pre-MBA-1356 test surface) must still
        // succeed unchanged with the field simply absent from the literal.
        let result = solver_omitted.solve();
        assert!(
            result.is_ok(),
            "existing custom-deck solves must pass unchanged"
        );
    }

    /// The custom-deck interpolation site multiplies the deck's Cd by `cd_scale` exactly.
    #[test]
    fn cd_scale_multiplies_the_interpolated_cd_exactly() {
        let velocity = 700.0;
        let speed_of_sound = 340.0;
        let mach = velocity / speed_of_sound;
        let expected_unscaled = deck().interpolate(mach);

        for &scale in &[0.90, 1.0, 1.10, 1.5] {
            let solver = TrajectorySolver::new(
                deck_inputs(scale),
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            let cd = solver.calculate_drag_coefficient(velocity, speed_of_sound);
            assert!(
                (cd - expected_unscaled * scale).abs() < 1e-12,
                "scale={scale}: cd={cd} expected={}",
                expected_unscaled * scale
            );
        }
    }

    /// (b) Scale-direction test, cli_api (RK4/RK45) solver path: a higher cd_scale means more
    /// drag, so the solve loses more velocity (and correspondingly drops more) over the same
    /// downrange distance; a lower cd_scale loses less.
    #[test]
    fn cd_scale_direction_on_cli_api_solver() {
        let solve = |scale: f64| {
            TrajectorySolver::new(
                deck_inputs(scale),
                WindConditions::default(),
                AtmosphericConditions::default(),
            )
            .solve()
            .expect("custom-deck solve should succeed")
        };

        let baseline = solve(1.0);
        let scaled_up = solve(1.10);
        let scaled_down = solve(0.90);

        assert!(
            scaled_up.impact_velocity < baseline.impact_velocity,
            "cd_scale=1.10 must increase drag -> lower impact velocity: base={} up={}",
            baseline.impact_velocity,
            scaled_up.impact_velocity
        );
        assert!(
            scaled_down.impact_velocity > baseline.impact_velocity,
            "cd_scale=0.90 must decrease drag -> higher impact velocity: base={} down={}",
            baseline.impact_velocity,
            scaled_down.impact_velocity
        );
    }

    /// (d) `validate_for_solve` rejects a non-finite or non-positive `cd_scale`.
    #[test]
    fn validate_for_solve_rejects_invalid_cd_scale() {
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let solver = TrajectorySolver::new(
                deck_inputs(bad),
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            assert!(
                solver.solve().is_err(),
                "cd_scale={bad} must be rejected by validate_for_solve"
            );
        }
    }

    /// `require_positive("cd_scale", ...)` is unconditional in `validate_for_solve` (see the
    /// comment there) — it must reject an invalid scale even with NO custom drag table present,
    /// not just on the deck path the other tests in this module exercise. Otherwise a caller
    /// that sets an invalid `cd_scale` without ever touching `custom_drag_table` would slip
    /// through unvalidated (the field would simply go unread on this path, but the validation
    /// gate itself must not silently skip it).
    #[test]
    fn validate_for_solve_rejects_invalid_cd_scale_without_a_custom_drag_table() {
        for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let inputs = BallisticInputs {
                bc_value: 0.5,
                bc_type: crate::DragModel::G1,
                bullet_mass: 0.0106,
                bullet_diameter: 0.00782,
                muzzle_velocity: 850.0,
                cd_scale: bad,
                ..BallisticInputs::default()
            };
            assert!(
                inputs.custom_drag_table.is_none(),
                "precondition: no custom deck"
            );
            let solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            assert!(
                solver.solve().is_err(),
                "cd_scale={bad} must be rejected by validate_for_solve even without a custom \
                 drag table"
            );
        }
    }

    /// cd_scale must be inert on the standard G-model/BC path (no custom_drag_table): the
    /// scale is read only inside the `custom_drag_table` branch, so a scale far from 1.0 must
    /// not perturb a plain G1/G7 solve at all.
    #[test]
    fn cd_scale_is_inert_without_a_custom_drag_table() {
        let make = |cd_scale: f64| BallisticInputs {
            bc_value: 0.5,
            bc_type: crate::DragModel::G1,
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            cd_scale,
            ..BallisticInputs::default()
        };
        let solver_neutral = TrajectorySolver::new(
            make(1.0),
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let solver_far = TrajectorySolver::new(
            make(1.5),
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let cd_neutral = solver_neutral.calculate_drag_coefficient(700.0, 340.0);
        let cd_far = solver_far.calculate_drag_coefficient(700.0, 340.0);
        assert_eq!(
            cd_neutral.to_bits(),
            cd_far.to_bits(),
            "cd_scale must not affect the G-model/BC drag path"
        );
    }

    /// (c) Cross-solver consistency: cli_api (RK4/RK45), derivatives-driven, and fast_trajectory
    /// all shift together (same relative direction) under cd_scale != 1.0 on the same deck.
    #[test]
    fn cd_scale_shifts_all_three_solver_paths_in_the_same_direction() {
        // --- cli_api ---
        let cli_solve = |scale: f64| {
            TrajectorySolver::new(
                deck_inputs(scale),
                WindConditions::default(),
                AtmosphericConditions::default(),
            )
            .solve()
            .expect("cli_api custom-deck solve should succeed")
        };
        let cli_baseline = cli_solve(1.0);
        let cli_scaled = cli_solve(1.10);
        assert!(
            cli_scaled.impact_velocity < cli_baseline.impact_velocity,
            "cli_api: cd_scale=1.10 must lower impact velocity"
        );

        // --- derivatives (the RK4/RK45 generic integrator's kernel) ---
        let derivatives_accel_x = |scale: f64| {
            let inputs = deck_inputs(scale);
            crate::derivatives::compute_derivatives(
                nalgebra::Vector3::zeros(),
                nalgebra::Vector3::new(700.0, 0.0, 0.0),
                &inputs,
                nalgebra::Vector3::zeros(),
                &KernelAtmosphere::uniform(1.225, 340.0).unwrap(),
                inputs.bc_value,
                None,
                0.0,
                None,
            )[3]
        };
        let deriv_baseline = derivatives_accel_x(1.0);
        let deriv_scaled = derivatives_accel_x(1.10);
        assert!(
            deriv_scaled < deriv_baseline,
            "derivatives: cd_scale=1.10 must make x-acceleration more negative (more drag): \
             base={deriv_baseline} scaled={deriv_scaled}"
        );

        // --- fast_trajectory (fast_integrate) ---
        let fast_final_speed = |scale: f64| {
            let inputs = deck_inputs(scale);
            let wind_sock = crate::wind::WindSock::new(vec![]);
            let params = crate::fast_trajectory::FastIntegrationParams {
                horiz: 500.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, 850.0, 0.0, 0.0],
                t_span: (0.0, 5.0),
                atmosphere: KernelAtmosphere::from_legacy_params(
                    (0.0, 15.0, 1013.25, 1.0),
                    crate::atmosphere::RelativeHumidity::DRY,
                )
                .unwrap(),
                atmo_sock: None,
            };
            let solution = crate::fast_trajectory::fast_integrate(&inputs, &wind_sock, params);
            assert!(
                solution.success,
                "fast_integrate must succeed for scale={scale}"
            );
            let last = solution.t.len() - 1;
            let (vx, vy, vz) = (
                solution.y[3][last],
                solution.y[4][last],
                solution.y[5][last],
            );
            (vx * vx + vy * vy + vz * vz).sqrt()
        };
        let fast_baseline = fast_final_speed(1.0);
        let fast_scaled = fast_final_speed(1.10);
        assert!(
            fast_scaled < fast_baseline,
            "fast_trajectory: cd_scale=1.10 must lower final speed: base={fast_baseline} scaled={fast_scaled}"
        );
    }
}

/// `custom_drag_reference`: a custom table flown as a reference curve, divided by the resolved
/// BC exactly as a built-in model's curve is, instead of the projectile's own Cd over sectional
/// density.
#[cfg(test)]
mod custom_drag_reference_tests {
    use super::*;

    /// The engine's own G7 table, as a caller would send it.
    fn g7_table() -> crate::drag::DragTable {
        crate::drag::DragTable::from_csv_str(include_str!("../data/g7.csv"))
            .expect("bundled table parses")
    }

    /// The engine's own G1 table, a curve far from `bc_type: G7`'s.
    fn g1_table() -> crate::drag::DragTable {
        crate::drag::DragTable::from_csv_str(include_str!("../data/g1.csv"))
            .expect("bundled table parses")
    }

    /// A .308 175 gr G7 0.243 at 823 m/s with a two-band ladder (edge at 2400 fps) whose BCs both
    /// differ from the scalar. The imperial mirrors are set too, so the sectional density read
    /// off these inputs is the one `TrajectorySolver::new` re-derives from the SI fields.
    fn laddered_inputs() -> BallisticInputs {
        BallisticInputs {
            bc_value: 0.243,
            bc_type: DragModel::G7,
            bullet_mass: 175.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.308 * 0.0254,
            weight_grains: 175.0,
            caliber_inches: 0.308,
            muzzle_velocity: 823.0,
            use_bc_segments: true,
            bc_segments_data: Some(vec![
                crate::BCSegmentData {
                    velocity_min: 2400.0,
                    velocity_max: 4000.0,
                    bc_value: 0.260,
                },
                crate::BCSegmentData {
                    velocity_min: 0.0,
                    velocity_max: 2400.0,
                    bc_value: 0.220,
                },
            ]),
            ..BallisticInputs::default()
        }
    }

    fn reference(inputs: BallisticInputs) -> BallisticInputs {
        BallisticInputs {
            custom_drag_table: Some(g7_table()),
            custom_drag_reference: true,
            ..inputs
        }
    }

    fn solve(inputs: BallisticInputs) -> TrajectoryResult {
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(800.0);
        solver.solve().expect("solve")
    }

    #[test]
    fn default_is_the_projectiles_own_curve() {
        assert!(!BallisticInputs::default().custom_drag_reference);
    }

    #[test]
    fn the_denominator_is_the_resolved_bc_for_a_reference_curve() {
        let own = BallisticInputs {
            custom_drag_table: Some(g7_table()),
            ..laddered_inputs()
        };
        let sd = own.sectional_density_lb_in2().expect("SD");
        assert_eq!(own.custom_drag_denominator(0.220), sd);
        let reference = reference(laddered_inputs());
        assert_eq!(reference.custom_drag_denominator(0.220), 0.220);
        assert_eq!(reference.custom_drag_denominator(0.260), 0.260);
    }

    /// The same ladder on the built-in G7 model and on the engine's G7 table sent as a reference
    /// curve is the same arithmetic, so the two fly bit-identically. Without the flag the table
    /// is read as the projectile's own Cd over sectional density, a different projectile.
    #[test]
    fn a_reference_curve_flies_a_ladder_exactly_as_the_builtin_model() {
        let builtin = solve(laddered_inputs());
        let table = solve(reference(laddered_inputs()));
        assert_eq!(table.points.len(), builtin.points.len());
        for (t, b) in table.points.iter().zip(&builtin.points) {
            assert_eq!(t.position, b.position);
            assert_eq!(
                t.velocity_magnitude.to_bits(),
                b.velocity_magnitude.to_bits()
            );
        }

        let own_curve = solve(BallisticInputs {
            custom_drag_reference: false,
            ..reference(laddered_inputs())
        });
        assert!(
            (own_curve.impact_velocity - builtin.impact_velocity).abs() > 10.0,
            "the fixture must tell the readings apart: {} vs {}",
            own_curve.impact_velocity,
            builtin.impact_velocity
        );
    }

    /// The table is what flies, not `bc_type`'s curve: the G7 table above is the same numbers as
    /// `bc_type: G7`, so it cannot tell them apart. The G1 table flown as a reference curve while
    /// `bc_type` stays G7 must equal the built-in G1 model with the same ladder, bit for bit; a
    /// drag site that read `bc_type` beside the flag would give the G7 answer instead.
    #[test]
    fn a_reference_curve_flies_the_table_not_bc_types_curve() {
        let table = solve(BallisticInputs {
            custom_drag_table: Some(g1_table()),
            custom_drag_reference: true,
            bc_type: DragModel::G7,
            ..laddered_inputs()
        });
        let builtin_g1 = solve(BallisticInputs {
            bc_type: DragModel::G1,
            ..laddered_inputs()
        });
        assert_eq!(table.points.len(), builtin_g1.points.len());
        for (t, b) in table.points.iter().zip(&builtin_g1.points) {
            assert_eq!(t.position, b.position);
            assert_eq!(
                t.velocity_magnitude.to_bits(),
                b.velocity_magnitude.to_bits()
            );
        }

        let builtin_g7 = solve(laddered_inputs());
        assert!(
            (builtin_g1.impact_velocity - builtin_g7.impact_velocity).abs() > 50.0,
            "the fixture must tell the curves apart: G1 {} vs G7 {}",
            builtin_g1.impact_velocity,
            builtin_g7.impact_velocity
        );
    }

    /// The BC divides the curve again, so it is held to the built-in model's rule, while the
    /// own-curve reading still ignores it.
    #[test]
    fn validate_for_solve_requires_a_bc_for_a_reference_curve() {
        for bad in [0.0, -0.1, f64::NAN, f64::INFINITY] {
            let inputs = BallisticInputs {
                bc_value: bad,
                ..reference(laddered_inputs())
            };
            let error = TrajectorySolver::new(
                inputs.clone(),
                WindConditions::default(),
                AtmosphericConditions::default(),
            )
            .solve()
            .expect_err("a reference curve needs a finite positive BC");
            assert!(error.to_string().contains("bc_value"), "{error}");

            let own_curve = BallisticInputs {
                custom_drag_reference: false,
                use_bc_segments: false,
                bc_segments_data: None,
                ..inputs
            };
            assert!(
                TrajectorySolver::new(
                    own_curve,
                    WindConditions::default(),
                    AtmosphericConditions::default(),
                )
                .solve()
                .is_ok(),
                "bc_value={bad} is still ignored by the own-curve reading"
            );
        }
    }

    /// An Army Standard Metro BC divides a reference curve, so its conversion is real: the
    /// scalar and every band convert exactly as they would on the built-in model, and no inert
    /// warning is raised.
    #[test]
    fn army_standard_metro_converts_a_reference_curves_bcs() {
        let asm = BallisticInputs {
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            ..reference(laddered_inputs())
        };
        assert!(asm.bc_reference_standard_inert_warning().is_none());
        assert!(BallisticInputs {
            custom_drag_reference: false,
            ..asm.clone()
        }
        .bc_reference_standard_inert_warning()
        .is_some());

        let converted = solve(asm);
        let builtin_asm = solve(BallisticInputs {
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            ..laddered_inputs()
        });
        let icao = solve(reference(laddered_inputs()));
        assert_eq!(
            converted.impact_velocity.to_bits(),
            builtin_asm.impact_velocity.to_bits()
        );
        assert!(
            converted.impact_velocity < icao.impact_velocity,
            "the ASM BCs are smaller once converted, so the bullet must slow more: {} vs {}",
            converted.impact_velocity,
            icao.impact_velocity
        );
    }

    /// The reported Cd is the projectile's own: the reference curve times SD over the band BC
    /// that flies, exactly as for a built-in model.
    #[test]
    fn the_reported_cd_is_the_projectiles_own() {
        let inputs = reference(laddered_inputs());
        let sd = inputs.sectional_density_lb_in2().expect("SD");
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let sos = 340.0;
        for (fps, band_bc) in [(2600.0, 0.260), (2200.0, 0.220)] {
            let velocity = fps / crate::constants::MPS_TO_FPS;
            let expected = g7_table().interpolate(velocity / sos) * sd / band_bc;
            let reported = solver
                .effective_drag_coefficient(velocity, sos)
                .expect("mass and diameter are set");
            assert!(
                (reported - expected).abs() < 1e-12,
                "{fps} fps: reported {reported}, expected {expected}"
            );
        }
    }
}

#[cfg(test)]
mod humid_local_mach_tests {
    use super::*;

    fn solver_with_station_humidity(humidity_percent: f64) -> TrajectorySolver {
        let inputs = BallisticInputs {
            custom_drag_table: Some(crate::drag::DragTable::new(vec![0.5, 1.5], vec![0.1, 1.1])),
            ..BallisticInputs::default()
        };
        TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions {
                temperature: 30.0,
                pressure: 1013.25,
                humidity: humidity_percent,
                altitude: 0.0,
            },
        )
    }

    fn acceleration(solver: &TrajectorySolver, base_ratio: f64) -> Vector3<f64> {
        // The solver's own 30 C / 1013.25 hPa station and humidity, with a density ratio the
        // test holds fixed so that only the sound speed can respond to the humidity.
        let humidity =
            crate::atmosphere::RelativeHumidity::try_percent(solver.atmosphere.humidity).unwrap();
        let station = StationAir::with_density_ratio(
            solver.atmosphere.altitude,
            30.0,
            1013.25,
            base_ratio,
            humidity,
        )
        .unwrap();
        solver.calculate_acceleration(
            &Vector3::zeros(),
            &Vector3::new(350.0, 0.0, 0.0),
            &Vector3::zeros(),
            &station,
        )
    }

    #[test]
    fn local_mach_uses_station_humidity_when_density_is_held_constant() {
        let dry = acceleration(&solver_with_station_humidity(0.0), 1.0);
        let humid = acceleration(&solver_with_station_humidity(100.0), 1.0);

        assert!(
            humid.x > dry.x,
            "humid sound speed should lower Mach and drag on the rising test curve: dry ax={} humid ax={}",
            dry.x,
            humid.x
        );
    }

    #[test]
    fn active_atmosphere_zone_uses_zone_humidity_instead_of_station_humidity() {
        let zone_humidity = 80.0;
        let zone_ratio =
            crate::atmosphere::calculate_air_density_cimp(30.0, 1013.25, zone_humidity) / 1.225;
        let station_solver = solver_with_station_humidity(zone_humidity);
        let mut zoned_solver = solver_with_station_humidity(0.0);
        zoned_solver.set_atmo_segments(vec![(30.0, 1013.25, zone_humidity, 1_000.0)]);

        let station = acceleration(&station_solver, zone_ratio);
        let zoned = acceleration(&zoned_solver, zone_ratio);

        assert!(
            (zoned - station).norm() < 1e-12,
            "active zone T/P/RH should override the station atmosphere: station={station:?} zoned={zoned:?}"
        );
    }
}

#[cfg(test)]
mod inclined_atmosphere_frame_tests {
    use super::*;

    fn expected_shot_frame_vector(level: Vector3<f64>, angle: f64) -> Vector3<f64> {
        let (sin_angle, cos_angle) = angle.sin_cos();
        Vector3::new(
            level.x * cos_angle + level.y * sin_angle,
            -level.x * sin_angle + level.y * cos_angle,
            level.z,
        )
    }

    #[test]
    fn inclined_positions_at_same_world_altitude_have_same_solver_acceleration() {
        let angle = std::f64::consts::FRAC_PI_6;
        let inputs = BallisticInputs {
            shooting_angle: angle,
            ..BallisticInputs::default()
        };
        let atmosphere = AtmosphericConditions {
            altitude: 100.0,
            ..AtmosphericConditions::default()
        };
        let solver = TrajectorySolver::new(inputs, WindConditions::default(), atmosphere);
        let station = solver.station_air().unwrap();
        let velocity = Vector3::new(600.0, 0.0, 0.0);
        let along_slant = Vector3::new(1_000.0, 0.0, 0.0);
        let across_slant = Vector3::new(0.0, 500.0 / angle.cos(), 0.0);

        let a = solver.calculate_acceleration(&along_slant, &velocity, &Vector3::zeros(), &station);
        let b =
            solver.calculate_acceleration(&across_slant, &velocity, &Vector3::zeros(), &station);

        assert!(
            (a - b).norm() < 1e-10,
            "solver acceleration differs at equal world altitude: {a:?} vs {b:?}"
        );
    }

    #[test]
    fn inclined_headwind_is_rotated_into_solver_frame() {
        let angle = std::f64::consts::FRAC_PI_6;
        let inputs = BallisticInputs {
            shooting_angle: angle,
            ..BallisticInputs::default()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let level_headwind = Vector3::new(-100.0, 0.0, 0.0);
        let velocity = expected_shot_frame_vector(level_headwind, angle);
        let station = solver.station_air().unwrap();
        let actual =
            solver.calculate_acceleration(&Vector3::zeros(), &velocity, &level_headwind, &station);

        assert!(
            (actual - solver.gravity_acceleration()).norm() < 1e-12,
            "co-moving horizontal wind must leave only shot-frame gravity: {actual:?}"
        );
    }

    #[test]
    fn inclined_coriolis_is_rotated_into_solver_frame() {
        let angle = std::f64::consts::FRAC_PI_6;
        let latitude_deg = 45.0_f64;
        let shot_azimuth = 0.4_f64;
        let velocity = Vector3::new(600.0, 20.0, 5.0);
        let base_inputs = BallisticInputs {
            shooting_angle: angle,
            latitude: Some(latitude_deg),
            shot_azimuth,
            ..BallisticInputs::default()
        };
        let acceleration = |enable_coriolis| {
            let mut inputs = base_inputs.clone();
            inputs.enable_coriolis = enable_coriolis;
            let solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            let station = solver.station_air().unwrap();
            solver.calculate_acceleration(&Vector3::zeros(), &velocity, &Vector3::zeros(), &station)
        };

        let omega_earth = 7.2921159e-5_f64;
        let latitude = latitude_deg.to_radians();
        let level_omega = Vector3::new(
            omega_earth * latitude.cos() * shot_azimuth.cos(),
            omega_earth * latitude.sin(),
            -omega_earth * latitude.cos() * shot_azimuth.sin(),
        );
        let expected = -2.0 * expected_shot_frame_vector(level_omega, angle).cross(&velocity);
        let actual = acceleration(true) - acceleration(false);

        assert!(
            (actual - expected).norm() < 1e-12,
            "inclined Coriolis mismatch: actual={actual:?}, expected={expected:?}"
        );
    }
}

#[cfg(test)]
mod terminal_range_interpolation_tests {
    use super::*;

    #[test]
    fn terminal_finalizer_selects_the_earliest_crossed_boundary() {
        let inputs = BallisticInputs {
            ground_threshold: 0.0,
            ..BallisticInputs::default()
        };
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(120.0);

        let previous_speed = 700.0;
        let mut points = vec![TrajectoryPoint {
            time: 99.0,
            position: Vector3::new(90.0, 1.0, -1.0),
            velocity_magnitude: previous_speed,
            kinetic_energy: 0.5 * solver.inputs.bullet_mass * previous_speed.powi(2),
            drag_coefficient: None,
        }];
        let mut max_height = 1.0;
        let termination = solver
            .append_terminal_endpoint(
                &mut points,
                Vector3::new(130.0, -3.0, 3.0),
                Vector3::new(600.0, 0.0, 0.0),
                101.0,
                &mut max_height,
                &mut 0,
            )
            .expect("the final step brackets supported boundaries");

        assert_eq!(termination, TrajectoryTermination::GroundThreshold);
        assert_eq!(points.len(), 2);
        let terminal = points.last().expect("terminal point");
        assert_eq!(terminal.time, 99.5);
        assert_eq!(terminal.position, Vector3::new(100.0, 0.0, 0.0));
        assert_eq!(terminal.velocity_magnitude, 675.0);
        assert_eq!(
            terminal.kinetic_energy,
            0.5 * solver.inputs.bullet_mass * 675.0_f64.powi(2)
        );

        // At x=100 the range and ground crossings tie; physical ground impact wins explicitly.
        solver.set_max_range(100.0);
        let mut tied_points = vec![points[0].clone()];
        assert_eq!(
            solver
                .append_terminal_endpoint(
                    &mut tied_points,
                    Vector3::new(130.0, -3.0, 3.0),
                    Vector3::new(600.0, 0.0, 0.0),
                    101.0,
                    &mut max_height,
                    &mut 0,
                )
                .expect("tied boundaries remain a valid terminal"),
            TrajectoryTermination::GroundThreshold
        );
    }

    #[test]
    fn sub_ulp_terminal_crossing_replaces_instead_of_duplicating_range() {
        let ground_threshold = f64::from_bits(1.0_f64.to_bits() - 1);
        let inputs = BallisticInputs {
            ground_threshold,
            ..BallisticInputs::default()
        };
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(1_000.0);

        let speed = 700.0;
        let mut points = vec![TrajectoryPoint {
            time: 0.0,
            position: Vector3::new(100.0, 1.0, 0.0),
            velocity_magnitude: speed,
            kinetic_energy: 0.5 * solver.inputs.bullet_mass * speed.powi(2),
            drag_coefficient: None,
        }];
        let mut max_height = 1.0;
        let termination = solver
            .append_terminal_endpoint(
                &mut points,
                Vector3::new(101.0, 0.0, 0.0),
                Vector3::new(699.0, 0.0, 0.0),
                1.0,
                &mut max_height,
                &mut 0,
            )
            .expect("sub-ULP ground crossing remains representable as one terminal state");

        assert_eq!(termination, TrajectoryTermination::GroundThreshold);
        assert_eq!(points.len(), 1);
        assert_eq!(points[0].position.x, 100.0);
        assert_eq!(points[0].position.y.to_bits(), ground_threshold.to_bits());
        assert!(points[0].time > 0.0);
    }

    /// MBA-1599: at the bottom of the BC range the projectile sheds its downrange speed within a
    /// few metres and then falls almost straight down. Once a whole step moves x by less than half
    /// a ULP, `x + vx*dt == x` while y keeps falling. Every solver must keep one stored point per
    /// downrange distance and still end at the real boundary, so the checked observation API
    /// accepts the flight. Euler flies 2e-4 because explicit Euler at 1 ms is unstable at 1e-4.
    #[test]
    fn downrange_stall_replaces_instead_of_duplicating_range() {
        for (name, use_rk4, use_adaptive_rk45, bc_value) in [
            ("Euler", false, false, 2.0e-4),
            ("RK4", true, false, 1.0e-4),
            ("RK45", true, true, 1.0e-4),
        ] {
            let inputs = BallisticInputs {
                bc_value,
                bc_type: DragModel::G7,
                bullet_mass: 0.01134,
                bullet_diameter: 0.00782,
                muzzle_velocity: 823.0,
                use_rk4,
                use_adaptive_rk45,
                ground_threshold: -100.0,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(300.0);
            solver.set_time_step(0.001);

            let result = solver
                .solve()
                .unwrap_or_else(|error| panic!("{name}: a stalled flight still solves: {error}"));
            assert!(
                result
                    .points
                    .windows(2)
                    .all(|pair| pair[1].position.x > pair[0].position.x),
                "{name}: stored downrange distances must strictly increase"
            );
            assert_eq!(
                result.termination,
                TrajectoryTermination::GroundThreshold,
                "{name}"
            );
            assert!(
                result.max_range > 0.0 && result.max_range < 300.0,
                "{name}: the stall ends short of max_range, got {} m",
                result.max_range
            );
            let terminal = result.points.last().expect("terminal point");
            assert_eq!(terminal.position.y, -100.0, "{name}");
            result
                .sample_observations(50.0, 100)
                .unwrap_or_else(|error| panic!("{name}: checked sampling refused: {error}"));
        }
    }

    #[test]
    fn every_solver_appends_an_exact_max_range_endpoint() {
        let target_range = 0.1;
        let modes = [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ];

        for (name, use_rk4, use_adaptive_rk45) in modes {
            let inputs = BallisticInputs {
                use_rk4,
                use_adaptive_rk45,
                ground_threshold: f64::NEG_INFINITY,
                enable_trajectory_sampling: true,
                sample_interval: target_range,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(target_range);

            let result = solver.solve().expect("short-range solve should succeed");
            let terminal = result.points.last().expect("terminal point is missing");
            let muzzle = result.points.first().expect("muzzle point is missing");

            assert_eq!(result.termination, TrajectoryTermination::MaxRange);
            assert_eq!(
                terminal.position.x.to_bits(),
                target_range.to_bits(),
                "{name} did not terminate exactly at max_range"
            );
            assert_eq!(result.max_range.to_bits(), target_range.to_bits());
            assert!(
                result.time_of_flight > 0.0 && result.time_of_flight < solver.time_step,
                "{name} terminal time was not interpolated within the crossing step: {}",
                result.time_of_flight
            );
            assert_eq!(result.time_of_flight.to_bits(), terminal.time.to_bits());
            assert_eq!(
                result.impact_velocity.to_bits(),
                terminal.velocity_magnitude.to_bits()
            );
            assert_eq!(
                result.impact_energy.to_bits(),
                terminal.kinetic_energy.to_bits()
            );
            let expected_energy = 0.5 * solver.inputs.bullet_mass * result.impact_velocity.powi(2);
            assert!((result.impact_energy - expected_energy).abs() < 1e-12);
            assert!(terminal.velocity_magnitude < muzzle.velocity_magnitude);
            assert!(terminal.kinetic_energy < muzzle.kinetic_energy);

            let terminal_sample = result
                .sampled_points
                .as_ref()
                .and_then(|samples| samples.last())
                .expect("terminal trajectory sample is missing");
            assert_eq!(
                terminal_sample.distance_m.to_bits(),
                target_range.to_bits(),
                "{name} sampling did not include max_range"
            );
            assert_eq!(
                terminal_sample.time_s.to_bits(),
                result.time_of_flight.to_bits()
            );
            assert_eq!(
                terminal_sample.velocity_mps.to_bits(),
                result.impact_velocity.to_bits()
            );
            assert!((terminal_sample.energy_j - result.impact_energy).abs() < 1e-12);
        }
    }
}

#[cfg(test)]
mod precession_inertia_wiring_tests {
    use super::*;

    #[test]
    fn solver_uses_projectile_specific_moments_of_inertia() {
        let mass_kg = 55.0 * crate::constants::GRAINS_TO_KG;
        let caliber_m = 0.224 * 0.0254;
        let length_m = 0.75 * 0.0254;
        let inputs = BallisticInputs {
            bullet_mass: mass_kg,
            bullet_diameter: caliber_m,
            bullet_length: length_m,
            muzzle_velocity: 800.0,
            twist_rate: 7.0,
            enable_precession_nutation: true,
            use_rk4: false,
            use_adaptive_rk45: false,
            ..BallisticInputs::default()
        };
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(0.1);

        let (air_density, speed_of_sound, _, _) = solver.resolved_atmosphere();
        let velocity_mps = solver.inputs.muzzle_velocity;
        let velocity_fps = velocity_mps * crate::constants::MPS_TO_FPS;
        let twist_rate_ft = solver.inputs.twist_rate / 12.0;
        let spin_rate_rad_s = (velocity_fps / twist_rate_ft) * 2.0 * std::f64::consts::PI;
        let initial_state = AngularState {
            pitch_angle: 0.001,
            yaw_angle: 0.001,
            pitch_rate: 0.0,
            yaw_rate: 0.0,
            precession_angle: 0.0,
            nutation_phase: 0.0,
        };
        let params = PrecessionNutationParams {
            mass_kg,
            caliber_m,
            length_m,
            spin_rate_rad_s,
            spin_inertia: crate::spin_decay::calculate_moment_of_inertia(
                mass_kg, caliber_m, length_m, "ogive",
            ),
            transverse_inertia: crate::pitch_damping::calculate_transverse_moment_of_inertia(
                mass_kg, caliber_m, length_m, "ogive",
            ),
            velocity_mps,
            air_density_kg_m3: air_density,
            mach: velocity_mps / speed_of_sound,
            pitch_damping_coeff: PitchDampingCoefficients::default().subsonic,
            nutation_damping_factor: 0.05,
        };
        let expected = calculate_combined_angular_motion(
            &params,
            &initial_state,
            0.0,
            solver.time_step,
            0.001,
        );
        let actual = solver
            .solve()
            .expect("one-step solve should succeed")
            .angular_state
            .expect("precession/nutation was enabled");

        assert!(
            (actual.precession_angle - expected.precession_angle).abs() < 1e-15,
            "precession phase used the wrong inertia: actual={}, expected={}",
            actual.precession_angle,
            expected.precession_angle
        );
        assert!(
            (actual.nutation_phase - expected.nutation_phase).abs() < 1e-15,
            "nutation phase used the wrong inertia: actual={}, expected={}",
            actual.nutation_phase,
            expected.nutation_phase
        );
    }
}

#[cfg(test)]
mod form_factor_drag_tests {
    use super::*;

    fn acceleration_with_form_factor_flag(enabled: bool) -> Vector3<f64> {
        let inputs = BallisticInputs {
            bc_value: 0.462,
            bc_type: DragModel::G1,
            bullet_model: Some("168gr SMK Match".to_string()),
            use_form_factor: enabled,
            ..BallisticInputs::default()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let station = solver.station_air().unwrap();
        solver.calculate_acceleration(
            &Vector3::zeros(),
            &Vector3::new(600.0, 0.0, 0.0),
            &Vector3::zeros(),
            &station,
        )
    }

    #[test]
    fn measured_bc_drag_does_not_apply_name_based_form_factor_again() {
        let baseline = acceleration_with_form_factor_flag(false);
        let flagged = acceleration_with_form_factor_flag(true);

        assert!(
            (flagged - baseline).norm() < 1e-12,
            "published BC already encodes form factor: baseline={baseline:?} flagged={flagged:?}"
        );
    }
}

#[cfg(test)]
mod rk45_adaptivity_tests {
    use super::*;

    #[test]
    fn cli_rk45_error_norm_scales_components_independently() {
        let position = Vector3::new(1.0e9, 0.0, 0.0);
        let velocity = Vector3::new(800.0, 0.0, 0.0);
        let fifth_position = position;
        let fifth_velocity = velocity;
        let fourth_position = position;
        let fourth_velocity = Vector3::new(800.0, 1.0e-3, 0.0);

        let error = cli_rk45_error_norm(
            &position,
            &velocity,
            &fifth_position,
            &fifth_velocity,
            &fourth_position,
            &fourth_velocity,
        );
        let expected = 1.0e-3 / 6.0_f64.sqrt();

        assert!(
            (error - expected).abs() <= 1e-15,
            "large downrange position masked a velocity-component error: {error}"
        );
    }

    fn discontinuous_wind_solver() -> TrajectorySolver {
        let inputs = BallisticInputs::default();
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_wind_segments(vec![
            crate::wind::WindSegment::new(0.0, 90.0, 4.0),
            crate::wind::WindSegment::new(1_000.0, 90.0, 10_000.0),
        ]);
        solver
    }

    #[test]
    fn rk45_retries_discontinuous_trial_before_advancing() {
        let solver = discontinuous_wind_solver();
        let position = Vector3::new(0.0, solver.inputs.muzzle_height, 0.0);
        let velocity = Vector3::new(solver.inputs.muzzle_velocity, 0.0, 0.0);
        let station = solver.station_air().unwrap();
        let dt = 0.01;

        let rejected_trial = solver.rk45_step(
            &position,
            &velocity,
            dt,
            &Vector3::zeros(),
            RK45_TOLERANCE,
            &station,
        );
        assert!(
            rejected_trial.error > RK45_TOLERANCE,
            "discontinuous full step must exceed tolerance, got {}",
            rejected_trial.error
        );

        let accepted =
            solver.adaptive_rk45_step(&position, &velocity, dt, &Vector3::zeros(), &station);
        assert!(accepted.used_dt < dt, "oversized trial was not retried");
        assert!(
            accepted.error <= RK45_TOLERANCE || accepted.used_dt <= RK45_MIN_DT,
            "accepted error {} exceeds tolerance at dt {}",
            accepted.error,
            accepted.used_dt
        );

        let accepted_trial = solver.rk45_step(
            &position,
            &velocity,
            accepted.used_dt,
            &Vector3::zeros(),
            RK45_TOLERANCE,
            &station,
        );
        assert_eq!(accepted.position, accepted_trial.position);
        assert_eq!(accepted.velocity, accepted_trial.velocity);
        assert!((RK45_MIN_DT..=RK45_MAX_DT).contains(&accepted.next_dt));
    }
}

#[cfg(test)]
mod ground_termination_tests {
    use super::*;
    use crate::trajectory_observation::TrajectoryObservationFlag;

    #[test]
    fn every_solver_reports_one_exact_early_ground_endpoint() {
        for (name, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let inputs = BallisticInputs {
                muzzle_height: 1.0,
                muzzle_angle: -0.2,
                ground_threshold: 0.0,
                use_rk4,
                use_adaptive_rk45,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(1_000.0);

            let result = solver.solve().expect("early-ground solve should succeed");
            let terminal = result.points.last().expect("terminal point is missing");

            assert_eq!(result.termination, TrajectoryTermination::GroundThreshold);
            assert_eq!(terminal.position.y.to_bits(), 0.0_f64.to_bits());
            assert!(
                terminal.position.x < 1_000.0,
                "{name} incorrectly reached max range"
            );
            assert_eq!(result.max_range.to_bits(), terminal.position.x.to_bits());
            assert_eq!(
                result
                    .points
                    .iter()
                    .filter(|point| point.position.y == 0.0)
                    .count(),
                1,
                "{name} did not retain exactly one ground endpoint"
            );

            let observations = result
                .sample_observations(1.0, 100)
                .expect("checked early-ground sampling should succeed");
            assert!(observations[..observations.len() - 1]
                .iter()
                .all(|observation| observation.distance_m < terminal.position.x));
            let terminal_observation = observations.last().expect("terminal observation");
            assert_eq!(
                terminal_observation.distance_m.to_bits(),
                terminal.position.x.to_bits()
            );
            assert!(terminal_observation
                .flags
                .contains(&TrajectoryObservationFlag::Terminal));
            assert!(terminal_observation
                .flags
                .contains(&TrajectoryObservationFlag::GroundThreshold));
            assert_eq!(
                observations
                    .iter()
                    .filter(|observation| observation
                        .flags
                        .contains(&TrajectoryObservationFlag::Terminal))
                    .count(),
                1,
                "{name} repeated the terminal observation"
            );
        }
    }

    // Regression lock for the unified ground termination: solve_euler/solve_rk4/solve_rk45 all
    // loop while `position.y > ground_threshold` (default -100.0), so they agree with RK45. A
    // lofted shot that returns to launch level before reaching max_range must keep descending to
    // the -100 m floor instead of stopping at y = 0 — and RK4-fixed and RK45 must behave the same.
    #[test]
    fn rk4_and_rk45_descend_to_ground_threshold() {
        for adaptive in [false, true] {
            let inputs = BallisticInputs {
                muzzle_angle: 0.1, // ~5.7 deg: arcs up, then descends past launch level
                use_rk4: true,
                use_adaptive_rk45: adaptive,
                ..BallisticInputs::default()
            };
            assert_eq!(
                inputs.ground_threshold, -100.0,
                "default ground_threshold is -100 m"
            );

            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            // Huge max range: termination must be driven by ground_threshold, not the range cap.
            solver.set_max_range(1.0e7);

            let result = solver.solve().expect("solve should succeed");
            let final_y = result
                .points
                .last()
                .expect("trajectory has points")
                .position
                .y;
            assert!(
                final_y < -1.0,
                "adaptive_rk45={adaptive}: final y = {final_y} m; a lofted shot should descend \
                 past launch level toward the ground_threshold floor, not stop at y = 0"
            );
        }
    }
}

#[cfg(test)]
mod magnus_stability_tests {
    use super::*;

    #[test]
    fn yaw_of_repose_magnus_force_is_vertical_and_twist_signed() {
        let acceleration = |enable_magnus, is_twist_right| {
            let inputs = BallisticInputs {
                muzzle_velocity: 822.96,
                bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
                bullet_diameter: 0.308 * 0.0254,
                bullet_length: 1.215 * 0.0254,
                twist_rate: 10.0,
                is_twist_right,
                enable_magnus,
                ..BallisticInputs::default()
            };
            let solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            let station = solver.station_air().unwrap();
            solver.calculate_acceleration(
                &Vector3::zeros(),
                &Vector3::new(822.96, 0.0, 0.0),
                &Vector3::zeros(),
                &station,
            )
        };

        let baseline = acceleration(false, true);
        let right_twist = acceleration(true, true) - baseline;
        let left_twist = acceleration(true, false) - baseline;

        assert!(
            right_twist.y < 0.0,
            "right-hand Magnus must point down, got {right_twist:?}"
        );
        assert!(
            left_twist.y > 0.0,
            "left-hand Magnus must point up, got {left_twist:?}"
        );
        assert!((right_twist.y + left_twist.y).abs() < 1e-12);
        assert!(right_twist.x.abs() < 1e-12 && right_twist.z.abs() < 1e-12);
        assert!(left_twist.x.abs() < 1e-12 && left_twist.z.abs() < 1e-12);
    }

    #[test]
    fn magnus_uses_velocity_corrected_muzzle_stability_gate() {
        let muzzle_velocity = 1_400.0 / crate::constants::MPS_TO_FPS;
        let inputs = BallisticInputs {
            muzzle_velocity,
            bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.308 * 0.0254,
            bullet_length: 1.215 * 0.0254,
            twist_rate: 15.0,
            enable_magnus: true,
            ..BallisticInputs::default()
        };
        let solver = TrajectorySolver::new(
            inputs.clone(),
            WindConditions::default(),
            AtmosphericConditions::default(),
        );

        let bare_sg = crate::spin_drift::miller_stability(0.308, 168.0, 15.0, 1.215);
        let canonical_sg = solver.effective_spin_drift_sg();
        assert!(bare_sg > 1.0, "test requires bare Sg above the Magnus gate");
        assert!(
            canonical_sg < 1.0,
            "velocity-corrected Sg must be below the gate, got {canonical_sg}"
        );

        let station = solver.station_air().unwrap();
        let acceleration = solver.calculate_acceleration(
            &Vector3::zeros(),
            &Vector3::new(muzzle_velocity, 0.0, 0.0),
            &Vector3::zeros(),
            &station,
        );
        let mut baseline_inputs = inputs;
        baseline_inputs.enable_magnus = false;
        let baseline_solver = TrajectorySolver::new(
            baseline_inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let baseline = baseline_solver.calculate_acceleration(
            &Vector3::zeros(),
            &Vector3::new(muzzle_velocity, 0.0, 0.0),
            &Vector3::zeros(),
            &station,
        );

        assert_eq!(
            acceleration, baseline,
            "canonical Sg below 1 must suppress every Magnus acceleration component"
        );
    }

    #[test]
    fn magnus_force_grows_as_fixed_spin_projectile_slows() {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.308 * 0.0254,
            bullet_length: 1.215 * 0.0254,
            twist_rate: 12.0,
            enable_magnus: true,
            ..BallisticInputs::default()
        };

        let magnus_acceleration = |speed_mps| {
            let evaluate = |enable_magnus| {
                let mut run_inputs = inputs.clone();
                run_inputs.enable_magnus = enable_magnus;
                let solver = TrajectorySolver::new(
                    run_inputs,
                    WindConditions::default(),
                    AtmosphericConditions::default(),
                );
                let station = solver.station_air().unwrap();
                solver
                    .calculate_acceleration(
                        &Vector3::zeros(),
                        &Vector3::new(speed_mps, 0.0, 0.0),
                        &Vector3::zeros(),
                        &station,
                    )
                    .y
            };
            (evaluate(true) - evaluate(false)).abs()
        };

        let fast = magnus_acceleration(200.0);
        let slow = magnus_acceleration(100.0);
        let ratio = slow / fast;
        // Both speeds are below 1120 ft/s, where the Miller velocity factor holds its 1120 ft/s
        // value (0.54.0): Sg goes as (spin / V)^2, so the fixed-spin Magnus acceleration
        // quadruples when the speed halves. Through 0.53.0 the factor kept falling below the
        // speed of sound and the ratio was 2^(5/3).
        let expected_ratio = 4.0;

        assert!(fast > 0.0 && slow > 0.0, "fast={fast}, slow={slow}");
        assert!(
            (ratio - expected_ratio).abs() < 1e-3,
            "fixed-spin Magnus acceleration must grow downrange; slow/fast={ratio}, \
             expected={expected_ratio}"
        );
    }
}

#[cfg(test)]
mod coriolis_direction_tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn supersonic_crossing_flags_a_positive_range_sample() {
        // A supersonic shot that slows past Mach 1 must flag a sampled point as a Mach
        // transition. The underlying transonic_distances were a Vec::new() TODO, so this
        // flag was NEVER set regardless of trajectory — this is the regression guard.
        use crate::trajectory_sampling::TrajectoryFlag;

        for (solver_name, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let inputs = BallisticInputs {
                muzzle_velocity: 850.0,
                bc_value: 0.2,
                bc_type: DragModel::G7,
                muzzle_angle: 0.03,
                enable_trajectory_sampling: true,
                sample_interval: 50.0,
                use_rk4,
                use_adaptive_rk45,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(2000.0);
            let samples = solver
                .solve()
                .expect("supersonic solve should succeed")
                .sampled_points
                .expect("sampling was enabled");
            let flagged_distances: Vec<_> = samples
                .iter()
                .filter(|sample| sample.flags.contains(&TrajectoryFlag::MachTransition))
                .map(|sample| sample.distance_m)
                .collect();

            assert!(
                !flagged_distances.is_empty()
                    && flagged_distances.iter().all(|distance| *distance > 0.0),
                "{solver_name} must flag genuine crossings only at positive range: {flagged_distances:?}"
            );
        }
    }

    #[test]
    fn subsonic_launch_does_not_flag_a_muzzle_transition() {
        use crate::trajectory_sampling::TrajectoryFlag;

        for (solver_name, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let inputs = BallisticInputs {
                muzzle_velocity: 250.0,
                muzzle_angle: 0.02,
                enable_trajectory_sampling: true,
                sample_interval: 25.0,
                use_rk4,
                use_adaptive_rk45,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(300.0);
            let samples = solver
                .solve()
                .expect("subsonic solve should succeed")
                .sampled_points
                .expect("sampling was enabled");

            assert!(
                samples
                    .iter()
                    .all(|sample| !sample.flags.contains(&TrajectoryFlag::MachTransition)),
                "{solver_name} marked a Mach transition for a launch already below Mach 1"
            );
        }
    }

    #[test]
    fn mach_transition_tracker_requires_a_downward_crossing() {
        fn record(mach_values: &[f64]) -> Vec<f64> {
            let mut tracker = MachTransitionTracker::default();
            let mut distances = Vec::new();
            for (index, mach) in mach_values.iter().copied().enumerate() {
                tracker.record_downward_crossings(mach, index as f64 * 10.0, &mut distances);
            }
            distances
        }

        assert!(record(&[0.9, 0.8, 0.7]).is_empty());
        assert_eq!(record(&[1.1, 1.05, 0.99]), vec![20.0]);
        assert_eq!(record(&[1.2, 1.19, 1.0, 0.99]), vec![10.0, 30.0]);
        assert_eq!(record(&[0.9, 1.3, 1.1, 0.9, 1.3, 0.8]), vec![20.0, 30.0]);
        assert!(record(&[1.3, f64::NAN, 1.1]).is_empty());
    }

    #[test]
    fn mach_transition_tracker_labels_0_9_without_touching_the_flat_vec() {
        // MBA-1405: the tracker gains a third (0.9) threshold, but it must NEVER be appended
        // to the flat `distances` Vec — only its own labeled field. Reuses the exact input
        // sequences pinned by `mach_transition_tracker_requires_a_downward_crossing` above (the
        // pre-change flat-Vec behavior for those sequences) and additionally asserts the
        // labeled fields.
        fn record(mach_values: &[f64]) -> (Vec<f64>, MachTransitionTracker) {
            let mut tracker = MachTransitionTracker::default();
            let mut distances = Vec::new();
            for (index, mach) in mach_values.iter().copied().enumerate() {
                tracker.record_downward_crossings(mach, index as f64 * 10.0, &mut distances);
            }
            (distances, tracker)
        }

        // Already at/below 1.2 and 1.0 at the muzzle (never crosses those downward from
        // above), but DOES cross 0.9 downward at x=10 (previous_mach 0.9 >= 0.9, mach 0.8 < 0.9).
        let (distances, tracker) = record(&[0.9, 0.8, 0.7]);
        assert!(distances.is_empty()); // flat Vec unchanged (pinned pre-change value)
        assert_eq!(tracker.mach_1_2_distance_m, None);
        assert_eq!(tracker.mach_1_0_distance_m, None);
        assert_eq!(tracker.mach_0_9_distance_m, Some(10.0));

        // Crosses 1.0 only (never reaches 1.2 from above, never reaches 0.9).
        let (distances, tracker) = record(&[1.1, 1.05, 0.99]);
        assert_eq!(distances, vec![20.0]);
        assert_eq!(tracker.mach_1_2_distance_m, None);
        assert_eq!(tracker.mach_1_0_distance_m, Some(20.0));
        assert_eq!(tracker.mach_0_9_distance_m, None);

        // Crosses 1.2 then 1.0, never reaches 0.9 (lowest sample is 0.99).
        let (distances, tracker) = record(&[1.2, 1.19, 1.0, 0.99]);
        assert_eq!(distances, vec![10.0, 30.0]); // flat Vec unchanged
        assert_eq!(tracker.mach_1_2_distance_m, Some(10.0));
        assert_eq!(tracker.mach_1_0_distance_m, Some(30.0));
        assert_eq!(tracker.mach_0_9_distance_m, None);

        // Crosses 1.2, then 1.0, then 0.9 — the flat Vec must be EXACTLY {20.0, 30.0} as
        // before (0.9 crossing at x=50.0 must NOT appear in it).
        let (distances, tracker) = record(&[0.9, 1.3, 1.1, 0.9, 1.3, 0.8]);
        assert_eq!(distances, vec![20.0, 30.0]); // flat Vec unchanged (pinned pre-change value)
        assert_eq!(tracker.mach_1_2_distance_m, Some(20.0));
        assert_eq!(tracker.mach_1_0_distance_m, Some(30.0));
        assert_eq!(tracker.mach_0_9_distance_m, Some(50.0));
        assert!(
            tracker.mach_1_2_distance_m < tracker.mach_1_0_distance_m
                && tracker.mach_1_0_distance_m < tracker.mach_0_9_distance_m,
            "labeled crossings must be strictly increasing downrange"
        );

        // NAN resets tracking exactly as before; no labels set either.
        let (distances, tracker) = record(&[1.3, f64::NAN, 1.1]);
        assert!(distances.is_empty());
        assert_eq!(tracker.mach_1_2_distance_m, None);
        assert_eq!(tracker.mach_1_0_distance_m, None);
        assert_eq!(tracker.mach_0_9_distance_m, None);
    }

    #[test]
    fn humidity_percent_is_a_percent_field_that_relative_humidity_validates_never_clamps() {
        // 0.50.0: the field is a PERCENT with the engine's one default, and the clamping
        // 0-1 -> 0-100 helper is gone. RelativeHumidity::try_percent is its validator: it keeps
        // 0..=100 bit for bit, reads a sensor reading within 5 points of it as its end, and
        // refuses anything farther out. 0.49.0's helper clamped 1.5 to 100 %.
        let inputs = BallisticInputs::default();
        assert_eq!(
            inputs.humidity_percent.to_bits(),
            DEFAULT_HUMIDITY_PERCENT.to_bits()
        );
        assert_eq!(
            inputs.humidity_percent.to_bits(),
            AtmosphericConditions::default().humidity.to_bits()
        );
        for percent in [0.0, 7.0, 50.0, 55.0, 100.0] {
            let validated = crate::RelativeHumidity::try_percent(percent).expect("in range");
            assert_eq!(validated.percent().to_bits(), percent.to_bits());
        }
        for percent in [150.0, -5.000_000_1, 105.000_000_1, f64::NAN, f64::INFINITY] {
            assert!(
                crate::RelativeHumidity::try_percent(percent).is_err(),
                "{percent} must be refused, not clamped"
            );
        }
        // A sensor reading within 5 points of the range is the end it reads as.
        for (percent, end) in [(-5.0, 0.0), (100.0001, 100.0)] {
            assert_eq!(
                crate::RelativeHumidity::try_percent(percent)
                    .expect("a reading in the band")
                    .percent()
                    .to_bits(),
                f64::to_bits(end),
                "{percent}"
            );
        }
    }

    /// Vertical position (m) at a given downrange `range_m`, for a shot fired along
    /// compass bearing `shot_azimuth` (radians, 0=N) with Coriolis enabled.
    fn vertical_at(shot_azimuth: f64, range_m: f64) -> f64 {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            muzzle_angle: 0.02, // ~20 mrad so it carries well past range_m
            enable_coriolis: true,
            latitude: Some(45.0),
            shot_azimuth,
            ground_threshold: f64::NEG_INFINITY, // never terminate early
            ..BallisticInputs::default()
        };
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(range_m + 50.0);
        let r = solver.solve().expect("solve");
        let pts = &r.points;
        for i in 1..pts.len() {
            if pts[i].position.x >= range_m {
                let p1 = &pts[i - 1];
                let p2 = &pts[i];
                let t = (range_m - p1.position.x) / (p2.position.x - p1.position.x);
                return p1.position.y + t * (p2.position.y - p1.position.y);
            }
        }
        panic!("range {range_m} not reached");
    }

    /// Regression for the shot-direction Coriolis bug: the Eötvös vertical term
    /// `a_up = +2Ω cosφ v_east` lifts an EAST shot and depresses a WEST shot, so at a
    /// common range east must sit HIGHER than west, with north in between. Before the
    /// fix, `--shot-direction` never reached the solver and E/W/N were identical.
    #[test]
    fn eotvos_east_higher_than_west() {
        let range = 600.0;
        let east = vertical_at(FRAC_PI_2, range); // 90° E
        let west = vertical_at(3.0 * FRAC_PI_2, range); // 270° W
        let north = vertical_at(0.0, range); // 0° N
        assert!(
            east > west,
            "east ({east:.5}) must be higher than west ({west:.5}) at {range} m (Eötvös)"
        );
        assert!(
            east > north && north > west,
            "north ({north:.5}) must lie between east ({east:.5}) and west ({west:.5})"
        );
        assert!(
            (east - west) > 1e-3,
            "E-W vertical separation ({:.6} m) should be physically meaningful, not FP noise",
            east - west
        );
    }

    /// MBA-1405: labeled Mach-crossing distances on `TrajectoryResult`, pinned exactly against
    /// a capture of the (pre-change) flat `transonic_distances` Vec taken from this same
    /// muzzle_velocity=850/bc=0.2 G7/angle=0.03/max_range=2000 scenario, for all three solver
    /// paths. Because `MachTransitionTracker::record_downward_crossings` writes the labeled
    /// field and pushes to the flat Vec from the SAME `downrange_m` value at the SAME crossing,
    /// these pinned labels ARE the flat-Vec content for the 1.2/1.0 thresholds — proving the
    /// flat Vec is untouched by the 0.9 addition.
    #[test]
    fn labeled_mach_crossings_match_pinned_pre_change_flat_vec_across_solvers() {
        // (solver_name, use_rk4, use_adaptive_rk45, expected mach_1_2, expected mach_1_0)
        // Re-captured in 0.50.0 (the default 50 % RH aloft now holds the
        // station's water-vapour mole fraction, with a virtual-temperature lapse), old -> new: Mach
        // 1.2 at 670.9878683238721 -> 670.9870968186207, 671.7257336844475 -> 671.7249603175201 and
        // 672.4905711917901 -> 672.4897951903022 m; Mach 1.0 at 805.5274119916264 ->
        // 805.5261199258687, 805.933409072171 -> 805.9321158082175 and 806.5709746782849 ->
        // 806.5696791258861 m (Euler, RK4, RK45; -0.77 to -1.30 mm): this shot climbs above the
        // station, where the held vapour gives a faster sound speed, so Mach falls sooner.
        // Re-captured in 0.53.0 (the drag kernels convert m/s to fps with the exact 1 / 0.3048,
        // not the rounded 3.280 84, so the drag is 3.2e-8 lower), old -> new: Mach 1.2 at
        // 670.9870968186207 -> 670.9871099941238, 671.7249603175201 -> 671.7249734922065 and
        // 672.4897951903022 -> 672.4898083952156 m; Mach 1.0 at 805.5261199258687 ->
        // 805.5261388277769, 805.9321158082175 -> 805.932134692157 and 806.5696791258861 ->
        // 806.5696980368841 m (Euler, RK4, RK45; +0.013 to +0.019 mm).
        let cases = [
            (
                "Euler",
                false,
                false,
                670.9871099941238_f64,
                805.5261388277769_f64,
            ),
            (
                "RK4",
                true,
                false,
                671.7249734922065_f64,
                805.932134692157_f64,
            ),
            (
                "RK45",
                true,
                true,
                672.4898083952156_f64,
                806.5696980368841_f64,
            ),
        ];

        for (solver_name, use_rk4, use_adaptive_rk45, expected_1_2, expected_1_0) in cases {
            let inputs = BallisticInputs {
                muzzle_velocity: 850.0,
                bc_value: 0.2,
                bc_type: DragModel::G7,
                muzzle_angle: 0.03,
                use_rk4,
                use_adaptive_rk45,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(2000.0);
            let result = solver.solve().expect("solve should succeed");

            assert_eq!(
                result.mach_1_2_distance_m,
                Some(expected_1_2),
                "{solver_name}: mach_1_2_distance_m must match its pin (the pre-change flat-Vec \
                 capture, re-captured for 0.50.0's aloft vapour model)"
            );
            assert_eq!(
                result.mach_1_0_distance_m,
                Some(expected_1_0),
                "{solver_name}: mach_1_0_distance_m must match its pin (the pre-change flat-Vec \
                 capture, re-captured for 0.50.0's aloft vapour model)"
            );

            let mach_1_2 = result.mach_1_2_distance_m.expect("crosses 1.2");
            let mach_1_0 = result.mach_1_0_distance_m.expect("crosses 1.0");
            let mach_0_9 = result
                .mach_0_9_distance_m
                .expect("this trajectory also goes past 0.9 within 2000 m");
            assert!(
                mach_1_2 < mach_1_0 && mach_1_0 < mach_0_9,
                "{solver_name}: labeled crossings must be strictly increasing downrange \
                 (1.2={mach_1_2}, 1.0={mach_1_0}, 0.9={mach_0_9})"
            );
        }
    }

    /// A trajectory that terminates while still well above Mach 1.2 must leave all three
    /// labeled crossings `None` (there is nothing to cross), across all three solver paths.
    #[test]
    fn labeled_mach_crossings_are_none_for_a_fully_supersonic_trajectory() {
        for (solver_name, use_rk4, use_adaptive_rk45) in [
            ("Euler", false, false),
            ("RK4", true, false),
            ("RK45", true, true),
        ] {
            let inputs = BallisticInputs {
                muzzle_velocity: 850.0,
                bc_value: 0.2,
                bc_type: DragModel::G7,
                muzzle_angle: 0.03,
                use_rk4,
                use_adaptive_rk45,
                ..BallisticInputs::default()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            // Well short of the ~671 m downward 1.2 crossing measured for this load.
            solver.set_max_range(200.0);
            let result = solver.solve().expect("solve should succeed");

            assert_eq!(
                result.mach_1_2_distance_m, None,
                "{solver_name}: must not report a 1.2 crossing that never happens"
            );
            assert_eq!(
                result.mach_1_0_distance_m, None,
                "{solver_name}: must not report a 1.0 crossing that never happens"
            );
            assert_eq!(
                result.mach_0_9_distance_m, None,
                "{solver_name}: must not report a 0.9 crossing that never happens"
            );
        }
    }
}

#[cfg(test)]
mod cant_tests {
    use super::*;

    fn base_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            bullet_length: 0.0309,
            sight_height: 0.05,
            twist_rate: 10.0,
            use_rk4: true,
            ..BallisticInputs::default()
        }
    }

    fn solve_with(inputs: BallisticInputs, max_range: f64) -> TrajectoryResult {
        let mut s = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        s.set_max_range(max_range);
        s.solve().expect("solve")
    }

    /// Interpolate (y, z) at downrange x.
    fn yz_at(result: &TrajectoryResult, x: f64) -> (f64, f64) {
        let pts = &result.points;
        for i in 1..pts.len() {
            if pts[i].position.x >= x {
                let (p1, p2) = (&pts[i - 1], &pts[i]);
                let dx = p2.position.x - p1.position.x;
                let t = if dx.abs() < 1e-12 {
                    0.0
                } else {
                    (x - p1.position.x) / dx
                };
                return (
                    p1.position.y + t * (p2.position.y - p1.position.y),
                    p1.position.z + t * (p2.position.z - p1.position.z),
                );
            }
        }
        panic!("trajectory never reached {x} m");
    }

    #[test]
    fn cant_sign_clockwise_up_offset_goes_right_and_low() {
        // Upward zero offset + clockwise cant => POI right (+z) and low vs un-canted.
        let mut level = base_inputs();
        level.muzzle_angle = 0.003; // ~10 MOA up
        let mut canted = level.clone();
        canted.cant_angle = 10f64.to_radians();

        let (y0, z0) = yz_at(&solve_with(level, 400.0), 300.0);
        let (y1, z1) = yz_at(&solve_with(canted, 400.0), 300.0);
        assert!(
            z1 > z0 + 0.01,
            "clockwise cant must move POI right: z0={z0} z1={z1}"
        );
        assert!(
            y1 < y0 - 0.001,
            "clockwise cant must move POI low: y0={y0} y1={y1}"
        );
    }

    #[test]
    fn pure_cant_shows_bore_offset_near_range() {
        // No aim offset: the only lateral source near the muzzle is the swung bore,
        // z0 = -sight_height*sin(cant) (left of the aim plane for clockwise cant).
        let mut i = base_inputs();
        i.muzzle_angle = 0.0;
        i.cant_angle = 10f64.to_radians();
        let sh = i.sight_height;
        let r = solve_with(i, 60.0);
        let first = &r.points[1]; // just past the muzzle
        let expected = -sh * 10f64.to_radians().sin();
        assert!(
            (first.position.z - expected).abs() < 0.005,
            "near-muzzle lateral {} should be ~bore offset {expected}",
            first.position.z
        );
    }

    #[test]
    fn zero_angle_is_independent_of_cant() {
        let a = base_inputs();
        let mut b = base_inputs();
        b.cant_angle = 15f64.to_radians();
        let za = calculate_zero_angle(a.clone(), 100.0, 0.0).expect("zero a");
        let zb = calculate_zero_angle(b.clone(), 100.0, 0.0).expect("zero b");
        assert_eq!(
            za.to_bits(),
            zb.to_bits(),
            "zeroing must ignore cant: {za} vs {zb}"
        );
        // silence unused warnings
        let _ = (a.cant_angle, b.cant_angle);
    }

    #[test]
    fn nonfinite_cant_is_rejected() {
        let mut i = base_inputs();
        i.cant_angle = f64::NAN;
        let s = TrajectorySolver::new(
            i,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        assert!(s.solve().is_err());
    }

    #[test]
    fn incline_and_cant_compose_without_breaking() {
        // 15-degree incline + 10-degree cant: finite result, cant still pushes right.
        let mut flat = base_inputs();
        flat.muzzle_angle = 0.003;
        flat.shooting_angle = 15f64.to_radians();
        let mut canted = flat.clone();
        canted.cant_angle = 10f64.to_radians();
        let (_, z_flat) = yz_at(&solve_with(flat, 400.0), 300.0);
        let (_, z_cant) = yz_at(&solve_with(canted, 400.0), 300.0);
        assert!(
            z_cant > z_flat,
            "cant must still deflect right on an incline"
        );
    }
}

#[cfg(test)]
mod vertical_wind_tests {
    use super::*;

    fn base_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            bullet_length: 0.0309,
            sight_height: 0.05,
            twist_rate: 10.0,
            use_rk4: true,
            ..BallisticInputs::default()
        }
    }

    /// Interpolate trajectory height (McCoy Y) at downrange distance `x`.
    fn y_at(result: &TrajectoryResult, x: f64) -> f64 {
        let pts = &result.points;
        for i in 1..pts.len() {
            if pts[i].position.x >= x {
                let (p1, p2) = (&pts[i - 1], &pts[i]);
                let dx = p2.position.x - p1.position.x;
                let t = if dx.abs() < 1e-12 {
                    0.0
                } else {
                    (x - p1.position.x) / dx
                };
                return p1.position.y + t * (p2.position.y - p1.position.y);
            }
        }
        panic!("trajectory never reached {x} m");
    }

    fn solve_with(
        inputs: BallisticInputs,
        wind: WindConditions,
        max_range: f64,
    ) -> TrajectoryResult {
        let mut s = TrajectorySolver::new(inputs, wind, AtmosphericConditions::default());
        s.set_max_range(max_range);
        s.solve().expect("solve")
    }

    #[test]
    fn updraft_raises_poi_downrange() {
        // No shear, no segments: this exercises the constant-wind sites in
        // solve_euler/solve_rk4/solve_rk45 directly (MBA-728).
        let calm_inputs = base_inputs();
        let calm_wind = WindConditions::default();
        let updraft = WindConditions {
            vertical_speed: 5.0,
            ..Default::default()
        };

        let calm = solve_with(calm_inputs.clone(), calm_wind, 500.0);
        let updraft_result = solve_with(calm_inputs, updraft, 500.0);

        let y_calm = y_at(&calm, 400.0);
        let y_updraft = y_at(&updraft_result, 400.0);
        assert!(
            y_updraft > y_calm,
            "5 m/s updraft must raise POI at 400m: calm={y_calm}, updraft={y_updraft}"
        );
    }

    #[test]
    fn zero_vertical_is_default_and_finite_required() {
        assert_eq!(WindConditions::default().vertical_speed, 0.0);

        let inputs = base_inputs();
        let wind = WindConditions {
            vertical_speed: f64::NAN,
            ..Default::default()
        };
        let s = TrajectorySolver::new(inputs, wind, AtmosphericConditions::default());
        assert!(
            s.solve().is_err(),
            "NaN wind.vertical_speed must be rejected by validate_for_solve"
        );
    }
}

/// MBA-1365: declare whether a BC is ICAO- or Army-Standard-Metro-referenced.
#[cfg(test)]
mod bc_reference_standard_tests {
    use super::*;

    fn base_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            bullet_mass: 0.0109,
            bullet_diameter: 0.00782,
            bullet_length: 0.0309,
            sight_height: 0.05,
            twist_rate: 10.0,
            use_rk4: true,
            ..BallisticInputs::default()
        }
    }

    /// Interpolate trajectory height (McCoy Y) and speed at downrange distance `x`.
    fn y_and_speed_at(result: &TrajectoryResult, x: f64) -> (f64, f64) {
        let pts = &result.points;
        for i in 1..pts.len() {
            if pts[i].position.x >= x {
                let (p1, p2) = (&pts[i - 1], &pts[i]);
                let dx = p2.position.x - p1.position.x;
                let t = if dx.abs() < 1e-12 {
                    0.0
                } else {
                    (x - p1.position.x) / dx
                };
                return (
                    p1.position.y + t * (p2.position.y - p1.position.y),
                    p1.velocity_magnitude + t * (p2.velocity_magnitude - p1.velocity_magnitude),
                );
            }
        }
        panic!("trajectory never reached {x} m");
    }

    // ---- The constant itself -----------------------------------------------------------

    #[test]
    fn asm_to_icao_ratio_matches_documented_value() {
        assert!(
            (crate::constants::ASM_TO_ICAO_BC - 0.98237).abs() < 1e-5,
            "ASM_TO_ICAO_BC = {} must equal 0.98237 to 5 decimal places",
            crate::constants::ASM_TO_ICAO_BC
        );
        // Derived from the two named densities, not a bare literal. (The ratio being < 1.0
        // — a denser reference atmosphere implying a numerically smaller ICAO-equivalent
        // BC — is already established by the 0.98237 check above; a bare `assert!` on a
        // const-only comparison here would be compiled away, so it isn't repeated.)
        assert_eq!(
            crate::constants::ASM_TO_ICAO_BC,
            crate::constants::ASM_DENSITY_LB_FT3 / crate::constants::ICAO_DENSITY_LB_FT3
        );
    }

    // ---- Default / byte-identical --------------------------------------------------------

    #[test]
    fn default_bc_reference_standard_is_icao() {
        assert_eq!(
            BallisticInputs::default().bc_reference_standard,
            BcReferenceStandard::Icao
        );
    }

    /// RED (pre-MBA-1365) would not compile at all — there was no field to normalize.
    /// GREEN: with the field defaulted to `Icao`, `TrajectorySolver::new` must never
    /// touch `bc_value` — bit-for-bit, not just approximately — so every existing
    /// caller that never sets this field is byte-identical to today.
    #[test]
    fn icao_reference_leaves_bc_value_bit_identical() {
        let raw_bc: f64 = 0.4372911; // an arbitrary, non-round value
        let inputs = BallisticInputs {
            bc_value: raw_bc,
            bc_reference_standard: BcReferenceStandard::Icao,
            ..base_inputs()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        assert_eq!(solver.inputs.bc_value.to_bits(), raw_bc.to_bits());
    }

    #[test]
    fn default_inputs_solve_is_unaffected_by_the_new_field_existing() {
        // A solve built entirely from BallisticInputs::default() (which now carries
        // bc_reference_standard: Icao) must match a solve of an equivalent struct that
        // never mentions the field at all in its literal (relying on ..default()).
        let a = TrajectorySolver::new(
            base_inputs(),
            WindConditions::default(),
            AtmosphericConditions::default(),
        )
        .solve()
        .expect("solve a");
        let b = TrajectorySolver::new(
            BallisticInputs { ..base_inputs() },
            WindConditions::default(),
            AtmosphericConditions::default(),
        )
        .solve()
        .expect("solve b");
        assert_eq!(a.impact_velocity.to_bits(), b.impact_velocity.to_bits());
        assert_eq!(a.max_range.to_bits(), b.max_range.to_bits());
    }

    // ---- ArmyStandardMetro normalization --------------------------------------------------

    #[test]
    fn army_standard_metro_scales_bc_value_by_exactly_the_derived_ratio() {
        let raw_bc = 0.5;
        let inputs = BallisticInputs {
            bc_value: raw_bc,
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            ..base_inputs()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        assert_eq!(
            solver.inputs.bc_value,
            raw_bc * crate::constants::ASM_TO_ICAO_BC
        );
    }

    #[test]
    fn army_standard_metro_scales_mach_keyed_bc_segments() {
        let inputs = BallisticInputs {
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            bc_segments: Some(vec![(0.5, 0.40), (1.5, 0.30)]),
            ..base_inputs()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let segments = solver.inputs.bc_segments.as_ref().expect("segments");
        assert_eq!(segments[0], (0.5, 0.40 * crate::constants::ASM_TO_ICAO_BC));
        assert_eq!(segments[1], (1.5, 0.30 * crate::constants::ASM_TO_ICAO_BC));
    }

    #[test]
    fn army_standard_metro_scales_velocity_keyed_bc_segments_data() {
        let inputs = BallisticInputs {
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            bc_segments_data: Some(vec![
                crate::BCSegmentData {
                    velocity_min: 0.0,
                    velocity_max: 500.0,
                    bc_value: 0.40,
                },
                crate::BCSegmentData {
                    velocity_min: 500.0,
                    velocity_max: 900.0,
                    bc_value: 0.45,
                },
            ]),
            ..base_inputs()
        };
        let solver = TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        let segments = solver.inputs.bc_segments_data.as_ref().expect("segments");
        assert_eq!(
            segments[0].bc_value,
            0.40 * crate::constants::ASM_TO_ICAO_BC
        );
        assert_eq!(
            segments[1].bc_value,
            0.45 * crate::constants::ASM_TO_ICAO_BC
        );
        // Non-BC fields must be untouched.
        assert_eq!(segments[0].velocity_min, 0.0);
        assert_eq!(segments[1].velocity_max, 900.0);
    }

    /// Empirically verify the drag DIRECTION (not just the arithmetic): declaring the
    /// SAME raw BC number as Army-Standard-Metro must produce MORE drop and LOWER
    /// remaining velocity downrange than declaring it ICAO, because the normalized
    /// (smaller) BC feeds MORE drag into the ICAO-calibrated retardation formula.
    #[test]
    fn army_standard_metro_moves_impact_in_the_more_drag_direction() {
        let solve_at = |standard: BcReferenceStandard| {
            let inputs = BallisticInputs {
                bc_value: 0.475,
                bc_reference_standard: standard,
                ..base_inputs()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(500.0);
            solver.solve().expect("solve")
        };

        let icao = solve_at(BcReferenceStandard::Icao);
        let asm = solve_at(BcReferenceStandard::ArmyStandardMetro);

        let (y_icao, v_icao) = y_and_speed_at(&icao, 400.0);
        let (y_asm, v_asm) = y_and_speed_at(&asm, 400.0);

        assert!(
            y_asm < y_icao,
            "ArmyStandardMetro must drop MORE (lower y) at 400m than Icao for the same raw \
             bc_value: icao_y={y_icao}, asm_y={y_asm}"
        );
        assert!(
            v_asm < v_icao,
            "ArmyStandardMetro must retain LESS velocity at 400m than Icao for the same raw \
             bc_value: icao_v={v_icao}, asm_v={v_asm}"
        );
    }

    // ---- Downstream inheritance: Monte Carlo ----------------------------------------------

    /// Monte Carlo must inherit the exact same normalization with zero duplicated math:
    /// with every std-dev pinned to 0 (so every sample is deterministically the base
    /// input, unperturbed), a single-sample MC run must match a plain direct solve of the
    /// identical base inputs bit-for-bit.
    #[test]
    fn monte_carlo_inherits_the_normalized_bc_reference() {
        let base_inputs_asm = BallisticInputs {
            bc_value: 0.475,
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            ..base_inputs()
        };
        let wind = WindConditions::default();

        // Match run_monte_carlo_with_wind_and_direction_std_dev_using_rng's own
        // solver_max_range derivation exactly (target_hint.max(1000.0) * 2.0, with
        // target_hint = base_inputs.target_distance since MonteCarloParams.target_distance
        // is None below) — otherwise the two solves integrate to different caps and a
        // level, non-ground-impacting shot legitimately reports a different max_range.
        let mut direct_solver = TrajectorySolver::new(
            base_inputs_asm.clone(),
            wind.clone(),
            AtmosphericConditions::default(),
        );
        direct_solver.set_max_range(base_inputs_asm.target_distance.max(1000.0) * 2.0);
        let direct = direct_solver.solve().expect("direct solve");

        let mc_params = MonteCarloParams {
            num_simulations: 1,
            velocity_std_dev: 0.0,
            angle_std_dev: 0.0,
            bc_std_dev: 0.0,
            wind_speed_std_dev: 0.0,
            target_distance: None,
            base_wind_speed: 0.0,
            base_wind_direction: 0.0,
            azimuth_std_dev: 0.0,
        };
        let mc = run_monte_carlo_with_wind_and_direction_std_dev_seeded(
            base_inputs_asm,
            wind,
            mc_params,
            0.0,
            42,
        )
        .expect("monte carlo");

        assert_eq!(mc.ranges.len(), 1);
        assert_eq!(
            mc.ranges[0].to_bits(),
            direct.max_range.to_bits(),
            "a zero-dispersion single MC sample must match a plain solve of the same \
             ASM-referenced inputs bit-for-bit"
        );
        assert_eq!(
            mc.impact_velocities[0].to_bits(),
            direct.impact_velocity.to_bits()
        );
    }

    // ---- Downstream inheritance: estimate-bc fitting --------------------------------------

    /// `estimate_bc_fit` always builds its internal search trials from
    /// `BallisticInputs { ..Default::default() }`, which defaults to `Icao` — so a fitted
    /// BC is always ICAO-referenced regardless of any other configuration in the process.
    /// Prove it by generating synthetic drop data from a KNOWN Icao-referenced bc_value and
    /// confirming the fit recovers that same value (not an ASM-shifted one).
    #[test]
    fn estimate_bc_fit_recovers_an_icao_referenced_bc() {
        let known_bc = 0.475;
        let velocity = 800.0;
        let mass = 0.0109;
        let diameter = 0.00782;
        let atmosphere = AtmosphericConditions::default();

        let synth_inputs = BallisticInputs {
            muzzle_velocity: velocity,
            bc_value: known_bc,
            bc_type: DragModel::G7,
            bullet_mass: mass,
            bullet_diameter: diameter,
            bullet_length: 0.0309,
            sight_height: 0.05,
            twist_rate: 10.0,
            use_rk4: true,
            bc_reference_standard: BcReferenceStandard::Icao,
            ..BallisticInputs::default()
        };
        let mut solver =
            TrajectorySolver::new(synth_inputs, WindConditions::default(), atmosphere.clone());
        solver.set_max_range(500.0);
        let trajectory = solver.solve().expect("synthetic solve");

        let points: Vec<(f64, f64)> = [100.0, 200.0, 300.0, 400.0]
            .iter()
            .map(|&d| {
                let (y, _) = {
                    let pts = &trajectory.points;
                    let mut found = None;
                    for i in 1..pts.len() {
                        if pts[i].position.x >= d {
                            let (p1, p2) = (&pts[i - 1], &pts[i]);
                            let dx = p2.position.x - p1.position.x;
                            let t = if dx.abs() < 1e-12 {
                                0.0
                            } else {
                                (d - p1.position.x) / dx
                            };
                            found =
                                Some((p1.position.y + t * (p2.position.y - p1.position.y), 0.0));
                            break;
                        }
                    }
                    found.expect("trajectory reached observation distance")
                };
                (d, -y) // drop is positive-down
            })
            .collect();

        let estimate = estimate_bc_fit(
            velocity,
            mass,
            diameter,
            &points,
            DragModel::G7,
            BcFitMode::Drop,
            atmosphere,
            None,
            0.05,
        )
        .expect("fit should converge");

        assert!(
            (estimate.bc - known_bc).abs() < 0.02,
            "fit should recover the known ICAO-referenced bc={known_bc}, got {}",
            estimate.bc
        );
    }

    // ---- Custom drag table: documented inert behavior -------------------------------------

    #[test]
    fn custom_drag_table_makes_bc_reference_standard_numerically_inert() {
        let table =
            crate::drag::DragTable::try_new(vec![0.5, 1.0, 2.0, 3.0], vec![0.3, 0.4, 0.3, 0.2])
                .expect("valid table");

        let solve_with = |standard: BcReferenceStandard| {
            let inputs = BallisticInputs {
                bc_value: 0.5, // irrelevant once a custom drag table is active
                bc_reference_standard: standard,
                custom_drag_table: Some(table.clone()),
                ..base_inputs()
            };
            let mut solver = TrajectorySolver::new(
                inputs,
                WindConditions::default(),
                AtmosphericConditions::default(),
            );
            solver.set_max_range(500.0);
            solver.solve().expect("solve")
        };

        let icao = solve_with(BcReferenceStandard::Icao);
        let asm = solve_with(BcReferenceStandard::ArmyStandardMetro);

        assert_eq!(
            icao.impact_velocity.to_bits(),
            asm.impact_velocity.to_bits(),
            "a custom drag table must make bc_reference_standard fully inert"
        );
        assert_eq!(icao.max_range.to_bits(), asm.max_range.to_bits());
    }

    #[test]
    fn custom_drag_table_inert_warning_fires_only_for_army_standard_metro_with_a_table() {
        let table = crate::drag::DragTable::try_new(vec![0.5, 1.0, 2.0], vec![0.3, 0.4, 0.3])
            .expect("valid table");

        // No table: never warns, regardless of the declared standard.
        let no_table_icao = base_inputs();
        assert!(no_table_icao
            .bc_reference_standard_inert_warning()
            .is_none());
        let no_table_asm = BallisticInputs {
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            ..base_inputs()
        };
        assert!(no_table_asm.bc_reference_standard_inert_warning().is_none());

        // Table + Icao: no conversion was ever going to apply, so no warning either.
        let table_icao = BallisticInputs {
            custom_drag_table: Some(table.clone()),
            ..base_inputs()
        };
        assert!(table_icao.bc_reference_standard_inert_warning().is_none());

        // Table + ArmyStandardMetro: the one case that is actually inert -> warn.
        let table_asm = BallisticInputs {
            custom_drag_table: Some(table),
            bc_reference_standard: BcReferenceStandard::ArmyStandardMetro,
            ..base_inputs()
        };
        let warning = table_asm
            .bc_reference_standard_inert_warning()
            .expect("must warn");
        assert!(warning.contains("--bc-reference"));
        assert!(warning.contains("--drag-table"));
    }
}

/// MBA-1423: the per-point effective drag coefficient.
///
/// These pin the DEFINITION (the projectile's own Cd, form-factor scaled) rather than the
/// plumbing, because the plumbing being present is not the risk — reporting a plausible number
/// that is not the one flown is.
#[cfg(test)]
mod effective_drag_coefficient_tests {
    use super::*;

    fn inputs_175gr_g7() -> BallisticInputs {
        let mut inputs = BallisticInputs {
            bc_value: 0.243,
            bc_type: DragModel::G7,
            muzzle_velocity: 823.0,
            ..Default::default()
        };
        // Set the SI fields: TrajectorySolver::new re-derives caliber_inches/weight_grains
        // from bullet_diameter/bullet_mass, so setting only the imperial pair would be
        // silently overwritten by the SI defaults (a 154gr .30, not a 175gr .308).
        inputs.bullet_mass = 175.0 * crate::constants::GRAINS_TO_KG;
        inputs.bullet_diameter = 0.308 * 0.0254;
        inputs.weight_grains = 175.0;
        inputs.caliber_inches = 0.308;
        inputs
    }

    fn solver(inputs: BallisticInputs) -> TrajectorySolver {
        TrajectorySolver::new(
            inputs,
            WindConditions::default(),
            AtmosphericConditions::default(),
        )
    }

    /// The reported Cd is the projectile's own, i.e. the reference Cd scaled by the form factor
    /// SD/BC — not the reference table value itself, which would be identical for every bullet
    /// sharing a drag model and so useless for charting a specific load.
    #[test]
    fn reports_the_projectiles_own_cd_not_the_reference_tables() {
        let inputs = inputs_175gr_g7();
        let sd = inputs.sectional_density_lb_in2().expect("SD");
        let solver = solver(inputs);

        let sos = 340.0;
        let velocity = 800.0;
        let mach = velocity / sos;

        let reference = crate::drag::get_drag_coefficient(mach, &DragModel::G7);
        let reported = solver
            .effective_drag_coefficient(velocity, sos)
            .expect("mass and diameter are set");

        let expected = reference * sd / 0.243;
        assert!(
            (reported - expected).abs() < 1e-12,
            "reported {reported} != Cd_ref * SD / BC {expected}"
        );
        // The form factor here is > 1, so the two genuinely differ: a test that passed with
        // `reported == reference` would not be testing anything.
        assert!(
            (reported - reference).abs() > 1e-6,
            "form factor collapsed to 1; this fixture no longer distinguishes the two values"
        );
    }

    /// A custom drag table already supplies the projectile's actual Cd and divides by sectional
    /// density, so the form-factor scale must collapse to exactly 1 and pass the curve through.
    #[test]
    fn a_custom_drag_table_passes_through_unscaled() {
        let mut inputs = inputs_175gr_g7();
        inputs.custom_drag_table = Some(crate::drag::DragTable::new(
            vec![0.5, 3.0],
            vec![0.15, 0.40],
        ));
        let solver = solver(inputs);

        let sos = 340.0;
        let velocity = 0.9 * sos;
        let table_value = solver
            .inputs
            .custom_drag_table
            .as_ref()
            .expect("table")
            .interpolate(0.9);

        let reported = solver
            .effective_drag_coefficient(velocity, sos)
            .expect("mass and diameter are set");
        assert!(
            (reported - table_value).abs() < 1e-12,
            "custom table Cd {table_value} was rescaled to {reported}"
        );
    }

    /// The band step a segmented BC produces is the whole reason this field exists: it is the
    /// one feature of a real load's drag curve a consumer cannot reconstruct from a published BC.
    #[test]
    fn a_velocity_segmented_bc_steps_the_reported_cd() {
        let mut inputs = inputs_175gr_g7();
        inputs.use_bc_segments = true;
        inputs.bc_segments_data = Some(vec![
            crate::BCSegmentData {
                velocity_min: 2400.0,
                velocity_max: 4000.0,
                bc_value: 0.243,
            },
            crate::BCSegmentData {
                velocity_min: 0.0,
                velocity_max: 2400.0,
                bc_value: 0.200,
            },
        ]);
        let solver = solver(inputs);

        let sos = 340.0;
        // Straddle the 2400 fps boundary (fps -> m/s).
        let above = solver
            .effective_drag_coefficient(2500.0 / crate::constants::MPS_TO_FPS, sos)
            .expect("cd");
        let below = solver
            .effective_drag_coefficient(2300.0 / crate::constants::MPS_TO_FPS, sos)
            .expect("cd");

        // Lower BC below the boundary means MORE drag for the same reference curve.
        assert!(
            below > above,
            "expected the 0.200 band to report a higher Cd than the 0.243 band; got {below} vs {above}"
        );
    }

    /// Sectional density is undefined without both mass and diameter, and so is the projectile's
    /// own Cd. Reporting the reference value there would be a silently wrong number.
    #[test]
    fn is_absent_when_sectional_density_is_unknown() {
        let mut inputs = inputs_175gr_g7();
        inputs.weight_grains = 0.0;
        inputs.bullet_mass = 0.0;
        let solver = solver(inputs);
        assert!(solver.effective_drag_coefficient(800.0, 340.0).is_none());
    }

    /// MBA-1427: the emit rule the browser terminal applies, pinned natively because the WASM
    /// emit site is cfg-gated out of every native build and so is never executed by CI. Three
    /// cases, and the third is the contract: absent — not null — when sectional density is
    /// unknown, even with the flag set.
    #[test]
    fn the_json_emit_rule_is_flag_gated_and_absent_when_cd_is_unknown() {
        let mut point = TrajectoryPoint {
            time: 0.0,
            position: nalgebra::Vector3::new(0.0, 0.0, 0.0),
            velocity_magnitude: 800.0,
            kinetic_energy: 3000.0,
            drag_coefficient: Some(0.31),
        };
        assert_eq!(point.drag_coefficient_json_value(true), Some(0.31));
        assert_eq!(
            point.drag_coefficient_json_value(false),
            None,
            "without the flag the key must not exist, so default JSON stays byte-identical"
        );
        point.drag_coefficient = None;
        assert_eq!(
            point.drag_coefficient_json_value(true),
            None,
            "unknown sectional density must yield an ABSENT key, not null"
        );
    }

    /// Every solver family runs the same post-pass, so none may leave the field empty.
    #[test]
    fn every_point_of_a_solved_trajectory_carries_the_value() {
        let mut solver = solver(inputs_175gr_g7());
        solver.set_max_range(300.0);
        let result = solver.solve().expect("solve");
        assert!(!result.points.is_empty());
        assert!(
            result.points.iter().all(|p| p.drag_coefficient.is_some()),
            "the post-integration pass missed at least one point"
        );
    }
}

#[cfg(test)]
mod boundary_layer_shear_height_tests {
    //! Boundary-layer shear keys off the bullet's height above the GROUND. `TrajectorySolver`
    //! measures y from the level `muzzle_height` is measured from and integrates an inclined
    //! shot in the shot frame, whose ground runs parallel to the line of sight (the plane its
    //! ground_threshold check uses), so the shear height is the shot-frame y plus the height of
    //! y = 0 above the ground: nothing when `muzzle_height` is set (y = 0 is the ground it was
    //! measured from), the assumed 1.5 m bore height when it is left at 0 (y = 0 is the bore).
    use super::*;

    const MODELS: [&str; 2] = ["logarithmic", "power_law"];

    fn ratio_rel_launch(height_rel_launch_m: f64, model: &str) -> f64 {
        crate::wind_shear::boundary_layer_speed_ratio(
            height_rel_launch_m,
            crate::wind_shear::boundary_layer_model_from_name(model),
        )
    }

    /// Asserts that the boundary-layer multiplier `TrajectorySolver` applies at `position` is
    /// `expected_ratio`: its acceleration with shear on equals its acceleration with shear off
    /// and the wind scaled by that ratio. Both are evaluated at the same point, so the local
    /// atmosphere is the same in each.
    fn assert_solver_shear_ratio(
        model: &str,
        muzzle_height: f64,
        shooting_angle: f64,
        position: Vector3<f64>,
        expected_ratio: f64,
    ) {
        let inputs = BallisticInputs {
            muzzle_height,
            shooting_angle,
            enable_wind_shear: true,
            wind_shear_model: model.to_string(),
            ..BallisticInputs::default()
        };
        let wind = WindConditions {
            speed: 10.0,
            direction: std::f64::consts::FRAC_PI_2,
            vertical_speed: 0.0,
        };
        let sheared = TrajectorySolver::new(
            inputs.clone(),
            wind.clone(),
            AtmosphericConditions::default(),
        );
        let uniform = TrajectorySolver::new(
            BallisticInputs {
                enable_wind_shear: false,
                ..inputs
            },
            wind.clone(),
            AtmosphericConditions::default(),
        );
        let station = sheared.station_air().unwrap();
        let velocity = Vector3::new(700.0, 5.0, 0.0);
        let scaled_wind =
            crate::wind::wind_vector(wind.speed, wind.direction, 0.0) * expected_ratio;

        let with_shear =
            sheared.calculate_acceleration(&position, &velocity, &Vector3::zeros(), &station);
        let with_scaled_wind =
            uniform.calculate_acceleration(&position, &velocity, &scaled_wind, &station);
        assert!(
            (with_shear - with_scaled_wind).norm() <= 1e-12,
            "{model}, muzzle_height {muzzle_height} m, shooting angle {shooting_angle} rad, \
             position {position:?}: the shear multiplier is not {expected_ratio} \
             (acceleration {with_shear:?}, with the wind scaled by it {with_scaled_wind:?})"
        );
    }

    /// (a) One height above the ground reads one multiplier, whatever `muzzle_height` says.
    /// With `muzzle_height` 1.5 m, y = 60 m is 60 m above the ground; with it left at 0, y = 0
    /// is the bore, taken as 1.5 m up, so y = 58.5 m is. The bore height used to be counted
    /// twice in the first case (61.5 m).
    #[test]
    fn solver_shear_reads_one_multiplier_at_one_height_above_ground() {
        for model in MODELS {
            // Height relative to the bore plus the assumed 1.5 m: 60 m above the ground.
            let expected = ratio_rel_launch(58.5, model);
            assert!(
                expected > 1.2,
                "{model}: the fixture must be well above the floor"
            );
            assert_solver_shear_ratio(model, 1.5, 0.0, Vector3::new(1_000.0, 60.0, 0.0), expected);
            assert_solver_shear_ratio(model, 0.0, 0.0, Vector3::new(1_000.0, 58.5, 0.0), expected);
        }
    }

    /// (b) On an inclined shot the shear height is the shot-frame y plus the height of y = 0
    /// above the ground: the ground runs parallel to the line of sight, as it does for the
    /// ground_threshold check, so the shooting angle does not enter. The world height above
    /// the shooter's level, x·sin θ + y·cos θ, would read this point as hundreds of metres up
    /// on the uphill shot and below the ground on the downhill one. The fast kernel and the
    /// RK45 kernel read the same multiplier at the same point:
    /// `fast_trajectory::tests::inclined_fast_shear_measures_height_along_the_line_of_sight`
    /// and `trajectory_integration::tests::inclined_kernel_shear_measures_height_along_the_line_of_sight`
    /// pin it on this fixture.
    #[test]
    fn inclined_solver_shear_measures_height_along_the_line_of_sight() {
        let (x, y) = (800.0, 60.0);
        for angle in [0.3_f64, -0.3] {
            let world_height = crate::atmosphere::shot_frame_altitude(0.0, x, y, angle);
            for model in MODELS {
                // muzzle_height 0: y = 0 is the bore, taken as 1.5 m up, which is the public
                // function's height-relative-to-launch reading.
                let bore_frame = ratio_rel_launch(y, model);
                // muzzle_height 1.5 m: y = 0 is the ground.
                let ground_frame = ratio_rel_launch(y - 1.5, model);
                assert!(
                    bore_frame > 1.25 && ground_frame > 1.25,
                    "{model}: fixture too low"
                );
                assert!(
                    (ratio_rel_launch(world_height, model) - bore_frame).abs() > 0.1,
                    "{model}, angle {angle}: the fixture must tell the world height apart"
                );
                assert_solver_shear_ratio(model, 0.0, angle, Vector3::new(x, y, 0.0), bore_frame);
                assert_solver_shear_ratio(model, 1.5, angle, Vector3::new(x, y, 0.0), ground_frame);
            }
        }
    }

    fn solve_end(inputs: BallisticInputs, max_range: f64) -> (Vector3<f64>, f64) {
        let mut solver = TrajectorySolver::new(
            inputs,
            WindConditions {
                speed: 10.0,
                direction: std::f64::consts::FRAC_PI_2,
                vertical_speed: 0.0,
            },
            AtmosphericConditions::default(),
        );
        solver.set_max_range(max_range);
        let result = solver.solve().unwrap();
        let peak_y = result
            .points
            .iter()
            .map(|p| p.position.y)
            .fold(f64::NEG_INFINITY, f64::max);
        (result.points.last().unwrap().position, peak_y)
    }

    /// A flat shot fired up or down a slope stays within a few metres of the ground running
    /// along its line of sight, below the 10 m reference height, so shear on must leave it
    /// exactly where shear off does. Read against level ground at the shooter's elevation, the
    /// 15° uphill shot climbed into wind nearly 50% stronger by 600 m (155 m up).
    #[test]
    fn inclined_flat_fire_keeps_the_operative_wind_with_shear_on() {
        for shooting_angle in [15.0_f64.to_radians(), (-10.0_f64).to_radians()] {
            let inputs = BallisticInputs {
                muzzle_height: 1.5,
                muzzle_angle: 0.002,
                shooting_angle,
                bc_type: DragModel::G7,
                ..BallisticInputs::default()
            };
            let (off, peak_y) = solve_end(inputs.clone(), 600.0);
            assert!(
                peak_y < 8.0 && off.z.abs() > 0.5,
                "the fixture must stay low and drift: peak y {peak_y} m, drift {} m",
                off.z
            );
            for model in MODELS {
                let (on, _) = solve_end(
                    BallisticInputs {
                        enable_wind_shear: true,
                        wind_shear_model: model.to_string(),
                        ..inputs.clone()
                    },
                    600.0,
                );
                assert_eq!(
                    (on.x.to_bits(), on.y.to_bits(), on.z.to_bits()),
                    (off.x.to_bits(), off.y.to_bits(), off.z.to_bits()),
                    "{model}, shooting angle {shooting_angle} rad: shear moved a flat shot \
                     ({on:?} vs {off:?})"
                );
            }
        }
    }

    /// `wind_shear_model` `"none"` is no shear, as it is for `fast_integrate`, the RK45 kernel
    /// and `get_wind_at_position`, even with `enable_wind_shear` set (the CLI's
    /// `--enable-wind-shear --wind-shear-model none`). It used to fall into the unknown-name
    /// fallback and apply the power law; an unknown name is now refused.
    #[test]
    fn model_none_applies_no_shear_with_the_flag_set() {
        let inputs = BallisticInputs {
            muzzle_height: 1.5,
            muzzle_angle: 0.12,
            bc_type: DragModel::G7,
            ..BallisticInputs::default()
        };
        let (off, peak_y) = solve_end(inputs.clone(), 1_000.0);
        assert!(
            peak_y > 100.0,
            "the fixture must be lofted: peak y {peak_y} m"
        );
        let with_model = |model: &str| {
            solve_end(
                BallisticInputs {
                    enable_wind_shear: true,
                    wind_shear_model: model.to_string(),
                    ..inputs.clone()
                },
                1_000.0,
            )
            .0
        };
        let none = with_model("none");
        assert_eq!(
            (none.x.to_bits(), none.y.to_bits(), none.z.to_bits()),
            (off.x.to_bits(), off.y.to_bits(), off.z.to_bits()),
            "model none moved the shot: {none:?} vs shear off {off:?}"
        );
        let power_law = with_model("power_law");
        assert!(
            (power_law.z - off.z).abs() > 0.05,
            "the fixture must show shear: power law {} m vs off {} m",
            power_law.z,
            off.z
        );
        // An unrecognized name is refused, naming the models (0.52.0; it flew as the power law).
        let mut solver = TrajectorySolver::new(
            BallisticInputs {
                enable_wind_shear: true,
                wind_shear_model: "typo".to_string(),
                ..inputs.clone()
            },
            WindConditions::default(),
            AtmosphericConditions::default(),
        );
        solver.set_max_range(1_000.0);
        assert_eq!(
            solver.solve().unwrap_err().to_string(),
            "unknown wind shear model 'typo': the models are none, logarithmic, power_law, \
             ekman_spiral and custom_layers"
        );
    }
}

#[cfg(test)]
mod station_air_tests {
    //! TrajectorySolver's station air comes from `StationAir`, and its per-step air from
    //! `atmosphere::air_at_with_gravity`. The end-to-end bits are pinned by the byte-identity
    //! byte-identity files; these check the station itself, that a humidity beyond the sensor
    //! band is refused, never clamped, and that a reading within it flies as its end.
    use super::*;
    use crate::atmosphere::{calculate_atmosphere, resolve_station_conditions_with_presence};

    fn solver(
        atmosphere: AtmosphericConditions,
        presence: StationAtmospherePresence,
    ) -> TrajectorySolver {
        TrajectorySolver::new_with_station_presence(
            BallisticInputs::default(),
            WindConditions::default(),
            atmosphere,
            presence,
        )
    }

    #[test]
    fn station_air_is_calculate_atmosphere_at_the_resolved_station() {
        let atmospheres = [
            (0.0, 15.0, 1013.25, 0.0),
            (0.0, 15.0, 1013.25, 50.0),
            (1_500.0, 25.0, 830.0, 100.0),
            // The legacy omission sentinels at altitude: NEITHER flies ICAO here, BOTH flies
            // the typed values, and the station must follow whichever was resolved.
            (1_500.0, 15.0, 1013.25, 37.5),
            (2_000.0, 15.0, 1013.25, 50.0),
        ];
        for presence in [
            StationAtmospherePresence::NEITHER,
            StationAtmospherePresence::BOTH,
        ] {
            for (altitude, temperature, pressure, humidity) in atmospheres {
                let solver = solver(
                    AtmosphericConditions {
                        temperature,
                        pressure,
                        humidity,
                        altitude,
                    },
                    presence,
                );
                let station = solver.station_air().expect("valid station");
                let (temp_c, pressure_hpa) = resolve_station_conditions_with_presence(
                    temperature,
                    pressure,
                    altitude,
                    PressureReferenceMode::Absolute,
                    presence,
                );
                let (density, sound) =
                    calculate_atmosphere(altitude, Some(temp_c), Some(pressure_hpa), humidity);
                let got = [
                    station.altitude_m(),
                    station.temperature_c(),
                    station.pressure_hpa(),
                    station.humidity().percent(),
                    station.density_kg_m3(),
                    station.density_ratio(),
                    station.speed_of_sound_mps(),
                ];
                let want = [
                    altitude,
                    temp_c,
                    pressure_hpa,
                    humidity,
                    density,
                    density / 1.225,
                    sound,
                ];
                assert_eq!(
                    got.map(f64::to_bits),
                    want.map(f64::to_bits),
                    "{presence:?} {altitude} m {temperature} C {pressure} hPa {humidity}%"
                );
                // The test-only tuple view reads the same station.
                assert_eq!(
                    [
                        solver.resolved_atmosphere().0,
                        solver.resolved_atmosphere().1,
                        solver.resolved_atmosphere().2,
                        solver.resolved_atmosphere().3,
                    ]
                    .map(f64::to_bits),
                    [density, sound, temp_c, pressure_hpa].map(f64::to_bits)
                );
            }
        }
    }

    /// An out-of-range station RH (beyond the sensor band) is REJECTED, never clamped. 0.49.0
    /// flew 150 % as 100 % and -5 % as 0 %; `validate_for_solve` now refuses both, and the
    /// station itself (`station_air`) refuses them through `StationAir::new` too, so no solve
    /// path can fly an unvalidated humidity.
    #[test]
    fn out_of_range_station_humidity_is_rejected_never_clamped() {
        // Beyond the 5-point sensor band (a reading within it is the next test's).
        for humidity in [150.0, -5.000_000_1, 105.000_000_1, f64::NAN, f64::INFINITY] {
            let mut solver = solver(
                AtmosphericConditions {
                    humidity,
                    temperature: 30.0,
                    ..AtmosphericConditions::default()
                },
                StationAtmospherePresence::BOTH,
            );
            solver.set_max_range(600.0);
            let station = solver
                .station_air()
                .expect_err(&format!("RH {humidity}: the station refuses it"));
            assert!(
                station.to_string().contains("atmosphere.humidity"),
                "{station}"
            );
            let solve = solver
                .solve()
                .expect_err(&format!("RH {humidity}: the solve refuses it"));
            assert!(solve.to_string().contains("atmosphere.humidity"), "{solve}");
        }
        // The ends of the range are humidities and fly as given, with no clamp in between.
        for humidity in [0.0, 100.0] {
            let solver = solver(
                AtmosphericConditions {
                    humidity,
                    temperature: 30.0,
                    ..AtmosphericConditions::default()
                },
                StationAtmospherePresence::BOTH,
            );
            let station = solver.station_air().expect("a valid station");
            assert_eq!(station.humidity().percent().to_bits(), humidity.to_bits());
            solver.solve().expect("a valid humidity flies");
        }
    }

    /// The sensor band (owner decision 2026-11-01): a station reading within 5 points of the range
    /// is sensor error in saturated or dry air, so the station is the end it reads as, and the
    /// solve flies that end to the bit, on every integrator: the 0.49.0 clamp's numbers, now for
    /// the band only.
    #[test]
    fn a_station_reading_within_five_points_of_the_range_flies_the_end_bit_for_bit() {
        let flight = |humidity: f64, rk4: bool, rk45: bool| -> Vec<u64> {
            let mut solver = TrajectorySolver::new_with_station_presence(
                BallisticInputs {
                    use_rk4: rk4,
                    use_adaptive_rk45: rk45,
                    ..BallisticInputs::default()
                },
                WindConditions::default(),
                AtmosphericConditions {
                    humidity,
                    temperature: 30.0,
                    ..AtmosphericConditions::default()
                },
                StationAtmospherePresence::BOTH,
            );
            solver.set_max_range(600.0);
            let station = solver
                .station_air()
                .expect("a reading in the band is a station");
            let result = solver.solve().expect("a reading in the band flies");
            let mut bits = vec![
                station.humidity().percent().to_bits(),
                station.density_kg_m3().to_bits(),
                station.speed_of_sound_mps().to_bits(),
            ];
            for point in &result.points {
                bits.extend([
                    point.time.to_bits(),
                    point.position.x.to_bits(),
                    point.position.y.to_bits(),
                    point.position.z.to_bits(),
                    point.velocity_magnitude.to_bits(),
                ]);
            }
            bits
        };
        for (rk4, rk45) in [(false, false), (true, false), (true, true)] {
            for (reading, end) in [
                (100.0001, 100.0),
                (101.7, 100.0),
                (105.0, 100.0),
                (-0.0001, 0.0),
                (-2.0, 0.0),
                (-5.0, 0.0),
            ] {
                assert_eq!(
                    flight(reading, rk4, rk45),
                    flight(end, rk4, rk45),
                    "RH {reading} must fly {end} (rk4 {rk4}, rk45 {rk45})"
                );
            }
        }
    }
}

// The humidity class guard: every solver family flies TrajectorySolver's humid air, at every
// step. A child module so it can drive the solver's own per-step acceleration.
#[cfg(test)]
mod humidity_consistency_tests;

// Builder pins: every builder of a BallisticInputs leaves the humidity in it as the percent the
// engine flies. A child module so it can read the solver's and the Monte Carlo sampler's own
// inputs.
#[cfg(test)]
mod humidity_inputs_tests;
