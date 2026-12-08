//! Physical constants used in ballistics calculations.

/// Standard Earth gravitational acceleration in m/s² (public API default).
pub const G_ACCEL_MPS2: f64 = 9.80665;

/// Conversion factor: feet per second to meters per second, exact by definition
/// (1 ft = 0.3048 m).
pub const FPS_TO_MPS: f64 = 0.3048;

/// Conversion factor: meters per second to feet per second, the exact reciprocal of
/// [`FPS_TO_MPS`] (3.280839895...). It was the rounded 3.28084 before 0.53.0.
pub const MPS_TO_FPS: f64 = 1.0 / FPS_TO_MPS;

// Exact unit conversions. Each is a definition (or the reciprocal of one), so every surface
// that converts a unit uses the same factor and none re-rounds it (`tests/constants_guard.rs`).

/// Meters per inch, exact by definition (1 in = 25.4 mm).
pub const METERS_PER_INCH: f64 = 0.0254;

/// Inches per meter, the exact reciprocal of [`METERS_PER_INCH`] (39.37007874...).
pub const INCHES_PER_METER: f64 = 1.0 / METERS_PER_INCH;

/// Meters per foot, exact by definition (1 ft = 0.3048 m).
pub const METERS_PER_FOOT: f64 = 0.3048;

/// Feet per meter, the exact reciprocal of [`METERS_PER_FOOT`] (3.280839895...).
pub const FEET_PER_METER: f64 = 1.0 / METERS_PER_FOOT;

/// Meters per yard, exact by definition (1 yd = 0.9144 m).
pub const METERS_PER_YARD: f64 = 0.9144;

/// Yards per meter, the exact reciprocal of [`METERS_PER_YARD`] (1.093613298...).
pub const YARDS_PER_METER: f64 = 1.0 / METERS_PER_YARD;

/// Meters per second per mile per hour, exact by definition (1 mi = 1609.344 m).
pub const MPS_PER_MPH: f64 = 0.44704;

/// Miles per hour per meter per second, the exact reciprocal of [`MPS_PER_MPH`]
/// (2.236936292...).
pub const MPH_PER_MPS: f64 = 1.0 / MPS_PER_MPH;

/// Meters per second per kilometer per hour, exact: 1000 m / 3600 s (0.2777...).
pub const MPS_PER_KMH: f64 = 1000.0 / 3600.0;

/// Kilograms per pound, exact by definition (the international avoirdupois pound).
pub const KG_PER_POUND: f64 = 0.45359237;

/// Hectopascals per inch of mercury, the conventional inch of mercury exactly: a 25.4 mm column
/// of mercury at the conventional density 13 595.1 kg/m^3 under standard gravity
/// 9.806 65 m/s^2 is 3386.388 640 341 Pa (3386.389 Pa to the seven digits usually quoted).
/// It replaced the rounded 33.8639 (native) and the 1-atm-derived 33.863 886 666 667 (the
/// browser terminal and the PDF dope card) in 0.53.0.
pub const HPA_PER_INHG: f64 = 33.863_886_403_41;

/// The rounded hPa-per-inHg factor the native surfaces converted inHg with before 0.53.0, which
/// [`HPA_PER_INHG`] replaced. Never convert with it: it is kept only so a value an earlier
/// version converted can still be recognised (a saved profile loaded or rewritten in the other
/// unit system stored its omitted-pressure default converted with it).
#[doc(hidden)]
pub const PRE_0_53_HPA_PER_INHG: f64 = 33.8639;

/// The ICAO standard sea-level pressure, hPa.
pub const STANDARD_PRESSURE_HPA: f64 = 1013.25;

/// The ICAO standard sea-level pressure in inches of mercury, 29.921 255 579 748 475 inHg, which
/// converts back to [`STANDARD_PRESSURE_HPA`] exactly. Since 0.53.0 it is what an omitted
/// imperial pressure flies on every surface, as 1013.25 hPa is an omitted metric one.
pub const STANDARD_PRESSURE_INHG: f64 = STANDARD_PRESSURE_HPA / HPA_PER_INHG;

/// The rounded 29.92 inHg (1013.2075 hPa, not the standard 1013.25 hPa) that was the omitted
/// imperial pressure before 0.53.0, which [`STANDARD_PRESSURE_INHG`] replaced. Never fly it as a
/// default. A saved profile still stores it, unmarked, for an omitted imperial pressure, as
/// every version since 0.49.0 has, so every version reads that pressure as omitted and flies
/// its own default in its place.
#[doc(hidden)]
pub const LEGACY_OMITTED_PRESSURE_INHG: f64 = 29.92;

/// Joules per foot-pound-force, exact by definition: 0.3048 m x 0.45359237 kg x 9.80665 m/s^2
/// (1.355817948...).
pub const JOULES_PER_FOOT_POUND: f64 = 1.355_817_948_331_400_4;

/// Foot-pounds-force per joule, the exact reciprocal of [`JOULES_PER_FOOT_POUND`]
/// (0.737562149...).
pub const FOOT_POUNDS_PER_JOULE: f64 = 1.0 / JOULES_PER_FOOT_POUND;

/// Default powder reference temperature in Fahrenheit.
pub const DEFAULT_POWDER_REFERENCE_TEMP_F: f64 = 70.0;

/// Default powder reference temperature in Celsius.
pub const DEFAULT_POWDER_REFERENCE_TEMP_C: f64 =
    (DEFAULT_POWDER_REFERENCE_TEMP_F - 32.0) * 5.0 / 9.0;

/// Standard air density at sea level (kg/m³)
pub const STANDARD_AIR_DENSITY: f64 = 1.225;

/// Standard sea-level air density under the ICAO Standard Atmosphere (lb/ft^3).
///
/// This is the density basis for [`CD_TO_RETARD`] below — see its doc comment. Most
/// modern published ballistic coefficients (this engine's own retardation formula
/// included) are referenced to this density.
pub const ICAO_DENSITY_LB_FT3: f64 = 0.076474;

/// Standard sea-level air density under the (older) Army Standard Metro atmosphere
/// (lb/ft^3).
///
/// Many published Sierra/Hornady/Barnes ballistic coefficients are referenced to THIS
/// density instead of [`ICAO_DENSITY_LB_FT3`] — quoting the same physical drag at a
/// ~1.8% different reference air density. Not used by this engine's retardation math
/// directly (which is calibrated to the ICAO figure via [`CD_TO_RETARD`]); it exists so
/// [`ASM_TO_ICAO_BC`] can convert an ASM-referenced BC to the ICAO-referenced value the
/// engine expects (`BallisticInputs::bc_reference_standard`, MBA-1365).
pub const ASM_DENSITY_LB_FT3: f64 = 0.075126;

/// Multiplier that converts an Army-Standard-Metro-referenced BC to the ICAO-referenced
/// value this engine's retardation formula expects (MBA-1365):
///
/// `BC_icao = ASM_TO_ICAO_BC * BC_asm`
///
/// A denser reference atmosphere implies a numerically SMALLER published BC for the same
/// physical bullet (the same real drag is attributed to a "worse" — smaller — BC when the
/// assumed air is denser), so this ratio is `ASM_DENSITY_LB_FT3 / ICAO_DENSITY_LB_FT3`
/// (< 1), not its reciprocal. Evaluates to 0.98237 to 5 decimal places (asserted by a
/// unit test in `cli_api.rs`).
pub const ASM_TO_ICAO_BC: f64 = ASM_DENSITY_LB_FT3 / ICAO_DENSITY_LB_FT3;

/// Cd-to-retardation conversion for ICAO-referenced BCs.
///
/// Exact imperial retardation form for density normalized to ICAO sea-level air
/// (1.225 kg/m^3 / [`ICAO_DENSITY_LB_FT3`]):
///
/// `a_ft/s^2 = Cd * v_fps^2 * (rho / 1.225) * CD_TO_RETARD / BC`
///
/// The older `0.000683 * 0.30` value is the Army Standard Metro constant and is
/// only consistent with an [`ASM_DENSITY_LB_FT3`] density reference.
pub const CD_TO_RETARD: f64 = 2.08551e-4;

/// Conversion factor: grains to kilograms
pub const GRAINS_TO_KG: f64 = 0.00006479891;

/// Grams per grain — exact by definition.
///
/// The international avoirdupois pound is defined as exactly 0.45359237 kg
/// (i.e. 453.59237 g), and one pound is exactly 7000 grains, so this value
/// is exact (not a measured or rounded conversion):
/// 453.59237 g / 7000 = 0.06479891 g/grain (equivalently,
/// 0.45359237 kg / 7000 = 0.00006479891 kg/grain, then x1000 to get grams).
///
/// This is the single source of truth for the grain<->gram conversion; do
/// not re-derive or re-round it elsewhere (see `tests/constants_guard.rs`).
pub const GRAMS_PER_GRAIN: f64 = 0.06479891;

/// Grains per gram — the exact reciprocal of [`GRAMS_PER_GRAIN`].
pub const GRAINS_PER_GRAM: f64 = 1.0 / GRAMS_PER_GRAIN;

/// Air density at sea level (kg/m³)
pub const AIR_DENSITY_SEA_LEVEL: f64 = 1.225;

/// Speed of sound at sea level, standard atmospheric conditions: a FIXED reference value.
///
/// Value: 340.29 m/s (1116.44 ft/s)
/// Conditions: 15°C (59°F), 1013.25 hPa, dry air
///
/// Source: International Standard Atmosphere (ISO 2533)
///
/// No trajectory flies this constant. Every solver takes its local sound speed from
/// [`crate::atmosphere::air_at`]: the moist-air
/// [`crate::atmosphere::moist_speed_of_sound`] formula at the local temperature and the
/// station's (or zone's) own water-vapour mole fraction, held aloft, which at 0 % is the
/// engine's one dry value `sqrt(1.4 · 287.0531 · T)`, 340.294 m/s at 15 °C (and 340.748 m/s at
/// the default 50 %). The constant serves only the
/// fixed-Mach estimates the `tests/humidity_guard.rs` allowlist names (for example the legacy
/// aerodynamic-jump estimator and `bc-convert`'s default sound speed).
pub const SPEED_OF_SOUND_MPS: f64 = 340.29;

// Numerical stability constants
/// General numerical tolerance for floating point comparisons.
///
/// No code in this crate reads it; it stays for API compatibility.
pub const NUMERICAL_TOLERANCE: f64 = 1e-9;

/// Minimum threshold for velocity magnitude to avoid division by zero
pub const MIN_VELOCITY_THRESHOLD: f64 = 1e-6;

/// Minimum threshold for preventing division by zero in general calculations
pub const MIN_DIVISION_THRESHOLD: f64 = 1e-12;

/// Tolerance for root finding algorithms.
///
/// No code in this crate reads it (each solver states its own tolerance); it stays for API
/// compatibility.
pub const ROOT_FINDING_TOLERANCE: f64 = 1e-6;

/// Minimum threshold for Mach number calculations near unity.
///
/// No code in this crate reads it: nothing clamps the Mach number with it. It stays for API
/// compatibility.
pub const MIN_MACH_THRESHOLD: f64 = 1e-3;

// Ballistic Coefficient (BC) fallback constants
//
// These values are used when BC calculations fail or data is missing.
// Derived from statistical analysis of 2,000+ projectile database.
// Values represent conservative estimates (25th percentile) to avoid
// over-predicting ballistic performance.

/// Conservative overall BC fallback value
///
/// Value: 0.31 (25th percentile from comprehensive ballistics database)
/// Usage: General fallback when no specific projectile data available
/// Methodology: Statistical analysis of measured BC values across all categories
pub const BC_FALLBACK_CONSERVATIVE: f64 = 0.31;

// BC fallback values by projectile weight category (grains).
// Values are based on statistical analysis of ballistic coefficient vs mass relationships.
// Each constant represents the 25th-percentile BC for that weight category.
//
// No code in this crate reads the weight or caliber constants below: only
// `BC_FALLBACK_CONSERVATIVE` is used (for an empty BC segment table). They stay for API
// compatibility.

/// Ultra-light projectiles (0-50 grains)
/// Typical: .17 caliber varmint bullets, .22 caliber target bullets
pub const BC_FALLBACK_ULTRA_LIGHT: f64 = 0.172;

/// Light projectiles (50-100 grains)  
/// Typical: .223 Remington, .243 Winchester hunting bullets
pub const BC_FALLBACK_LIGHT: f64 = 0.242;

/// Medium projectiles (100-150 grains)
/// Typical: .270 Winchester, .30-06 hunting bullets
pub const BC_FALLBACK_MEDIUM: f64 = 0.310;

/// Heavy projectiles (150-200 grains)
/// Typical: .308 Winchester match bullets, .300 Winchester Magnum
pub const BC_FALLBACK_HEAVY: f64 = 0.393;

/// Very heavy projectiles (200+ grains)
/// Typical: .338 Lapua Magnum, .50 BMG bullets
pub const BC_FALLBACK_VERY_HEAVY: f64 = 0.441;

// BC fallback values by caliber category (inches).
// Values account for diameter limitations on achievable ballistic coefficient.
// Larger calibers generally allow higher BC but with diminishing returns.

/// Small calibers (.224" and smaller)
/// Examples: .17 Remington, .22-250, .223 Remington
pub const BC_FALLBACK_SMALL_CALIBER: f64 = 0.215;

/// Medium calibers (.243")
/// Examples: .243 Winchester, 6mm Creedmoor
pub const BC_FALLBACK_MEDIUM_CALIBER: f64 = 0.300;

/// Large calibers (.264" to .284")
/// Examples: .270 Winchester, .280 Remington, 7mm Remington Magnum
pub const BC_FALLBACK_LARGE_CALIBER: f64 = 0.404;

/// Extra large calibers (.308" and larger)
/// Examples: .308 Winchester, .30-06, .300 Winchester Magnum
/// Note: Lower than expected due to inclusion of older, less aerodynamic designs
pub const BC_FALLBACK_XLARGE_CALIBER: f64 = 0.291;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn powder_reference_temperature_defaults_are_equivalent() {
        let converted = (DEFAULT_POWDER_REFERENCE_TEMP_F - 32.0) * 5.0 / 9.0;

        assert_eq!(
            DEFAULT_POWDER_REFERENCE_TEMP_C.to_bits(),
            converted.to_bits()
        );
    }

    /// Every unit constant is its definition, checked here from the defining decimals.
    #[test]
    fn unit_constants_are_their_definitions() {
        assert_eq!(MPS_TO_FPS.to_bits(), (1.0 / 0.3048_f64).to_bits());
        assert_eq!(FEET_PER_METER.to_bits(), MPS_TO_FPS.to_bits());
        assert_eq!(INCHES_PER_METER.to_bits(), (1.0 / 0.0254_f64).to_bits());
        assert_eq!(YARDS_PER_METER.to_bits(), (1.0 / 0.9144_f64).to_bits());
        assert_eq!(MPH_PER_MPS.to_bits(), (1.0 / 0.44704_f64).to_bits());
        assert_eq!(MPS_PER_KMH.to_bits(), (1.0 / 3.6_f64).to_bits());
        // 0.0254 m x 13 595.1 kg/m^3 x 9.806 65 m/s^2 = 3386.388 640 341 Pa exactly.
        assert!((HPA_PER_INHG * 100.0 - 0.0254 * 13_595.1 * 9.806_65).abs() < 1e-9);
        // 0.3048 m x 0.453 592 37 kg x 9.806 65 m/s^2 exactly.
        assert!((JOULES_PER_FOOT_POUND - 0.3048 * 0.453_592_37 * 9.806_65).abs() < 1e-15);
        assert_eq!(
            FOOT_POUNDS_PER_JOULE.to_bits(),
            (1.0 / JOULES_PER_FOOT_POUND).to_bits()
        );
        assert!((KG_PER_POUND * 1000.0 / 7000.0 - GRAMS_PER_GRAIN).abs() < 1e-17);
    }

    /// The omitted imperial pressure is the standard 1013.25 hPa, to the bit, through the one
    /// inHg-to-hPa conversion every surface applies (`value * HPA_PER_INHG`); the rounded
    /// 29.92 inHg it replaced was 1013.2079 hPa as 0.52.0 converted it.
    #[test]
    fn the_standard_pressure_in_inhg_converts_back_to_1013_25_hpa() {
        assert_eq!(
            STANDARD_PRESSURE_INHG.to_bits(),
            29.921_255_579_748_475_f64.to_bits()
        );
        assert_eq!(
            (STANDARD_PRESSURE_INHG * HPA_PER_INHG).to_bits(),
            1013.25_f64.to_bits()
        );
        assert!((LEGACY_OMITTED_PRESSURE_INHG * PRE_0_53_HPA_PER_INHG - 1_013.207_9).abs() < 1e-4);
    }

    /// Independent ground-truth check for the grain<->gram constants: this
    /// test does *not* reference `GRAMS_PER_GRAIN`/`GRAINS_PER_GRAM` in its
    /// expected values, so it fails if either constant is ever silently
    /// corrupted (re-truncated, re-rounded, or swapped for a sibling value),
    /// even if the corrupted value doesn't match one of the specific banned
    /// literals `tests/constants_guard.rs` greps for.
    #[test]
    fn grams_per_grain_matches_independent_ground_truth() {
        // 1 lb = exactly 0.45359237 kg = 453.59237 g (avoirdupois pound,
        // international definition); 1 lb = exactly 7000 grains.
        let independent_grams_per_grain: f64 = 453.59237 / 7000.0;
        assert_eq!(
            GRAMS_PER_GRAIN.to_bits(),
            independent_grams_per_grain.to_bits()
        );

        // Cross-check against the pre-existing kilogram-scale constant:
        // GRAMS_PER_GRAIN must equal GRAINS_TO_KG scaled from kg to g.
        assert!((GRAMS_PER_GRAIN - GRAINS_TO_KG * 1000.0).abs() < 1e-15);

        // GRAINS_PER_GRAM must be the exact reciprocal used in production.
        assert_eq!(GRAINS_PER_GRAM.to_bits(), (1.0 / GRAMS_PER_GRAIN).to_bits());
    }
}
