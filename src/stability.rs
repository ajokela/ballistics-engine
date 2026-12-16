use crate::InternalBallisticInputs as BallisticInputs;

/// Calculate the gyroscopic stability coefficient (SG) for the bullet.
///
/// This function uses the Miller stability formula. An SG value greater than 1.5
/// is generally considered to indicate adequate stability.
///
/// # Humidity: a deliberate exception (0.50.0)
///
/// Every solver flies humid air, but this muzzle Sg keeps Miller's published DRY atmospheric
/// correction, `(T / 288.15 K) · (1013.25 hPa / P)` (Miller's `(T_F + 460) / 519 · 29.92 / P`),
/// so it does not move with humidity. That is on purpose, for parity: Miller's rule and Litz's
/// spin-drift fit `1.25 (Sg + 1.2) t^1.83` were both published with this correction, and so is
/// every Miller calculator a shooter checks a twist against. The Sg here feeds the reported
/// stability, Litz spin drift and the Litz aerodynamic jump on every surface, so all of them stay
/// on the published numbers.
///
/// What a humid correction would change, measured with the engine (0.50.0): the factor
/// `ρ_dry / ρ_moist` (CIPM-2007, same T and P, 1013.25 hPa) would multiply Sg by 1.0032 at
/// 15 °C / 50 %, 1.0064 at 15 °C / 100 %, 1.0080 at 30 °C / 50 % and 1.0192 at 35 °C / 90 %.
/// For a .308 175 gr at 2600 fps (1:10, 1.24 in; Sg 2.398 at 15 °C) that moves Litz spin
/// drift at 1000 yd from 13.04 to 13.07 in at 15 °C / 50 % and from 12.83 to 13.00 in at
/// 35 °C / 90 %, and the aerodynamic jump in a 10 mph crosswind from 0.4631 to 0.4639 MOA and
/// from 0.4797 to 0.4846 MOA.
///
/// The in-flight dynamic stability (Magnus yaw of repose) is not this function: it reads each
/// step's local, humid density.
///
/// # Subsonic launch (0.54.0)
///
/// Miller's velocity factor `(V / 2800)^(1/3)` holds its value at the speed of sound for every
/// slower launch ([`MILLER_SUBSONIC_FLOOR_FPS`], 1120 ft/s; Miller 2005, Courtney & Miller
/// 2012). Through 0.53.0 it kept falling with the velocity, so a subsonic load's Sg, spin drift,
/// aerodynamic jump and twist recommendation were too low.
///
/// # Plastic tips (0.54.0)
///
/// A `plastic_tip_length` greater than zero and shorter than `bullet_length` applies the
/// Courtney & Miller (2012, arXiv 1410.5340) correction: the inertia term `(1 + L^2)` takes the
/// metal length `L_m = (bullet_length - plastic_tip_length) / d` while the leading `L` stays the
/// whole length. A light plastic tip adds length without the moment of inertia of metal, so the
/// uncorrected rule under-reports the bullet's stability. Any other tip leaves Sg uncorrected
/// here; the solvers and every front end refuse it first ([`plastic_tip_length_refusal`]).
///
/// # Arguments
/// * `inputs` - Ballistic input parameters
/// * `atmo_params` - Atmospheric parameters (altitude, temp_c, pressure_hpa, density_ratio)
///
/// # Returns
/// * Stability coefficient (dimensionless)
pub fn compute_stability_coefficient(
    inputs: &BallisticInputs,
    atmo_params: (f64, f64, f64, f64),
) -> f64 {
    const TEMP_REF_K: f64 = 288.15; // 15°C
    const PRESS_REF_HPA: f64 = 1013.25;

    let Some(standard_sg) = miller_sg_at_standard_air(inputs) else {
        return 0.0;
    };

    // Extract atmospheric parameters
    let (_, temp_c, current_press_hpa, _) = atmo_params;
    let temp_k = temp_c + 273.15;

    // Atmospheric density correction factor
    // Ratio of reference density to current density
    let density_correction = (temp_k / TEMP_REF_K) * (PRESS_REF_HPA / current_press_hpa);

    // Final stability calculation
    standard_sg * density_correction
}

/// Miller Sg in Miller's standard air: [`compute_stability_coefficient`] before its density
/// correction, which callers multiply on (`None` when twist, length or diameter is zero, or the
/// geometry term is). Shared with the standalone aerodynamic-jump helpers, which take an air
/// density rather than a temperature and pressure, so both compute one Sg.
pub(crate) fn miller_sg_at_standard_air(inputs: &BallisticInputs) -> Option<f64> {
    // Check for required parameters
    if inputs.twist_rate == 0.0 || inputs.bullet_length == 0.0 || inputs.bullet_diameter == 0.0 {
        return None;
    }

    const MILLER_CONST: f64 = 30.0;

    // Calculate intermediate values
    // Convert twist rate from inches to meters for consistency
    let twist_rate_m = inputs.twist_rate.abs() * 0.0254; // inches to meters
    let twist_calibers = twist_rate_m / inputs.bullet_diameter;
    let length_calibers = inputs.bullet_length / inputs.bullet_diameter;
    // Courtney & Miller: the inertia term reads the metal length of a plastic-tipped bullet.
    let inertia_length_calibers =
        match metal_length_m(inputs.bullet_length, inputs.plastic_tip_length) {
            Some(metal_length) => metal_length / inputs.bullet_diameter,
            None => length_calibers,
        };

    // Convert units for Miller formula
    let mass_grains = inputs.bullet_mass / crate::constants::GRAINS_TO_KG; // kg to grains
    let diameter_inches = inputs.bullet_diameter / 0.0254; // meters to inches

    // Miller stability formula components
    let mass_term = MILLER_CONST * mass_grains;
    let geom_term = twist_calibers.powi(2)
        * diameter_inches.powi(3)
        * length_calibers
        * (1.0 + inertia_length_calibers.powi(2));

    if geom_term == 0.0 {
        return None;
    }

    // Velocity correction factor
    let velocity_correction = miller_velocity_correction(inputs.muzzle_velocity);

    Some((mass_term / geom_term) * velocity_correction)
}

/// The metal length of a plastic-tipped bullet, `bullet_length - plastic_tip_length` (any one
/// length unit), or `None` when there is no tip to correct for: a tip of zero, or one that
/// [`plastic_tip_length_refusal`] refuses.
fn metal_length_m(bullet_length: f64, plastic_tip_length: f64) -> Option<f64> {
    (plastic_tip_length != 0.0
        && plastic_tip_length_refusal(plastic_tip_length, bullet_length).is_none())
    .then_some(bullet_length - plastic_tip_length)
}

/// Why `bullet_length` cannot be a bullet's whole length, or `None` when it can (0.54.0): it
/// must be a finite length greater than 0. Every front end that takes a bullet length refuses
/// through this one rule, naming its own field and unit: the CLI's `trajectory --bullet-length`,
/// `stability --length`, `true-velocity --bullet-length` and `profile save --bullet-length`, the
/// browser terminal's, a profile CSV's `BULLET_LENGTH` and a saved profile's `bullet_length`
/// (where a stored 0 is no length, as it has always been in the CSV). Up to 0.53.0 a typed 0 or
/// negative length gave a Miller Sg of 0 or below: no reported stability and no aerodynamic jump.
pub fn bullet_length_refusal(bullet_length: f64) -> Option<&'static str> {
    if !bullet_length.is_finite() {
        Some("the bullet length must be a finite number")
    } else if bullet_length < 0.0 {
        Some("the bullet length must not be negative")
    } else if bullet_length == 0.0 {
        Some("the bullet length must be greater than 0")
    } else {
        None
    }
}

/// Why a plastic tip of `plastic_tip_length` cannot be flown on a bullet `bullet_length` long
/// (both in one length unit), or `None` when it can. A tip of zero is no tip and is always
/// accepted. Otherwise the tip must be a finite length of at least zero and shorter than a
/// finite, positive bullet length: the Courtney & Miller correction takes the metal length
/// `bullet_length - plastic_tip_length`, which must be positive.
///
/// Every front end refuses through this one rule, naming its own field and unit: the CLI's
/// `--plastic-tip-length`, the browser terminal's, a profile CSV's `PLASTIC_TIP_LENGTH`,
/// solve-json's `projectile.plastic_tip_length_m` and the solver's
/// `BallisticInputs::plastic_tip_length`.
pub fn plastic_tip_length_refusal(
    plastic_tip_length: f64,
    bullet_length: f64,
) -> Option<&'static str> {
    if plastic_tip_length == 0.0 {
        None
    } else if !plastic_tip_length.is_finite() {
        Some("the plastic tip length must be a finite number")
    } else if plastic_tip_length < 0.0 {
        Some("the plastic tip length must not be negative")
    } else if !(bullet_length.is_finite() && bullet_length > 0.0) {
        Some("a plastic tip length needs the bullet's whole length, tip included")
    } else if plastic_tip_length >= bullet_length {
        Some("the plastic tip must be shorter than the bullet (its length includes the tip)")
    } else {
        None
    }
}

/// The Courtney & Miller plastic-tip factor `(1 + L^2) / (1 + L_m^2)` (lengths in calibers) by
/// which a plastic-tipped bullet's Miller Sg exceeds the uncorrected rule's, or `1.0` without a
/// tip. The in-flight Sg of the Magnus yaw of repose multiplies it on, as
/// [`compute_stability_coefficient`] builds it in.
pub(crate) fn plastic_tip_stability_factor(inputs: &BallisticInputs, length_m: f64) -> f64 {
    match metal_length_m(length_m, inputs.plastic_tip_length) {
        Some(metal_length) if inputs.bullet_diameter > 0.0 => {
            let total = length_m / inputs.bullet_diameter;
            let metal = metal_length / inputs.bullet_diameter;
            (1.0 + total * total) / (1.0 + metal * metal)
        }
        _ => 1.0,
    }
}

/// Effective density (kg/m^3) used by the mass-based bullet-length estimate.
///
/// A jacketed lead-core bullet is not a solid cylinder of lead (11340 kg/m^3): the ogive/boat-tail
/// taper and the copper jacket lower the *effective* density that relates total mass to a simple
/// `length * frontal-area` cylinder. 7600 kg/m^3 was fit so common lead-core match bullets land at
/// their real length / caliber ratio (see reference-bullet unit tests below). MBA-1135.
pub const BULLET_LENGTH_RHO_EFF_KG_M3: f64 = 7600.0;

/// Lower / upper bound on the estimated length-to-diameter ratio (calibers). Keeps degenerate
/// mass/diameter combinations inside the range of real small-arms projectiles, including short
/// handgun bullets.
const MIN_LENGTH_CALIBERS: f64 = 1.2;
const MAX_LENGTH_CALIBERS: f64 = 6.5;

/// Gyroscopic-stability target used to synthesize a default twist when the shooter does not
/// supply one (MBA-1135).
///
/// Chosen = **2.0** (see [`default_twist_inches`] docs for the reference-bullet comparison that
/// motivated 2.0 over 1.5). A synthesized default should slightly *over*-stabilize rather than
/// under-stabilize, and 2.0 reproduces the real factory twists of the twist-sensitive high-BC
/// match bullets (.308/175 gr -> ~1:11", 6.5mm/140 gr -> ~1:8") most faithfully.
pub const DEFAULT_TWIST_SG_TARGET: f64 = 2.0;

const GRAINS_PER_KG: f64 = 1.0 / crate::constants::GRAINS_TO_KG;
const METERS_PER_INCH: f64 = 0.0254;
const MILLER_VEL_REF_FPS: f64 = 2800.0;

/// The speed below which Miller's velocity factor stops falling, ft/s: the speed of sound of
/// his rule, 1120 ft/s (Mach 1.0). Miller (2005, "A New Rule for Estimating Rifling Twist") gives
/// `f_v = (v / 2800)^(1/3)` with "below 1120 ft/sec, use value for 1120", and Courtney & Miller
/// (2012, arXiv 1410.5340) restate it: the factor "for all velocities below the velocity of
/// sound has the value at the velocity of sound". It is a constant of the rule, like the 2800
/// ft/s reference, not the air's sound speed: the factor is a function of the velocity alone,
/// and the rule's air correction is its separate temperature-and-pressure term.
pub const MILLER_SUBSONIC_FLOOR_FPS: f64 = 1120.0;

/// Miller's cube-root launch-velocity correction relative to 2800 ft/s, held at its
/// [`MILLER_SUBSONIC_FLOOR_FPS`] value for any slower positive velocity.
///
/// Gyroscopic stability is a launch property, so callers must pass muzzle velocity rather than
/// re-evaluating this term from the decaying downrange airspeed.
pub(crate) fn miller_velocity_correction(muzzle_velocity_mps: f64) -> f64 {
    miller_velocity_factor_fps(muzzle_velocity_mps * crate::constants::MPS_TO_FPS)
}

/// Miller's velocity factor `(v / 2800)^(1/3)` for a velocity in ft/s, with `v` held at
/// [`MILLER_SUBSONIC_FLOOR_FPS`] for any positive velocity below it. Zero, negative and
/// non-finite velocities are no launch and go through the cube root unchanged, as they always
/// did. Every Miller Sg in the crate takes its velocity factor here.
pub(crate) fn miller_velocity_factor_fps(velocity_fps: f64) -> f64 {
    let held = if velocity_fps > 0.0 && velocity_fps < MILLER_SUBSONIC_FLOOR_FPS {
        MILLER_SUBSONIC_FLOOR_FPS
    } else {
        velocity_fps
    };
    (held / MILLER_VEL_REF_FPS).powf(1.0 / 3.0)
}

/// Estimate a bullet's length (meters) from its diameter and mass using a constant-effective-density
/// cylinder model (MBA-1135).
///
/// Replaces the historical mass-blind `diameter * 4.5` fallback: two bullets of the same caliber but
/// very different weights get very different lengths, which is what the Miller stability formula and
/// the enhanced spin-drift / Magnus models actually need.
///
/// Model: `L = mass / (rho_eff * (pi/4) * d^2)` with `rho_eff = 7600 kg/m^3`, then the length/diameter
/// ratio is clamped to `[1.2, 6.5]` calibers so pathological inputs stay physical without stretching
/// common handgun bullets to rifle-like proportions.
///
/// Returns `0.0` for non-physical inputs (`mass_kg <= 0` or `diameter_m <= 0`); callers that need a
/// non-zero length should fall back to their historical literal in that case.
pub fn estimate_bullet_length_m(diameter_m: f64, mass_kg: f64) -> f64 {
    if mass_kg <= 0.0 || diameter_m <= 0.0 || !mass_kg.is_finite() || !diameter_m.is_finite() {
        return 0.0;
    }

    let frontal_area = std::f64::consts::FRAC_PI_4 * diameter_m * diameter_m;
    let raw_length = mass_kg / (BULLET_LENGTH_RHO_EFF_KG_M3 * frontal_area);

    // Clamp the length-to-diameter ratio (calibers) into a physically sensible band.
    let length_calibers = (raw_length / diameter_m).clamp(MIN_LENGTH_CALIBERS, MAX_LENGTH_CALIBERS);
    length_calibers * diameter_m
}

/// Synthesize a default barrel twist (inches per turn) for a bullet whose twist the shooter did not
/// supply, by inverting the Miller stability formula for the twist that yields
/// [`DEFAULT_TWIST_SG_TARGET`] (MBA-1135).
///
/// This replaces the mass-blind fixed `1:12"` fallback: heavier / longer bullets correctly demand a
/// faster twist. The bullet length is taken from [`estimate_bullet_length_m`] (so the whole default
/// is caliber + weight aware), the velocity term is `(v_fps / 2800)^(1/3)` at the supplied muzzle
/// velocity (held at its 1120 ft/s value below that speed, [`MILLER_SUBSONIC_FLOOR_FPS`]), and
/// the density correction is `1.0` (sea-level ICAO standard).
///
/// Inverting `Sg = 30 m_gr * vel_corr / (t_cal^2 * d_in^3 * L_cal * (1 + L_cal^2))`:
///
/// `t_cal = sqrt( 30 m_gr * vel_corr / (Sg_target * d_in^3 * L_cal * (1 + L_cal^2)) )`,
/// `twist_in = t_cal * d_in`.
///
/// `Sg_target` was selected by comparing 1.5 vs 2.0 against common factory twists
/// (velocities: .308/175 gr @ 2600 fps, .223/55 gr @ 3240 fps, .224/77 gr @ 2750 fps,
/// 6.5mm/140 gr @ 2700 fps):
///
/// | bullet          | factory | Sg=1.5 | Sg=2.0 |
/// |-----------------|---------|--------|--------|
/// | .308 / 175 gr   | 1:10-12"| 1:12.9"| 1:11.2"|
/// | .223 / 55 gr    | ~1:12"  | 1:11.7"| 1:10.1"|
/// | .224 / 77 gr    | ~1:8"   | 1:8.4" | 1:7.2" |
/// | 6.5mm / 140 gr  | ~1:8"   | 1:8.9" | 1:7.7" |
///
/// 2.0 wins: Sg=1.5 gives 1:12.9" for the 175 gr match bullet (no real .308 barrel is that slow and
/// it under-stabilizes 175 gr), whereas 2.0's 1:11.2" / 1:8" are exactly the standard twists for the
/// twist-sensitive high-BC bullets, and slight over-stabilization is the safe direction for a default.
///
/// Guards degenerate inputs (`diameter_m`, `mass_kg`, or `muzzle_velocity_mps` <= 0) by returning the
/// historical `12.0` (1:12") fallback. Always returns a positive inches-per-turn value.
pub fn default_twist_inches(diameter_m: f64, mass_kg: f64, muzzle_velocity_mps: f64) -> f64 {
    const FALLBACK_TWIST_IN: f64 = 12.0;

    if diameter_m <= 0.0
        || mass_kg <= 0.0
        || muzzle_velocity_mps <= 0.0
        || !diameter_m.is_finite()
        || !mass_kg.is_finite()
        || !muzzle_velocity_mps.is_finite()
    {
        return FALLBACK_TWIST_IN;
    }

    let length_m = estimate_bullet_length_m(diameter_m, mass_kg);
    if length_m <= 0.0 {
        return FALLBACK_TWIST_IN;
    }

    let d_in = diameter_m / METERS_PER_INCH;
    let m_gr = mass_kg * GRAINS_PER_KG;
    let l_cal = length_m / diameter_m;
    let velocity_correction = miller_velocity_correction(muzzle_velocity_mps);

    let geom = d_in.powi(3) * l_cal * (1.0 + l_cal * l_cal);
    let denom = DEFAULT_TWIST_SG_TARGET * geom;
    if denom <= 0.0 {
        return FALLBACK_TWIST_IN;
    }

    let t_cal_sq = 30.0 * m_gr * velocity_correction / denom;
    if !t_cal_sq.is_finite() || t_cal_sq <= 0.0 {
        return FALLBACK_TWIST_IN;
    }

    let twist_in = t_cal_sq.sqrt() * d_in;
    if twist_in.is_finite() && twist_in > 0.0 {
        twist_in
    } else {
        FALLBACK_TWIST_IN
    }
}

/// Preserve a supplied twist (already converted to inches per turn), or synthesize the
/// caliber/weight/velocity-aware default used by frontend argument parsers.
#[cfg(any(target_arch = "wasm32", test))]
pub(crate) fn resolve_twist_inches(
    explicit_twist_inches: Option<f64>,
    diameter_m: f64,
    mass_kg: f64,
    muzzle_velocity_mps: f64,
) -> f64 {
    explicit_twist_inches
        .unwrap_or_else(|| default_twist_inches(diameter_m, mass_kg, muzzle_velocity_mps))
}

/// Calculate spin drift in meters using Litz approximation.
///
/// # Arguments
/// * `time_s` - Time of flight in seconds
/// * `stability` - Stability coefficient
/// * `twist_rate` - Twist rate in inches (calibers per turn)
/// * `is_twist_right` - True for right-hand twist, false for left-hand
///
/// # Returns
/// * Spin drift in meters
pub fn compute_spin_drift(
    time_s: f64,
    stability: f64,
    twist_rate: f64,
    is_twist_right: bool,
) -> f64 {
    compute_spin_drift_with_decay(time_s, stability, twist_rate, is_twist_right, None)
}

/// Calculate Litz spin drift with an optional extra retained-spin multiplier.
///
/// Canonical solver paths pass no multiplier because the empirical Litz time exponent already
/// reflects real spin history. `Some` remains for source compatibility and experimental callers
/// intentionally applying an extra scalar; canonical solvers must not use it for spin decay.
#[allow(clippy::manual_clamp)] // max/min intentionally maps a NaN decay factor to zero.
pub fn compute_spin_drift_with_decay(
    time_s: f64,
    stability: f64,
    twist_rate: f64,
    is_twist_right: bool,
    decay_factor: Option<f64>, // Optional spin decay factor (0-1)
) -> f64 {
    if stability == 0.0 || time_s <= 0.0 || twist_rate == 0.0 {
        return 0.0;
    }

    let sign = if is_twist_right { 1.0 } else { -1.0 };

    // Litz empirical spin drift: inches = 1.25 * (SG + 1.2) * TOF^1.83.
    // Keep this summary/API path consistent with cli_api::apply_spin_drift.
    let scaling_factor = 1.25;
    let base_drift = sign * scaling_factor * (stability + 1.2) * time_s.powf(1.83);

    // Apply spin decay if provided
    let effective_drift = if let Some(decay) = decay_factor {
        base_drift * decay.max(0.0).min(1.0)
    } else {
        base_drift
    };

    // Convert inches to meters
    effective_drift * 0.0254
}

#[cfg(test)]
mod tests {
    use super::*;

    fn create_test_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 823.0, // 2700 fps in m/s
            bc_value: 0.5,
            bullet_mass: 0.0109,      // 168 grains in kg
            bullet_diameter: 0.00782, // 0.308 inches in meters
            bullet_length: 0.033,     // in meters (1.3 inches)
            twist_rate: 10.0,
            ..Default::default()
        }
    }

    #[test]
    fn test_compute_stability_coefficient() {
        let inputs = create_test_inputs();
        let atmo_params = (0.0, 15.0, 1013.25, 1.0); // Standard conditions

        let stability = compute_stability_coefficient(&inputs, atmo_params);

        // Debug output
        println!("Computed stability: {}", stability);

        // Should be a reasonable stability value
        assert!(stability > 0.0);
        assert!(stability < 10.0); // Sanity check

        // Test with typical values should give stability around 1.5-2.5
        assert!(stability > 1.0);
        assert!(stability < 3.0);
    }

    #[test]
    fn test_compute_stability_coefficient_zero_cases() {
        let mut inputs = create_test_inputs();
        let atmo_params = (0.0, 15.0, 1013.25, 1.0);

        // Test with zero twist rate
        inputs.twist_rate = 0.0;
        assert_eq!(compute_stability_coefficient(&inputs, atmo_params), 0.0);

        // Test with zero bullet length
        inputs = create_test_inputs();
        inputs.bullet_length = 0.0;
        assert_eq!(compute_stability_coefficient(&inputs, atmo_params), 0.0);

        // Test with zero bullet diameter
        inputs = create_test_inputs();
        inputs.bullet_diameter = 0.0;
        assert_eq!(compute_stability_coefficient(&inputs, atmo_params), 0.0);
    }

    #[test]
    fn test_compute_stability_coefficient_atmospheric_effects() {
        let inputs = create_test_inputs();

        // Standard conditions
        let standard_atmo = (0.0, 15.0, 1013.25, 1.0);
        let standard_stability = compute_stability_coefficient(&inputs, standard_atmo);

        // High altitude (lower pressure, lower temperature)
        let high_alt_atmo = (3000.0, 5.0, 900.0, 1.0);
        let high_alt_stability = compute_stability_coefficient(&inputs, high_alt_atmo);

        // High altitude should have higher stability due to lower air density
        assert!(high_alt_stability > standard_stability);

        // Hot conditions (higher temperature)
        let hot_atmo = (0.0, 35.0, 1013.25, 1.0);
        let hot_stability = compute_stability_coefficient(&inputs, hot_atmo);

        // Hot conditions should have higher stability due to lower air density
        assert!(hot_stability > standard_stability);
    }

    #[test]
    fn test_compute_spin_drift() {
        let time_s = 1.5;
        let stability = 2.0;
        let twist_rate = 10.0;

        // Test right-hand twist
        let drift_right = compute_spin_drift(time_s, stability, twist_rate, true);
        assert!(drift_right > 0.0); // Should drift to the right (positive)

        // Test left-hand twist
        let drift_left = compute_spin_drift(time_s, stability, twist_rate, false);
        assert!(drift_left < 0.0); // Should drift to the left (negative)
        assert!((drift_left + drift_right).abs() < 1e-10); // Should be equal magnitude

        // Litz spin drift remains a small correction for this flight time.
        assert!(drift_right.abs() < 0.25); // Less than 25cm for 1.5s flight
    }

    #[test]
    fn test_compute_spin_drift_zero_cases() {
        // Test with zero stability
        assert_eq!(compute_spin_drift(1.5, 0.0, 10.0, true), 0.0);

        // Test with zero time
        assert_eq!(compute_spin_drift(0.0, 2.0, 10.0, true), 0.0);

        // Test with negative time
        assert_eq!(compute_spin_drift(-1.0, 2.0, 10.0, true), 0.0);

        // Test with zero twist rate
        assert_eq!(compute_spin_drift(1.5, 2.0, 0.0, true), 0.0);
    }

    // --- MBA-1135: mass-based length + Miller-inverse twist defaults ---

    const GR_TO_KG: f64 = crate::constants::GRAINS_TO_KG;
    const IN_TO_M: f64 = 0.0254;

    fn len_in(diameter_in: f64, mass_gr: f64) -> f64 {
        estimate_bullet_length_m(diameter_in * IN_TO_M, mass_gr * GR_TO_KG) / IN_TO_M
    }

    fn twist_in(diameter_in: f64, mass_gr: f64, v_fps: f64) -> f64 {
        default_twist_inches(diameter_in * IN_TO_M, mass_gr * GR_TO_KG, v_fps * 0.3048)
    }

    #[test]
    fn test_estimate_bullet_length_reference_bullets() {
        // (diameter_in, mass_gr, expected_in, tolerance_in)
        let cases = [
            (0.308, 175.0, 1.24, 0.06), // .308 175 gr match  -> L/d ~4.0
            (0.224, 77.0, 0.99, 0.06),  // .224 77 gr         -> long for caliber
            (0.338, 300.0, 1.74, 0.06), // .338 300 gr
            (0.224, 55.0, 0.72, 0.05),  // .224 55 gr varmint -> L/d ~3.2
            (0.510, 750.0, 1.90, 0.08), // .510 750 gr
        ];
        for (d, m, expected, tol) in cases {
            let got = len_in(d, m);
            assert!(
                (got - expected).abs() < tol,
                ".{d}/{m}gr length: expected ~{expected}\", got {got:.4}\" (L/d {:.2})",
                got / d
            );
        }
    }

    #[test]
    fn test_estimate_bullet_length_preserves_handgun_geometry() {
        // These common handgun bullets are shorter than the old 2.5-caliber rifle-oriented floor.
        // The safety clamp must preserve the effective-density model for all of them.
        for (diameter_in, mass_gr, expected_ratio) in [
            (0.355, 115.0, 1.702_847_900_515), // 9 mm
            (0.451, 230.0, 1.660_968_083_966), // .45 ACP
            (0.355, 90.0, 1.332_663_574_316),  // .380 ACP
        ] {
            let diameter_m = diameter_in * IN_TO_M;
            let mass_kg = mass_gr * GR_TO_KG;
            let frontal_area = std::f64::consts::FRAC_PI_4 * diameter_m * diameter_m;
            let model_ratio = mass_kg / (BULLET_LENGTH_RHO_EFF_KG_M3 * frontal_area) / diameter_m;
            let estimated_ratio = estimate_bullet_length_m(diameter_m, mass_kg) / diameter_m;

            assert!((estimated_ratio - model_ratio).abs() < 1e-12);
            assert!((estimated_ratio - expected_ratio).abs() < 1e-12);
        }
    }

    #[test]
    fn test_estimate_bullet_length_degenerate_inputs() {
        assert_eq!(estimate_bullet_length_m(0.00782, 0.0), 0.0);
        assert_eq!(estimate_bullet_length_m(0.00782, -1.0), 0.0);
        assert_eq!(estimate_bullet_length_m(0.0, 0.011), 0.0);
        assert_eq!(estimate_bullet_length_m(-0.1, 0.011), 0.0);
        assert_eq!(estimate_bullet_length_m(f64::NAN, 0.011), 0.0);
    }

    #[test]
    fn test_estimate_bullet_length_clamps_ld_ratio() {
        const EXPECTED_MIN: f64 = 1.2;
        const EXPECTED_MAX: f64 = 6.5;

        let diameter_m = 0.355 * IN_TO_M;
        for raw_ratio in [1.19_f64, 1.20, 1.21, 6.49, 6.50, 6.51] {
            let mass_kg = raw_ratio
                * BULLET_LENGTH_RHO_EFF_KG_M3
                * std::f64::consts::FRAC_PI_4
                * diameter_m.powi(3);
            let actual_ratio = estimate_bullet_length_m(diameter_m, mass_kg) / diameter_m;
            let expected_ratio = raw_ratio.clamp(EXPECTED_MIN, EXPECTED_MAX);

            assert!(
                (actual_ratio - expected_ratio).abs() < 1e-12,
                "raw L/d {raw_ratio}: expected {expected_ratio}, got {actual_ratio}"
            );
        }
    }

    #[test]
    fn test_default_twist_reference_bullets() {
        // With DEFAULT_TWIST_SG_TARGET = 2.0, these should land near common factory twists.
        // (diameter_in, mass_gr, v_fps, expected_twist_in, tolerance_in)
        let cases = [
            (0.308, 175.0, 2600.0, 11.2, 1.2), // .308 175 gr -> ~1:10-12"
            (0.224, 55.0, 3240.0, 10.1, 1.5),  // .223 55 gr  -> ~1:10-12"
            (0.224, 77.0, 2750.0, 7.2, 1.2),   // .224 77 gr  -> ~1:7-8"
            (0.264, 140.0, 2700.0, 7.7, 1.2),  // 6.5mm 140 gr -> ~1:8"
        ];
        for (d, m, v, expected, tol) in cases {
            let got = twist_in(d, m, v);
            assert!(got > 0.0, ".{d}/{m}gr twist must be positive, got {got}");
            assert!(
                (got - expected).abs() < tol,
                ".{d}/{m}gr twist: expected ~1:{expected}\", got 1:{got:.2}\"",
            );
        }
    }

    #[test]
    fn test_default_twist_yields_target_sg() {
        // By construction, at sea-level standard the synthesized twist should reproduce
        // DEFAULT_TWIST_SG_TARGET when the same estimated length is used for the Sg check.
        let d_m = 0.308 * IN_TO_M;
        let m_kg = 175.0 * GR_TO_KG;
        let v_mps = 2600.0 * 0.3048;
        let twist = default_twist_inches(d_m, m_kg, v_mps);
        let inputs = BallisticInputs {
            muzzle_velocity: v_mps,
            bullet_mass: m_kg,
            bullet_diameter: d_m,
            bullet_length: estimate_bullet_length_m(d_m, m_kg),
            twist_rate: twist,
            ..Default::default()
        };
        let sg = compute_stability_coefficient(&inputs, (0.0, 15.0, 1013.25, 1.0));
        assert!(
            (sg - DEFAULT_TWIST_SG_TARGET).abs() < 0.02,
            "expected Sg ~{DEFAULT_TWIST_SG_TARGET}, got {sg}"
        );
    }

    #[test]
    fn test_default_twist_degenerate_inputs_fall_back() {
        assert_eq!(default_twist_inches(0.0, 0.011, 800.0), 12.0);
        assert_eq!(default_twist_inches(0.00782, 0.0, 800.0), 12.0);
        assert_eq!(default_twist_inches(0.00782, 0.011, 0.0), 12.0);
        assert_eq!(default_twist_inches(f64::NAN, 0.011, 800.0), 12.0);
    }

    #[test]
    fn test_resolve_twist_preserves_explicit_or_uses_miller_default() {
        let diameter_m = 0.224 * IN_TO_M;
        let mass_kg = 77.0 * GR_TO_KG;
        let velocity_mps = 2750.0 * 0.3048;
        let expected_default = default_twist_inches(diameter_m, mass_kg, velocity_mps);

        assert_eq!(
            resolve_twist_inches(Some(9.5), diameter_m, mass_kg, velocity_mps).to_bits(),
            9.5_f64.to_bits()
        );
        assert_eq!(
            resolve_twist_inches(None, diameter_m, mass_kg, velocity_mps).to_bits(),
            expected_default.to_bits()
        );
        assert_ne!(expected_default.to_bits(), 12.0_f64.to_bits());

        let metric_default = resolve_twist_inches(None, 5.6896 * 0.001, 4.98951607 * 0.001, 838.2);
        assert!((metric_default - expected_default).abs() < 1e-12);
    }

    #[test]
    fn test_heavier_bullet_needs_faster_twist() {
        // Same caliber + velocity: the heavier (longer) bullet must get a faster (smaller) twist.
        let light = twist_in(0.224, 55.0, 2900.0);
        let heavy = twist_in(0.224, 77.0, 2900.0);
        assert!(
            heavy < light,
            "77gr twist {heavy} should be faster than 55gr {light}"
        );
    }

    #[test]
    fn test_print_reference_estimates() {
        // Diagnostic dump for the MBA-1135 report: `cargo test print_reference_estimates -- --nocapture`.
        println!("\n=== MBA-1135 estimate_bullet_length_m ===");
        for (d, m) in [
            (0.308, 175.0),
            (0.224, 77.0),
            (0.338, 300.0),
            (0.224, 55.0),
            (0.510, 750.0),
            (0.264, 140.0),
        ] {
            let l = len_in(d, m);
            println!(".{d}/{m}gr -> {l:.4}\" (L/d {:.3})", l / d);
        }
        println!("\n=== MBA-1135 default_twist_inches (SG=1.5 vs 2.0) ===");
        for (d, m, v) in [
            (0.308, 175.0, 2600.0),
            (0.224, 55.0, 3240.0),
            (0.224, 77.0, 2750.0),
            (0.264, 140.0, 2700.0),
        ] {
            // Reconstruct both targets by scaling: t_cal ~ 1/sqrt(Sg) so twist(1.5)=twist(2.0)*sqrt(2.0/1.5).
            let t20 = twist_in(d, m, v);
            let t15 = t20 * (DEFAULT_TWIST_SG_TARGET / 1.5_f64).sqrt();
            println!(".{d}/{m}gr @ {v}fps -> SG1.5: 1:{t15:.2}\"  SG2.0: 1:{t20:.2}\"");
        }
        println!();
    }

    /// Miller (2005) and Courtney & Miller (2012): a subsonic launch keeps the velocity
    /// factor's 1120 ft/s value. Through 0.53.0 a 155 gr .308 (1.2 in, 1:13) read Sg 1.01 at
    /// 1000 ft/s and 0.97 at 900 ft/s against 1.04 at 1120 ft/s.
    #[test]
    fn a_subsonic_launch_holds_the_1120_fps_velocity_factor() {
        let sg_at = |fps: f64| {
            let inputs = BallisticInputs {
                muzzle_velocity: fps / crate::constants::MPS_TO_FPS,
                bullet_mass: 155.0 * GR_TO_KG,
                bullet_diameter: 0.308 * IN_TO_M,
                bullet_length: 1.2 * IN_TO_M,
                twist_rate: 13.0,
                ..Default::default()
            };
            compute_stability_coefficient(&inputs, (0.0, 15.0, 1013.25, 1.0))
        };
        let floor = sg_at(MILLER_SUBSONIC_FLOOR_FPS);
        assert_eq!((floor * 100.0).round() / 100.0, 1.04);
        for fps in [1119.9, 1000.0, 900.0, 600.0] {
            let sg = sg_at(fps);
            assert!(
                (sg - floor).abs() <= floor * 1e-12,
                "{fps} fps: {sg} vs {floor}"
            );
        }
        // Supersonic launches keep the cube root, unchanged.
        assert!((sg_at(2800.0) / sg_at(1400.0) - 2.0_f64.cbrt()).abs() < 1e-12);
        assert!(sg_at(1125.0) > floor);
        // The factor itself: no launch (zero, negative, NaN) goes through the cube root as before.
        assert_eq!(miller_velocity_factor_fps(0.0), 0.0);
        assert!(miller_velocity_factor_fps(-500.0).is_nan());
        assert!(miller_velocity_factor_fps(f64::NAN).is_nan());
        assert_eq!(
            miller_velocity_factor_fps(1500.0).to_bits(),
            (1500.0_f64 / 2800.0).powf(1.0 / 3.0).to_bits()
        );
    }

    /// The twist recommendation reads the same factor: a subsonic load is recommended the twist
    /// it gets at 1120 ft/s (300 BLK 220 gr at 1000 ft/s: 1:7.8, 1:7.7 through 0.53.0).
    #[test]
    fn a_subsonic_twist_recommendation_holds_the_1120_fps_factor() {
        let at_floor = twist_in(0.308, 220.0, MILLER_SUBSONIC_FLOOR_FPS);
        for fps in [1000.0, 900.0] {
            assert!(
                (twist_in(0.308, 220.0, fps) - at_floor).abs() < 1e-12,
                "{fps} fps"
            );
        }
        assert!((at_floor - 7.82).abs() < 0.005, "{at_floor}");
        // Faster supersonic launches stabilize more, so they are recommended a slower twist.
        assert!(twist_in(0.308, 220.0, 1200.0) > at_floor);
    }

    fn tipped_sg(tip_in: f64) -> f64 {
        let inputs = BallisticInputs {
            muzzle_velocity: 2650.0 / crate::constants::MPS_TO_FPS,
            bullet_mass: 178.0 * GR_TO_KG,
            bullet_diameter: 0.308 * IN_TO_M,
            bullet_length: 1.40 * IN_TO_M,
            plastic_tip_length: tip_in * IN_TO_M,
            twist_rate: 10.0,
            ..Default::default()
        };
        compute_stability_coefficient(&inputs, (0.0, 15.0, 1013.25, 1.0))
    }

    /// Courtney & Miller (2012): the inertia term of a plastic-tipped bullet reads the metal
    /// length. A 178 gr .308, 1.40 in with a 0.12 in tip, at 2650 ft/s in a 1:10 twist reads
    /// Sg 1.73 as an all-metal bullet and 2.05 with its tip, a factor (1 + L^2) / (1 + L_m^2).
    #[test]
    fn a_plastic_tip_takes_the_metal_length_for_the_inertia_term() {
        let untipped = tipped_sg(0.0);
        let tipped = tipped_sg(0.12);
        let (l, lm) = (1.40 / 0.308, 1.28 / 0.308);
        let factor = (1.0 + l * l) / (1.0 + lm * lm);
        assert!(
            (tipped / untipped - factor).abs() < 1e-12,
            "{tipped} / {untipped}"
        );
        assert_eq!((untipped * 100.0).round() / 100.0, 1.73);
        assert_eq!((tipped * 100.0).round() / 100.0, 2.05);
        // The same factor as the advanced module's published helper, which moves that module's
        // hunting boat-tail Sg for this bullet from 1.59 to 1.89.
        let published = crate::stability_advanced::apply_courtney_miller_plastic_tip_correction(
            untipped, 0.308, 1.40, 0.12,
        );
        assert!((tipped - published).abs() < 1e-12);
        // A refused tip corrects nothing here; the solvers and front ends refuse it first.
        for refused in [-0.01, 1.40, 1.5, f64::NAN, f64::INFINITY] {
            assert_eq!(
                tipped_sg(refused).to_bits(),
                untipped.to_bits(),
                "{refused}"
            );
        }
    }

    #[test]
    fn a_plastic_tip_must_be_at_least_zero_and_shorter_than_the_bullet() {
        assert_eq!(plastic_tip_length_refusal(0.0, 0.0), None);
        assert_eq!(plastic_tip_length_refusal(0.0, 0.035), None);
        assert_eq!(plastic_tip_length_refusal(0.003, 0.035), None);
        assert!(plastic_tip_length_refusal(-0.001, 0.035)
            .unwrap()
            .contains("must not be negative"));
        assert!(plastic_tip_length_refusal(f64::NAN, 0.035)
            .unwrap()
            .contains("finite"));
        assert!(plastic_tip_length_refusal(0.035, 0.035)
            .unwrap()
            .contains("shorter than the bullet"));
        assert!(plastic_tip_length_refusal(0.04, 0.035)
            .unwrap()
            .contains("shorter than the bullet"));
        assert!(plastic_tip_length_refusal(0.003, 0.0)
            .unwrap()
            .contains("whole length"));
        assert!(plastic_tip_length_refusal(0.003, f64::NAN)
            .unwrap()
            .contains("whole length"));
    }

    #[test]
    fn a_bullet_length_must_be_finite_and_greater_than_zero() {
        assert_eq!(bullet_length_refusal(0.035), None);
        assert_eq!(bullet_length_refusal(1e-6), None);
        for (length, reason) in [
            (0.0, "the bullet length must be greater than 0"),
            (-0.0, "the bullet length must be greater than 0"),
            (-0.035, "the bullet length must not be negative"),
            (f64::NAN, "the bullet length must be a finite number"),
            (f64::INFINITY, "the bullet length must be a finite number"),
            (
                f64::NEG_INFINITY,
                "the bullet length must be a finite number",
            ),
        ] {
            assert_eq!(bullet_length_refusal(length), Some(reason), "{length}");
        }
    }

    #[test]
    fn test_compute_spin_drift_scaling() {
        let stability = 2.0;
        let twist_rate = 10.0;

        // Test time scaling
        let drift_1s = compute_spin_drift(1.0, stability, twist_rate, true);
        let drift_2s = compute_spin_drift(2.0, stability, twist_rate, true);

        // Drift should increase with time (non-linearly due to 1.83 exponent)
        assert!(drift_2s > drift_1s);

        // Test stability scaling
        let drift_low_stability = compute_spin_drift(1.5, 1.0, twist_rate, true);
        let drift_high_stability = compute_spin_drift(1.5, 3.0, twist_rate, true);

        // Higher stability should produce more drift
        assert!(drift_high_stability > drift_low_stability);
    }
}
