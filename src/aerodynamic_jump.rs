use crate::constants::AIR_DENSITY_SEA_LEVEL;

/// Components of aerodynamic jump calculation
#[derive(Debug, Clone, Copy)]
pub struct AerodynamicJumpComponents {
    pub vertical_jump_moa: f64,    // Vertical displacement in MOA at 100 yards
    pub horizontal_jump_moa: f64,  // Horizontal displacement in MOA at 100 yards
    pub jump_angle_rad: f64,       // Total angular displacement in radians
    pub magnus_component_moa: f64, // Magnus effect contribution
    pub yaw_component_moa: f64,    // Initial yaw contribution
    pub stabilization_factor: f64, // How quickly projectile stabilizes (0-1)
}

/// Bryan Litz's crosswind aerodynamic-jump estimator ("Applied Ballistics").
///
/// Linear regression for the VERTICAL jump a crosswind imparts to a
/// spin-stabilized bullet, in MOA per mph of crosswind:
///
/// ```text
///   Y = 0.01*Sg - 0.0024*L + 0.032        [MOA per mph]
/// ```
///
/// where `sg` is the gyroscopic (Miller) stability factor and `length_calibers`
/// is the bullet length in calibers. The returned value is the SIGNED vertical
/// jump in MOA for the supplied crosswind and twist hand: per Litz a right-twist
/// bullet jumps UP for a crosswind from the right and DOWN for one from the left,
/// so `crosswind_from_right_mph` is positive for a wind coming from the right.
///
/// This is a regression valid mainly near `Sg ~ 1.75`; accuracy degrades for
/// bullets well outside the fitted data set. See MBA-959.
pub fn litz_crosswind_jump_moa(
    sg: f64,
    length_calibers: f64,
    crosswind_from_right_mph: f64,
    is_right_twist: bool,
) -> f64 {
    let y_per_mph = 0.01 * sg - 0.0024 * length_calibers + 0.032;
    let hand = if is_right_twist { 1.0 } else { -1.0 };
    hand * y_per_mph * crosswind_from_right_mph
}

/// The aerodynamic jump the solvers fly, as components: the Litz estimator
/// ([`litz_crosswind_jump_moa`]) for Miller Sg `sg`, a bullet `length_calibers` long and a
/// crosswind from the right of `crosswind_from_right_mph`. `None` when the jump is not finite.
///
/// The estimator is a vertical jump only, so `horizontal_jump_moa`, `magnus_component_moa` and
/// `yaw_component_moa` are 0; `jump_angle_rad` is the vertical jump's size in radians and
/// `stabilization_factor` is `Sg / 1.5` clamped to `[0, 1]`. `TrajectorySolver` applies exactly
/// these components; the fast path applies the same vertical jump.
pub(crate) fn litz_jump_components(
    sg: f64,
    length_calibers: f64,
    crosswind_from_right_mph: f64,
    is_right_twist: bool,
) -> Option<AerodynamicJumpComponents> {
    let vertical_jump_moa = litz_crosswind_jump_moa(
        sg,
        length_calibers,
        crosswind_from_right_mph,
        is_right_twist,
    );
    if !vertical_jump_moa.is_finite() {
        return None;
    }
    Some(AerodynamicJumpComponents {
        vertical_jump_moa,
        // Aerodynamic jump is a vertical effect; the Litz estimator has no horizontal term.
        horizontal_jump_moa: 0.0,
        jump_angle_rad: vertical_jump_moa.abs() / MOA_PER_RADIAN,
        magnus_component_moa: 0.0,
        yaw_component_moa: 0.0,
        stabilization_factor: (sg / 1.5).clamp(0.0, 1.0),
    })
}

/// Radians to MOA, the factor the solvers convert the jump with.
const MOA_PER_RADIAN: f64 = 3437.7467707849;

/// No jump: what the helpers return for inputs they cannot compute a jump from.
const NO_JUMP: AerodynamicJumpComponents = AerodynamicJumpComponents {
    vertical_jump_moa: 0.0,
    horizontal_jump_moa: 0.0,
    jump_angle_rad: 0.0,
    magnus_component_moa: 0.0,
    yaw_component_moa: 0.0,
    stabilization_factor: 0.0,
};

/// The aerodynamic jump a crosswind gives a bullet at the muzzle, as the trajectory solvers fly
/// it with `enable_aerodynamic_jump` (0.54.0): Litz's estimator ([`litz_crosswind_jump_moa`])
/// on the bullet's Miller Sg ([`crate::stability::compute_stability_coefficient`], subsonic
/// floor and plastic-tip correction included). For the same bullet, twist, velocity and air the
/// vertical jump equals what the solver adds to the launch angle.
///
/// * `crosswind_mps` - crosswind at the muzzle, m/s, positive FROM THE RIGHT. A right-hand twist
///   jumps up in a wind from the right and down in one from the left; a left-hand twist the
///   other way.
/// * `bullet_length_m` - the bullet's whole length, plastic tip included. `0.0` estimates it from
///   mass and caliber ([`crate::stability::estimate_bullet_length_m`]), the length a solve uses
///   when none is given.
/// * `plastic_tip_length_m` - the plastic tip's length, `0.0` for none. A tip needs a stated
///   `bullet_length_m`, and must be shorter than it.
/// * `twist_rate_calibers` - barrel twist in calibers per turn; `is_right_twist` its hand.
/// * `air_density_kg_m3` - the air's density. Miller's correction `rho_0 / rho` uses
///   `rho_0` = 1.225 kg/m^3, the density of the 15 °C, 1013.25 hPa air his correction is
///   referenced to, so this equals the solver's temperature-and-pressure correction for the same
///   dry air.
///
/// Returns zero components for a non-positive or non-finite velocity, caliber, mass, twist or
/// density, and for a refused plastic tip
/// ([`crate::stability::plastic_tip_length_refusal`]).
#[allow(clippy::too_many_arguments)] // Flat scalars, like the helper it extends.
pub fn calculate_aerodynamic_jump_for_bullet(
    muzzle_velocity_mps: f64,
    crosswind_mps: f64,
    caliber_m: f64,
    mass_kg: f64,
    bullet_length_m: f64,
    plastic_tip_length_m: f64,
    twist_rate_calibers: f64,
    is_right_twist: bool,
    air_density_kg_m3: f64,
) -> AerodynamicJumpComponents {
    let positive = |value: f64| value.is_finite() && value > 0.0;
    if !(positive(muzzle_velocity_mps)
        && positive(caliber_m)
        && positive(mass_kg)
        && positive(twist_rate_calibers)
        && positive(air_density_kg_m3)
        && crosswind_mps.is_finite()
        && bullet_length_m.is_finite()
        && bullet_length_m >= 0.0)
    {
        return NO_JUMP;
    }
    let length_m = if bullet_length_m > 0.0 {
        bullet_length_m
    } else {
        crate::stability::estimate_bullet_length_m(caliber_m, mass_kg)
    };
    if crate::stability::plastic_tip_length_refusal(plastic_tip_length_m, bullet_length_m).is_some()
    {
        return NO_JUMP;
    }
    let inputs = crate::InternalBallisticInputs {
        muzzle_velocity: muzzle_velocity_mps,
        bullet_mass: mass_kg,
        bullet_diameter: caliber_m,
        bullet_length: length_m,
        plastic_tip_length: plastic_tip_length_m,
        twist_rate: twist_rate_calibers * caliber_m / crate::constants::METERS_PER_INCH,
        is_twist_right: is_right_twist,
        ..Default::default()
    };
    let Some(standard_sg) = crate::stability::miller_sg_at_standard_air(&inputs) else {
        return NO_JUMP;
    };
    let sg = standard_sg * (AIR_DENSITY_SEA_LEVEL / air_density_kg_m3);
    if !(sg.is_finite() && sg > 0.0) {
        return NO_JUMP;
    }
    litz_jump_components(
        sg,
        length_m / caliber_m,
        crosswind_mps * crate::constants::MPH_PER_MPS,
        is_right_twist,
    )
    .unwrap_or(NO_JUMP)
}

/// Calculate aerodynamic jump for a spinning projectile: the solvers' model, with the bullet's
/// length estimated from its mass and caliber.
///
/// Since 0.54.0 this is [`calculate_aerodynamic_jump_for_bullet`] with
/// `bullet_length_m = 0.0` (estimated, as a solve without a length does) and no plastic tip, so
/// it gives the jump the trajectory solvers fly (Litz's estimator on the Miller Sg). Through
/// 0.53.0 it ran a self-calibrated heuristic no solver used: 0.070 MOA for a .308 175 gr at
/// 2650 fps, 1:10, in a 10 mph crosswind, where the solver flies 0.465 MOA (4.87 in at 1000 yd)
/// for its stated 1.24 in, and almost no change with twist (0.072 MOA at 1:8, 0.068 at 1:14).
/// It now gives 0.477 MOA there, for the 1.222 in it estimates (0.618 at 1:8, 0.353 at 1:14).
/// Give the bullet's length through [`calculate_aerodynamic_jump_for_bullet`] to match a solve
/// that states it.
///
/// Three arguments no longer change the result, kept so the signature does not break:
/// `spin_rate_rad_s` (the twist and velocity set the spin), `barrel_length_m` and
/// `initial_yaw_rad` (Litz's estimator is a crosswind regression with neither term; a solve
/// models tip-off yaw separately). `crosswind_mps` is positive from the right.
#[allow(clippy::too_many_arguments)] // Public compatibility API; callers already supply scalars.
pub fn calculate_aerodynamic_jump(
    muzzle_velocity_mps: f64,
    _spin_rate_rad_s: f64,
    crosswind_mps: f64,
    caliber_m: f64,
    mass_kg: f64,
    _barrel_length_m: f64,
    twist_rate_calibers: f64,
    is_right_twist: bool,
    _initial_yaw_rad: f64,
    air_density_kg_m3: f64,
) -> AerodynamicJumpComponents {
    calculate_aerodynamic_jump_for_bullet(
        muzzle_velocity_mps,
        crosswind_mps,
        caliber_m,
        mass_kg,
        0.0,
        0.0,
        twist_rate_calibers,
        is_right_twist,
        air_density_kg_m3,
    )
}

/// Calculate sight corrections needed to compensate for aerodynamic jump
///
/// Aerodynamic jump is an angular muzzle departure, so its equal-and-opposite
/// sight correction is independent of zero range and sight height. Those
/// parameters remain in the public signature for backward compatibility.
pub fn calculate_sight_correction_for_jump(
    jump_components: &AerodynamicJumpComponents,
    zero_range_m: f64,
    _sight_height_m: f64,
) -> (f64, f64) {
    // Preserve the public helper's established invalid-range behavior.
    if !zero_range_m.is_finite() || zero_range_m <= 0.0 {
        return (0.0, 0.0);
    }

    (
        -jump_components.vertical_jump_moa,
        -jump_components.horizontal_jump_moa,
    )
}

/// Calculate sensitivity to crosswind for aerodynamic jump (MOA per mph): the size of the jump
/// the solvers fly for 1 mph of crosswind, with the bullet's length estimated from its mass and
/// caliber, in sea-level standard air (1.225 kg/m^3).
///
/// Since 0.54.0 this is [`calculate_crosswind_jump_sensitivity_for_bullet`] with an estimated
/// length, no plastic tip and that air; through 0.53.0 it ran the heuristic
/// [`calculate_aerodynamic_jump`] used to: 0.0069 MOA per mph for a .308 175 gr at 2650 fps,
/// 1:10, where it now gives 0.0477 (0.0465 for a stated 1.24 in, the solver's).
/// `spin_rate_rad_s` no longer changes the result.
pub fn calculate_crosswind_jump_sensitivity(
    muzzle_velocity_mps: f64,
    _spin_rate_rad_s: f64,
    caliber_m: f64,
    mass_kg: f64,
    twist_rate_calibers: f64,
    is_right_twist: bool,
) -> f64 {
    calculate_crosswind_jump_sensitivity_for_bullet(
        muzzle_velocity_mps,
        caliber_m,
        mass_kg,
        0.0,
        0.0,
        twist_rate_calibers,
        is_right_twist,
        AIR_DENSITY_SEA_LEVEL,
    )
}

/// The size of the aerodynamic jump per mph of crosswind (MOA per mph) the solvers fly for this
/// bullet: [`calculate_aerodynamic_jump_for_bullet`] at 1 mph, as a magnitude. Its direction is
/// up for a right-hand twist in a wind from the right (see that function), unless Litz's
/// regression turns negative for a long, marginally stable bullet. Arguments as there.
#[allow(clippy::too_many_arguments)] // Flat scalars, like the helper it extends.
pub fn calculate_crosswind_jump_sensitivity_for_bullet(
    muzzle_velocity_mps: f64,
    caliber_m: f64,
    mass_kg: f64,
    bullet_length_m: f64,
    plastic_tip_length_m: f64,
    twist_rate_calibers: f64,
    is_right_twist: bool,
    air_density_kg_m3: f64,
) -> f64 {
    calculate_aerodynamic_jump_for_bullet(
        muzzle_velocity_mps,
        crate::constants::MPS_PER_MPH,
        caliber_m,
        mass_kg,
        bullet_length_m,
        plastic_tip_length_m,
        twist_rate_calibers,
        is_right_twist,
        air_density_kg_m3,
    )
    .vertical_jump_moa
    .abs()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_aerodynamic_jump_zero_conditions() {
        // Test with no crosswind
        let jump = calculate_aerodynamic_jump(
            800.0,   // velocity
            1000.0,  // spin rate
            0.0,     // no crosswind
            0.00762, // .30 cal
            0.01134, // 175gr
            0.6,     // barrel length
            32.47,   // twist rate in calibers
            true,    // right twist
            0.0,     // no initial yaw
            1.225,   // air density
        );

        assert_eq!(jump.vertical_jump_moa, 0.0);
        assert!(jump.horizontal_jump_moa.abs() < 0.001);
    }

    #[test]
    fn test_aerodynamic_jump_with_crosswind() {
        // Test with 10 mph right crosswind
        let jump = calculate_aerodynamic_jump(
            800.0,   // velocity
            17593.0, // spin rate for 1:10 twist
            4.4704,  // 10 mph crosswind
            0.00782, // .308 cal
            0.01134, // 175gr
            0.6096,  // 24" barrel
            32.47,   // twist rate in calibers
            true,    // right twist
            0.0,     // no initial yaw
            1.225,   // air density
        );

        // Right twist + right wind should give positive (upward) jump
        assert!(jump.vertical_jump_moa > 0.0);
        // Just check that we have some stabilization
        assert!(jump.stabilization_factor > 0.0);
    }

    #[test]
    fn stabilization_factor_distinguishes_stable_and_marginal_twists() {
        let calculate = |spin_rate_rad_s, twist_rate_calibers| {
            calculate_aerodynamic_jump(
                800.0,
                spin_rate_rad_s,
                4.4704,
                0.00782,
                0.01134,
                0.6096,
                twist_rate_calibers,
                true,
                0.0,
                1.225,
            )
        };

        let stable = calculate(17_593.0, 32.47); // 1:10 twist
        let marginal_twist_calibers = 14.0 / (0.00782 / 0.0254);
        let marginal = calculate(14_135.0, marginal_twist_calibers); // 1:14 twist

        assert!(
            stable.stabilization_factor > marginal.stabilization_factor,
            "stability diagnostic saturated: stable={}, marginal={}",
            stable.stabilization_factor,
            marginal.stabilization_factor
        );

        // The factor is the solver's: the engine's Miller Sg (velocity factor included) / 1.5.
        let caliber_m = 0.00782;
        let mass_kg = 0.01134;
        let inputs = crate::InternalBallisticInputs {
            muzzle_velocity: 800.0,
            bullet_mass: mass_kg,
            bullet_diameter: caliber_m,
            bullet_length: crate::stability::estimate_bullet_length_m(caliber_m, mass_kg),
            twist_rate: marginal_twist_calibers * caliber_m / 0.0254,
            ..Default::default()
        };
        let expected_sg =
            crate::stability::compute_stability_coefficient(&inputs, (0.0, 15.0, 1013.25, 0.0));
        let expected_factor = (expected_sg / 1.5).clamp(0.0, 1.0);
        assert!((marginal.stabilization_factor - expected_factor).abs() < 1e-12);
    }

    /// The public helpers run the solvers' model since 0.54.0: Litz's estimator on the engine's
    /// Miller Sg. Through 0.53.0 they ran a heuristic that gave 0.070 MOA here (0.072 at 1:8,
    /// 0.068 at 1:14) where the solver flies 0.465 MOA.
    #[test]
    fn the_helpers_give_the_litz_jump_on_the_engine_sg() {
        let mv = 2650.0 * 0.3048;
        let caliber_m = 0.308 * 0.0254;
        let mass_kg = 175.0 * crate::constants::GRAINS_TO_KG;
        let length_m = 1.24 * 0.0254;
        let jump = |twist_in: f64| {
            calculate_aerodynamic_jump_for_bullet(
                mv,
                4.4704, // 10 mph from the right
                caliber_m,
                mass_kg,
                length_m,
                0.0,
                twist_in / 0.308,
                true,
                1.225,
            )
        };
        for (twist_in, expected_moa) in [(8.0, 0.600814), (10.0, 0.464936), (14.0, 0.346621)] {
            let inputs = crate::InternalBallisticInputs {
                muzzle_velocity: mv,
                bullet_mass: mass_kg,
                bullet_diameter: caliber_m,
                bullet_length: length_m,
                twist_rate: twist_in,
                ..Default::default()
            };
            let sg =
                crate::stability::compute_stability_coefficient(&inputs, (0.0, 15.0, 1013.25, 0.0));
            let litz = litz_crosswind_jump_moa(sg, length_m / caliber_m, 10.0, true);
            let got = jump(twist_in);
            assert!(
                (got.vertical_jump_moa - litz).abs() < 1e-12,
                "1:{twist_in}: {} vs Litz {litz}",
                got.vertical_jump_moa
            );
            assert!(
                (got.vertical_jump_moa - expected_moa).abs() < 5e-7,
                "1:{twist_in}"
            );
            assert_eq!(got.horizontal_jump_moa, 0.0);
            assert!((got.stabilization_factor - (sg / 1.5).clamp(0.0, 1.0)).abs() < 1e-12);
        }
        // The legacy signature estimates the length and ignores spin, barrel and initial yaw.
        let legacy = calculate_aerodynamic_jump(
            mv,
            1.0,
            4.4704,
            caliber_m,
            mass_kg,
            0.3,
            10.0 / 0.308,
            true,
            0.05,
            1.225,
        );
        let estimated = calculate_aerodynamic_jump_for_bullet(
            mv,
            4.4704,
            caliber_m,
            mass_kg,
            crate::stability::estimate_bullet_length_m(caliber_m, mass_kg),
            0.0,
            10.0 / 0.308,
            true,
            1.225,
        );
        assert_eq!(
            legacy.vertical_jump_moa.to_bits(),
            estimated.vertical_jump_moa.to_bits()
        );
        // Thinner air raises Sg by rho_0 / rho, exactly as the solver's T/P correction does.
        let thin = calculate_aerodynamic_jump_for_bullet(
            mv,
            4.4704,
            caliber_m,
            mass_kg,
            length_m,
            0.0,
            10.0 / 0.308,
            true,
            1.0,
        );
        assert!(thin.vertical_jump_moa > jump(10.0).vertical_jump_moa);
    }

    #[test]
    fn the_sensitivity_is_the_jump_for_one_mph() {
        let (mv, caliber_m, mass_kg, length_m) = (807.72, 0.00782, 0.01134, 0.0315);
        let per_mph = calculate_crosswind_jump_sensitivity_for_bullet(
            mv, caliber_m, mass_kg, length_m, 0.0, 32.47, true, 1.225,
        );
        let ten = calculate_aerodynamic_jump_for_bullet(
            mv, 4.4704, caliber_m, mass_kg, length_m, 0.0, 32.47, true, 1.225,
        );
        assert!((10.0 * per_mph - ten.vertical_jump_moa).abs() < 1e-12);
        let legacy = calculate_crosswind_jump_sensitivity(mv, 0.0, caliber_m, mass_kg, 32.47, true);
        let estimated = calculate_crosswind_jump_sensitivity_for_bullet(
            mv, caliber_m, mass_kg, 0.0, 0.0, 32.47, true, 1.225,
        );
        assert_eq!(legacy.to_bits(), estimated.to_bits());
    }

    #[test]
    fn a_plastic_tip_raises_the_jump_and_a_refused_one_gives_none() {
        let jump = |tip_m: f64| {
            calculate_aerodynamic_jump_for_bullet(
                807.72,
                4.4704,
                0.00782,
                0.01153,
                1.40 * 0.0254,
                tip_m,
                10.0 / 0.308,
                true,
                1.225,
            )
            .vertical_jump_moa
        };
        let untipped = jump(0.0);
        let tipped = jump(0.12 * 0.0254);
        // Sg rises by (1 + L^2) / (1 + L_m^2) = 1.1857, and Litz's jump with it.
        assert!(tipped > untipped, "{tipped} <= {untipped}");
        for refused in [-0.001, 1.40 * 0.0254, 2.0 * 0.0254, f64::NAN] {
            assert_eq!(jump(refused), 0.0, "tip {refused}");
        }
        // A tip needs a stated length.
        let estimated_with_tip = calculate_aerodynamic_jump_for_bullet(
            807.72,
            4.4704,
            0.00782,
            0.01153,
            0.0,
            0.003,
            10.0 / 0.308,
            true,
            1.225,
        );
        assert_eq!(estimated_with_tip.vertical_jump_moa, 0.0);
    }

    #[test]
    fn test_opposite_twist_direction() {
        let crosswind = 4.4704; // 10 mph

        // Right twist
        let jump_right = calculate_aerodynamic_jump(
            800.0, 17593.0, crosswind, 0.00782, 0.01134, 0.6096, 32.47, true, 0.0, 1.225,
        );

        // Left twist
        let jump_left = calculate_aerodynamic_jump(
            800.0, 17593.0, crosswind, 0.00782, 0.01134, 0.6096, 32.47, false, 0.0, 1.225,
        );

        // Opposite twist should give opposite vertical jump
        assert!((jump_right.vertical_jump_moa + jump_left.vertical_jump_moa).abs() < 0.001);
    }

    #[test]
    fn sight_correction_is_the_equal_and_opposite_jump_angle() {
        let jump = AerodynamicJumpComponents {
            vertical_jump_moa: 0.5,
            horizontal_jump_moa: 0.1,
            jump_angle_rad: 0.0001,
            magnus_component_moa: 0.4,
            yaw_component_moa: 0.1,
            stabilization_factor: 0.9,
        };

        for (zero_range_m, sight_height_m) in [
            (22.86, 0.0),  // 25 yards
            (91.44, 0.05), // 100 yards, 2-inch sight height
            (274.32, 0.1), // 300 yards, tall sight
        ] {
            let (vertical, horizontal) =
                calculate_sight_correction_for_jump(&jump, zero_range_m, sight_height_m);

            assert!(
                (vertical + 0.5).abs() < 1e-12,
                "vertical correction changed with range/height: range={zero_range_m}, height={sight_height_m}, correction={vertical}"
            );
            assert!(
                (horizontal + 0.1).abs() < 1e-12,
                "horizontal correction changed with range/height: range={zero_range_m}, height={sight_height_m}, correction={horizontal}"
            );
        }
    }

    #[test]
    fn sight_correction_rejects_invalid_zero_ranges() {
        let jump = AerodynamicJumpComponents {
            vertical_jump_moa: 0.5,
            horizontal_jump_moa: 0.1,
            jump_angle_rad: 0.0001,
            magnus_component_moa: 0.4,
            yaw_component_moa: 0.1,
            stabilization_factor: 0.9,
        };

        for zero_range_m in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                calculate_sight_correction_for_jump(&jump, zero_range_m, 0.05),
                (0.0, 0.0),
                "invalid zero range must be rejected: {zero_range_m}"
            );
        }
    }

    #[test]
    fn test_crosswind_sensitivity() {
        let sensitivity = calculate_crosswind_jump_sensitivity(
            800.0,   // velocity
            17593.0, // spin rate
            0.00782, // caliber
            0.01134, // mass
            32.47,   // twist rate
            true,    // right twist
        );

        // Should be positive and reasonable (typically 0.01-0.1 MOA/mph)
        assert!(sensitivity > 0.0);
        assert!(sensitivity < 0.5);
    }

    // ---- Litz crosswind aerodynamic-jump estimator (the canonical solver model) ----

    #[test]
    fn litz_matches_the_published_formula() {
        // Y = 0.01*Sg - 0.0024*L + 0.032 [MOA/mph], scaled by crosswind and twist hand.
        // Sg = 1.75, L = 4.0 -> 0.0175 - 0.0096 + 0.032 = 0.0399 MOA/mph.
        let per_mph = 0.01 * 1.75 - 0.0024 * 4.0 + 0.032;
        let got = litz_crosswind_jump_moa(1.75, 4.0, 10.0, true);
        assert!(
            (got - per_mph * 10.0).abs() < 1e-12,
            "got {got}, expected {}",
            per_mph * 10.0
        );
        // Sanity: a few tenths of an MOA at 10 mph.
        assert!((got - 0.399).abs() < 1e-3);
    }

    #[test]
    fn litz_is_linear_in_crosswind() {
        let one = litz_crosswind_jump_moa(1.8, 3.5, 1.0, true);
        let ten = litz_crosswind_jump_moa(1.8, 3.5, 10.0, true);
        assert!((ten - 10.0 * one).abs() < 1e-12);
        assert_eq!(litz_crosswind_jump_moa(1.8, 3.5, 0.0, true), 0.0);
    }

    #[test]
    fn litz_sign_flips_with_wind_side_and_twist() {
        // Wind from the right + right twist -> up (positive).
        let base = litz_crosswind_jump_moa(1.9, 4.0, 12.0, true);
        assert!(base > 0.0);
        // Reversing the wind side flips the sign, same magnitude.
        assert!((litz_crosswind_jump_moa(1.9, 4.0, -12.0, true) + base).abs() < 1e-12);
        // Flipping the twist hand flips the sign.
        assert!((litz_crosswind_jump_moa(1.9, 4.0, 12.0, false) + base).abs() < 1e-12);
    }

    #[test]
    fn litz_regression_can_go_negative_outside_its_fitted_range() {
        // The estimator is a faithful linear fit (not clamped): a very long, marginally
        // stable bullet drives 0.01*Sg - 0.0024*L + 0.032 below zero, reversing the jump.
        // This is the extrapolation regime — see MBA-959.
        let per_mph = 0.01 * 1.0 - 0.0024 * 20.0 + 0.032; // = -0.006
        assert!(per_mph < 0.0);
        let got = litz_crosswind_jump_moa(1.0, 20.0, 10.0, true);
        assert!((got - per_mph * 10.0).abs() < 1e-12);
        assert!(got < 0.0);
    }
}
