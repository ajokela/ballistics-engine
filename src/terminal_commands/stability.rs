//! `stability`: the Miller gyroscopic stability factor of a bullet at a twist, and the slowest
//! twists that keep it at Sg 1.5 and 1.0, for the installed CLI and the browser terminal alike.
//!
//! Moved here from the CLI binary unchanged, so both surfaces print the same bytes.

use super::{CommandFormat, UnitConverter};
use crate::cli_api::UnitSystem;
use crate::BallisticInputs;
use std::error::Error;
use std::fmt::Write as _;

/// Everything `stability` computes and prints, resolved, in the run's display units.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StabilityRequest {
    /// Bullet mass, grains / grams.
    pub mass: f64,
    /// Bullet diameter, inches / mm.
    pub diameter: f64,
    /// Bullet length, inches / mm.
    pub length: f64,
    /// Barrel twist, inches / mm per turn.
    pub twist_rate: f64,
    /// Muzzle velocity, fps / m/s.
    pub velocity: f64,
    /// The station temperature the Miller correction uses, °F / °C.
    pub temperature: f64,
    /// The station pressure the Miller correction uses, inHg / hPa (a QNH already reduced).
    pub pressure: f64,
    /// The station altitude, feet / metres.
    pub altitude: f64,
}

/// `stability`: the Miller stability factor at the request's twist, its status (fully stable
/// at Sg 1.5 or more, marginally from 1.0, else unstable) and the slowest twists for Sg 1.5
/// and 1.0, in `format`. Returns the CLI's stdout. The caller refuses the air first; the
/// Miller correction is dry.
pub fn stability(
    request: StabilityRequest,
    units: UnitSystem,
    format: CommandFormat,
) -> Result<String, Box<dyn Error>> {
    let StabilityRequest {
        mass,
        diameter,
        length,
        twist_rate,
        velocity,
        temperature,
        pressure,
        altitude,
    } = request;
    // Convert to metric (SI) for the stability calculation
    let mass_kg = UnitConverter::mass_to_metric(mass, units);
    let diameter_m = UnitConverter::diameter_to_metric(diameter, units);
    let length_m = UnitConverter::sight_height_to_metric(length, units); // inches/mm to meters
    let velocity_m = UnitConverter::velocity_to_metric(velocity, units);
    let temperature_c = UnitConverter::temperature_to_metric(temperature, units);
    let pressure_hpa = UnitConverter::pressure_to_metric(pressure, units);
    let altitude_m = UnitConverter::altitude_to_metric(altitude, units);

    // Twist rate: for imperial it's inches/turn, for metric it's mm/turn
    // compute_stability_coefficient expects twist_rate in inches/turn
    let twist_rate_inches = match units {
        UnitSystem::Imperial => twist_rate,
        UnitSystem::Metric => twist_rate / 25.4, // mm to inches
    };

    // Build BallisticInputs for the stability calculation
    let inputs = BallisticInputs {
        bullet_mass: mass_kg,
        bullet_diameter: diameter_m,
        bullet_length: length_m,
        muzzle_velocity: velocity_m,
        twist_rate: twist_rate_inches,
        ..Default::default()
    };

    let atmo_params = (altitude_m, temperature_c, pressure_hpa, 1.0);

    // Calculate stability factor
    let sg = crate::stability::compute_stability_coefficient(&inputs, atmo_params);

    let status = if sg >= 1.5 {
        "Fully Stable"
    } else if sg >= 1.0 {
        "Marginally Stable"
    } else {
        "UNSTABLE"
    };

    // Calculate minimum twist rate for Sg=1.5 and Sg=1.0 by binary search.
    // Lower twist number = faster spin = higher Sg.
    let find_twist_for_sg = |target_sg: f64| -> f64 {
        let mut low = 1.0_f64; // 1 inch/turn (extremely fast)
        let mut high = 40.0_f64; // 40 inches/turn (very slow)

        for _ in 0..100 {
            let mid = (low + high) / 2.0;
            let test_inputs = BallisticInputs {
                bullet_mass: mass_kg,
                bullet_diameter: diameter_m,
                bullet_length: length_m,
                muzzle_velocity: velocity_m,
                twist_rate: mid,
                ..Default::default()
            };
            let test_sg =
                crate::stability::compute_stability_coefficient(&test_inputs, atmo_params);
            if test_sg > target_sg {
                low = mid;
            } else {
                high = mid;
            }
            if (test_sg - target_sg).abs() < 0.001 {
                break;
            }
        }
        (low + high) / 2.0
    };

    let min_twist_1_5 = find_twist_for_sg(1.5);
    let min_twist_1_0 = find_twist_for_sg(1.0);

    // min_twist_* are in INCHES (compute_stability_coefficient treats twist_rate as inches/turn);
    // convert to mm for metric so the JSON/CSV values match their labeled unit (the Table path
    // already converts). Imperial is unchanged.
    let (min15_out, min10_out) = match units {
        UnitSystem::Imperial => (min_twist_1_5, min_twist_1_0),
        UnitSystem::Metric => (min_twist_1_5 * 25.4, min_twist_1_0 * 25.4),
    };

    // Display units
    let (len_unit, vel_unit, twist_display, min15_display, min10_display) = match units {
        UnitSystem::Imperial => (
            "\"",
            "fps",
            format!("1:{:.0}\" RH", twist_rate),
            format!("1:{:.1}\"", min_twist_1_5),
            format!("1:{:.1}\"", min_twist_1_0),
        ),
        UnitSystem::Metric => (
            "mm",
            "m/s",
            format!("1:{:.0}mm RH", twist_rate),
            format!("1:{:.1}mm", min_twist_1_5 * 25.4),
            format!("1:{:.1}mm", min_twist_1_0 * 25.4),
        ),
    };

    let mut out = String::new();
    match format {
        CommandFormat::Json => {
            let json = serde_json::json!({
                "stability_factor": (sg * 100.0).round() / 100.0,
                "status": status,
                "twist_rate": twist_rate,
                "twist_rate_unit": if units == UnitSystem::Imperial { "in/turn" } else { "mm/turn" },
                "min_twist_sg_1_5": (min15_out * 100.0).round() / 100.0,
                "min_twist_sg_1_0": (min10_out * 100.0).round() / 100.0,
                "bullet_length": length,
                "bullet_diameter": diameter,
                "bullet_mass": mass,
                "muzzle_velocity": velocity,
                "units": if units == UnitSystem::Imperial { "imperial" } else { "metric" },
            });
            writeln!(out, "{}", serde_json::to_string_pretty(&json)?)?;
        }
        CommandFormat::Csv => {
            writeln!(
                out,
                "sg,status,twist_rate,min_twist_sg1.5,min_twist_sg1.0,length,velocity"
            )?;
            writeln!(
                out,
                "{:.2},{},{:.1},{:.1},{:.1},{:.3},{:.0}",
                sg, status, twist_rate, min15_out, min10_out, length, velocity
            )?;
        }
        CommandFormat::Table | CommandFormat::Pdf => {
            writeln!(out)?;
            writeln!(out, "╔════════════════════════════════════════╗")?;
            writeln!(out, "║         Stability Analysis            ║")?;
            writeln!(out, "╠════════════════════════════════════════╣")?;
            writeln!(out, "║ Stability Factor (Sg):  {:>12.2}  ║", sg)?;
            writeln!(out, "║ Status:              {:>14}  ║", status)?;
            writeln!(out, "║ Twist Rate:          {:>14}  ║", twist_display)?;
            writeln!(out, "║ Min Twist (Sg=1.5):  {:>14}  ║", min15_display)?;
            writeln!(out, "║ Min Twist (Sg=1.0):  {:>14}  ║", min10_display)?;
            writeln!(
                out,
                "║ Bullet Length:     {:>12.3}{:>4}  ║",
                length, len_unit
            )?;
            writeln!(
                out,
                "║ Muzzle Velocity:     {:>10.0} {:<3}  ║",
                velocity, vel_unit
            )?;
            writeln!(out, "╚════════════════════════════════════════╝")?;
        }
    }

    Ok(out)
}
