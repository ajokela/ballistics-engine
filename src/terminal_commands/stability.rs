//! `stability`: the Miller gyroscopic stability factor of a bullet at a twist, and the slowest
//! twists that keep it at Sg 1.5 and 1.0, for the installed CLI and the browser terminal alike.
//!
//! Moved here from the CLI binary unchanged, so both surfaces print the same bytes.

use super::boxes::SummaryBox;
use super::{CommandFormat, UnitConverter};
use crate::atmosphere::{
    resolve_station_conditions_with_presence, PressureReferenceMode, StationAtmospherePresence,
};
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
    /// The station temperature, °F / °C.
    pub temperature: f64,
    /// The station pressure, inHg / hPa (a QNH already reduced).
    pub pressure: f64,
    /// The station altitude, feet / metres.
    pub altitude: f64,
    /// Which of `temperature` and `pressure` were readings (typed, or stored in a profile).
    /// The Miller correction uses the air every solve flies by the presence rule
    /// ([`resolve_station_conditions_with_presence`]): a reading as given, an omitted one the
    /// ICAO standard value at `altitude`. Up to 0.52.0 an omitted one was the sea-level default
    /// at any altitude, so `--altitude` alone moved nothing (0.53.0).
    pub presence: StationAtmospherePresence,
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
        presence,
    } = request;
    // Convert to metric (SI) for the stability calculation
    let mass_kg = UnitConverter::mass_to_metric(mass, units);
    let diameter_m = UnitConverter::diameter_to_metric(diameter, units);
    let length_m = UnitConverter::sight_height_to_metric(length, units); // inches/mm to meters
    let velocity_m = UnitConverter::velocity_to_metric(velocity, units);
    let altitude_m = UnitConverter::altitude_to_metric(altitude, units);
    // The air `trajectory` flies at this station: a reading as given, an omitted one the ICAO
    // standard value at the altitude.
    let (temperature_c, pressure_hpa) = resolve_station_conditions_with_presence(
        UnitConverter::temperature_to_metric(temperature, units),
        UnitConverter::pressure_to_metric(pressure, units),
        altitude_m,
        PressureReferenceMode::Absolute,
        presence,
    );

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
            // Every value ends two columns inside the right border.
            let mut summary = SummaryBox::new(40);
            summary
                .line("         Stability Analysis")
                .rule()
                .line(format!(" Stability Factor (Sg):  {:>13.2}", sg))
                .line(format!(" Status:              {:>16}", status))
                .line(format!(" Twist Rate:          {:>16}", twist_display))
                .line(format!(" Min Twist (Sg=1.5):  {:>16}", min15_display))
                .line(format!(" Min Twist (Sg=1.0):  {:>16}", min10_display))
                .line(format!(
                    " Bullet Length:     {:>14.3}{:>4}",
                    length, len_unit
                ))
                .line(format!(
                    " Muzzle Velocity:     {:>12.0} {:<3}",
                    velocity, vel_unit
                ));
            out.push_str(&summary.render());
        }
    }

    Ok(out)
}
