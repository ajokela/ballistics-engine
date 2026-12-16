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
    /// Bullet length, inches / mm, plastic tip included.
    pub length: f64,
    /// Plastic tip length, inches / mm, part of `length`; `0.0` for none (0.54.0). A tip applies
    /// the Courtney & Miller (2012) correction; `stability` refuses a negative or non-finite
    /// one, and one not shorter than `length`.
    pub plastic_tip_length: f64,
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
///
/// Below 1120 ft/s the velocity factor holds its 1120 ft/s value (Miller 2005; Courtney &
/// Miller 2012), and a plastic tip applies the Courtney & Miller correction, which the
/// output then names; without one the output is what it always was (0.54.0).
pub fn stability(
    request: StabilityRequest,
    units: UnitSystem,
    format: CommandFormat,
) -> Result<String, Box<dyn Error>> {
    let StabilityRequest {
        mass,
        diameter,
        length,
        plastic_tip_length,
        twist_rate,
        velocity,
        temperature,
        pressure,
        altitude,
        presence,
    } = request;
    let length_unit = match units {
        UnitSystem::Imperial => "in",
        UnitSystem::Metric => "mm",
    };
    // A length no bullet has is refused, not flown as a Miller Sg of 0 or below (0.54.0).
    super::check_bullet_length(length, units, "--length")?;
    if let Some(reason) = crate::stability::plastic_tip_length_refusal(plastic_tip_length, length) {
        return Err(format!(
            "--plastic-tip-length = {plastic_tip_length} {length_unit} with --length = {length} \
             {length_unit}: {reason}"
        )
        .into());
    }
    // Convert to metric (SI) for the stability calculation
    let mass_kg = UnitConverter::mass_to_metric(mass, units);
    let diameter_m = UnitConverter::diameter_to_metric(diameter, units);
    let length_m = UnitConverter::sight_height_to_metric(length, units); // inches/mm to meters
    let plastic_tip_length_m = UnitConverter::sight_height_to_metric(plastic_tip_length, units);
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
        plastic_tip_length: plastic_tip_length_m,
        muzzle_velocity: velocity_m,
        twist_rate: twist_rate_inches,
        ..Default::default()
    };
    let tipped = plastic_tip_length != 0.0;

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

    // The slowest twist (inches per turn) that still gives each Sg.
    let find_twist_for_sg = |target_sg: f64| twist_for_sg(&inputs, atmo_params, target_sg);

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
            let mut json = serde_json::json!({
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
            if tipped {
                json["plastic_tip_length"] = serde_json::json!(plastic_tip_length);
            }
            writeln!(out, "{}", serde_json::to_string_pretty(&json)?)?;
        }
        CommandFormat::Csv => {
            let (tip_header, tip_cell) = if tipped {
                (",plastic_tip_length", format!(",{plastic_tip_length:.3}"))
            } else {
                ("", String::new())
            };
            writeln!(
                out,
                "sg,status,twist_rate,min_twist_sg1.5,min_twist_sg1.0,length,velocity{tip_header}"
            )?;
            writeln!(
                out,
                "{:.2},{},{:.1},{:.1},{:.1},{:.3},{:.0}{}",
                sg, status, twist_rate, min15_out, min10_out, length, velocity, tip_cell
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
                ));
            if tipped {
                summary.line(format!(
                    " Plastic Tip:       {:>14.3}{:>4}",
                    plastic_tip_length, len_unit
                ));
            }
            summary.line(format!(
                " Muzzle Velocity:     {:>12.0} {:<3}",
                velocity, vel_unit
            ));
            out.push_str(&summary.render());
        }
    }

    Ok(out)
}

/// The twist, in inches per turn, at which `inputs` (its own twist ignored) reaches
/// `target_sg`, searched between 1 and 40 inches per turn. Sg falls strictly as the twist slows,
/// so the bisection runs until the bracket cannot narrow in `f64`, and the answer is the point
/// where Sg crosses the target. It is monotone in every input Sg is: a faster bullet never gets
/// a faster minimum twist. A target outside the bracket returns its nearer end.
fn twist_for_sg(
    inputs: &BallisticInputs,
    atmo_params: (f64, f64, f64, f64),
    target_sg: f64,
) -> f64 {
    let mut low = 1.0_f64; // 1 inch per turn: very fast spin, high Sg
    let mut high = 40.0_f64; // 40 inches per turn: very slow spin, low Sg
    loop {
        let mid = 0.5 * (low + high);
        if mid <= low || mid >= high {
            return mid;
        }
        let trial = BallisticInputs {
            twist_rate: mid,
            ..inputs.clone()
        };
        if crate::stability::compute_stability_coefficient(&trial, atmo_params) > target_sg {
            low = mid;
        } else {
            high = mid;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bullet(velocity_mps: f64) -> BallisticInputs {
        BallisticInputs {
            bullet_mass: 175.0 * 0.000_064_798_91,
            bullet_diameter: 0.308 * 0.0254,
            bullet_length: 1.24 * 0.0254,
            muzzle_velocity: velocity_mps,
            ..Default::default()
        }
    }

    const STANDARD_AIR: (f64, f64, f64, f64) = (0.0, 15.0, 1013.25, 1.0);

    /// The answer is where Sg crosses the target, not a point near it: Sg there is the target to
    /// within the bracket's last step (the earlier search stopped at |Sg - target| < 0.001 and
    /// then returned the midpoint of a bracket it had already narrowed past that point).
    #[test]
    fn the_twist_is_where_sg_crosses_the_target() {
        for velocity in [700.0, 800.0, 900.0] {
            let inputs = bullet(velocity);
            for target in [1.0, 1.5, 2.0] {
                let twist = twist_for_sg(&inputs, STANDARD_AIR, target);
                let at = |t: f64| {
                    crate::stability::compute_stability_coefficient(
                        &BallisticInputs {
                            twist_rate: t,
                            ..inputs.clone()
                        },
                        STANDARD_AIR,
                    )
                };
                let sg = at(twist);
                assert!(
                    (sg - target).abs() <= 1e-12 * target,
                    "{velocity} m/s, Sg {target}: twist {twist} gives Sg {sg}"
                );
            }
        }
    }

    /// A faster bullet is more stable, so its slowest stable twist is never faster. The search
    /// this replaced gave 12.8 in at 2775 ft/s and 12.7 in at 2900 ft/s for Sg 1.5.
    #[test]
    fn a_faster_bullet_never_gets_a_faster_minimum_twist() {
        let mut previous = [0.0_f64; 2];
        for step in 0..=40 {
            let velocity_fps = 2400.0 + 12.5 * f64::from(step);
            let inputs = bullet(velocity_fps * 0.3048);
            for (slot, target) in [1.5, 1.0].into_iter().enumerate() {
                let twist = twist_for_sg(&inputs, STANDARD_AIR, target);
                assert!(
                    twist > previous[slot],
                    "Sg {target} at {velocity_fps} ft/s: {twist} after {}",
                    previous[slot]
                );
                previous[slot] = twist;
            }
        }
    }
}
