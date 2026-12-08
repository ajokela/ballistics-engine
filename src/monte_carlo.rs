//! Monte Carlo simulation support with statistical analysis
//!
//! This module provides core statistical functions for Monte Carlo trajectory analysis,
//! including CEP (Circular Error Probable), confidence ellipses, and trajectory evaluation.
//!
//! MBA-157: Upstreamed from ballistics_rust for shared use across the ecosystem

use crate::atmosphere::{KernelAtmosphere, RelativeHumidity, StationAir};
use crate::fast_trajectory::{fast_integrate_flight, FastIntegrationParams};
use crate::wind::WindSock;
use crate::BallisticInputs;
use nalgebra::Vector3;

/// Simple trajectory output for Monte Carlo analysis
#[derive(Debug, Clone)]
pub struct TrajectoryOutput {
    /// Meters below the horizontal line of sight (positive = below LOS).
    pub drop: f64,
    pub wind_drift: f64, // meters
    pub time: f64,       // seconds
    pub velocity: f64,   // m/s
    pub energy: f64,     // joules
    pub mach: f64,       // mach number
    pub spin_drift: f64, // meters
    pub distance: f64,   // meters
}

/// Solve trajectory for Monte Carlo run
///
/// This function evaluates a single trajectory with the given inputs and returns
/// simplified output suitable for statistical analysis.
///
/// It flies `inputs`' station air, its humidity included, exactly as `TrajectorySolver` does
/// (the station is a [`StationAir`], and `fast_integrate` takes each step's air from
/// [`crate::atmosphere::air_at`]); the reported Mach is the final speed over that station's
/// sound speed. An `inputs.humidity_percent` within [`crate::HUMIDITY_SENSOR_TOLERANCE_PERCENT`]
/// (5 points) of `0..=100` is a sensor reading of saturated or dry air and flies exactly as 100
/// or 0; one beyond that band, or air that cannot exist, is an `Err`, never clamped.
///
/// Presence-blind: `inputs`' temperature and pressure go through the legacy default-sentinel
/// rule (a sea-level default at a real altitude flies ICAO standard air). See
/// [`solve_trajectory_for_monte_carlo_with_station_presence`].
pub fn solve_trajectory_for_monte_carlo(
    inputs: &BallisticInputs,
) -> Result<TrajectoryOutput, String> {
    solve_trajectory_for_monte_carlo_with_station_presence(
        inputs,
        crate::atmosphere::StationAtmospherePresence::NEITHER,
    )
}

/// [`solve_trajectory_for_monte_carlo`] knowing which of `inputs`' temperature and pressure the
/// caller supplied (0.49.0): a supplied value flies as given, an omitted one keeps the legacy
/// default-sentinel rule. `NEITHER` is bit-identical to the presence-blind function.
pub fn solve_trajectory_for_monte_carlo_with_station_presence(
    inputs: &BallisticInputs,
    station_presence: crate::atmosphere::StationAtmospherePresence,
) -> Result<TrajectoryOutput, String> {
    // BallisticInputs is SI-canonical (meters, m/s, kg, radians).
    let target_distance_m = inputs.target_distance; // meters
    let muzzle_velocity_mps = inputs.muzzle_velocity; // m/s
    let mass_kg = inputs.bullet_mass; // kg

    // Guard a non-finite or non-positive target distance: the wind extent, integration target,
    // and reachability check all scale with target_distance_m, so 0/NaN/negative/+inf would yield
    // a degenerate result that poisons mean/stddev/CEP aggregation. The is_finite() check also
    // rejects +inf, which `> 0.0` alone lets through. Engine default is 100 m.
    if !(target_distance_m.is_finite() && target_distance_m > 0.0) {
        return Err("target_distance must be a positive, finite distance".to_string());
    }
    // Shear that cannot be flown is refused here, with why, rather than flown as a degenerate
    // solution.
    crate::wind_shear::validate_wind_shear_inputs(inputs).map_err(|error| error.to_string())?;

    // Resolve the station. A supplied value is authoritative (no altitude double-count); an
    // omitted one left at the sea-level default is replaced by the ICAO standard at the
    // altitude, so altitude drives BOTH the base station pressure AND the lapse-rate temperature.
    // Matches calculate_air_density.
    let (resolved_temp_c, resolved_pressure_hpa) =
        crate::atmosphere::resolve_station_conditions_with_presence(
            inputs.temperature,
            inputs.pressure,
            inputs.altitude,
            crate::atmosphere::PressureReferenceMode::Absolute,
            station_presence,
        );
    // ONE station air, built once: its density ratio seeds the flight's density, and its
    // water-vapour mole fraction, held at every height, the lapse, the density and the sound
    // speed aloft (all at every step, through air_at); its sound speed is the reference the
    // reported Mach divides by. So the flight and the report cannot disagree about the
    // humidity.
    let humidity = RelativeHumidity::try_percent(inputs.humidity_percent)
        .map_err(|error| error.at_field("humidity_percent").to_string())?;
    let station = StationAir::new(
        inputs.altitude, // meters
        resolved_temp_c,
        resolved_pressure_hpa,
        humidity,
    )
    .map_err(|error| error.to_string())?;
    let speed_of_sound = station.speed_of_sound_mps();

    // Create wind segments. WindSock expects (speed_kmh, angle_deg, until_distance_m);
    // convert from the SI fields (m/s, radians) at this boundary.
    let wind_segments = vec![crate::wind::WindSegment::new(
        inputs.wind_speed * 3.6,        // m/s -> km/h
        inputs.wind_angle.to_degrees(), // radians -> degrees
        target_distance_m * 2.0,        // wind extends beyond target
    )];
    let wind_sock = WindSock::new(wind_segments);

    // Set up initial state
    let muzzle_angle_rad = inputs.muzzle_angle;
    // McCoy: X=downrange, Y=vertical, Z=lateral
    let initial_velocity = Vector3::new(
        muzzle_velocity_mps * muzzle_angle_rad.cos(),
        muzzle_velocity_mps * muzzle_angle_rad.sin(),
        0.0,
    );

    // Launch from the bore, not from the sight. In this shot-aligned McCoy frame the horizontal
    // line of sight sits `sight_height` above the bore (MBA-1160).
    let bore_y = inputs.muzzle_height;
    let line_of_sight_y = bore_y + inputs.sight_height;
    let initial_position = Vector3::new(0.0, bore_y, 0.0); // meters
    let mut initial_state_array = [0.0; 6];
    initial_state_array[0..3].copy_from_slice(&[
        initial_position.x,
        initial_position.y,
        initial_position.z,
    ]);
    initial_state_array[3..6].copy_from_slice(&[
        initial_velocity.x,
        initial_velocity.y,
        initial_velocity.z,
    ]);

    // Create integration params: the station itself, humidity included.
    let params = FastIntegrationParams {
        initial_state: initial_state_array,
        t_span: (0.0, 30.0),
        horiz: target_distance_m,
        vert: line_of_sight_y,
        atmosphere: KernelAtmosphere::Station(station),
        // MBA-1137: the Monte-Carlo entry takes a single BallisticInputs with no downrange
        // atmosphere, so no zones here. The fast kernel still honors the field for callers that
        // build a FastIntegrationParams directly with a Some(AtmoSock).
        atmo_sock: None,
    };

    // Solve trajectory. A flight into air that cannot exist aloft is refused as that, never
    // reported as a NaN impact.
    let (solution, refusal) =
        fast_integrate_flight(inputs, &wind_sock, params, crate::gravity::Gravity::EARTH);
    if let Some(refusal) = refusal {
        return Err(refusal.to_string());
    }

    if solution.t.is_empty() {
        return Err("Empty trajectory solution".to_string());
    }

    // Get final state
    // FastSolution.y is Vec<Vec<f64>> where y[i] is the ith state variable across all time points
    let final_idx = solution.t.len() - 1;

    let final_downrange = solution.y[0][final_idx]; // McCoy: X=downrange

    // Exclude runs that did not reach the target distance (a short/steep/subsonic shot, or any
    // residual time-budget truncation) instead of silently reporting their too-short impact
    // metrics at the target downrange, which would poison the mean / stddev / CEP aggregation.
    if final_downrange < target_distance_m * 0.999 {
        return Err("trajectory did not reach target distance".to_string());
    }

    let final_y = solution.y[1][final_idx]; // vertical
    let final_lateral = solution.y[2][final_idx]; // McCoy: Z=lateral drift

    let final_vx = solution.y[3][final_idx];
    let final_vy = solution.y[4][final_idx];
    let final_vz = solution.y[5][final_idx];

    let final_speed = (final_vx * final_vx + final_vy * final_vy + final_vz * final_vz).sqrt();
    // Station Mach, against the sound speed of the station this flight flew.
    let final_mach = final_speed / speed_of_sound;
    let final_energy = 0.5 * mass_kg * final_speed * final_speed;

    // Positive drop is below the horizontal line of sight. The launch angle is already relative
    // to that line, so it must not be used to tilt the LOS a second time.
    let drop = line_of_sight_y - final_y;

    // MBA-1134 (rank 6/10): the canonical empirical Litz spin drift is now applied INSIDE
    // fast_integrate itself (post-process on the state lateral), so `final_lateral` already
    // includes it — matching cli_api::apply_spin_drift and fast_integrate_with_segments. We
    // therefore must NOT add it a second time here (doing so double-counted the drift, ~2x).
    // We still recompute the Litz component with the SAME muzzle Sg for the reported
    // `spin_drift` field (the old `// Approximation for now` had copied total lateral).
    let spin_drift_m = if inputs.use_enhanced_spin_drift {
        let sg = crate::spin_drift::effective_sg_from_inputs(
            inputs,
            resolved_temp_c,
            resolved_pressure_hpa,
        );
        crate::spin_drift::litz_drift_meters(sg, solution.t[final_idx], inputs.is_twist_right)
    } else {
        0.0
    };

    Ok(TrajectoryOutput {
        drop,
        // final_lateral already carries the Litz spin drift (applied in fast_integrate).
        wind_drift: final_lateral,
        time: solution.t[final_idx],
        velocity: final_speed,
        energy: final_energy,
        mach: final_mach,
        spin_drift: spin_drift_m,
        distance: final_downrange,
    })
}

/// Calculate CEP (Circular Error Probable) from impact points
///
/// CEP is the radius of a circle centered at the mean point of impact,
/// within which 50% of the shots fall. It's a standard measure of precision.
pub fn calculate_cep(wind_drift_values: &[f64], drop_values: &[f64]) -> f64 {
    if wind_drift_values.len() != drop_values.len() || wind_drift_values.is_empty() {
        return 0.0;
    }

    // Calculate mean point of impact
    let mean_x = wind_drift_values.iter().sum::<f64>() / wind_drift_values.len() as f64;
    let mean_y = drop_values.iter().sum::<f64>() / drop_values.len() as f64;

    // Calculate distance from each point to mean
    let mut distances: Vec<f64> = wind_drift_values
        .iter()
        .zip(drop_values.iter())
        .map(|(x, y)| {
            let dx = x - mean_x;
            let dy = y - mean_y;
            (dx * dx + dy * dy).sqrt()
        })
        .collect();

    // Sort distances to find median (50th percentile)
    distances.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    // CEP is the median distance from center
    percentile(&distances, 0.50)
}

/// Calculate 95% confidence ellipse parameters using covariance matrix
///
/// Returns (center_x, center_y, semi_major_axis, semi_minor_axis, rotation_degrees)
pub fn calculate_confidence_ellipse(
    wind_drift_values: &[f64],
    drop_values: &[f64],
) -> (f64, f64, f64, f64, f64) {
    if wind_drift_values.len() != drop_values.len() || wind_drift_values.len() < 2 {
        return (0.0, 0.0, 0.0, 0.0, 0.0);
    }

    let n = wind_drift_values.len() as f64;

    // Calculate means
    let mean_x = wind_drift_values.iter().sum::<f64>() / n;
    let mean_y = drop_values.iter().sum::<f64>() / n;

    // Calculate covariance matrix elements
    let mut cov_xx = 0.0;
    let mut cov_yy = 0.0;
    let mut cov_xy = 0.0;

    for (x, y) in wind_drift_values.iter().zip(drop_values.iter()) {
        let dx = x - mean_x;
        let dy = y - mean_y;
        cov_xx += dx * dx;
        cov_yy += dy * dy;
        cov_xy += dx * dy;
    }

    cov_xx /= n - 1.0;
    cov_yy /= n - 1.0;
    cov_xy /= n - 1.0;

    // Calculate eigenvalues of covariance matrix
    // For 2x2 matrix: [[cov_xx, cov_xy], [cov_xy, cov_yy]]
    let trace = cov_xx + cov_yy;
    let det = cov_xx * cov_yy - cov_xy * cov_xy;
    let discriminant = (trace * trace / 4.0 - det).max(0.0).sqrt();

    let lambda1 = trace / 2.0 + discriminant; // Larger eigenvalue
    let lambda2 = trace / 2.0 - discriminant; // Smaller eigenvalue

    // 95% confidence interval chi-square value for 2 DOF is 5.991
    let scale_factor = 5.991_f64.sqrt();
    let semi_major = lambda1.max(0.0).sqrt() * scale_factor;
    let semi_minor = lambda2.max(0.0).sqrt() * scale_factor;

    // Calculate rotation angle (angle of major axis)
    let rotation_rad = if cov_xy.abs() < 1e-10 {
        if cov_xx >= cov_yy {
            0.0
        } else {
            std::f64::consts::PI / 2.0
        }
    } else {
        ((lambda1 - cov_xx) / cov_xy).atan()
    };

    let rotation_deg = rotation_rad.to_degrees();

    (mean_x, mean_y, semi_major, semi_minor, rotation_deg)
}

/// Sample points for visualization (limit to avoid huge payloads)
pub fn sample_points_for_visualization(
    wind_drift_values: &[f64],
    drop_values: &[f64],
    max_points: usize,
) -> Vec<(f64, f64)> {
    let n = wind_drift_values.len();
    if n == 0 {
        return Vec::new();
    }

    if n <= max_points {
        // Return all points
        wind_drift_values
            .iter()
            .zip(drop_values.iter())
            .map(|(x, y)| (*x, *y))
            .collect()
    } else {
        // Sample evenly spaced points
        let step = n as f64 / max_points as f64;
        (0..max_points)
            .map(|i| {
                let idx = (i as f64 * step) as usize;
                (wind_drift_values[idx], drop_values[idx])
            })
            .collect()
    }
}

/// Calculate percentile from sorted values
pub fn percentile(sorted_values: &[f64], p: f64) -> f64 {
    if sorted_values.is_empty() {
        return 0.0;
    }

    if sorted_values.len() == 1 {
        return sorted_values[0];
    }

    // Clamp p to [0,1]: percentile is public (callable from ballistics_rust / FFI). p > 1 made
    // upper_idx exceed the slice and panic; p < 0 silently returned a wrong value.
    let p = p.clamp(0.0, 1.0);
    let rank = p * (sorted_values.len() - 1) as f64;
    let lower_idx = rank.floor() as usize;
    let upper_idx = rank.ceil() as usize;
    let fraction = rank - lower_idx as f64;

    if lower_idx == upper_idx {
        sorted_values[lower_idx]
    } else {
        sorted_values[lower_idx] * (1.0 - fraction) + sorted_values[upper_idx] * fraction
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_calculate_cep() {
        let wind_drift = vec![0.0, 1.0, -1.0, 0.5, -0.5];
        let drop = vec![0.0, 0.5, -0.5, 1.0, -1.0];

        let cep = calculate_cep(&wind_drift, &drop);
        assert!(cep > 0.0);
        assert!(cep < 2.0); // Reasonable range
    }

    #[test]
    fn test_calculate_confidence_ellipse() {
        let wind_drift = vec![0.0, 1.0, -1.0, 0.5, -0.5];
        let drop = vec![0.0, 0.5, -0.5, 1.0, -1.0];

        let (cx, cy, major, minor, _rotation) = calculate_confidence_ellipse(&wind_drift, &drop);

        // Center should be near origin
        assert!(cx.abs() < 0.5);
        assert!(cy.abs() < 0.5);

        // Axes should be positive
        assert!(major > 0.0);
        assert!(minor > 0.0);
        assert!(major >= minor); // Major axis should be >= minor axis
    }

    #[test]
    fn test_sample_points() {
        let wind_drift = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
        let drop = vec![0.0, 0.1, 0.2, 0.3, 0.4, 0.5];

        let sampled = sample_points_for_visualization(&wind_drift, &drop, 3);
        assert_eq!(sampled.len(), 3);
    }

    #[test]
    fn test_percentile() {
        let values = vec![1.0, 2.0, 3.0, 4.0, 5.0];

        assert_eq!(percentile(&values, 0.0), 1.0);
        assert_eq!(percentile(&values, 0.5), 3.0);
        assert_eq!(percentile(&values, 1.0), 5.0);
    }
}
