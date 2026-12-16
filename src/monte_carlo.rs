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

    let (_, _, distances) = sorted_radii_about_mean(wind_drift_values, drop_values);

    // CEP is the median distance from center
    percentile(&distances, 0.50)
}

/// The mean point `(mean_x, mean_y)` of equal-length, non-empty `x` and `y`, and each point's
/// distance from it, sorted ascending.
///
/// [`calculate_cep`], [`radial_dispersion`] and [`radial_percentile`] all take their radii from
/// here, so their medians agree bit for bit.
fn sorted_radii_about_mean(x: &[f64], y: &[f64]) -> (f64, f64, Vec<f64>) {
    // Calculate mean point of impact
    let mean_x = x.iter().sum::<f64>() / x.len() as f64;
    let mean_y = y.iter().sum::<f64>() / y.len() as f64;

    // Calculate distance from each point to mean
    let mut distances: Vec<f64> = x
        .iter()
        .zip(y.iter())
        .map(|(x, y)| {
            let dx = x - mean_x;
            let dy = y - mean_y;
            (dx * dx + dy * dy).sqrt()
        })
        .collect();

    // Sort distances to find median (50th percentile)
    distances.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    (mean_x, mean_y, distances)
}

/// How many shots must lie beyond a measured radius percentile for
/// [`RadialDispersion::measured_is_supported`] to call it well supported.
pub const MEASURED_PERCENTILE_MIN_SHOTS_BEYOND: usize = 10;

/// Miss-radius statistics of a group of impacts, about the group's own center (its mean point
/// of impact), as Ballistipedia and the `mcgs` tool report them. [`radial_dispersion`] builds
/// one.
///
/// Every radius is in the units of the coordinates given. Two sets of figures:
///
/// - **Measured** (`mean_radius`, `r50` to `r99`): the sample's own mean radius and radius
///   percentiles, read with [`percentile`]'s rule (linear interpolation between the sorted radii
///   at rank `p * (n - 1)`), the rule [`calculate_cep`] uses, so `r50` equals
///   `calculate_cep(x, y)` bit for bit.
/// - **Rayleigh** (`rayleigh_*`): the circular normal model fitted to all `n` shots. `R_p =
///   sigma * sqrt(-2 ln(1 - p))` (1.17741, 2.14597, 2.44775 and 3.03485 sigma for R50, R90, R95
///   and R99) and mean radius `sigma * sqrt(pi / 2)` (1.25331 sigma), from the estimate
///   `rayleigh_sigma` (see [`radial_dispersion`] for the estimator and its source).
///
/// # Which to read
///
/// The Rayleigh figures assume a circular normal pattern: normal x and y spreads that are equal
/// and uncorrelated, about one center. They use every shot, so they are the stable figures for a
/// small group.
///
/// A measured percentile `R_p` is set by the roughly `n * (1 - p)` shots beyond it: in a 10-shot
/// group R90, R95 and R99 all lie between the two farthest shots. Such a figure is low, since a
/// radius read from the sample can never pass its farthest shot, and noisy: over 100,000
/// 10-shot circular-normal groups the measured R99 averages 0.72 of the true R99, with a
/// coefficient of variation of 0.21 and a root-mean-square error of 0.31 of the true R99, where
/// the Rayleigh R99 gives 1.00, 0.17 and 0.17. [`Self::measured_is_supported`] applies the rule
/// this crate uses: at least [`MEASURED_PERCENTILE_MIN_SHOTS_BEYOND`] (10) shots beyond it,
/// `n * (1 - p) >= 10`. So R50 needs 20 shots, R90 100, R95 200 and R99 1000.
///
/// An elongated or skewed pattern (a vertical string from muzzle-velocity spread, a horizontal
/// one from wind) breaks the Rayleigh assumption, and a supported measured percentile describes
/// it better than the Rayleigh figure. A measured percentile that fails the rule does not: for
/// small groups, read the Rayleigh figures. The measured mean radius uses every shot and needs
/// no such rule.
#[derive(Debug, Clone, Copy, PartialEq, serde::Serialize)]
#[non_exhaustive]
pub struct RadialDispersion {
    /// Number of impacts.
    pub n: usize,
    /// The center the radii are measured from: the mean of the x coordinates.
    pub center_x: f64,
    /// The center the radii are measured from: the mean of the y coordinates.
    pub center_y: f64,
    /// Measured mean radius about the center.
    pub mean_radius: f64,
    /// Measured median radius (CEP) about the center; equals [`calculate_cep`] bit for bit.
    pub r50: f64,
    /// Measured 90th-percentile radius about the center.
    pub r90: f64,
    /// Measured 95th-percentile radius about the center.
    pub r95: f64,
    /// Measured 99th-percentile radius about the center.
    pub r99: f64,
    /// Estimated circular normal sigma (the per-axis standard deviation), unbiased for radii
    /// measured from the sample center; see [`radial_dispersion`].
    pub rayleigh_sigma: f64,
    /// Rayleigh mean radius, `rayleigh_sigma * sqrt(pi / 2)`.
    pub rayleigh_mean_radius: f64,
    /// Rayleigh R50 (CEP), `rayleigh_sigma * sqrt(2 ln 2)`.
    pub rayleigh_r50: f64,
    /// Rayleigh R90, `rayleigh_sigma * sqrt(2 ln 10)`.
    pub rayleigh_r90: f64,
    /// Rayleigh R95, `rayleigh_sigma * sqrt(2 ln 20)`.
    pub rayleigh_r95: f64,
    /// Rayleigh R99, `rayleigh_sigma * sqrt(2 ln 100)`.
    pub rayleigh_r99: f64,
    /// The confidence level of [`Self::rayleigh_sigma_lower`] and [`Self::rayleigh_sigma_upper`]:
    /// [`DEFAULT_SIGMA_CONFIDENCE`] (0.90). [`Self::sigma_interval`] takes any other level.
    pub sigma_confidence: f64,
    /// Lower bound of the two-sided [`Self::sigma_confidence`] interval for the true sigma; see
    /// [`RadialDispersion::sigma_interval`].
    pub rayleigh_sigma_lower: f64,
    /// Upper bound of the two-sided [`Self::sigma_confidence`] interval for the true sigma.
    pub rayleigh_sigma_upper: f64,
    /// Sum of the squared radii about the center, `sum(r_i^2)`: what the interval is built from.
    /// Not in the JSON.
    #[serde(skip)]
    pub sum_squared_radii: f64,
}

/// The confidence level of the interval a [`RadialDispersion`] carries: 90% two-sided.
pub const DEFAULT_SIGMA_CONFIDENCE: f64 = 0.90;

impl RadialDispersion {
    /// The two-sided `confidence` interval `(lower, upper)` for the true circular normal sigma, in
    /// the units of the coordinates; `None` unless `0 < confidence < 1`.
    ///
    /// With `S = sum(r_i^2)` the sum of squared radii about the sample center, `S / sigma^2` has a
    /// chi-square distribution with `2(n - 1)` degrees of freedom (the center costs one
    /// degree of freedom per axis), so
    ///
    /// ```text
    /// sigma in [ sqrt(S / chi2_upper), sqrt(S / chi2_lower) ]
    /// chi2_lower, chi2_upper = the (1 - c) / 2 and (1 + c) / 2 quantiles of chi-square(2(n - 1))
    /// ```
    ///
    /// the closed form of Ballistipedia's "Confidence Intervals" in
    /// <https://dbookstaber.github.io/ballistipedia/closed-form-precision/>. The point estimate
    /// [`Self::rayleigh_sigma`] carries the Gaussian correction `c_G` and so is not the midpoint:
    /// it can sit slightly off the middle of the interval. A small group's interval is wide: ten
    /// shots give roughly 0.78 to 1.37 times the estimate at 90%.
    pub fn sigma_interval(&self, confidence: f64) -> Option<(f64, f64)> {
        sigma_interval_from_sum(self.sum_squared_radii, self.n, confidence)
    }

    /// Whether the measured `p` radius percentile of this group is well supported: at least
    /// [`MEASURED_PERCENTILE_MIN_SHOTS_BEYOND`] (10) shots lie beyond it, `n * (1 - p) >= 10`.
    ///
    /// R50 needs `n >= 20`, R90 `n >= 100`, R95 `n >= 200` and R99 `n >= 1000`. When this is
    /// false, the Rayleigh figure is the better estimate of that radius (see
    /// [`RadialDispersion`]). `false` for a `p` outside `[0, 1)`, NaN included.
    ///
    /// The comparison allows 1e-9 for the rounding of `1 - p`: in `f64`, `1 - 0.9` is
    /// 0.09999999999999998, so 100 shots would otherwise not support R90.
    pub fn measured_is_supported(&self, p: f64) -> bool {
        (0.0..1.0).contains(&p)
            && self.n as f64 * (1.0 - p) >= MEASURED_PERCENTILE_MIN_SHOTS_BEYOND as f64 - 1e-9
    }
}

/// Miss-radius statistics of the points `(x[i], y[i])` about their mean point: the measured mean
/// radius and R50/R90/R95/R99, and the Rayleigh (circular normal) sigma, mean radius and
/// R50/R90/R95/R99. See [`RadialDispersion`] for what each assumes and which to read.
///
/// `None` when `x` and `y` differ in length, hold fewer than 2 points, hold a NaN or an
/// infinity, or are so large that a statistic overflows `f64`.
///
/// # The sigma estimator
///
/// The radii are measured from the sample center, which costs two degrees of freedom, so the
/// estimate is Ballistipedia's unbiased Rayleigh estimator for an unknown center (the "Rayleigh
/// Estimates" section of <https://dbookstaber.github.io/ballistipedia/closed-form-precision/>,
/// derived on <https://dbookstaber.github.io/ballistipedia/rayleigh-sigma-estimate/>; Singh's
/// 1992 estimator C2):
///
/// ```text
/// sigma_R^2 = c_B(n) * sum(r_i^2) / (2n) = sum(r_i^2) / (2(n - 1))     c_B(n) = n / (n - 1)
/// sigma     = c_G(2n - 1) * sqrt(sigma_R^2)
/// 1 / c_G(m) = c_4(m) = sqrt(2 / (m - 1)) * Gamma(m / 2) / Gamma((m - 1) / 2)
/// ```
///
/// `sigma_R^2` is unbiased for `sigma^2` (Bessel's correction for the estimated center), and the
/// Gaussian correction `c_G(2n - 1) = sqrt(n - 1) * Gamma(n - 1) / Gamma(n - 1/2)` removes the
/// bias of its square root, so `sigma` is unbiased for `sigma`: 1.12838 at n = 2, 1.03166 at
/// n = 5, 1.01398 at n = 10. The gamma ratio is evaluated by the exact recurrence
/// `Gamma(k + 1) / Gamma(k + 3/2) = Gamma(k) / Gamma(k + 1/2) * k / (k + 1/2)` from
/// `Gamma(1) / Gamma(3/2) = 2 / sqrt(pi)`: plain IEEE arithmetic, so every platform gets the
/// same bits.
///
/// The result also carries the 90% confidence interval for the true sigma
/// ([`RadialDispersion::rayleigh_sigma_lower`], [`RadialDispersion::rayleigh_sigma_upper`]);
/// [`RadialDispersion::sigma_interval`] gives it at any other level.
pub fn radial_dispersion(x: &[f64], y: &[f64]) -> Option<RadialDispersion> {
    if !radial_input_is_valid(x, y) {
        return None;
    }
    let n = x.len();
    let (center_x, center_y, radii) = sorted_radii_about_mean(x, y);

    let mean_radius = radii.iter().sum::<f64>() / n as f64;
    // Sum the squared radii from the coordinates, not by squaring the rounded radii.
    let sum_r2: f64 = x
        .iter()
        .zip(y)
        .map(|(x, y)| {
            let dx = x - center_x;
            let dy = y - center_y;
            dx * dx + dy * dy
        })
        .sum();
    let sigma_r2 = sum_r2 / (2.0 * (n - 1) as f64);
    let sigma = gaussian_correction_2n_minus_1(n) * sigma_r2.sqrt();

    // sqrt(-2 ln(1 - p)) from exact logarithm constants: ln(1/0.5) = ln 2, ln(1/0.1) = ln 10,
    // ln(1/0.05) = ln 2 + ln 10, ln(1/0.01) = 2 ln 10. No libm call, so the bits match on every
    // platform.
    let k50 = (2.0 * std::f64::consts::LN_2).sqrt();
    let k90 = (2.0 * std::f64::consts::LN_10).sqrt();
    let k95 = (2.0 * (std::f64::consts::LN_2 + std::f64::consts::LN_10)).sqrt();
    let k99 = (4.0 * std::f64::consts::LN_10).sqrt();
    let k_mean = std::f64::consts::FRAC_PI_2.sqrt();

    let (sigma_lower, sigma_upper) = sigma_interval_from_sum(sum_r2, n, DEFAULT_SIGMA_CONFIDENCE)
        .unwrap_or((f64::NAN, f64::NAN));
    let dispersion = RadialDispersion {
        n,
        center_x,
        center_y,
        mean_radius,
        r50: percentile(&radii, 0.50),
        r90: percentile(&radii, 0.90),
        r95: percentile(&radii, 0.95),
        r99: percentile(&radii, 0.99),
        rayleigh_sigma: sigma,
        rayleigh_mean_radius: sigma * k_mean,
        rayleigh_r50: sigma * k50,
        rayleigh_r90: sigma * k90,
        rayleigh_r95: sigma * k95,
        rayleigh_r99: sigma * k99,
        sigma_confidence: DEFAULT_SIGMA_CONFIDENCE,
        rayleigh_sigma_lower: sigma_lower,
        rayleigh_sigma_upper: sigma_upper,
        sum_squared_radii: sum_r2,
    };
    let all_finite = [
        dispersion.center_x,
        dispersion.center_y,
        dispersion.mean_radius,
        dispersion.r99,
        dispersion.rayleigh_r99,
        dispersion.rayleigh_sigma_lower,
        dispersion.rayleigh_sigma_upper,
    ]
    .iter()
    .all(|v| v.is_finite());
    all_finite.then_some(dispersion)
}

/// The measured `p` radius percentile of the points `(x[i], y[i])` about their mean point, for
/// any `p` in `[0, 1]` (0 is the nearest shot's radius, 1 the farthest's), read with the rule
/// [`calculate_cep`] and [`radial_dispersion`] use: `radial_percentile(x, y, 0.5)` equals
/// `calculate_cep(x, y)` bit for bit.
///
/// A measured percentile rests on the roughly `n * (1 - p)` shots beyond it; see
/// [`RadialDispersion::measured_is_supported`] for when that is enough.
///
/// `None` for the inputs [`radial_dispersion`] refuses, or a `p` outside `[0, 1]` (NaN
/// included).
pub fn radial_percentile(x: &[f64], y: &[f64], p: f64) -> Option<f64> {
    if !radial_input_is_valid(x, y) || !(0.0..=1.0).contains(&p) {
        return None;
    }
    let (_, _, radii) = sorted_radii_about_mean(x, y);
    Some(percentile(&radii, p)).filter(|r| r.is_finite())
}

/// The chi-square interval for sigma from `S = sum_r2` over `n` points: see
/// [`RadialDispersion::sigma_interval`]. `None` for `n < 2` or a `confidence` outside `(0, 1)`.
fn sigma_interval_from_sum(sum_r2: f64, n: usize, confidence: f64) -> Option<(f64, f64)> {
    if n < 2 || !(confidence > 0.0 && confidence < 1.0) {
        return None;
    }
    let df = 2.0 * (n - 1) as f64;
    let tail = (1.0 - confidence) / 2.0;
    let chi2_lower = crate::special::chi_square_quantile(tail, df);
    let chi2_upper = crate::special::chi_square_quantile(1.0 - tail, df);
    Some(((sum_r2 / chi2_upper).sqrt(), (sum_r2 / chi2_lower).sqrt()))
}

/// Equal lengths, at least 2 points, every coordinate finite.
fn radial_input_is_valid(x: &[f64], y: &[f64]) -> bool {
    x.len() == y.len() && x.len() >= 2 && x.iter().chain(y).all(|v| v.is_finite())
}

/// Ballistipedia's Gaussian correction factor `c_G(2n - 1) = 1 / c_4(2n - 1) = sqrt(n - 1) *
/// Gamma(n - 1) / Gamma(n - 1/2)`, for `n >= 2`.
///
/// `g(k) = Gamma(k) / Gamma(k + 1/2)` runs from `g(1) = 2 / sqrt(pi)` by `g(k + 1) = g(k) * k /
/// (k + 1/2)` up to `g(n - 1)`. Against a 50-digit evaluation of the same product its relative
/// error is 5e-15 at n = 1000 and 1e-13 at n = 1,000,000, where the log-gamma route loses about
/// 3e-10 to cancellation.
fn gaussian_correction_2n_minus_1(n: usize) -> f64 {
    debug_assert!(n >= 2);
    let mut g = std::f64::consts::FRAC_2_SQRT_PI;
    for k in 1..n - 1 {
        let k = k as f64;
        g *= k / (k + 0.5);
    }
    ((n - 1) as f64).sqrt() * g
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

    // --- radial_dispersion -----------------------------------------------------------------

    use rand::{rngs::StdRng, SeedableRng};
    use rand_distr::{Distribution, Normal};

    /// `n` circular-normal points with per-axis `sigma` about `(cx, cy)`.
    fn circular_normal(rng: &mut StdRng, n: usize, cx: f64, cy: f64, sigma: f64) -> [Vec<f64>; 2] {
        let normal = Normal::new(0.0, sigma).unwrap();
        let mut x = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        for _ in 0..n {
            x.push(cx + normal.sample(rng));
            y.push(cy + normal.sample(rng));
        }
        [x, y]
    }

    fn relative_error(actual: f64, expected: f64) -> f64 {
        ((actual - expected) / expected).abs()
    }

    /// A fixed 12-shot group (elongated on purpose: the oracle checks arithmetic, not the model).
    const ORACLE_X: [f64; 12] = [
        0.4123, 1.9871, -0.8342, 0.0457, 2.6619, -1.4120, 0.9003, 0.3311, -0.2768, 1.2245, -2.0391,
        0.7180,
    ];
    const ORACLE_Y: [f64; 12] = [
        -2.1034, -1.4410, -2.9927, -1.8826, -2.3305, -3.0472, -0.9851, -2.6614, -1.7203, -2.2209,
        -2.4486, -1.1937,
    ];

    /// The same statistics of `ORACLE_X`/`ORACLE_Y`, computed independently in Python 3.15 with
    /// numpy 2.5.5: `numpy.mean`, `numpy.hypot`, `numpy.percentile` (its default linear rule),
    /// and sigma from Ballistipedia's closed-form-precision page as written there, `c_G(2n - 1)
    /// * sqrt(c_B(n) * sum(r^2) / (2n))` with `c_G` from the page's spreadsheet formula
    /// `EXP(GAMMALN((N-1)/2) - LN(SQRT(2/(N-1))) - GAMMALN(N/2))` (`math.lgamma`), and
    /// `sigma * sqrt(-2 * math.log(1 - p))`, `sigma * sqrt(pi / 2)`. Printed with `repr`.
    #[test]
    fn radial_dispersion_matches_an_independent_python_oracle() {
        let d = radial_dispersion(&ORACLE_X, &ORACLE_Y).unwrap();
        assert_eq!(d.n, 12);
        let pins = [
            ("center_x", d.center_x, 0.30989999999999995),
            ("center_y", d.center_y, -2.0856166666666667),
            ("mean_radius", d.mean_radius, 1.2357819239182823),
            ("r50", d.r50, 1.1148650980144876),
            ("r90", d.r90, 2.3254627486353745),
            ("r95", d.r95, 2.3701885870766644),
            ("r99", d.r99, 2.375541610700271),
            ("rayleigh_sigma", d.rayleigh_sigma, 1.073846473786909),
            (
                "rayleigh_mean_radius",
                d.rayleigh_mean_radius,
                1.3458669669035315,
            ),
            ("rayleigh_r50", d.rayleigh_r50, 1.2643576008796076),
            ("rayleigh_r90", d.rayleigh_r90, 2.3044380501973203),
            ("rayleigh_r95", d.rayleigh_r95, 2.6285043028496764),
            ("rayleigh_r99", d.rayleigh_r99, 3.2589675442376618),
        ];
        for (name, actual, oracle) in pins {
            assert!(
                relative_error(actual, oracle) < 1e-12,
                "{name}: crate {actual:?}, oracle {oracle:?}"
            );
        }
    }

    /// Ballistipedia's worked 3-shot example: an equilateral triangle with 1/2" sides has
    /// sigma = c_G(5) * sqrt(1/16) = (4/3) * sqrt(2/pi) / 4, about 0.25 (the page's "The 3-shot
    /// Group").
    #[test]
    fn radial_dispersion_reproduces_ballistipedias_three_shot_group() {
        let r = 1.0 / (2.0 * 3f64.sqrt());
        let angles = [90f64, 210.0, 330.0].map(f64::to_radians);
        let x = angles.map(|a| 5.0 + r * a.cos());
        let y = angles.map(|a| -1.0 + r * a.sin());
        let d = radial_dispersion(&x, &y).unwrap();
        let expected = (4.0 / 3.0) * (2.0 / std::f64::consts::PI).sqrt() / 4.0;
        assert!(
            relative_error(d.rayleigh_sigma, expected) < 1e-14,
            "{} vs {expected}",
            d.rayleigh_sigma
        );
        assert!((d.rayleigh_sigma - 0.266).abs() < 0.001);
    }

    #[test]
    fn gaussian_correction_matches_the_published_factor() {
        // c_G(3) = 1 / c_4(3) = Gamma(1) / Gamma(3/2) = 2 / sqrt(pi), exactly the seed.
        assert_eq!(
            gaussian_correction_2n_minus_1(2),
            std::f64::consts::FRAC_2_SQRT_PI
        );
        // c_G(5) = (4/3) sqrt(2/pi), the page's 3-shot factor.
        let c5 = (4.0 / 3.0) * (2.0 / std::f64::consts::PI).sqrt();
        assert!(relative_error(gaussian_correction_2n_minus_1(3), c5) < 1e-15);
        // The page's series, c_4(m) = 1 - 1/(4m) - 7/(32m^2) - 19/(128m^3) + O(m^-4), at
        // m = 2n - 1.
        for n in [10usize, 100, 1000, 100_000] {
            let m = (2 * n - 1) as f64;
            let c4 = 1.0 - 1.0 / (4.0 * m) - 7.0 / (32.0 * m * m) - 19.0 / (128.0 * m * m * m);
            // The series truncation, plus the recurrence's own rounding (4e-14 at n = 100,000).
            let tolerance = 2.0 / (m * m * m * m) + 2e-13;
            assert!(
                relative_error(gaussian_correction_2n_minus_1(n), 1.0 / c4) < tolerance,
                "n = {n}"
            );
        }
    }

    #[test]
    fn rayleigh_quantile_constants() {
        let d = radial_dispersion(&ORACLE_X, &ORACLE_Y).unwrap();
        let s = d.rayleigh_sigma;
        for (name, value, constant) in [
            ("R50", d.rayleigh_r50, 1.17741),
            ("R90", d.rayleigh_r90, 2.14597),
            ("R95", d.rayleigh_r95, 2.44775),
            ("R99", d.rayleigh_r99, 3.03485),
            ("mean radius", d.rayleigh_mean_radius, 1.25331),
        ] {
            assert!(
                (value / s - constant).abs() < 5e-6,
                "{name}: {} sigma",
                value / s
            );
        }
        for (value, p) in [
            (d.rayleigh_r50, 0.5f64),
            (d.rayleigh_r90, 0.9),
            (d.rayleigh_r95, 0.95),
            (d.rayleigh_r99, 0.99),
        ] {
            let quantile = s * (-2.0 * (1.0 - p).ln()).sqrt();
            assert!(relative_error(value, quantile) < 1e-15, "p = {p}");
        }
    }

    #[test]
    fn r50_equals_calculate_cep_bit_for_bit() {
        let mut rng = StdRng::seed_from_u64(20261208);
        let mut samples = vec![
            [ORACLE_X.to_vec(), ORACLE_Y.to_vec()],
            [
                vec![0.0, 1.0, -1.0, 0.5, -0.5],
                vec![0.0, 0.5, -0.5, 1.0, -1.0],
            ],
            [vec![3.0, 3.0], vec![-1.0, 2.5]],
        ];
        for n in [2usize, 3, 10, 11, 1000, 1001] {
            samples.push(circular_normal(&mut rng, n, 0.12, -3.4, 0.07));
        }
        for [x, y] in &samples {
            let cep = calculate_cep(x, y);
            let d = radial_dispersion(x, y).unwrap();
            assert_eq!(d.r50.to_bits(), cep.to_bits(), "n = {}", x.len());
            assert_eq!(
                radial_percentile(x, y, 0.5).unwrap().to_bits(),
                cep.to_bits(),
                "n = {}",
                x.len()
            );
            for (p, value) in [(0.9, d.r90), (0.95, d.r95), (0.99, d.r99)] {
                assert_eq!(
                    radial_percentile(x, y, p).unwrap().to_bits(),
                    value.to_bits()
                );
            }
        }
    }

    #[test]
    fn radial_dispersion_refuses_what_has_no_answer() {
        let x = [0.0, 1.0, 2.0];
        let y = [0.0, 1.0, 2.0];
        assert_eq!(radial_dispersion(&x, &y[..2]), None, "mismatched lengths");
        assert_eq!(radial_dispersion(&[], &[]), None, "no points");
        assert_eq!(radial_dispersion(&[1.0], &[2.0]), None, "one point");
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(radial_dispersion(&[0.0, bad], &[0.0, 1.0]), None);
            assert_eq!(radial_dispersion(&[0.0, 1.0], &[bad, 1.0]), None);
            assert_eq!(radial_percentile(&[0.0, bad], &[0.0, 1.0], 0.5), None);
        }
        // Finite input whose statistics overflow f64.
        assert_eq!(radial_dispersion(&[1e308, -1e308], &[0.0, 0.0]), None);
        assert_eq!(radial_dispersion(&[1e308, 1e308], &[0.0, 0.0]), None);
        assert_eq!(radial_percentile(&[1e308, -1e308], &[0.0, 0.0], 0.5), None);

        assert_eq!(radial_percentile(&x, &y[..2], 0.5), None);
        assert_eq!(radial_percentile(&[1.0], &[2.0], 0.5), None);
        for p in [-0.01, 1.01, f64::NAN, f64::INFINITY] {
            assert_eq!(radial_percentile(&x, &y, p), None, "p = {p}");
        }
        // The ends of [0, 1] are the nearest and farthest shots.
        let radii = [2f64.sqrt(), 0.0, 2f64.sqrt()];
        assert_eq!(radial_percentile(&x, &y, 0.0), Some(0.0));
        assert_eq!(radial_percentile(&x, &y, 1.0), Some(radii[0]));

        // Every shot through one hole is an honest zero, not a refusal.
        let d = radial_dispersion(&[4.0; 5], &[-2.0; 5]).unwrap();
        assert_eq!((d.center_x, d.center_y), (4.0, -2.0));
        assert_eq!((d.r50, d.r99, d.mean_radius), (0.0, 0.0, 0.0));
        assert_eq!((d.rayleigh_sigma, d.rayleigh_r99), (0.0, 0.0));
    }

    /// A large circular-normal sample satisfies the Rayleigh model, so the measured and Rayleigh
    /// figures agree within sampling error, and both find the true center and sigma.
    #[test]
    fn measured_and_rayleigh_figures_agree_on_a_large_circular_normal_sample() {
        let n = 100_000usize;
        let sigma = 2.0;
        let mut rng = StdRng::seed_from_u64(53);
        let [x, y] = circular_normal(&mut rng, n, 3.0, -7.0, sigma);
        let d = radial_dispersion(&x, &y).unwrap();
        let nf = n as f64;

        // Standard errors: the center, sigma (2n - 2 degrees of freedom), the mean radius
        // (Var R = (2 - pi/2) sigma^2), and a sample p-quantile of the Rayleigh density f:
        // sqrt(p (1 - p) / n) / f(R_p), with f(r) = r / sigma^2 exp(-r^2 / (2 sigma^2)).
        let se_center = sigma / nf.sqrt();
        assert!((d.center_x - 3.0).abs() < 5.0 * se_center, "{}", d.center_x);
        assert!((d.center_y + 7.0).abs() < 5.0 * se_center, "{}", d.center_y);
        let se_sigma = sigma / (2.0 * (nf - 1.0)).sqrt();
        assert!((d.rayleigh_sigma - sigma).abs() < 5.0 * se_sigma);
        let se_mean_radius = ((2.0 - std::f64::consts::FRAC_PI_2) / nf).sqrt() * sigma;
        assert!(
            (d.mean_radius - d.rayleigh_mean_radius).abs() < 5.0 * se_mean_radius,
            "mean radius {} vs {}",
            d.mean_radius,
            d.rayleigh_mean_radius
        );
        for (p, measured, rayleigh) in [
            (0.5, d.r50, d.rayleigh_r50),
            (0.9, d.r90, d.rayleigh_r90),
            (0.95, d.r95, d.rayleigh_r95),
            (0.99, d.r99, d.rayleigh_r99),
        ] {
            let density =
                rayleigh / (sigma * sigma) * (-(rayleigh * rayleigh) / (2.0 * sigma * sigma)).exp();
            let se = (p * (1.0 - p) / nf).sqrt() / density;
            assert!(
                (measured - rayleigh).abs() < 5.0 * se,
                "p = {p}: measured {measured}, Rayleigh {rayleigh}, se {se}"
            );
            assert!(d.measured_is_supported(p));
        }
    }

    /// Ballistipedia's claim for the estimator: unbiased for sigma once the Gaussian correction
    /// is applied, and low by the factor 1 / c_G(2n - 1) = c_4(2n - 1) without it. Checked over
    /// 200,000 five-shot groups (c_4(9) = 0.96931).
    /// The 10-shot group (inches) of the 0.54.0 notes. Reference: R,
    /// `S <- sum(r^2); sqrt(S / qchisq(c(0.95, 0.05), 18))`.
    #[test]
    fn sigma_interval_matches_an_independent_r_computation() {
        let x = [0.4, -0.3, 0.9, -0.6, 0.1, 0.5, -0.2, -0.8, 0.3, 0.0];
        let y = [-0.2, 0.6, 0.1, -0.5, 0.9, -0.7, 0.3, 0.2, -0.4, -0.1];
        let d = radial_dispersion(&x, &y).unwrap();
        assert_eq!(d.sigma_confidence, 0.90);
        assert_eq!(
            (d.rayleigh_sigma_lower, d.rayleigh_sigma_upper),
            d.sigma_interval(0.90).unwrap()
        );
        let (lo, hi) = d.sigma_interval(0.90).unwrap();
        // R: sqrt(S / qchisq(c(0.95, 0.05), 18)) with S = 4.697.
        const R_LOWER: f64 = 0.403_359_377_031_607_5;
        const R_UPPER: f64 = 0.707_240_235_845_633;
        assert!((lo - R_LOWER).abs() < 1e-9, "{lo}");
        assert!((hi - R_UPPER).abs() < 1e-9, "{hi}");
        // R: cG * sqrt(S / (2 * 9)), cG = sqrt(9) * gamma(9) / gamma(9.5).
        assert!((d.rayleigh_sigma - 0.517_967_849_728_744_9).abs() < 1e-12);
        assert!(lo < d.rayleigh_sigma && d.rayleigh_sigma < hi);
        // A higher level is wider; a level outside (0, 1) has no interval.
        let (lo99, hi99) = d.sigma_interval(0.99).unwrap();
        assert!(lo99 < lo && hi < hi99);
        for bad in [0.0, 1.0, -0.5, 1.5, f64::NAN] {
            assert_eq!(d.sigma_interval(bad), None);
        }
    }

    /// The interval covers the true sigma about 90% of the time over simulated 10-shot groups.
    #[test]
    fn sigma_interval_covers_the_true_sigma_at_its_level() {
        let mut rng = StdRng::seed_from_u64(54);
        let normal = Normal::new(0.0, 1.7).unwrap();
        let trials = 20_000;
        let mut covered = 0;
        for _ in 0..trials {
            let x: Vec<f64> = (0..10).map(|_| normal.sample(&mut rng)).collect();
            let y: Vec<f64> = (0..10).map(|_| normal.sample(&mut rng)).collect();
            let d = radial_dispersion(&x, &y).unwrap();
            if d.rayleigh_sigma_lower <= 1.7 && 1.7 <= d.rayleigh_sigma_upper {
                covered += 1;
            }
        }
        let rate = covered as f64 / trials as f64;
        assert!((rate - 0.90).abs() < 0.01, "coverage {rate}");
    }

    #[test]
    fn sigma_estimator_is_unbiased_over_five_shot_groups() {
        let groups = 200_000usize;
        let mut rng = StdRng::seed_from_u64(5);
        let (mut sum, mut sum_sq, mut sum_uncorrected, mut sum_variance) = (0.0, 0.0, 0.0, 0.0);
        for _ in 0..groups {
            let [x, y] = circular_normal(&mut rng, 5, 0.0, 0.0, 1.0);
            let s = radial_dispersion(&x, &y).unwrap().rayleigh_sigma;
            let uncorrected = s / gaussian_correction_2n_minus_1(5);
            sum += s;
            sum_sq += s * s;
            sum_uncorrected += uncorrected;
            sum_variance += uncorrected * uncorrected;
        }
        let g = groups as f64;
        let mean = sum / g;
        let se = ((sum_sq / g - mean * mean) / g).sqrt();
        let mean_uncorrected = sum_uncorrected / g;
        let mean_variance = sum_variance / g;
        let c4 = 1.0 / gaussian_correction_2n_minus_1(5);
        println!(
            "5-shot groups: mean sigma {mean:.5} (se {se:.5}), uncorrected {mean_uncorrected:.5} \
             (c_4(9) = {c4:.5}), mean sigma_R^2 {mean_variance:.5}"
        );
        assert!((mean - 1.0).abs() < 4.0 * se, "corrected mean {mean}");
        assert!(
            (mean_uncorrected - c4).abs() < 4.0 * se,
            "uncorrected {mean_uncorrected}"
        );
        assert!(
            (1.0 - mean_uncorrected) > 20.0 * se,
            "the correction matters"
        );
        // sigma_R^2 = sum r^2 / (2(n - 1)) is unbiased for sigma^2.
        assert!(
            (mean_variance - 1.0).abs() < 0.01,
            "sigma_R^2 {mean_variance}"
        );
    }

    /// Why the measured R99 of a small group is flagged: over 100,000 ten-shot circular-normal
    /// groups it is low (it cannot pass the farthest shot) and spreads more than the Rayleigh
    /// R99, which uses every shot.
    #[test]
    fn measured_r99_of_ten_shot_groups_is_low_and_noisy() {
        let groups = 100_000usize;
        let true_r99 = (2.0 * 100f64.ln()).sqrt();
        let mut rng = StdRng::seed_from_u64(10);
        let mut measured = Vec::with_capacity(groups);
        let mut rayleigh = Vec::with_capacity(groups);
        for _ in 0..groups {
            let [x, y] = circular_normal(&mut rng, 10, 0.0, 0.0, 1.0);
            let d = radial_dispersion(&x, &y).unwrap();
            assert!(!d.measured_is_supported(0.99));
            measured.push(d.r99);
            rayleigh.push(d.rayleigh_r99);
        }
        // (mean / true R99, coefficient of variation, root-mean-square error / true R99)
        let summary = |values: &[f64]| {
            let n = values.len() as f64;
            let mean = values.iter().sum::<f64>() / n;
            let variance = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
            let mse = values.iter().map(|v| (v - true_r99).powi(2)).sum::<f64>() / n;
            (
                mean / true_r99,
                variance.sqrt() / mean,
                mse.sqrt() / true_r99,
            )
        };
        let (m_bias, m_cv, m_rmse) = summary(&measured);
        let (r_bias, r_cv, r_rmse) = summary(&rayleigh);
        println!(
            "10-shot R99: measured mean/true {m_bias:.3} cv {m_cv:.3} rmse/true {m_rmse:.3}; \
             Rayleigh mean/true {r_bias:.3} cv {r_cv:.3} rmse/true {r_rmse:.3}"
        );
        assert!(m_bias < 0.75, "measured R99 is low: {m_bias}");
        assert!(
            (r_bias - 1.0).abs() < 0.005,
            "Rayleigh R99 is unbiased: {r_bias}"
        );
        assert!(m_cv > 1.15 * r_cv, "measured cv {m_cv} vs Rayleigh {r_cv}");
        assert!(
            m_rmse > 1.7 * r_rmse,
            "measured rmse {m_rmse} vs Rayleigh {r_rmse}"
        );
    }

    #[test]
    fn measured_support_rule_at_its_boundaries() {
        let group = |n: usize| {
            let x: Vec<f64> = (0..n).map(|i| i as f64).collect();
            let y: Vec<f64> = (0..n).map(|i| (i % 7) as f64).collect();
            radial_dispersion(&x, &y).unwrap()
        };
        // n (1 - p) = 9.99 is short of 10; 10 is enough, whatever the rounding of 1 - p.
        for (p, short, enough) in [
            (0.5, 19, 20),
            (0.9, 99, 100),
            (0.95, 199, 200),
            (0.99, 999, 1000),
        ] {
            assert!(
                !group(short).measured_is_supported(p),
                "p = {p}, n = {short}"
            );
            assert!(
                group(enough).measured_is_supported(p),
                "p = {p}, n = {enough}"
            );
        }
        let d = group(999);
        assert!((d.n as f64 * (1.0 - 0.99) - 9.99).abs() < 1e-9);
        assert!(!d.measured_is_supported(0.99));
        let d = group(1000);
        assert!(d.measured_is_supported(0.99));
        assert!(d.measured_is_supported(0.0));
        for p in [1.0, -0.1, f64::NAN] {
            assert!(!d.measured_is_supported(p), "p = {p}");
        }
        assert_eq!(MEASURED_PERCENTILE_MIN_SHOTS_BEYOND, 10);
    }
}
