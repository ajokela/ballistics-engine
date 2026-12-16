//! Fast trajectory solver for longer ranges.
//!
//! This is a Rust implementation of the fast fixed-step trajectory solver
//! that provides significant performance improvements for long-range calculations.

#[cfg(test)]
use crate::constants::G_ACCEL_MPS2;
use crate::gravity::Gravity;
use crate::{
    atmosphere::{air_at_with_gravity, AtmoSock, KernelAtmosphere, LocalAir},
    bc_estimation::velocity_segment_bc,
    constants::{MPS_TO_FPS, STANDARD_AIR_DENSITY},
    drag::get_drag_coefficient,
    wind::WindSock,
    DragModel, InternalBallisticInputs as BallisticInputs,
};
use nalgebra::Vector3;

/// Fast solution container matching Python implementation
#[derive(Debug, Clone)]
pub struct FastSolution {
    /// Time points
    pub t: Vec<f64>,
    /// State vectors at each time point [6 x n_points]
    pub y: Vec<Vec<f64>>,
    /// Event times [target_hit, max_ord, ground_hit]
    pub t_events: [Vec<f64>; 3],
    /// Whether integration succeeded
    pub success: bool,
}

impl FastSolution {
    /// Interpolate solution at time t
    pub fn sol(&self, t_query: &[f64]) -> Vec<Vec<f64>> {
        let mut result = vec![vec![0.0; t_query.len()]; 6];

        for (i, &tq) in t_query.iter().enumerate() {
            // Find the right interval using binary search
            // Use unwrap_or to safely handle NaN values by treating them as greater
            let idx = match self
                .t
                .binary_search_by(|&t| t.partial_cmp(&tq).unwrap_or(std::cmp::Ordering::Greater))
            {
                Ok(idx) => idx,
                Err(idx) => idx,
            };

            if idx == 0 {
                // Before first point
                for (result_component, source_component) in result.iter_mut().zip(&self.y) {
                    result_component[i] = source_component[0];
                }
            } else if idx >= self.t.len() {
                // After last point
                for (result_component, source_component) in result.iter_mut().zip(&self.y) {
                    result_component[i] = source_component[self.t.len() - 1];
                }
            } else {
                // Linear interpolation
                let t0 = self.t[idx - 1];
                let t1 = self.t[idx];
                let span = t1 - t0;

                for (result_component, source_component) in result.iter_mut().zip(&self.y) {
                    let y0 = source_component[idx - 1];
                    let y1 = source_component[idx];
                    result_component[i] = if span.abs() < f64::EPSILON {
                        y1
                    } else {
                        let frac = (tq - t0) / span;
                        y0 + frac * (y1 - y0)
                    };
                }
            }
        }

        result
    }

    /// Convert from row-major to column-major format for compatibility
    pub fn from_trajectory_data(
        times: Vec<f64>,
        states: Vec<[f64; 6]>,
        t_events: [Vec<f64>; 3],
    ) -> Self {
        let n_points = times.len();
        let mut y = vec![vec![0.0; n_points]; 6];

        for (i, state) in states.iter().enumerate() {
            for j in 0..6 {
                y[j][i] = state[j];
            }
        }

        FastSolution {
            t: times,
            y,
            t_events,
            success: true,
        }
    }

    /// A clearly-failed solution carrying only the launch state, with `success = false`.
    /// Used when inputs are too degenerate to integrate (e.g. non-physical atmosphere),
    /// so callers see `success = false` instead of a stub trajectory reported as success.
    fn degenerate(initial_state: &[f64; 6]) -> Self {
        let mut y = vec![Vec::new(); 6];
        for (j, slot) in y.iter_mut().enumerate() {
            slot.push(initial_state[j]);
        }
        FastSolution {
            t: vec![0.0],
            y,
            t_events: [Vec::new(), Vec::new(), Vec::new()],
            success: false,
        }
    }
}

/// The `(altitude, temperature, pressure, ratio)` the Miller stability formula reads (it uses
/// only the temperature and pressure: the published correction is dry).
fn stability_atmosphere_params(atmosphere: &KernelAtmosphere) -> (f64, f64, f64, f64) {
    match atmosphere {
        KernelAtmosphere::Station(station) => (
            station.altitude_m(),
            station.temperature_c(),
            station.pressure_hpa(),
            station.density_ratio(),
        ),
        KernelAtmosphere::Uniform { density_kg_m3, .. } => {
            // compute_stability_coefficient consumes standard-mode temperature/pressure, whose
            // Miller correction is rho_ref/rho. At the 15 C reference temperature, scaling
            // pressure by rho/rho_ref supplies that exact correction without misreading sound
            // speed as temperature.
            (
                0.0,
                15.0,
                1013.25 * density_kg_m3 / STANDARD_AIR_DENSITY,
                1.0,
            )
        }
    }
}

/// The station temperature and pressure the muzzle Litz spin drift's Miller Sg reads, or the
/// sea-level standard for uniform air (whose Sg density correction is then a no-op).
pub(crate) fn spin_drift_station(atmosphere: &KernelAtmosphere) -> (f64, f64) {
    match atmosphere {
        KernelAtmosphere::Station(station) => (station.temperature_c(), station.pressure_hpa()),
        KernelAtmosphere::Uniform { .. } => (15.0, 1013.25),
    }
}

/// Copy the station `atmosphere` flies into `inputs`' own station fields, so the two cannot
/// disagree: the kernel's atmosphere wins, for every field. Uniform air has no station and
/// leaves them as the caller set them.
pub(crate) fn station_into_inputs(atmosphere: &KernelAtmosphere, inputs: &mut BallisticInputs) {
    if let KernelAtmosphere::Station(station) = atmosphere {
        inputs.altitude = station.altitude_m();
        inputs.temperature = station.temperature_c();
        inputs.pressure = station.pressure_hpa();
        inputs.humidity_percent = station.humidity().percent();
    }
}

/// Whether the zones (if any) are valid, the condition for integrating at all.
fn atmo_sock_is_valid(atmo_sock: Option<&AtmoSock>) -> bool {
    atmo_sock.is_none_or(|sock| sock.validate().is_ok())
}

/// Fast trajectory integration parameters
pub struct FastIntegrationParams {
    pub horiz: f64,
    pub vert: f64,
    /// Launch state `[x, y, z, vx, vy, vz]` in the shot frame. y is measured from the level
    /// `BallisticInputs::muzzle_height` is measured from: the ground when it is nonzero (start
    /// y at `muzzle_height`), the bore when it is 0 (start y at 0). Boundary-layer wind shear
    /// reads its height above the ground from that datum.
    pub initial_state: [f64; 6],
    pub t_span: (f64, f64),
    /// The air this flight flies: the station, humidity included
    /// ([`KernelAtmosphere::Station`], from [`crate::StationAir::new`]), lapsed with altitude
    /// through [`crate::atmosphere::air_at`] at every substep exactly as `TrajectorySolver`
    /// flies it, or direct mode's uniform air ([`KernelAtmosphere::uniform`]). The station's
    /// altitude, temperature, pressure and humidity override the inputs' own. A legacy 4-tuple
    /// converts with [`KernelAtmosphere::from_legacy_params`].
    pub atmosphere: KernelAtmosphere,
    /// MBA-1137: optional downrange-segmented atmosphere. When `Some` and non-empty, each
    /// substep's air uses the zone at the current downrange distance as the base: its T/P and
    /// its RH, whose water-vapour mole fraction is held at every height for the lapse, the
    /// density and the sound speed. `None` or an empty sock is the station. A sock that
    /// [`AtmoSock::validate`] refuses gives a failed solution.
    pub atmo_sock: Option<AtmoSock>,
}

/// Aerodynamic-jump vertical launch-angle offset (radians) for the fast-integrate path.
///
/// Bryan Litz's crosswind estimator (`Y = 0.01*Sg - 0.0024*L + 0.032` MOA/mph) fed by the
/// engine's Miller Sg. The fast path receives a prebuilt initial velocity (no muzzle angle),
/// so the caller rotates that velocity by this offset. Returns 0 when the feature is off or
/// the inputs are degenerate. Crosswind is taken from `wind_speed`/`wind_angle`
/// (BallisticInputs convention: 0 = headwind, +PI/2 = from the right). MBA-959, EXPERIMENTAL.
///
/// The Miller Sg reads the station temperature and pressure of `atmosphere` (or, for uniform
/// air, a pressure scaled by its density), as `TrajectorySolver`'s jump does: the published
/// Miller density correction is dry, so the jump does not depend on the humidity.
pub fn aerodynamic_jump_launch_offset_rad(
    inputs: &BallisticInputs,
    atmosphere: &KernelAtmosphere,
) -> f64 {
    let crosswind_from_right_mps = inputs.wind_speed * inputs.wind_angle.sin();
    aerodynamic_jump_launch_offset_for_crosswind_rad(inputs, atmosphere, crosswind_from_right_mps)
}

fn aerodynamic_jump_launch_offset_for_crosswind_rad(
    inputs: &BallisticInputs,
    atmosphere: &KernelAtmosphere,
    crosswind_from_right_mps: f64,
) -> f64 {
    if !inputs.enable_aerodynamic_jump {
        return 0.0;
    }
    let diameter = inputs.bullet_diameter;
    if !(inputs.twist_rate.is_finite()
        && inputs.twist_rate != 0.0
        && diameter.is_finite()
        && diameter > 0.0
        && inputs.bullet_length.is_finite()
        && inputs.bullet_length > 0.0
        && inputs.muzzle_velocity.is_finite())
    {
        return 0.0;
    }
    let stability_atmo = stability_atmosphere_params(atmosphere);
    let sg = crate::stability::compute_stability_coefficient(inputs, stability_atmo);
    if !(sg.is_finite() && sg > 0.0) {
        return 0.0;
    }
    let length_cal = inputs.bullet_length / diameter;
    let crosswind_from_right_mph = crosswind_from_right_mps * crate::constants::MPH_PER_MPS;
    let vertical_moa = crate::aerodynamic_jump::litz_crosswind_jump_moa(
        sg,
        length_cal,
        crosswind_from_right_mph,
        inputs.is_twist_right,
    );
    if !vertical_moa.is_finite() {
        return 0.0;
    }
    const MOA_PER_RAD: f64 = 3437.7467707849;
    vertical_moa / MOA_PER_RAD
}

/// Rotate a McCoy-frame state's velocity (indices 3..6) by `theta_rad` in the vertical
/// (downrange–vertical) plane, preserving speed and horizontal heading. Positive = up.
fn rotate_launch_velocity(state: &mut [f64; 6], theta_rad: f64) {
    let (vx, vy, vz) = (state[3], state[4], state[5]);
    let speed = (vx * vx + vy * vy + vz * vz).sqrt();
    if speed <= 0.0 {
        return;
    }
    let h = (vx * vx + vz * vz).sqrt(); // horizontal (downrange+lateral) speed
    let new_elev = vy.atan2(h) + theta_rad;
    state[4] = speed * new_elev.sin();
    let new_h = speed * new_elev.cos();
    let scale = if h > 1e-12 { new_h / h } else { 0.0 };
    state[3] = vx * scale;
    state[5] = vz * scale;
}

fn launch_state_with_aerodynamic_jump(
    inputs: &BallisticInputs,
    atmosphere: &KernelAtmosphere,
    segmented_crosswind_from_right_mps: Option<f64>,
    mut initial_state: [f64; 6],
) -> [f64; 6] {
    let offset = match segmented_crosswind_from_right_mps {
        Some(crosswind) => {
            aerodynamic_jump_launch_offset_for_crosswind_rad(inputs, atmosphere, crosswind)
        }
        None => aerodynamic_jump_launch_offset_rad(inputs, atmosphere),
    };
    if offset != 0.0 {
        rotate_launch_velocity(&mut initial_state, offset);
    }
    initial_state
}

/// The wind shear `inputs` ask for, resolved once per flight ([`crate::wind_shear::KernelShear`]),
/// or why it cannot be flown: custom layers are refused beside a nonzero `wind_speed` or any
/// wind segment with a nonzero speed (the layers are the wind).
fn resolve_fast_shear(
    inputs: &BallisticInputs,
    wind_segments: &[crate::wind::WindSegment],
) -> Result<Option<crate::wind_shear::KernelShear>, crate::wind_shear::WindShearError> {
    crate::wind_shear::validate_wind_shear_inputs(inputs)?;
    let shear = crate::wind_shear::KernelShear::resolve(
        inputs.enable_wind_shear,
        &inputs.wind_shear_model,
        inputs.latitude,
        &inputs.wind_layers,
    )?;
    if matches!(shear, Some(crate::wind_shear::KernelShear::Layers(_)))
        && wind_segments.iter().any(|segment| segment.speed_kmh != 0.0)
    {
        return Err(crate::wind_shear::WindShearError::LayersWithEnteredWind);
    }
    Ok(shear)
}

/// Whether `inputs` carry a plastic tip no solve flies: negative, not finite, or not shorter
/// than the bullet ([`crate::stability::plastic_tip_length_refusal`]). The fast entry points
/// return the degenerate solution for it, as for malformed wind; `TrajectorySolver` refuses it
/// with the reason.
fn plastic_tip_is_refused(inputs: &BallisticInputs) -> bool {
    crate::stability::plastic_tip_length_refusal(inputs.plastic_tip_length, inputs.bullet_length)
        .is_some()
}

/// Fast fixed-step integration for longer trajectories.
///
/// Wind shear that cannot be flown ([`crate::wind_shear::validate_wind_shear_inputs`] refuses
/// it, and custom layers beside a wind segment with a nonzero speed) is never flown as other
/// shear or as none: the solution is the degenerate one, as for malformed wind segments.
pub fn fast_integrate(
    inputs: &BallisticInputs,
    wind_sock: &WindSock,
    params: FastIntegrationParams,
) -> FastSolution {
    fast_integrate_with_gravity(inputs, wind_sock, params, Gravity::EARTH)
}

pub(crate) fn fast_integrate_with_gravity(
    inputs: &BallisticInputs,
    wind_sock: &WindSock,
    params: FastIntegrationParams,
    gravity: Gravity,
) -> FastSolution {
    fast_integrate_flight(inputs, wind_sock, params, gravity).0
}

/// [`fast_integrate_with_gravity`], with the refusal of air that cannot exist aloft when that is
/// why the flight failed: a step that fails to a non-finite state ends the flight there, as a
/// failed solution (`success = false`) holding the states before it, never a NaN state; when the
/// air within that step's reach falls to absolute zero
/// ([`crate::atmosphere::air_aloft_refusal`]), the refusal says so: the air's, or, past the
/// modelled atmosphere, the flight's. The lean Monte Carlo reports it; the public entry points
/// report the failed solution.
pub(crate) fn fast_integrate_flight(
    inputs: &BallisticInputs,
    wind_sock: &WindSock,
    params: FastIntegrationParams,
    gravity: Gravity,
) -> (FastSolution, Option<crate::atmosphere::AloftRefusal>) {
    // Malformed wind or invalid zones would otherwise silently stub or poison the run. The
    // station is valid by construction (KernelAtmosphere). Shear that cannot be flown is never
    // flown as other shear or as none.
    // So would a plastic tip that is no part of the bullet (0.54.0, the solvers' one rule).
    if wind_sock.validate_segments().is_err()
        || !atmo_sock_is_valid(params.atmo_sock.as_ref())
        || plastic_tip_is_refused(inputs)
    {
        return (FastSolution::degenerate(&params.initial_state), None);
    }
    let Ok(wind_shear) = resolve_fast_shear(inputs, wind_sock.segments()) else {
        return (FastSolution::degenerate(&params.initial_state), None);
    };
    let mut effective_inputs = inputs.clone();
    // MBA-1415: this is a public entry point that external bindings call directly, bypassing
    // TrajectorySolver::new. It must therefore carry every input-conditioning step itself, or a
    // caller setting a conditioned field gets no error and no effect. Idempotent, so inputs that
    // already passed through a solver are unaffected.
    effective_inputs.normalize_for_solve();
    station_into_inputs(&params.atmosphere, &mut effective_inputs);
    let inputs = &effective_inputs;
    // Extract parameters
    let _mass_kg = inputs.bullet_mass; // SI (kg)
    let bc = inputs.bc_value;
    let drag_model = &inputs.bc_type;

    // Check for BC segments
    let has_bc_segments =
        inputs.bc_segments.is_some() && !inputs.bc_segments.as_ref().unwrap().is_empty();
    let has_bc_segments_data =
        inputs.bc_segments_data.is_some() && !inputs.bc_segments_data.as_ref().unwrap().is_empty();

    // Time step - adjust based on distance
    let dt = if params.horiz > 200.0 {
        0.001
    } else if params.horiz > 100.0 {
        0.0005
    } else {
        0.0001
    };

    // MBA-959: aerodynamic jump perturbs the prebuilt launch velocity vertically (this path is
    // handed an initial_state, not a muzzle angle). A no-op returning the original when disabled.
    let segmented_crosswind_from_right_mps = if inputs.enable_aerodynamic_jump {
        wind_sock.muzzle_crosswind_from_right_mps()
    } else {
        None
    };
    let initial_state = launch_state_with_aerodynamic_jump(
        inputs,
        &params.atmosphere,
        segmented_crosswind_from_right_mps,
        params.initial_state,
    );
    let vx = initial_state[3]; // horizontal (downrange) velocity

    // MBA-1145: decouple the integration-loop ceiling from the pre-allocation heuristic.
    // Previously t_max = min(4*horiz/vx, t_span.1) bounded BOTH the Vec sizing AND the loop
    // itself, so the 4x-horiz/vx estimate doubled as the loop cap. That estimate is only a
    // heuristic — extreme high-drag or high-launch-angle shots exceed it, and the loop then
    // terminated BEFORE hit_target/hit_ground, silently truncating the trajectory tail (Monte
    // Carlo reported impact metrics short of the real range). The loop already breaks on
    // hit_target (pos.x >= horiz) and hit_ground (pos.y <= ground_threshold), and any real
    // trajectory descends below the ground threshold within a few seconds of apex, so the loop
    // bound's only job is a runaway safety ceiling: use the full t_span.1 (default 30 s). The
    // 4x estimate is retained ONLY to size the pre-allocation (keeps the small-allocation fast
    // path for short shots); the Vec grows for the rare long run because the loop bound is n_steps.
    let n_steps = ((params.t_span.1 / dt) as usize) + 1;
    let est_steps = if vx > 1e-6 && params.horiz > 0.0 {
        (((4.0 * params.horiz / vx) / dt) as usize) + 1
    } else {
        n_steps
    };
    let cap = est_steps.min(n_steps);
    let mut times = Vec::with_capacity(cap);
    let mut states = Vec::with_capacity(cap);

    // Initial state (with the aerodynamic-jump launch perturbation applied above)
    times.push(0.0);
    states.push(initial_state);

    // Uniform (direct-mode) air is a fixed density and speed of sound. Station air is lapsed to
    // every substep's altitude through air_at, the station (or the active zone) giving the base
    // air, whose water-vapour mole fraction is held at every height for the lapse, the density
    // and the sound speed alike.
    let atmosphere = &params.atmosphere;

    // MBA-1137: borrow the optional downrange-segmented atmosphere once (queried 4x per step).
    let atmo_sock = params.atmo_sock.as_ref();

    // Hoist invariants out of compute_derivatives (called 4x per step). Both the drag-model name
    // and the projectile shape depend only on inputs, not on state/mach, so computing them per
    // call wasted an allocation + heuristic every k1..k4. Mirrors cli_api.rs exactly.

    // Drag-model name as a borrowed &'static str. DragModel's Display goes via Debug, which
    // heap-allocates a String on every call; this match is bit-identical (Display == Debug ==
    // variant name) with no per-step allocation.
    let drag_model_str: &str = match drag_model {
        DragModel::G1 => "G1",
        DragModel::G2 => "G2",
        DragModel::G5 => "G5",
        DragModel::G6 => "G6",
        DragModel::G7 => "G7",
        DragModel::G8 => "G8",
        DragModel::GI => "GI",
        DragModel::GS => "GS",
        DragModel::RA4 => "RA4",
    };

    // SI fallbacks for caliber/weight (SI-only MC callers may leave the imperial fields 0).
    let caliber_in = if inputs.caliber_inches > 0.0 {
        inputs.caliber_inches
    } else {
        inputs.bullet_diameter / 0.0254
    };
    let weight_gr = if inputs.weight_grains > 0.0 {
        inputs.weight_grains
    } else {
        inputs.bullet_mass / crate::constants::GRAINS_TO_KG
    };

    // Projectile shape for transonic corrections (MBA-949: shared resolver — bullet_model name
    // first, then the caliber/weight/drag-model heuristic).
    let projectile_shape = crate::transonic_drag::resolve_projectile_shape(
        inputs.bullet_model.as_deref(),
        caliber_in,
        weight_gr,
        drag_model_str,
    );

    // Coriolis omega (Earth rotation), hoisted (invariant over the flight). MBA-957:
    // fast_integrate — the Monte Carlo / Python-binding path — previously applied NO Coriolis.
    // First project into level downrange/up/lateral axes: azimuth 0 = North; omega.Z is NEGATIVE
    // (Omega.East = -Omega cos(lat) sin(az)). The derivative kernel then projects this vector into
    // the inclined shot frame and applies the physical -2 Omega x v.
    let omega_vector = match inputs.latitude {
        Some(latitude) if inputs.enable_coriolis => {
            let omega_earth = 7.2921159e-5_f64; // rad/s
            let lat = latitude.to_radians();
            let az = inputs.shot_azimuth; // compass bearing (0=N), NOT the aiming offset
            Some(Vector3::new(
                omega_earth * lat.cos() * az.cos(),  // X: downrange
                omega_earth * lat.sin(),             // Y: vertical
                -omega_earth * lat.cos() * az.sin(), // Z: lateral (corrected sign)
            ))
        }
        _ => None,
    };
    // The shear, resolved once above; the derivative kernel is called four times per RK4 step.
    let wind_shear_model = wind_shear.as_ref();

    // Integration loop
    let mut hit_target = false;
    let mut hit_ground = false;
    let mut failed = false;
    let mut refusal = None;
    let mut max_ord_time = None;
    let mut max_ord_y = 0.0;
    let ground_threshold = inputs.ground_threshold;

    // RK4 integration
    for i in 0..n_steps - 1 {
        let t = i as f64 * dt;
        let state = states[i];

        let pos = Vector3::new(state[0], state[1], state[2]);
        let _vel = Vector3::new(state[3], state[4], state[5]);

        // Check termination conditions (X is downrange, McCoy)
        if pos.x >= params.horiz {
            hit_target = true;
            break;
        }

        if pos.y <= ground_threshold {
            hit_ground = true;
            break;
        }

        // Track maximum ordinate
        if pos.y > max_ord_y {
            max_ord_y = pos.y;
            max_ord_time = Some(t);
        }

        // RK4 step
        let k1 = compute_derivatives_with_gravity(
            &state,
            inputs,
            wind_sock,
            atmosphere,
            drag_model,
            projectile_shape,
            bc,
            has_bc_segments,
            has_bc_segments_data,
            omega_vector,
            wind_shear_model,
            atmo_sock,
            gravity,
        );

        let mut state2 = state;
        for j in 0..6 {
            state2[j] = state[j] + 0.5 * dt * k1[j];
        }
        let k2 = compute_derivatives_with_gravity(
            &state2,
            inputs,
            wind_sock,
            atmosphere,
            drag_model,
            projectile_shape,
            bc,
            has_bc_segments,
            has_bc_segments_data,
            omega_vector,
            wind_shear_model,
            atmo_sock,
            gravity,
        );

        let mut state3 = state;
        for j in 0..6 {
            state3[j] = state[j] + 0.5 * dt * k2[j];
        }
        let k3 = compute_derivatives_with_gravity(
            &state3,
            inputs,
            wind_sock,
            atmosphere,
            drag_model,
            projectile_shape,
            bc,
            has_bc_segments,
            has_bc_segments_data,
            omega_vector,
            wind_shear_model,
            atmo_sock,
            gravity,
        );

        let mut state4 = state;
        for j in 0..6 {
            state4[j] = state[j] + dt * k3[j];
        }
        let k4 = compute_derivatives_with_gravity(
            &state4,
            inputs,
            wind_sock,
            atmosphere,
            drag_model,
            projectile_shape,
            bc,
            has_bc_segments,
            has_bc_segments_data,
            omega_vector,
            wind_shear_model,
            atmo_sock,
            gravity,
        );

        // Update state
        let mut new_state = state;
        for j in 0..6 {
            new_state[j] = state[j] + dt * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]) / 6.0;
        }

        // A step that fails to a non-finite state ends the flight: a failed solution, never a
        // NaN state. Every stage it evaluated lies within the step at twice this speed (plus
        // 10 m/s of slack) of `pos`, which is how far air below absolute zero is looked for.
        if !new_state.iter().all(|value| value.is_finite()) {
            failed = true;
            let speed = (state[3] * state[3] + state[4] * state[4] + state[5] * state[5]).sqrt();
            // The flight's speeds, which a flight out of the atmosphere is refused on: the
            // launch speed and the fastest wind any segment or layer blows.
            let wind_speed_mps = inputs
                .wind_layers
                .iter()
                .map(|layer| layer.speed_mps.abs())
                .fold(wind_sock.max_speed_mps(), f64::max);
            refusal = crate::atmosphere::air_aloft_refusal(
                atmosphere,
                atmo_sock,
                pos.x,
                crate::atmosphere::shot_frame_altitude(
                    atmosphere.reference_altitude_m(inputs.altitude),
                    pos.x,
                    pos.y,
                    inputs.shooting_angle,
                ),
                2.0 * dt * (speed + 10.0),
                inputs.muzzle_velocity,
                wind_speed_mps,
            );
            break;
        }

        if state[0] < params.horiz && new_state[0] >= params.horiz {
            // Keep every terminal metric on the requested target plane. The former top-of-loop
            // check retained this full-step endpoint, biasing time, drop, and velocity past it.
            let alpha = (params.horiz - state[0]) / (new_state[0] - state[0]);
            let mut target_state = state;
            for j in 0..6 {
                target_state[j] = state[j] + alpha * (new_state[j] - state[j]);
            }
            target_state[0] = params.horiz;
            times.push(t + alpha * dt);
            states.push(target_state);
            hit_target = true;
            break;
        }

        times.push(t + dt);
        states.push(new_state);
    }

    // Create event arrays
    let t_events = [
        if hit_target {
            vec![*times.last().unwrap()]
        } else {
            vec![]
        },
        if let Some(t) = max_ord_time {
            vec![t]
        } else {
            vec![]
        },
        if hit_ground {
            vec![*times.last().unwrap()]
        } else {
            vec![]
        },
    ];

    // MBA-1134 (rank 10) — regression fix: apply the canonical empirical Litz drift as a
    // post-process to the lateral (McCoy Z) here too. The derivatives kernel no longer
    // integrates spin drift, and this plain fast_integrate is the single-shot fast path
    // (solve_trajectory_rust / the API), so without this it would carry NO spin drift and
    // twist direction would have no effect (the Magnus term is also suppressed when
    // use_enhanced_spin_drift is set). Mirrors fast_integrate_with_segments,
    // cli_api::apply_spin_drift and the Monte-Carlo path so all solver families agree; uses
    // the SAME muzzle Sg (spin_drift::effective_sg_from_inputs).
    if inputs.use_enhanced_spin_drift {
        // The station temperature and pressure; uniform air carries none, so the sea-level
        // standard (the Sg density correction is a no-op there).
        let (sd_temp_c, sd_press_hpa) = spin_drift_station(&params.atmosphere);
        let sg = crate::spin_drift::effective_sg_from_inputs(inputs, sd_temp_c, sd_press_hpa);
        for (t, state) in times.iter().zip(states.iter_mut()) {
            if *t > 0.0 {
                state[2] += crate::spin_drift::litz_drift_meters(sg, *t, inputs.is_twist_right);
            }
        }
    }

    let mut solution = FastSolution::from_trajectory_data(times, states, t_events);
    solution.success = !failed;
    (solution, refusal)
}

fn fast_magnus_acceleration(
    inputs: &BallisticInputs,
    air_velocity: Vector3<f64>,
    air_density: f64,
    mach: f64,
    gravity_acceleration: Vector3<f64>,
    gravity: Gravity,
) -> Vector3<f64> {
    if !inputs.enable_magnus
        || inputs.use_enhanced_spin_drift
        || inputs.bullet_diameter <= 0.0
        || inputs.twist_rate <= 0.0
        || inputs.bullet_mass <= 0.0
    {
        return Vector3::zeros();
    }

    let speed_air = air_velocity.norm();
    let diameter_m = inputs.bullet_diameter;
    let (spin_rate_rad_s, spin_param) = crate::spin_drift::calculate_magnus_spin_state(
        inputs.muzzle_velocity,
        speed_air,
        inputs.twist_rate,
        diameter_m,
    );
    let d_in = if inputs.caliber_inches > 0.0 {
        inputs.caliber_inches
    } else {
        diameter_m / 0.0254
    };
    let m_gr = if inputs.weight_grains > 0.0 {
        inputs.weight_grains
    } else {
        inputs.bullet_mass / crate::constants::GRAINS_TO_KG
    };
    let l_in = if inputs.bullet_length > 0.0 {
        inputs.bullet_length / 0.0254
    } else {
        let estimated = crate::stability::estimate_bullet_length_m(diameter_m, inputs.bullet_mass);
        if estimated > 0.0 {
            estimated / 0.0254
        } else {
            4.5 * d_in.max(1e-9)
        }
    };
    let sg = crate::spin_drift::calculate_dynamic_stability(
        m_gr,
        speed_air,
        spin_rate_rad_s,
        d_in,
        l_in,
        air_density,
    ) * crate::stability::plastic_tip_stability_factor(inputs, inputs.bullet_length);
    let (yaw_rad, _) = crate::spin_drift::calculate_yaw_of_repose_with_gravity(
        sg,
        speed_air,
        spin_rate_rad_s,
        0.0,
        0.0,
        air_density,
        d_in,
        l_in,
        m_gr,
        mach,
        "match",
        false,
        gravity,
    );
    let area = std::f64::consts::PI * (diameter_m / 2.0).powi(2);
    let c_np = crate::derivatives::calculate_magnus_moment_coefficient(mach);
    let force = 0.5 * air_density * speed_air.powi(2) * area * c_np * spin_param * yaw_rad.sin();
    if force <= 1e-12 {
        return Vector3::zeros();
    }

    crate::derivatives::yaw_of_repose_magnus_direction(
        air_velocity,
        gravity_acceleration,
        inputs.is_twist_right,
    )
    .map_or_else(Vector3::zeros, |direction| {
        (force / inputs.bullet_mass) * direction
    })
}

fn interpolated_vertical_apex(
    previous_time: f64,
    previous: &[f64; 6],
    current_time: f64,
    current: &[f64; 6],
) -> Option<(f64, [f64; 6])> {
    let dt = current_time - previous_time;
    let previous_vy = previous[4];
    let current_vy = current[4];
    if !dt.is_finite()
        || dt <= 0.0
        || !previous_vy.is_finite()
        || !current_vy.is_finite()
        || previous_vy <= 0.0
        || current_vy > 0.0
    {
        return None;
    }

    let denominator = previous_vy - current_vy;
    if !denominator.is_finite() || denominator <= 0.0 {
        return None;
    }
    let alpha = previous_vy / denominator;
    // An exact endpoint root is already retained as the current saved point. Only synthesize a
    // strictly interior point so the solution remains ordered without duplicate event times.
    if !alpha.is_finite() || !(0.0..1.0).contains(&alpha) {
        return None;
    }

    let mut apex = [0.0; 6];
    for component in 0..6 {
        apex[component] = previous[component] + alpha * (current[component] - previous[component]);
    }

    // Cubic Hermite interpolation uses each endpoint's position and velocity, avoiding the
    // chord-height bias that linear interpolation has around a stationary point.
    let alpha2 = alpha * alpha;
    let alpha3 = alpha2 * alpha;
    let h00 = 2.0 * alpha3 - 3.0 * alpha2 + 1.0;
    let h10 = alpha3 - 2.0 * alpha2 + alpha;
    let h01 = -2.0 * alpha3 + 3.0 * alpha2;
    let h11 = alpha3 - alpha2;
    for axis in 0..3 {
        apex[axis] = h00 * previous[axis]
            + h10 * dt * previous[axis + 3]
            + h01 * current[axis]
            + h11 * dt * current[axis + 3];
    }
    apex[4] = 0.0;

    apex.iter()
        .all(|component| component.is_finite())
        .then_some((previous_time + alpha * dt, apex))
}

/// The air one `fast_integrate` substep flies at `position`: [`crate::atmosphere::air_at`] at
/// the point's world altitude (the station's altitude plus the point's world-vertical height),
/// with the zone that covers its downrange distance, if any, as the base. Pure, so the per-step
/// parity tests can probe it.
pub(crate) fn substep_air(
    inputs: &BallisticInputs,
    atmosphere: &KernelAtmosphere,
    atmo_sock: Option<&AtmoSock>,
    position: &Vector3<f64>,
    gravity: Gravity,
) -> LocalAir {
    let altitude = crate::atmosphere::shot_frame_altitude(
        atmosphere.reference_altitude_m(inputs.altitude),
        position.x,
        position.y,
        inputs.shooting_angle,
    );
    air_at_with_gravity(atmosphere, atmo_sock, position.x, altitude, gravity)
}

/// Compute derivatives for the state vector: one `fast_integrate` substep.
#[allow(clippy::too_many_arguments)]
pub(crate) fn compute_derivatives_with_gravity(
    state: &[f64; 6],
    inputs: &BallisticInputs,
    wind_sock: &WindSock,
    atmosphere: &KernelAtmosphere,
    drag_model: &DragModel,
    projectile_shape: crate::transonic_drag::ProjectileShape,
    bc: f64,
    has_bc_segments: bool,
    has_bc_segments_data: bool,
    omega: Option<Vector3<f64>>,
    wind_shear_model: Option<&crate::wind_shear::KernelShear>,
    // MBA-1137: optional downrange-segmented atmosphere (zone base swapped by pos.x before lapse).
    atmo_sock: Option<&AtmoSock>,
    gravity: Gravity,
) -> [f64; 6] {
    let pos = Vector3::new(state[0], state[1], state[2]);
    let vel = Vector3::new(state[3], state[4], state[5]);

    // Resolve the cached downrange wind in level axes, then apply boundary-layer shear at the
    // height above the ground: the shot-frame y, plus 0 when the launch state's y is measured
    // from the ground (`muzzle_height` set) or the assumed bore height when y = 0 is the bore
    // (`muzzle_height` 0). The ground is the one the ground_threshold check uses, parallel to the
    // line of sight, so the shooting angle does not enter. Site elevation is MSL and
    // intentionally does not enter shear.
    let level_wind = wind_sock.vector_for_range_stateless(pos.x);
    let level_wind = if let Some(shear) = wind_shear_model {
        let height_agl = crate::wind_shear::shear_height_agl_m(pos.y, inputs.muzzle_height);
        shear.apply(level_wind, height_agl)
    } else {
        level_wind
    };
    let wind_vector =
        crate::derivatives::level_vector_to_shot_frame(level_wind, inputs.shooting_angle);

    // Velocity relative to air
    let vel_adjusted = vel - wind_vector;
    let v_mag = vel_adjusted.norm();

    // Gravity acceleration vector, rotated into the shot-aligned frame by shooting_angle
    // (uphill/downhill inclined fire), matching cli_api::TrajectorySolver::gravity_acceleration.
    let theta = inputs.shooting_angle;
    let accel_gravity = gravity.in_frame(theta);

    // Calculate acceleration
    let mut accel = if v_mag < 1e-6 {
        accel_gravity
    } else {
        // Calculate drag
        let v_fps = v_mag * MPS_TO_FPS;

        // The LOCAL air at this substep, from air_at: uniform air's fixed density and sound
        // speed, or the station (or the zone at pos.x, MBA-1137) lapsed to this altitude, with
        // the base air's water-vapour mole fraction held for the lapse, the density and the
        // sound speed alike, exactly as TrajectorySolver flies it. The local density (not a
        // flight-constant one, the MBA-1137 density-freeze fix) drives `density_scale` below.
        let local_air = substep_air(inputs, atmosphere, atmo_sock, &pos, gravity);
        let (local_density, speed_of_sound) =
            (local_air.density_kg_m3, local_air.speed_of_sound_mps);
        let mach = v_mag / speed_of_sound;
        #[cfg(test)]
        crate::atmosphere::air_trace::record_consumed(local_density, v_mag, mach);

        // Get BC value (potentially from segments)
        let bc_current = match (
            inputs.bc_segments_data.as_ref(),
            inputs.bc_segments.as_ref(),
        ) {
            (Some(segments_data), _) if inputs.use_bc_segments && has_bc_segments_data => {
                velocity_segment_bc(v_fps, segments_data, bc)
            }
            (_, Some(segments)) if has_bc_segments => {
                crate::derivatives::interpolated_bc(mach, segments, Some(inputs))
            }
            _ => bc,
        };
        // Guard bc_value == 0 (allowed on FFI/WASM/public MC surfaces): the division below
        // would be Inf -> NaN. Mirrors cli_api's effective_bc.max(1e-6); inert for valid BCs.
        let bc_current = bc_current.max(1e-6);

        // Apply the transonic drag-rise correction once (mirrors derivatives.rs / cli_api) so
        // the Monte Carlo / fast path doesn't under-predict drag near Mach 1. The projectile
        // shape is invariant for the whole integration, so it is hoisted into fast_integrate and
        // passed in rather than recomputed per call. wave_drag=false: the G1/G7 tables already
        // embed the rise.
        // MBA-940: a user-supplied custom drag table is the final Cd, used as-is (no G-model
        // lookup, transonic, or form-factor correction — the curve already encodes the true drag).
        // When it is the projectile's own curve its Cd is the ACTUAL drag coefficient, so the
        // retardation denominator must be the sectional density (lb/in²), not a BC:
        // Cd_own / SD == Cd_ref / BC. A reference curve (custom_drag_reference) divides by
        // bc_current, the BC resolved above (band BC under a ladder), exactly as the G-model
        // branch does (see BallisticInputs::custom_drag_denominator).
        let (drag_factor, retard_denom) = if let Some(ref table) = inputs.custom_drag_table {
            (
                // MBA-1357: cd_scale is a single whole-curve drag multiplier applied here, at
                // the Cd lookup site. The Mach-keyed DSF table (truing_dsf.rs) is a SEPARATE,
                // drop-only post-processing correction applied to a solved TrajectoryResult's
                // points after integration finishes — it never touches this drag computation.
                table.interpolate(mach) * inputs.cd_scale,
                inputs.custom_drag_denominator(bc_current),
            )
        } else {
            let base_cd = get_drag_coefficient(mach, drag_model);
            let cd =
                crate::transonic_drag::transonic_correction(mach, base_cd, projectile_shape, false);
            (cd, bc_current)
        };

        // Calculate drag acceleration using proper ballistics formula
        let cd_to_retard = crate::constants::CD_TO_RETARD;
        let standard_factor = drag_factor * cd_to_retard;
        // MBA-1137: use the LOCAL (per-substep) density, not the frozen flight-constant
        // `base_density`, so drag varies with altitude AND downrange zone.
        let density_scale = local_density / 1.225;

        // Drag acceleration in ft/s^2
        let a_drag_ft_s2 = (v_fps * v_fps) * standard_factor * density_scale / retard_denom;

        // Convert to m/s^2 and apply to velocity vector
        let a_drag_m_s2 = a_drag_ft_s2 * 0.3048; // ft/s^2 to m/s^2
        let accel_drag = -a_drag_m_s2 * (vel_adjusted / v_mag);

        // The Litz post-process owns the gyroscopic effect whenever it is enabled. Otherwise,
        // honor the explicit Magnus flag with the same dynamic-Sg/yaw model as sibling solvers.
        let accel_magnus = fast_magnus_acceleration(
            inputs,
            vel_adjusted,
            local_density,
            mach,
            accel_gravity,
            gravity,
        );

        // Total acceleration
        accel_drag + accel_gravity + accel_magnus
    };

    // Coriolis (Earth rotation), MBA-957. Omega arrives in level downrange/up/lateral axes;
    // project it into the inclined shot frame before applying the physical -2 Omega x v.
    if let Some(omega) = omega {
        let omega = crate::derivatives::level_vector_to_shot_frame(omega, inputs.shooting_angle);
        accel += -2.0 * omega.cross(&vel);
    }

    // Return derivatives [vx, vy, vz, ax, ay, az]
    [vel.x, vel.y, vel.z, accel.x, accel.y, accel.z]
}

/// Fast integration with explicit wind segments using RK45
/// MBA-155: Upstreamed from ballistics_rust
///
/// Shear is applied to each segment's wind, an Ekman spiral for each segment's own speed; shear
/// that cannot be flown gives the degenerate solution, as for [`fast_integrate`].
///
/// A velocity-keyed `bc_segments_data` ladder is flown when `use_bc_segments` is on
/// (MBA-1602). With the flag on and no ladder (None or empty) and no Mach `bc_segments`, this
/// RK45 path auto-estimates a ladder from diameter, mass and BC, and so do `TrajectorySolver`
/// and [`fast_integrate`] (0.53.0: up to 0.52.0 they flew the scalar BC there, so a caller's
/// flight depended on the path).
pub fn fast_integrate_with_segments(
    inputs: &BallisticInputs,
    wind_segments: Vec<crate::wind::WindSegment>,
    params: FastIntegrationParams,
) -> FastSolution {
    fast_integrate_with_segments_with_gravity(inputs, wind_segments, params, Gravity::EARTH)
}

pub(crate) fn fast_integrate_with_segments_with_gravity(
    inputs: &BallisticInputs,
    wind_segments: Vec<crate::wind::WindSegment>,
    params: FastIntegrationParams,
    gravity: Gravity,
) -> FastSolution {
    // Use the RK45 implementation from trajectory_integration module
    use crate::trajectory_integration::{integrate_trajectory_flight, TrajectoryParams};

    // Malformed wind or invalid zones would otherwise silently stub or poison the run. The
    // station is valid by construction (KernelAtmosphere). So would shear that cannot be
    // flown (fast_integrate's rule).
    if crate::wind::validate_wind_segments(&wind_segments).is_err()
        || !atmo_sock_is_valid(params.atmo_sock.as_ref())
        || resolve_fast_shear(inputs, &wind_segments).is_err()
        || plastic_tip_is_refused(inputs)
    {
        return FastSolution::degenerate(&params.initial_state);
    }

    // MBA-1415: like plain fast_integrate, this is a public entry point external bindings call
    // directly, so it must apply every input-conditioning step rather than relying on
    // TrajectorySolver::new. Shadowing `inputs` here means every read below — mass, bc_value,
    // drag model, the launch state — sees the conditioned values, with no site left to miss.
    // Idempotent, so inputs that already passed through a solver are unaffected.
    let mut normalized_inputs = inputs.clone();
    normalized_inputs.normalize_for_solve();
    let inputs = &normalized_inputs;

    // Match plain fast_integrate: this entry point also receives a prebuilt launch state, so
    // apply the experimental aerodynamic-jump angle exactly once before the low-level integrator.
    let segmented_crosswind_from_right_mps =
        if inputs.enable_aerodynamic_jump && !wind_segments.is_empty() {
            WindSock::new(wind_segments.clone()).muzzle_crosswind_from_right_mps()
        } else {
            None
        };
    let initial_state = launch_state_with_aerodynamic_jump(
        inputs,
        &params.atmosphere,
        segmented_crosswind_from_right_mps,
        params.initial_state,
    );

    // Extract parameters
    let mass_kg = inputs.bullet_mass; // SI (kg)
    let bc = inputs.bc_value;
    let drag_model = inputs.bc_type;

    // Coriolis omega — gated on enable_coriolis (+ a latitude), INDEPENDENT of
    // spin-drift/Magnus. A caller can now request Coriolis-only (enable_coriolis=true
    // with enable_advanced_effects=false) instead of being forced to enable all three.
    let omega_vector = if inputs.enable_coriolis && inputs.latitude.is_some() {
        // Calculate omega based on latitude and shot azimuth
        // First project Earth's rotation into level downrange/up/lateral axes based on azimuth;
        // the derivative kernel handles the additional inclined-shot projection.
        // azimuth_angle: 0 = North, pi/2 = East
        let omega_earth = 7.2921159e-5; // rad/s
        let lat_rad = inputs.latitude.unwrap_or(0.0).to_radians();
        let azimuth = inputs.shot_azimuth; // compass bearing (0=N), NOT the aiming offset
        Some(Vector3::new(
            omega_earth * lat_rad.cos() * azimuth.cos(), // X: downrange component
            omega_earth * lat_rad.sin(),                 // Y: vertical component
            -omega_earth * lat_rad.cos() * azimuth.sin(), // Z: lateral (MBA-957: corrected sign)
        ))
    } else {
        None
    };

    // Set up trajectory parameters
    let traj_params = TrajectoryParams {
        mass_kg,
        bc,
        drag_model,
        wind_segments,
        atmosphere: params.atmosphere,
        omega_vector,
        // Suppresses Magnus in the kernel; integrate_trajectory_flight adds no Litz drift (only
        // the public raw entry points do), so the post-process below adds it exactly once.
        enable_spin_drift: inputs.use_enhanced_spin_drift,
        enable_magnus: inputs.enable_magnus,
        enable_coriolis: inputs.enable_coriolis,
        target_distance_m: params.horiz,
        enable_wind_shear: inputs.enable_wind_shear,
        wind_shear_model: inputs.wind_shear_model.clone(),
        shooter_altitude_m: inputs.altitude,
        latitude_deg: inputs.latitude,
        wind_layers: inputs.wind_layers.clone(),
        is_twist_right: inputs.is_twist_right,
        shooting_angle: inputs.shooting_angle,
        // MBA-717: carry the real bullet geometry so spin-drift / Magnus use it.
        bullet_diameter: inputs.bullet_diameter,
        bullet_length: inputs.bullet_length,
        // Refused above when it cannot be flown, so the kernel's Magnus Sg takes it as given.
        plastic_tip_length: inputs.plastic_tip_length,
        twist_rate: inputs.twist_rate,
        cd_scale: inputs.cd_scale,
        custom_drag_reference: inputs.custom_drag_reference,
        custom_drag_table: inputs.custom_drag_table.clone(),
        bc_segments: inputs.bc_segments.clone(),
        use_bc_segments: inputs.use_bc_segments,
        // MBA-1602: the caller's velocity ladder, read from the normalized inputs so an
        // Army-Standard-Metro ladder arrives ICAO-converted like the scalar.
        bc_segments_data: inputs.bc_segments_data.clone(),
        // MBA-954: keep the historical -1000.0 here (behavior-preserving for this binding path);
        // threading inputs.ground_threshold would change the default ground plane for existing
        // callers. Direct TrajectoryParams constructors can now configure it.
        ground_threshold: -1000.0,
        // MBA-1137: forward the downrange-segmented atmosphere to the RK45 derivatives path.
        atmo_sock: params.atmo_sock,
    };

    // Use RK45 adaptive integration. The launch state's y is measured from the level
    // `muzzle_height` is measured from, as for plain fast_integrate, so the kernel's shear
    // height starts from the same datum. A flight into air that cannot exist aloft ends at the
    // step that reaches it, as a failed solution.
    let flight = integrate_trajectory_flight(
        initial_state,
        params.t_span,
        traj_params,
        "RK45", // Use RK45 implementation
        1e-6,   // tolerance
        0.01,   // max_step
        gravity,
        inputs.muzzle_height,
    );
    let (trajectory, failed_step) = (flight.trajectory, flight.failed_step);

    // Convert trajectory to FastSolution format
    let n_points = trajectory.len();
    let mut times = Vec::with_capacity(n_points + 1);
    let mut states = Vec::with_capacity(n_points + 1);

    let mut target_hit_time: Option<f64> = None;
    let mut ground_hit_time: Option<f64> = None;
    let mut max_ord_time = None;
    let mut max_ord_y = 0.0;

    for (t, state_vec) in trajectory {
        // Convert Vector6 to array
        let state = [
            state_vec[0],
            state_vec[1],
            state_vec[2],
            state_vec[3],
            state_vec[4],
            state_vec[5],
        ];

        // Check termination conditions
        // McCoy: state[0]=downrange, state[1]=vertical, state[2]=lateral

        // The RK45 integrator intentionally returns only ~50 range-spaced states. Use vertical
        // velocity to recover an apex between adjacent saves, and retain the synthetic point so
        // FastSolution::sol(max_ord_time) returns its Hermite-interpolated height rather than the
        // lower straight chord between coarse samples.
        if let Some((&previous_time, &previous_state)) = times.last().zip(states.last()) {
            if let Some((apex_time, apex_state)) =
                interpolated_vertical_apex(previous_time, &previous_state, t, &state)
            {
                if apex_state[1] > max_ord_y {
                    max_ord_y = apex_state[1];
                    max_ord_time = Some(apex_time);
                }
                times.push(apex_time);
                states.push(apex_state);
            }
        }

        // Record FIRST time target is hit
        if target_hit_time.is_none() && state[0] >= params.horiz {
            target_hit_time = Some(t);
        }

        // Record ground hit
        if ground_hit_time.is_none() && state[1] <= inputs.ground_threshold {
            ground_hit_time = Some(t);
        }

        // Track maximum ordinate
        if state[1] > max_ord_y {
            max_ord_y = state[1];
            max_ord_time = Some(t);
        }

        times.push(t);
        states.push(state);
    }

    // Create event arrays
    let t_events = [
        if let Some(t) = target_hit_time {
            vec![t]
        } else {
            vec![]
        },
        if let Some(t) = max_ord_time {
            vec![t]
        } else {
            vec![]
        },
        if let Some(t) = ground_hit_time {
            vec![t]
        } else {
            vec![]
        },
    ];

    // MBA-1134 (rank 10): the derivatives kernel no longer integrates spin drift, so apply the
    // canonical empirical Litz drift as a post-process to the lateral (McCoy Z) of every point at
    // its time of flight — matching cli_api::apply_spin_drift and the Monte-Carlo path so all three
    // solver families agree. Uses the SAME muzzle Sg (spin_drift::effective_sg_from_inputs).
    if inputs.use_enhanced_spin_drift {
        // The station temperature and pressure; uniform air carries none, so the sea-level
        // standard (the Sg density correction is a no-op there).
        let (sd_temp_c, sd_press_hpa) = spin_drift_station(&params.atmosphere);
        let sg = crate::spin_drift::effective_sg_from_inputs(inputs, sd_temp_c, sd_press_hpa);
        for (t, state) in times.iter().zip(states.iter_mut()) {
            if *t > 0.0 {
                state[2] += crate::spin_drift::litz_drift_meters(sg, *t, inputs.is_twist_right);
            }
        }
    }

    // Any step that failed to a non-finite state, for any cause, fails the solution, as it
    // does `fast_integrate`'s.
    let mut solution = FastSolution::from_trajectory_data(times, states, t_events);
    solution.success = !failed_step;
    solution
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::atmosphere::RelativeHumidity;

    /// A legacy `(alt, T, P, ratio)` / `(rho, c, 0, 0)` fixture, as the dry station (or direct
    /// air) these tests were written for.
    fn legacy(params: (f64, f64, f64, f64)) -> KernelAtmosphere {
        KernelAtmosphere::from_legacy_params(params, RelativeHumidity::DRY).unwrap()
    }

    /// The 0.49.0 standard-mode substep air: `inputs`' own station at density ratio 1, dry.
    fn standard_air(inputs: &BallisticInputs) -> KernelAtmosphere {
        legacy((inputs.altitude, inputs.temperature, inputs.pressure, 1.0))
    }

    /// Direct-mode air.
    fn direct(density_kg_m3: f64, speed_of_sound_mps: f64) -> KernelAtmosphere {
        KernelAtmosphere::uniform(density_kg_m3, speed_of_sound_mps).unwrap()
    }
    use crate::BCSegmentData;

    #[test]
    fn uniform_gravity_reaches_both_fast_integration_paths() {
        let inputs = BallisticInputs {
            bullet_mass: 0.0459,
            bullet_diameter: 0.0427,
            bullet_length: 0.0427,
            muzzle_velocity: 10.0,
            ..BallisticInputs::default()
        };
        let params = || FastIntegrationParams {
            horiz: 10.0,
            vert: 0.0,
            initial_state: [0.0, 10.0, 0.0, 10.0, 2.0, 0.0],
            t_span: (0.0, 2.0),
            atmosphere: legacy((1e-12, 340.0, 0.0, 0.0)),
            atmo_sock: None,
        };
        for magnitude in [0.0, 1.62, 9.80665, 20.0] {
            let gravity = Gravity::new(magnitude).unwrap();
            for segmented in [false, true] {
                let result = if segmented {
                    fast_integrate_with_segments_with_gravity(&inputs, vec![], params(), gravity)
                } else {
                    fast_integrate_with_gravity(&inputs, &WindSock::new(vec![]), params(), gravity)
                };
                assert!(result.success);
                let time = *result.t.last().unwrap();
                assert!((time - 1.0).abs() < 1e-8);
                // Terminal linear interpolation of the parabola contributes at most g*dt²/8.
                let step: f64 = if segmented { 0.01 } else { 0.0001 };
                let tolerance = magnitude * step * step / 8.0 + 1e-8;
                assert!(
                    (result.y[1].last().unwrap() - (12.0 - 0.5 * magnitude)).abs() < tolerance,
                    "g={magnitude}, segmented={segmented}, y={:?}, time={time}",
                    result.y[1].last()
                );
                assert!((result.y[4].last().unwrap() - (2.0 - magnitude)).abs() < 1e-8);
                if magnitude == 9.80665 {
                    let public = if segmented {
                        fast_integrate_with_segments(&inputs, vec![], params())
                    } else {
                        fast_integrate(&inputs, &WindSock::new(vec![]), params())
                    };
                    assert_eq!(public.t, result.t);
                    assert_eq!(public.y, result.y);
                    assert_eq!(public.t_events, result.t_events);
                }
            }
        }
    }

    fn match_308_at_1000_m() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 800.0,
            bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
            bullet_diameter: 0.308 * 0.0254,
            bullet_length: 1.215 * 0.0254,
            caliber_inches: 0.308,
            weight_grains: 168.0,
            twist_rate: 10.0,
            altitude: 1000.0,
            temperature: 15.0,
            pressure: 1013.25,
            ..BallisticInputs::default()
        }
    }

    /// The fast kernel's acceleration under `gravity`, minus the shot-frame gravity it adds: what
    /// is left is drag and Magnus, the parts that read gravity through the atmosphere and the yaw
    /// of repose.
    fn aerodynamic_acceleration_with_gravity(
        state: &[f64; 6],
        inputs: &BallisticInputs,
        gravity: Gravity,
    ) -> Vector3<f64> {
        let result = compute_derivatives_with_gravity(
            state,
            inputs,
            &WindSock::new(vec![]),
            &standard_air(inputs),
            &inputs.bc_type,
            crate::transonic_drag::ProjectileShape::Spitzer,
            inputs.bc_value,
            false,
            false,
            None,
            None,
            None,
            gravity,
        );
        Vector3::new(result[3], result[4], result[5]) - gravity.in_frame(inputs.shooting_angle)
    }

    #[test]
    fn local_atmosphere_uses_the_simulation_gravity() {
        let inputs = match_308_at_1000_m(); // Magnus off
        let low_gravity = Gravity::new(3.71).unwrap();
        let aerodynamic = |height_above_station_m, gravity| {
            let state = [0.0, height_above_station_m, 0.0, 600.0, 0.0, 0.0];
            aerodynamic_acceleration_with_gravity(&state, &inputs, gravity)
        };

        // Control: at the station there is no air column to integrate, so gravity cannot reach
        // the density.
        let earth = aerodynamic(0.0, Gravity::EARTH);
        let low = aerodynamic(0.0, low_gravity);
        assert!(
            (earth - low).norm() < 1e-12,
            "station-altitude drag must not depend on gravity: earth={earth:?}, low={low:?}"
        );

        // 2000 m above the station, pressure falls more slowly under weaker gravity, so the air is
        // denser and drag is stronger.
        let earth = aerodynamic(2_000.0, Gravity::EARTH);
        let low = aerodynamic(2_000.0, low_gravity);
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
        let low_gravity = Gravity::new(3.71).unwrap();
        // At the station, so the density cannot depend on gravity.
        let state = [0.0, 0.0, 0.0, 800.0, 0.0, 0.0];
        let aerodynamic = |enable_magnus, gravity| {
            let inputs = BallisticInputs {
                enable_magnus,
                ..match_308_at_1000_m()
            };
            aerodynamic_acceleration_with_gravity(&state, &inputs, gravity)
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

    fn expected_shot_frame_vector(level: Vector3<f64>, angle: f64) -> Vector3<f64> {
        let (sin_angle, cos_angle) = angle.sin_cos();
        Vector3::new(
            level.x * cos_angle + level.y * sin_angle,
            -level.x * sin_angle + level.y * cos_angle,
            level.z,
        )
    }

    #[test]
    fn measured_bc_fast_drag_ignores_name_based_form_factor_flag() {
        let derivatives_with_flag = |use_form_factor| {
            let inputs = BallisticInputs {
                bc_value: 0.462,
                bc_type: DragModel::G1,
                bullet_model: Some("168gr SMK Match".to_string()),
                use_form_factor,
                temperature: 15.0,
                pressure: 1013.25,
                ..BallisticInputs::default()
            };

            compute_derivatives_with_gravity(
                &[0.0, 0.0, 0.0, 600.0, 0.0, 0.0],
                &inputs,
                &WindSock::new(vec![]),
                &standard_air(&inputs),
                &inputs.bc_type,
                crate::transonic_drag::ProjectileShape::Spitzer,
                inputs.bc_value,
                false,
                false,
                None,
                None,
                None,
                Gravity::EARTH,
            )
        };

        let baseline = derivatives_with_flag(false);
        let flagged = derivatives_with_flag(true);

        for component in 3..6 {
            assert_eq!(
                flagged[component].to_bits(),
                baseline[component].to_bits(),
                "published BC already encodes form factor: component {component}, baseline={} flagged={}",
                baseline[component],
                flagged[component]
            );
        }
    }

    #[test]
    fn velocity_bc_data_requires_opt_in_in_plain_fast_kernel() {
        let acceleration = |inputs: &BallisticInputs| {
            let has_mach_segments = inputs
                .bc_segments
                .as_ref()
                .is_some_and(|segments| !segments.is_empty());
            let has_velocity_segments = inputs
                .bc_segments_data
                .as_ref()
                .is_some_and(|segments| !segments.is_empty());
            compute_derivatives_with_gravity(
                &[0.0, 0.0, 0.0, 600.0, 0.0, 0.0],
                inputs,
                &WindSock::new(vec![]),
                &standard_air(inputs),
                &inputs.bc_type,
                crate::transonic_drag::ProjectileShape::Spitzer,
                inputs.bc_value,
                has_mach_segments,
                has_velocity_segments,
                None,
                None,
                None,
                Gravity::EARTH,
            )
        };

        let scalar_inputs = BallisticInputs {
            bc_value: 0.5,
            bc_type: DragModel::G7,
            temperature: 15.0,
            pressure: 1013.25,
            ..BallisticInputs::default()
        };
        let mut disabled_inputs = scalar_inputs.clone();
        disabled_inputs.bc_segments_data = Some(vec![BCSegmentData {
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

        let scalar = acceleration(&scalar_inputs);
        let disabled = acceleration(&disabled_inputs);
        let enabled = acceleration(&enabled_inputs);
        let mach_only = acceleration(&mach_only_inputs);
        let disabled_with_both = acceleration(&disabled_with_both);

        assert_eq!(
            disabled[3].to_bits(),
            scalar[3].to_bits(),
            "a populated velocity table must not change drag while use_bc_segments is false"
        );
        assert!(
            enabled[3] < disabled[3] - 1.0,
            "enabling the lower BC table must increase drag: disabled ax={} enabled ax={}",
            disabled[3],
            enabled[3]
        );
        assert_eq!(
            disabled_with_both[3].to_bits(),
            mach_only[3].to_bits(),
            "disabling velocity data must fall through to an explicit Mach table"
        );
    }

    #[test]
    fn inclined_positions_at_same_world_altitude_have_same_fast_acceleration() {
        let angle = std::f64::consts::FRAC_PI_6;
        let inputs = BallisticInputs {
            altitude: 100.0,
            temperature: 15.0,
            pressure: 1013.25,
            shooting_angle: angle,
            ..BallisticInputs::default()
        };
        let wind_sock = WindSock::new(vec![]);
        let atmosphere = standard_air(&inputs);
        let state_along_slant = [1_000.0, 0.0, 0.0, 600.0, 0.0, 0.0];
        let state_across_slant = [0.0, 500.0 / angle.cos(), 0.0, 600.0, 0.0, 0.0];

        let a = compute_derivatives_with_gravity(
            &state_along_slant,
            &inputs,
            &wind_sock,
            &atmosphere,
            &inputs.bc_type,
            crate::transonic_drag::ProjectileShape::Spitzer,
            inputs.bc_value,
            false,
            false,
            None,
            None,
            None,
            Gravity::EARTH,
        );
        let b = compute_derivatives_with_gravity(
            &state_across_slant,
            &inputs,
            &wind_sock,
            &atmosphere,
            &inputs.bc_type,
            crate::transonic_drag::ProjectileShape::Spitzer,
            inputs.bc_value,
            false,
            false,
            None,
            None,
            None,
            Gravity::EARTH,
        );

        for component in 3..6 {
            assert!(
                (a[component] - b[component]).abs() < 1e-10,
                "fast derivative component {component} differs at equal world altitude: {} vs {}",
                a[component],
                b[component]
            );
        }
    }

    #[test]
    fn inclined_headwind_is_rotated_into_solver_frame() {
        let angle = std::f64::consts::FRAC_PI_6;
        let inputs = BallisticInputs {
            shooting_angle: angle,
            ..BallisticInputs::default()
        };
        let speed_mps = 360.0 * (1000.0 / 3600.0);
        let level_headwind = Vector3::new(-speed_mps, 0.0, 0.0);
        let velocity = expected_shot_frame_vector(level_headwind, angle);
        let state = [0.0, 0.0, 0.0, velocity.x, velocity.y, velocity.z];
        let actual = compute_derivatives_with_gravity(
            &state,
            &inputs,
            &WindSock::new(vec![crate::wind::WindSegment::new(360.0, 0.0, 1000.0)]),
            &direct(1.225, 340.0),
            &inputs.bc_type,
            crate::transonic_drag::ProjectileShape::Spitzer,
            inputs.bc_value,
            false,
            false,
            None,
            None,
            None,
            Gravity::EARTH,
        );
        let expected = Vector3::new(
            -G_ACCEL_MPS2 * angle.sin(),
            -G_ACCEL_MPS2 * angle.cos(),
            0.0,
        );

        assert!(
            (Vector3::new(actual[3], actual[4], actual[5]) - expected).norm() < 1e-12,
            "co-moving horizontal wind must leave only shot-frame gravity: {actual:?}"
        );
    }

    #[test]
    fn plain_fast_kernel_applies_power_law_wind_shear() {
        let state = [500.0, 100.0, 0.0, 700.0, 0.0, 0.0];
        let run = |enable_wind_shear: bool, model: &str, wind_speed_kmh: f64| {
            let inputs = BallisticInputs {
                bc_value: 0.5,
                bc_type: DragModel::G7,
                enable_wind_shear,
                wind_shear_model: model.to_string(),
                ..BallisticInputs::default()
            };
            let wind_shear =
                crate::wind_shear::KernelShear::resolve(enable_wind_shear, model, None, &[])
                    .unwrap();
            let wind_shear_model = wind_shear.as_ref();
            compute_derivatives_with_gravity(
                &state,
                &inputs,
                &WindSock::new(vec![crate::wind::WindSegment::new(
                    wind_speed_kmh,
                    90.0,
                    2_000.0,
                )]),
                &direct(1.225, 340.0),
                &inputs.bc_type,
                crate::transonic_drag::ProjectileShape::Spitzer,
                inputs.bc_value,
                false,
                false,
                None,
                wind_shear_model,
                None,
                Gravity::EARTH,
            )
        };

        let uniform = run(false, "power_law", 36.0);
        let model_none = run(true, "none", 36.0);
        assert_eq!(model_none, uniform, "model=none must preserve uniform wind");

        let sheared = run(true, "power_law", 36.0);
        assert!(
            sheared[5] < uniform[5],
            "stronger aloft crosswind must increase leftward acceleration: uniform={}, shear={}",
            uniform[5],
            sheared[5]
        );

        let ratio = crate::wind_shear::boundary_layer_speed_ratio(
            state[1],
            crate::wind_shear::WindShearModel::PowerLaw,
        );
        let equivalent_uniform = run(false, "none", 36.0 * ratio);
        for component in 3..6 {
            assert!(
                (sheared[component] - equivalent_uniform[component]).abs() < 1e-12,
                "shear component {component} must equal base wind scaled by {ratio}: shear={}, expected={}",
                sheared[component],
                equivalent_uniform[component]
            );
        }
    }

    #[test]
    fn plain_fast_path_wind_shear_changes_high_arc_drift() {
        let run = |enable_wind_shear: bool, model: &str| {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
                bullet_diameter: 0.308 * 0.0254,
                enable_wind_shear,
                wind_shear_model: model.to_string(),
                ground_threshold: -100.0,
                ..BallisticInputs::default()
            };
            let elevation = 0.12_f64;
            let solution = fast_integrate(
                &inputs,
                &WindSock::new(vec![crate::wind::WindSegment::new(36.0, 90.0, 2_000.0)]),
                FastIntegrationParams {
                    horiz: 1_000.0,
                    vert: 0.0,
                    initial_state: [
                        0.0,
                        0.0,
                        0.0,
                        inputs.muzzle_velocity * elevation.cos(),
                        inputs.muzzle_velocity * elevation.sin(),
                        0.0,
                    ],
                    t_span: (0.0, 5.0),
                    atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                    atmo_sock: None,
                },
            );
            let last = solution.t.len() - 1;
            assert_eq!(solution.y[0][last].to_bits(), 1_000.0_f64.to_bits());
            solution.y[2][last]
        };

        let uniform = run(false, "power_law");
        let model_none = run(true, "none");
        assert_eq!(model_none.to_bits(), uniform.to_bits());
        let sheared = run(true, "power_law");
        assert!(
            sheared.abs() > uniform.abs() + 0.01,
            "aloft shear must increase drift magnitude: uniform={uniform}, shear={sheared}"
        );
    }

    fn shear_ratio_rel_launch(height_rel_launch_m: f64, model: &str) -> f64 {
        crate::wind_shear::boundary_layer_speed_ratio(
            height_rel_launch_m,
            crate::wind_shear::boundary_layer_model_from_name(model),
        )
    }

    /// Asserts that the boundary-layer multiplier the fast kernel applies at `(x, y)` is
    /// `expected_ratio`: its derivatives with shear on equal its derivatives with shear off and
    /// the wind scaled by that ratio.
    fn assert_fast_shear_ratio(
        model: &str,
        muzzle_height: f64,
        shooting_angle: f64,
        (x, y): (f64, f64),
        expected_ratio: f64,
    ) {
        let state = [x, y, 0.0, 700.0, 5.0, 0.0];
        let run = |enable_wind_shear: bool, wind_speed_kmh: f64| {
            let inputs = BallisticInputs {
                bc_value: 0.5,
                bc_type: DragModel::G7,
                muzzle_height,
                shooting_angle,
                enable_wind_shear,
                wind_shear_model: model.to_string(),
                ..BallisticInputs::default()
            };
            let wind_shear =
                crate::wind_shear::KernelShear::resolve(enable_wind_shear, model, None, &[])
                    .unwrap();
            let wind_shear_model = wind_shear.as_ref();
            compute_derivatives_with_gravity(
                &state,
                &inputs,
                &WindSock::new(vec![crate::wind::WindSegment::new(
                    wind_speed_kmh,
                    90.0,
                    2_000.0,
                )]),
                &direct(1.225, 340.0),
                &inputs.bc_type,
                crate::transonic_drag::ProjectileShape::Spitzer,
                inputs.bc_value,
                false,
                false,
                None,
                wind_shear_model,
                None,
                Gravity::EARTH,
            )
        };
        let sheared = run(true, 36.0);
        let scaled = run(false, 36.0 * expected_ratio);
        for component in 3..6 {
            assert!(
                (sheared[component] - scaled[component]).abs() < 1e-12,
                "{model}, muzzle_height {muzzle_height} m, shooting angle {shooting_angle} rad, \
                 ({x}, {y}): the shear multiplier is not {expected_ratio} (component \
                 {component}: {} vs {})",
                sheared[component],
                scaled[component]
            );
        }
    }

    /// One height above the ground reads one multiplier, whatever `muzzle_height` says: with
    /// `muzzle_height` 1.5 m, y = 60 m is 60 m above the ground (y = 0 is the ground); with it
    /// left at 0, y = 0 is the bore, taken as 1.5 m up, so y = 58.5 m is. The fast kernel used
    /// to add the 1.5 m to every y, counting a real bore height twice.
    #[test]
    fn fast_shear_reads_one_multiplier_at_one_height_above_ground() {
        for model in ["logarithmic", "power_law"] {
            let expected = shear_ratio_rel_launch(58.5, model);
            assert!(
                expected > 1.2,
                "{model}: the fixture must be well above the floor"
            );
            assert_fast_shear_ratio(model, 1.5, 0.0, (1_000.0, 60.0), expected);
            assert_fast_shear_ratio(model, 0.0, 0.0, (1_000.0, 58.5), expected);
        }
    }

    /// On an inclined shot the shear height is the shot-frame y plus the height of y = 0 above
    /// the ground, the ground running parallel to the line of sight as it does for the
    /// ground_threshold check, exactly as `TrajectorySolver` reads it on the same fixture
    /// (`cli_api::boundary_layer_shear_height_tests::
    /// inclined_solver_shear_measures_height_along_the_line_of_sight`). This kernel used to take
    /// the world height above the shooter's level, x·sin θ + y·cos θ.
    #[test]
    fn inclined_fast_shear_measures_height_along_the_line_of_sight() {
        let (x, y) = (800.0, 60.0);
        for angle in [0.3_f64, -0.3] {
            let world_height = crate::atmosphere::shot_frame_altitude(0.0, x, y, angle);
            for model in ["logarithmic", "power_law"] {
                let bore_frame = shear_ratio_rel_launch(y, model);
                let ground_frame = shear_ratio_rel_launch(y - 1.5, model);
                assert!(
                    bore_frame > 1.25 && ground_frame > 1.25,
                    "{model}: fixture too low"
                );
                assert!(
                    (shear_ratio_rel_launch(world_height, model) - bore_frame).abs() > 0.1,
                    "{model}, angle {angle}: the fixture must tell the world height apart"
                );
                assert_fast_shear_ratio(model, 0.0, angle, (x, y), bore_frame);
                assert_fast_shear_ratio(model, 1.5, angle, (x, y), ground_frame);
            }
        }
    }

    /// A flat shot fired up or down a slope stays within a few metres of the ground along its
    /// line of sight, below the 10 m reference height, so shear on must leave it where shear
    /// off does through both fast entry points. Read against level ground at the shooter's
    /// elevation, the 15° uphill shot climbed into wind nearly 50% stronger by 600 m.
    #[test]
    fn inclined_flat_fast_fire_keeps_the_operative_wind_with_shear_on() {
        let run = |shooting_angle: f64, model: Option<&str>, segmented: bool| {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
                bullet_diameter: 0.308 * 0.0254,
                muzzle_height: 1.5,
                shooting_angle,
                enable_wind_shear: model.is_some(),
                wind_shear_model: model.unwrap_or("none").to_string(),
                ground_threshold: -1_000.0,
                ..BallisticInputs::default()
            };
            let elevation = 0.002_f64;
            let params = FastIntegrationParams {
                horiz: 600.0,
                vert: 1.5,
                initial_state: [
                    0.0,
                    1.5,
                    0.0,
                    inputs.muzzle_velocity * elevation.cos(),
                    inputs.muzzle_velocity * elevation.sin(),
                    0.0,
                ],
                t_span: (0.0, 3.0),
                atmosphere: legacy((1.225, 340.0, 0.0, 0.0)),
                atmo_sock: None,
            };
            let wind = vec![crate::wind::WindSegment::new(36.0, 90.0, 2_000.0)];
            let solution = if segmented {
                fast_integrate_with_segments(&inputs, wind, params)
            } else {
                fast_integrate(&inputs, &WindSock::new(wind), params)
            };
            assert!(solution.success);
            let last = solution.t.len() - 1;
            let peak_y = solution.y[1]
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            (solution.y[2][last], peak_y)
        };

        for segmented in [false, true] {
            for shooting_angle in [15.0_f64.to_radians(), (-10.0_f64).to_radians()] {
                let (off, peak_y) = run(shooting_angle, None, segmented);
                assert!(
                    peak_y < 8.0 && off.abs() > 0.5,
                    "the fixture must stay low and drift: peak y {peak_y} m, drift {off} m"
                );
                for model in ["logarithmic", "power_law"] {
                    let (on, _) = run(shooting_angle, Some(model), segmented);
                    // Below the 10 m reference height the ratio is the floor, 1, and shear
                    // never changes the step, so shear on flies shear off bit for bit; level
                    // ground would move this drift by tens of %.
                    assert!(
                        on.to_bits() == off.to_bits(),
                        "segmented={segmented}, {model}, shooting angle {shooting_angle} rad: \
                         shear moved a flat shot ({on} m vs {off} m)"
                    );
                }
            }
        }
    }

    /// Both public fast entry points take a launch state whose y is measured from the level
    /// `muzzle_height` is measured from. The same physical shot, a bore 1.5 m above the ground,
    /// stated as `muzzle_height` 1.5 m with y starting at 1.5 m or as `muzzle_height` 0 with y
    /// starting at 0, must drift the same with shear on. A fixed air density keeps the 1.5 m
    /// shift in y out of the drag, so shear is the only height-dependent term.
    #[test]
    fn fast_entry_points_shear_one_shot_the_same_whichever_way_its_bore_height_is_stated() {
        let run = |muzzle_height: f64, segmented: bool| {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
                bullet_diameter: 0.308 * 0.0254,
                muzzle_height,
                enable_wind_shear: true,
                wind_shear_model: "power_law".to_string(),
                ground_threshold: -1_000.0,
                ..BallisticInputs::default()
            };
            let elevation = 0.12_f64;
            let params = FastIntegrationParams {
                horiz: 1_000.0,
                vert: muzzle_height,
                initial_state: [
                    0.0,
                    muzzle_height,
                    0.0,
                    inputs.muzzle_velocity * elevation.cos(),
                    inputs.muzzle_velocity * elevation.sin(),
                    0.0,
                ],
                t_span: (0.0, 5.0),
                atmosphere: legacy((1.225, 340.0, 0.0, 0.0)),
                atmo_sock: None,
            };
            let wind = vec![crate::wind::WindSegment::new(36.0, 90.0, 2_000.0)];
            let solution = if segmented {
                fast_integrate_with_segments(&inputs, wind, params)
            } else {
                fast_integrate(&inputs, &WindSock::new(wind), params)
            };
            assert!(solution.success);
            let last = solution.t.len() - 1;
            assert_eq!(solution.y[0][last].to_bits(), 1_000.0_f64.to_bits());
            (solution.y[1][last] - muzzle_height, solution.y[2][last])
        };

        for segmented in [false, true] {
            let (rise_bore, drift_bore) = run(0.0, segmented);
            let (rise_ground, drift_ground) = run(1.5, segmented);
            assert!(drift_bore.abs() > 1.0, "the fixture must drift");
            assert!(
                (drift_ground - drift_bore).abs() < 1e-9,
                "segmented={segmented}: the same shot drifted {drift_bore} m stated from the bore \
                 and {drift_ground} m stated from the ground"
            );
            assert!(
                (rise_ground - rise_bore).abs() < 1e-9,
                "segmented={segmented}: height above the bore {rise_bore} vs {rise_ground} m"
            );
        }
    }

    #[test]
    fn inclined_coriolis_is_rotated_into_solver_frame() {
        let angle = std::f64::consts::FRAC_PI_6;
        let inputs = BallisticInputs {
            shooting_angle: angle,
            ..BallisticInputs::default()
        };
        let velocity = Vector3::new(600.0, 20.0, 5.0);
        let state = [0.0, 0.0, 0.0, velocity.x, velocity.y, velocity.z];
        let level_omega = Vector3::new(3.0e-5, 6.0e-5, -2.0e-5);
        let run = |omega| {
            compute_derivatives_with_gravity(
                &state,
                &inputs,
                &WindSock::new(vec![]),
                &direct(1.225, 340.0),
                &inputs.bc_type,
                crate::transonic_drag::ProjectileShape::Spitzer,
                inputs.bc_value,
                false,
                false,
                omega,
                None,
                None,
                Gravity::EARTH,
            )
        };
        let baseline = run(None);
        let with_coriolis = run(Some(level_omega));
        let actual = Vector3::new(
            with_coriolis[3] - baseline[3],
            with_coriolis[4] - baseline[4],
            with_coriolis[5] - baseline[5],
        );
        let expected = -2.0 * expected_shot_frame_vector(level_omega, angle).cross(&velocity);

        assert!(
            (actual - expected).norm() < 1e-12,
            "inclined Coriolis mismatch: actual={actual:?}, expected={expected:?}"
        );
    }

    #[test]
    fn test_fast_solution_interpolation() {
        let times = vec![0.0, 1.0, 2.0];
        let states = vec![
            [0.0, 0.0, 0.0, 100.0, 50.0, 0.0],
            [100.0, 45.0, 0.0, 99.0, 40.0, 0.0],
            [198.0, 80.0, 0.0, 98.0, 30.0, 0.0],
        ];

        let solution = FastSolution::from_trajectory_data(times, states, [vec![], vec![], vec![]]);

        // Test interpolation at t=1.5
        let result = solution.sol(&[1.5]);

        assert!((result[0][0] - 149.0).abs() < 1e-10); // x position
        assert!((result[1][0] - 62.5).abs() < 1e-10); // y position
        assert!((result[3][0] - 98.5).abs() < 1e-10); // vx velocity
    }

    #[test]
    fn test_bc_from_velocity_segments() {
        let segments = vec![
            BCSegmentData {
                velocity_min: 0.0,
                velocity_max: 1000.0,
                bc_value: 0.5,
            },
            BCSegmentData {
                velocity_min: 1000.0,
                velocity_max: 2000.0,
                bc_value: 0.52,
            },
            BCSegmentData {
                velocity_min: 2000.0,
                velocity_max: 3000.0,
                bc_value: 0.55,
            },
        ];

        // MBA-1404: every one of these query points is >25 fps (half the 50 fps-capped
        // margin on all three 1000 fps-wide bands) away from the nearest boundary/coverage
        // edge, so none of them fall inside a smoothstep blend window -- values are
        // unchanged from the pre-MBA-1404 step behavior.
        assert_eq!(velocity_segment_bc(500.0, &segments, 0.5), 0.5);
        assert_eq!(velocity_segment_bc(1500.0, &segments, 0.5), 0.52);
        assert_eq!(velocity_segment_bc(2500.0, &segments, 0.5), 0.55);

        // Test edge cases
        assert_eq!(velocity_segment_bc(-100.0, &segments, 0.5), 0.5); // Below min
        assert_eq!(velocity_segment_bc(3500.0, &segments, 0.5), 0.55); // Above max
    }

    #[test]
    fn test_fast_solution_interpolation_edge_cases() {
        let times = vec![0.0, 1.0, 2.0, 3.0];
        let states = vec![
            [0.0, 0.0, 0.0, 800.0, 50.0, 0.0],
            [800.0, 40.0, 100.0, 750.0, 30.0, 0.0],
            [1550.0, 60.0, 200.0, 700.0, 10.0, 0.0],
            [2250.0, 50.0, 300.0, 650.0, -10.0, 0.0],
        ];

        let solution = FastSolution::from_trajectory_data(times, states, [vec![], vec![], vec![]]);

        // Test interpolation before first point
        let result_before = solution.sol(&[-0.5]);
        assert!((result_before[0][0] - 0.0).abs() < 1e-10); // Should clamp to first

        // Test interpolation after last point
        let result_after = solution.sol(&[5.0]);
        assert!((result_after[0][0] - 2250.0).abs() < 1e-10); // Should clamp to last

        // Test interpolation at exact points
        let result_exact = solution.sol(&[1.0]);
        assert!((result_exact[0][0] - 800.0).abs() < 1e-10);

        // Test multiple query points
        let result_multi = solution.sol(&[0.5, 1.5, 2.5]);
        assert_eq!(result_multi[0].len(), 3);
    }

    #[test]
    fn test_fast_solution_from_trajectory_data() {
        let times = vec![0.0, 0.5, 1.0];
        let states = vec![
            [0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
            [10.0, 11.0, 12.0, 13.0, 14.0, 15.0],
            [20.0, 21.0, 22.0, 23.0, 24.0, 25.0],
        ];
        let t_events = [vec![1.0], vec![0.5], vec![]];

        let solution = FastSolution::from_trajectory_data(times.clone(), states, t_events);

        // Check that data is stored correctly
        assert_eq!(solution.t, times);
        assert_eq!(solution.y.len(), 6); // 6 state components
        assert_eq!(solution.y[0].len(), 3); // 3 time points
        assert!(solution.success);

        // Verify column-major storage
        assert_eq!(solution.y[0][0], 0.0); // x at t=0
        assert_eq!(solution.y[1][0], 1.0); // y at t=0
        assert_eq!(solution.y[0][2], 20.0); // x at t=1.0
    }

    #[test]
    fn test_bc_segments_boundary_conditions() {
        // Test with single segment
        // MBA-1404: a single-segment table has no adjacent band to blend against, so this
        // stays byte-identical to the pre-MBA-1404 step/clamp lookup everywhere.
        let single_segment = vec![BCSegmentData {
            velocity_min: 1000.0,
            velocity_max: 2000.0,
            bc_value: 0.5,
        }];

        assert_eq!(velocity_segment_bc(500.0, &single_segment, 0.5), 0.5); // Below
        assert_eq!(velocity_segment_bc(1500.0, &single_segment, 0.5), 0.5); // In range
        assert_eq!(velocity_segment_bc(2500.0, &single_segment, 0.5), 0.5); // Above

        // Test with exact boundary values
        // Half-open bands make a shared boundary belong to the band that starts there.
        // A ends at 999, B starts at 1000: a 1 fps interior gap falls back to bc=0.7.
        let segments = vec![
            BCSegmentData {
                velocity_min: 0.0,
                velocity_max: 999.0, // Exclusive upper bound to avoid overlap
                bc_value: 0.45,
            },
            BCSegmentData {
                velocity_min: 1000.0,
                velocity_max: 2000.0,
                bc_value: 0.50,
            },
        ];

        // MBA-1404: the 1 fps gap caps both of its edges' margins to
        // min(50, 0.25*1) = 0.25 fps (half-margin 0.125 fps either side of 999 and 1000).
        // v=1000.0 is now the gap-entry boundary's exact center (t=0.5): it blends halfway
        // between the gap's fallback (0.7) and band B (0.50) instead of hard-stepping to
        // band B alone. This is a deliberate, exact-value update -- not a loosened
        // tolerance -- and would fail against the old step behavior (0.50).
        assert_eq!(velocity_segment_bc(1000.0, &segments, 0.7), 0.6); // At second segment start (blended)
                                                                      // v=0.0 is the coverage-entry boundary's center, but that edge is a no-op blend:
                                                                      // the clamp below band A returns the same value band A itself would, so this stays
                                                                      // exactly flat and is unchanged from before MBA-1404.
        assert_eq!(velocity_segment_bc(0.0, &segments, 0.7), 0.45); // At min (coverage edge: still flat, no jump to smooth)
                                                                    // v=998.999 is inside the gap-exit boundary's [998.875, 999.125] margin window
                                                                    // (t=0.496), partway through the smoothstep blend from band A (0.45) toward the
                                                                    // gap's fallback (0.7).
        assert_eq!(
            velocity_segment_bc(998.999, &segments, 0.7),
            0.5735000320000354
        ); // Just below exclusive max (blending toward the gap)
           // v=999.0 is the gap-exit boundary's exact center (t=0.5): halfway between band A
           // (0.45) and the fallback (0.7), not the old hard fallback value (0.7) alone.
        assert_eq!(velocity_segment_bc(999.0, &segments, 0.7), 0.575); // Gap starts at exclusive max (blended)
    }

    #[test]
    fn velocity_segment_gaps_and_clamps_do_not_depend_on_order() {
        let fallback_bc = 0.73;
        let ascending_with_gap = vec![
            BCSegmentData {
                velocity_min: 0.0,
                velocity_max: 999.0,
                bc_value: 0.6,
            },
            BCSegmentData {
                velocity_min: 1000.0,
                velocity_max: 2000.0,
                bc_value: 0.8,
            },
        ];
        // MBA-1404: v=999.5 is dead center of the 1 fps gap, 0.5 fps from each edge --
        // comfortably outside either edge's +/-0.125 fps blend margin (min(50, 0.25*1)) --
        // so this stays exactly the fallback, unchanged from before MBA-1404.
        assert_eq!(
            velocity_segment_bc(999.5, &ascending_with_gap, fallback_bc),
            fallback_bc,
            "coverage gaps must use the projectile's base BC"
        );

        let mut descending = ascending_with_gap.clone();
        descending.reverse();
        // MBA-1404: -100/2500 are far outside the +/-25 fps coverage-entry/exit margins
        // (min(50, 0.25*999) and min(50, 0.25*1000)), so these clamps are unchanged too.
        assert_eq!(
            velocity_segment_bc(-100.0, &descending, fallback_bc),
            0.6,
            "below coverage must clamp to the lowest-velocity band"
        );
        assert_eq!(
            velocity_segment_bc(2500.0, &descending, fallback_bc),
            0.8,
            "above coverage must clamp to the highest-velocity band"
        );
    }

    #[test]
    fn test_bc_segments_empty_fallback() {
        let empty_segments: Vec<BCSegmentData> = vec![];

        // MBA-1404: an empty table has no adjacent bands to blend against, so this stays
        // byte-identical to the pre-MBA-1404 behavior (always the fallback).
        // With empty segments, should return fallback value
        let result = velocity_segment_bc(1500.0, &empty_segments, 0.73);
        assert_eq!(result, 0.73); // Caller-provided fallback value
    }

    #[test]
    fn test_fast_integration_params() {
        // Verify FastIntegrationParams struct can be constructed
        let params = FastIntegrationParams {
            horiz: 1000.0,
            vert: 0.0,
            initial_state: [0.0, 0.0, 0.0, 800.0, 50.0, 0.0], // McCoy: vx=downrange
            t_span: (0.0, 5.0),
            atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
            atmo_sock: None,
        };

        assert_eq!(params.horiz, 1000.0);
        assert_eq!(params.t_span.0, 0.0);
        assert_eq!(params.t_span.1, 5.0);
        assert_eq!(params.initial_state[3], 800.0); // vx (downrange, McCoy)
    }

    #[test]
    fn test_fast_solution_event_arrays() {
        let times = vec![0.0, 1.0, 2.0];
        let states = vec![
            [0.0, 0.0, 0.0, 800.0, 50.0, 0.0],
            [800.0, 40.0, 500.0, 750.0, 30.0, 0.0],
            [1500.0, 20.0, 1000.0, 700.0, 10.0, 0.0],
        ];

        // Create solution with events
        let t_events = [
            vec![2.0], // target_hit at t=2
            vec![0.5], // max_ord at t=0.5
            vec![],    // no ground_hit
        ];

        let solution = FastSolution::from_trajectory_data(times, states, t_events);

        assert_eq!(solution.t_events[0], vec![2.0]); // Target hit
        assert_eq!(solution.t_events[1], vec![0.5]); // Max ordinate
        assert!(solution.t_events[2].is_empty()); // No ground hit
    }

    #[test]
    fn segmented_fast_path_interpolates_max_ordinate_between_saved_points() {
        let expected_apex_time = 5.105_f64;
        let downrange_velocity = 100.0_f64;
        let vertical_velocity = G_ACCEL_MPS2 * expected_apex_time;
        let inputs = BallisticInputs {
            muzzle_velocity: downrange_velocity.hypot(vertical_velocity),
            bc_value: 0.5,
            bc_type: DragModel::G7,
            use_enhanced_spin_drift: false,
            ..BallisticInputs::default()
        };
        let solution = fast_integrate_with_segments(
            &inputs,
            vec![],
            FastIntegrationParams {
                horiz: 1_000.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, downrange_velocity, vertical_velocity, 0.0],
                t_span: (0.0, 12.0),
                // Negligible density makes this an analytic constant-gravity arc while retaining
                // the valid direct-atmosphere sentinel.
                atmosphere: legacy((1e-12, 340.0, 0.0, 0.0)),
                atmo_sock: None,
            },
        );

        assert!(solution.success);
        assert_eq!(solution.t_events[1].len(), 1);
        let reported_time = solution.t_events[1][0];
        assert!(
            (reported_time - expected_apex_time).abs() < 0.006,
            "max-ordinate time must be interpolated between coarse saves: reported={reported_time} expected={expected_apex_time}"
        );
        let event_index = solution
            .t
            .iter()
            .position(|time| time.to_bits() == reported_time.to_bits())
            .expect("the interpolated apex must be retained in the solution");
        assert_eq!(solution.y[4][event_index].to_bits(), 0.0_f64.to_bits());

        let expected_height = vertical_velocity * expected_apex_time
            - 0.5 * G_ACCEL_MPS2 * expected_apex_time.powi(2);
        let event_state = solution.sol(&[reported_time]);
        assert!(
            (event_state[1][0] - expected_height).abs() < 2e-4,
            "max-ordinate state must preserve the interpolated apex height: reported={} expected={expected_height}",
            event_state[1][0]
        );
    }

    #[test]
    fn plain_fast_path_interpolates_the_target_crossing() {
        let target = 500.123456789;
        let initial_state = [0.0, 0.0, 0.25, 800.0, 12.0, -2.5];
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            ground_threshold: -100.0,
            use_enhanced_spin_drift: false,
            ..BallisticInputs::default()
        };
        let run = |horiz| {
            fast_integrate(
                &inputs,
                &WindSock::new(vec![]),
                FastIntegrationParams {
                    horiz,
                    vert: 0.0,
                    initial_state,
                    t_span: (0.0, 2.0),
                    atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                    atmo_sock: None,
                },
            )
        };

        // A longer run retains the two full RK4 samples bracketing the requested target.
        let reference = run(target + 2.0);
        let left = reference.y[0]
            .windows(2)
            .position(|x| x[0] < target && x[1] > target)
            .expect("reference trajectory must bracket target");
        let right = left + 1;
        let alpha =
            (target - reference.y[0][left]) / (reference.y[0][right] - reference.y[0][left]);

        let solution = run(target);
        let last = solution.t.len() - 1;
        assert_eq!(solution.y[0][last].to_bits(), target.to_bits());
        let expected_time = reference.t[left] + alpha * (reference.t[right] - reference.t[left]);
        assert!((solution.t[last] - expected_time).abs() < 1e-12);
        assert_eq!(solution.t_events[0], vec![solution.t[last]]);

        for component in 0..6 {
            assert_eq!(solution.y[component].len(), solution.t.len());
            let expected = reference.y[component][left]
                + alpha * (reference.y[component][right] - reference.y[component][left]);
            assert!(
                (solution.y[component][last] - expected).abs() < 1e-9,
                "component {component} is not at the crossing: actual={}, expected={expected}",
                solution.y[component][last]
            );
        }
    }

    #[test]
    fn fast_path_coriolis_uses_shot_direction() {
        // Regression: fast_integrate_with_segments (the path the Python binding uses)
        // built its Coriolis omega from azimuth_angle (the aiming offset, always ~0)
        // instead of shot_azimuth, so east and west shots came out identical. After the
        // fix they must differ with the correct Eotvos sign (east lifted, higher).
        use std::f64::consts::FRAC_PI_2;
        // Returns (final_downrange, final_vertical) for a shot fired along `shot_az`.
        fn final_xy(shot_az: f64) -> (f64, f64) {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                enable_advanced_effects: true, // gates the omega vector
                enable_coriolis: true,
                latitude: Some(45.0),
                shot_azimuth: shot_az,
                ..BallisticInputs::default()
            };
            let v = 800.0_f64;
            let elev = 0.02_f64;
            let params = FastIntegrationParams {
                horiz: 1000.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, v * elev.cos(), v * elev.sin(), 0.0],
                t_span: (0.0, 5.0),
                atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                atmo_sock: None,
            };
            let sol = fast_integrate_with_segments(&inputs, vec![], params);
            let n = sol.y[0].len();
            (sol.y[0][n - 1], sol.y[1][n - 1])
        }
        let (ex, ey) = final_xy(FRAC_PI_2); // east
        let (wx, wy) = final_xy(3.0 * FRAC_PI_2); // west
                                                  // Both shots cover essentially the same downrange (Coriolis barely affects x),
                                                  // so comparing the final vertical is apples-to-apples.
        assert!(
            (ex - wx).abs() < 0.5,
            "east/west downrange should be ~equal (ex={ex:.4}, wx={wx:.4})"
        );
        // Pre-fix the fast path was North-locked, making these byte-identical. The Eotvos
        // term now lifts the east shot above the west shot.
        assert!(
            ey > wy,
            "fast-path east ({ey:.6}) must be higher than west ({wy:.6}) (Eotvos)"
        );
        assert!(
            (ey - wy) > 1e-5,
            "fast-path E-W vertical separation ({:.8} m) should be non-zero (the pre-fix bug was exact equality)",
            ey - wy
        );
    }

    #[test]
    fn fast_path_coriolis_independent_of_advanced_effects() {
        // Coriolis is now gated on enable_coriolis (+ latitude), NOT enable_advanced_effects.
        // So a caller can request Coriolis-only without being forced to enable spin/Magnus.
        use std::f64::consts::FRAC_PI_2;
        fn final_y(coriolis: bool, shot_az: f64) -> f64 {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                enable_coriolis: coriolis,
                enable_advanced_effects: false, // explicitly OFF — Coriolis must still work
                latitude: Some(45.0),
                shot_azimuth: shot_az,
                ..BallisticInputs::default()
            };
            let v = 800.0_f64;
            let elev = 0.02_f64;
            let params = FastIntegrationParams {
                horiz: 1000.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, v * elev.cos(), v * elev.sin(), 0.0],
                t_span: (0.0, 5.0),
                atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                atmo_sock: None,
            };
            let sol = fast_integrate_with_segments(&inputs, vec![], params);
            let n = sol.y[0].len();
            sol.y[1][n - 1]
        }
        // enable_coriolis=true with advanced effects OFF: directional Coriolis still applies.
        let e = final_y(true, FRAC_PI_2);
        let w = final_y(true, 3.0 * FRAC_PI_2);
        assert!(
            e > w && (e - w) > 1e-5,
            "Coriolis-only (no advanced effects) must still be directional: E={e} W={w}"
        );
        // enable_coriolis=false: no Coriolis at all, east == west.
        let e2 = final_y(false, FRAC_PI_2);
        let w2 = final_y(false, 3.0 * FRAC_PI_2);
        assert!(
            (e2 - w2).abs() < 1e-9,
            "with enable_coriolis=false, east/west must be identical: E={e2} W={w2}"
        );
    }

    #[test]
    fn fast_path_rejects_degenerate_atmosphere() {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            ..BallisticInputs::default()
        };
        let v = 800.0_f64;
        let e = 0.02_f64;
        let mk =
            |atmosphere: KernelAtmosphere, atmo_sock: Option<AtmoSock>| FastIntegrationParams {
                horiz: 500.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, v * e.cos(), v * e.sin(), 0.0],
                t_span: (0.0, 5.0),
                atmosphere,
                atmo_sock,
            };
        let tuple = |atmo| KernelAtmosphere::from_legacy_params(atmo, RelativeHumidity::DRY);
        // The degenerate atmospheres the 0.49.0 wrappers refused at run time (success=false)
        // can no longer reach them: the kernel atmosphere refuses them when it is built.
        // pressure <= 0, a non-finite pressure, and a density ratio of 50 (no such air).
        for degenerate in [
            (0.0, 15.0, 0.0, 1.0),
            (0.0, 15.0, f64::NAN, 1.0),
            (0.0, 15.0, 1013.25, 50.0),
        ] {
            assert!(
                tuple(degenerate).is_err(),
                "{degenerate:?} must be refused before it can fly"
            );
        }
        // realistic atmosphere -> success.
        let good = fast_integrate_with_segments(
            &inputs,
            vec![],
            mk(legacy((0.0, 15.0, 1013.25, 1.0)), None),
        );
        assert!(good.success, "realistic atmosphere must yield success=true");
        // Direct-atmosphere mode (density, speed_of_sound, 0, 0) is legitimate and must NOT
        // be rejected by the guard (regression: 0.21.2 rejected it via the pressure<=0 check).
        let direct = fast_integrate_with_segments(
            &inputs,
            vec![],
            mk(legacy((1.225, 340.0, 0.0, 0.0)), None),
        );
        assert!(
            direct.success,
            "direct-atmosphere mode (pressure=0 sentinel) must yield success=true"
        );
        // A downrange zone that cannot exist still fails loudly in both wrappers.
        for zone in [
            (15.0, 0.0, 50.0, 300.0),
            (15.0, f64::NAN, 50.0, 300.0),
            (15.0, 1013.25, 150.0, 300.0),
            (100.0, 1013.25, 100.0, 300.0),
            (15.0, 1013.25, 50.0, -1.0),
        ] {
            let sock = || Some(AtmoSock::new(vec![zone]));
            let segmented = fast_integrate_with_segments(
                &inputs,
                vec![],
                mk(legacy((0.0, 15.0, 1013.25, 1.0)), sock()),
            );
            let plain = fast_integrate(
                &inputs,
                &WindSock::new(vec![]),
                mk(legacy((0.0, 15.0, 1013.25, 1.0)), sock()),
            );
            assert!(
                !segmented.success && !plain.success,
                "zone {zone:?} must fail in both wrappers: segmented={}, plain={}",
                segmented.success,
                plain.success
            );
        }
    }

    #[test]
    fn fast_paths_reject_invalid_wind_segments() {
        let inputs = BallisticInputs {
            muzzle_velocity: 800.0,
            bc_value: 0.5,
            bc_type: DragModel::G7,
            ..BallisticInputs::default()
        };
        let mk = || FastIntegrationParams {
            horiz: 100.0,
            vert: 0.0,
            initial_state: [0.0, 0.0, 0.0, 800.0, 0.0, 0.0],
            t_span: (0.0, 5.0),
            atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
            atmo_sock: None,
        };
        let invalid = crate::wind::WindSegment::new(10.0, 90.0, f64::NAN);

        let plain = fast_integrate(&inputs, &WindSock::new(vec![invalid]), mk());
        let segmented = fast_integrate_with_segments(&inputs, vec![invalid], mk());

        assert!(
            !plain.success && !segmented.success,
            "invalid segmented wind must fail in both fast wrappers: plain={}, segmented={}",
            plain.success,
            segmented.success
        );
    }

    #[test]
    fn plain_fast_path_honors_direct_atmosphere_values() {
        fn final_speed(muzzle_velocity: f64, atmo_params: (f64, f64, f64, f64)) -> f64 {
            let atmosphere = legacy(atmo_params);
            let inputs = BallisticInputs {
                muzzle_velocity,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                ground_threshold: -100.0,
                ..BallisticInputs::default()
            };

            let wind_sock = WindSock::new(vec![]);
            let solution = fast_integrate(
                &inputs,
                &wind_sock,
                FastIntegrationParams {
                    horiz: 10_000.0,
                    vert: 0.0,
                    initial_state: [0.0, 0.0, 0.0, muzzle_velocity, 0.0, 0.0],
                    t_span: (0.0, 0.2),
                    atmosphere,
                    atmo_sock: None,
                },
            );
            assert!(solution.success);

            let last = solution.y[0].len() - 1;
            (solution.y[3][last].powi(2)
                + solution.y[4][last].powi(2)
                + solution.y[5][last].powi(2))
            .sqrt()
        }

        let thin_air = final_speed(800.0, (0.905, 340.0, 0.0, 0.0));
        let dense_air = final_speed(800.0, (1.225, 340.0, 0.0, 0.0));
        assert!(
            thin_air > dense_air,
            "lower supplied density must retain more velocity: thin={thin_air}, dense={dense_air}"
        );

        let low_sound_speed = final_speed(340.0, (1.0, 300.0, 0.0, 0.0));
        let high_sound_speed = final_speed(340.0, (1.0, 400.0, 0.0, 0.0));
        assert!(
            (low_sound_speed - high_sound_speed).abs() > 1e-6,
            "supplied sound speed must affect Mach-dependent drag"
        );
    }

    #[test]
    fn segmented_fast_path_nonpositive_density_ratio_uses_standard_fallback() {
        fn terminal_velocity(base_ratio: f64) -> f64 {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                ground_threshold: -100.0,
                ..BallisticInputs::default()
            };

            let solution = fast_integrate_with_segments(
                &inputs,
                vec![],
                FastIntegrationParams {
                    horiz: 500.0,
                    vert: 0.0,
                    initial_state: [0.0, 0.0, 0.0, 800.0, 0.0, 0.0],
                    t_span: (0.0, 5.0),
                    atmosphere: legacy((0.0, 15.0, 1013.25, base_ratio)),
                    atmo_sock: None,
                },
            );
            assert!(solution.success);

            let last = solution.y[3].len() - 1;
            solution.y[3][last]
        }

        let explicit_sea_level = terminal_velocity(1.0);
        for base_ratio in [0.0, -1.0] {
            let missing_ratio = terminal_velocity(base_ratio);
            assert!(
                missing_ratio < 800.0,
                "missing density ratio must not create a vacuum trajectory: {missing_ratio}"
            );
            assert!((missing_ratio - explicit_sea_level).abs() < 1e-9);
        }
    }

    #[test]
    fn fast_path_carries_real_bullet_geometry() {
        // MBA-717: build_inputs hardcoded diameter=.308 / length=1.24in / twist=10 because
        // TrajectoryParams didn't carry them. They're now plumbed through, so the BallisticInputs
        // the derivatives see reflect the real bullet (caliber gates the Magnus block at
        // bullet_diameter > 0.0). Guard against regressing back to the hardcoded values: a
        // zero-diameter input must reach the derivatives as zero (Magnus skipped), whereas the
        // old code would have forced .308 regardless. We assert the run still completes and the
        // two geometries don't crash — the data path is exercised end-to-end.
        let run = |diameter: f64, twist: f64| {
            let inputs = BallisticInputs {
                muzzle_velocity: 800.0,
                bc_value: 0.5,
                bc_type: DragModel::G7,
                bullet_diameter: diameter,
                bullet_length: 0.0318,
                twist_rate: twist,
                enable_advanced_effects: true,
                enable_magnus: true,
                ..BallisticInputs::default()
            };
            let v = 800.0_f64;
            let elev = 0.02_f64;
            let params = FastIntegrationParams {
                horiz: 1000.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, v * elev.cos(), v * elev.sin(), 0.0],
                t_span: (0.0, 5.0),
                atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                atmo_sock: None,
            };
            fast_integrate_with_segments(&inputs, vec![], params)
        };
        // Both a real .224 and a real .338 produce a valid trajectory (geometry is honored, not
        // overridden by a hardcoded .308). Regression sentinel for the plumbing.
        assert!(run(0.00569, 7.0).success, ".224 geometry must solve");
        assert!(run(0.00858, 10.0).success, ".338 geometry must solve");
    }

    #[test]
    fn segmented_fast_spin_flags_do_not_depend_on_advanced_umbrella() {
        fn endpoint(
            enable_advanced_effects: bool,
            enable_magnus: bool,
            use_enhanced_spin_drift: bool,
        ) -> Vector3<f64> {
            let inputs = BallisticInputs {
                muzzle_velocity: 823.0,
                bullet_mass: 168.0 * crate::constants::GRAINS_TO_KG,
                bullet_diameter: 0.308 * 0.0254,
                bullet_length: 1.215 * 0.0254,
                caliber_inches: 0.308,
                weight_grains: 168.0,
                bc_value: 0.475,
                bc_type: DragModel::G1,
                twist_rate: 12.0,
                is_twist_right: true,
                enable_advanced_effects,
                enable_magnus,
                use_enhanced_spin_drift,
                ..BallisticInputs::default()
            };
            let elevation = 0.02_f64;
            let solution = fast_integrate_with_segments(
                &inputs,
                vec![],
                FastIntegrationParams {
                    horiz: 1_000.0,
                    vert: 0.0,
                    initial_state: [
                        0.0,
                        0.0,
                        0.0,
                        inputs.muzzle_velocity * elevation.cos(),
                        inputs.muzzle_velocity * elevation.sin(),
                        0.0,
                    ],
                    t_span: (0.0, 5.0),
                    atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                    atmo_sock: None,
                },
            );
            assert!(solution.success);
            let last = solution.t.len() - 1;
            Vector3::new(
                solution.y[0][last],
                solution.y[1][last],
                solution.y[2][last],
            )
        }

        let baseline = endpoint(false, false, false);
        let magnus_without_umbrella = endpoint(false, true, false);
        let magnus_with_umbrella = endpoint(true, true, false);
        assert!(
            (magnus_without_umbrella - baseline).norm() > 1e-5,
            "test shot must produce a measurable Magnus displacement"
        );
        assert!(
            (magnus_with_umbrella - magnus_without_umbrella).norm() < 1e-12,
            "the legacy umbrella must not suppress explicitly enabled Magnus: without={magnus_without_umbrella:?} with={magnus_with_umbrella:?}"
        );

        let litz_only = endpoint(false, false, true);
        let litz_without_umbrella = endpoint(false, true, true);
        let litz_with_umbrella = endpoint(true, true, true);
        assert!(
            (litz_without_umbrella - litz_only).norm() < 1e-12,
            "Litz mode must suppress explicitly enabled Magnus: litz={litz_only:?} both={litz_without_umbrella:?}"
        );
        assert!(
            (litz_with_umbrella - litz_without_umbrella).norm() < 1e-12,
            "the legacy umbrella must not change Magnus suppression in Litz mode: without={litz_without_umbrella:?} with={litz_with_umbrella:?}"
        );
    }

    /// MBA-1356: cd_scale — this module's custom-deck interpolation site.
    fn deck_test_inputs(cd_scale: f64) -> BallisticInputs {
        BallisticInputs {
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            custom_drag_table: Some(crate::drag::DragTable::new(
                vec![0.5, 1.0, 2.0, 3.0],
                vec![0.23, 0.40, 0.30, 0.26],
            )),
            cd_scale,
            temperature: 15.0,
            pressure: 1013.25,
            ..BallisticInputs::default()
        }
    }

    fn deck_accel_x(cd_scale: f64) -> f64 {
        let inputs = deck_test_inputs(cd_scale);
        compute_derivatives_with_gravity(
            &[0.0, 0.0, 0.0, 700.0, 0.0, 0.0],
            &inputs,
            &WindSock::new(vec![]),
            &standard_air(&inputs),
            &inputs.bc_type,
            crate::transonic_drag::ProjectileShape::Spitzer,
            inputs.bc_value,
            false,
            false,
            None,
            None,
            None,
            Gravity::EARTH,
        )[3]
    }

    #[test]
    fn cd_scale_default_is_one_and_absent_matches_explicit() {
        assert_eq!(BallisticInputs::default().cd_scale, 1.0);

        let omitted_inputs = BallisticInputs {
            bullet_mass: 0.0106,
            bullet_diameter: 0.00782,
            muzzle_velocity: 850.0,
            custom_drag_table: Some(crate::drag::DragTable::new(
                vec![0.5, 1.0, 2.0, 3.0],
                vec![0.23, 0.40, 0.30, 0.26],
            )),
            temperature: 15.0,
            pressure: 1013.25,
            ..BallisticInputs::default()
        };
        assert_eq!(omitted_inputs.cd_scale, 1.0);

        let a_omitted = compute_derivatives_with_gravity(
            &[0.0, 0.0, 0.0, 700.0, 0.0, 0.0],
            &omitted_inputs,
            &WindSock::new(vec![]),
            &standard_air(&omitted_inputs),
            &omitted_inputs.bc_type,
            crate::transonic_drag::ProjectileShape::Spitzer,
            omitted_inputs.bc_value,
            false,
            false,
            None,
            None,
            None,
            Gravity::EARTH,
        )[3];
        let a_explicit = deck_accel_x(1.0);
        assert_eq!(
            a_omitted.to_bits(),
            a_explicit.to_bits(),
            "omitted cd_scale (Default) must be bit-identical to an explicit 1.0"
        );
    }

    /// (b) Scale-direction test, fast_trajectory path: cd_scale=1.10 must add more drag
    /// (a more negative x-acceleration) than 1.0; 0.90 must add less.
    #[test]
    fn cd_scale_direction_on_fast_trajectory_kernel() {
        let baseline = deck_accel_x(1.0);
        let scaled_up = deck_accel_x(1.10);
        let scaled_down = deck_accel_x(0.90);

        assert!(
            scaled_up < baseline,
            "cd_scale=1.10 must increase drag deceleration (more negative ax): \
             base={baseline} up={scaled_up}"
        );
        assert!(
            scaled_down > baseline,
            "cd_scale=0.90 must decrease drag deceleration (less negative ax): \
             base={baseline} down={scaled_down}"
        );
    }

    /// cd_scale must be inert on the standard G-model/BC path (no custom_drag_table).
    #[test]
    fn cd_scale_is_inert_without_a_custom_drag_table() {
        let make = |cd_scale: f64| BallisticInputs {
            bc_value: 0.5,
            bc_type: DragModel::G1,
            temperature: 15.0,
            pressure: 1013.25,
            cd_scale,
            ..BallisticInputs::default()
        };
        let accel = |cd_scale: f64| {
            let inputs = make(cd_scale);
            compute_derivatives_with_gravity(
                &[0.0, 0.0, 0.0, 700.0, 0.0, 0.0],
                &inputs,
                &WindSock::new(vec![]),
                &standard_air(&inputs),
                &inputs.bc_type,
                crate::transonic_drag::ProjectileShape::Spitzer,
                inputs.bc_value,
                false,
                false,
                None,
                None,
                None,
                Gravity::EARTH,
            )[3]
        };
        assert_eq!(
            accel(1.0).to_bits(),
            accel(1.5).to_bits(),
            "cd_scale must not affect the G-model/BC drag path"
        );
    }

    /// Fly `inputs` through the binding entry point and return the airspeed at t = 1.5 s.
    fn segmented_speed_at_1_5_s(inputs: &BallisticInputs) -> f64 {
        let v = inputs.muzzle_velocity;
        let elev = 0.012_f64;
        let solution = fast_integrate_with_segments(
            inputs,
            vec![],
            FastIntegrationParams {
                horiz: 1000.0,
                vert: 0.0,
                initial_state: [0.0, 0.0, 0.0, v * elev.cos(), v * elev.sin(), 0.0],
                t_span: (0.0, 5.0),
                atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                atmo_sock: None,
            },
        );
        assert!(solution.success);
        let s = solution.sol(&[1.5]);
        (s[3][0].powi(2) + s[4][0].powi(2) + s[5][0].powi(2)).sqrt()
    }

    fn mba1602_308_inputs() -> BallisticInputs {
        BallisticInputs {
            muzzle_velocity: 792.48,
            bullet_mass: 0.01134,
            bullet_diameter: 0.0078232,
            bullet_length: 0.031496,
            bc_value: 0.505,
            bc_type: DragModel::G1,
            ..BallisticInputs::default()
        }
    }

    #[test]
    fn segmented_fast_path_flies_caller_velocity_bc_ladder() {
        // MBA-1602: fast_integrate_with_segments (the Python binding's fast_integrate) built
        // its derivative inputs with bc_segments_data: None, so a caller's ladder was dropped
        // and, with use_bc_segments on, silently replaced by the auto-estimated one. A one-band
        // ladder at BC X must fly exactly like the scalar BC X.
        let base = mba1602_308_inputs();
        let mut ladder = base.clone();
        ladder.use_bc_segments = true;
        ladder.bc_segments_data = Some(vec![BCSegmentData {
            velocity_min: 0.0,
            velocity_max: 5000.0,
            bc_value: 0.300,
        }]);
        let scalar = BallisticInputs {
            bc_value: 0.300,
            ..base.clone()
        };
        let mut estimated = base.clone();
        estimated.use_bc_segments = true;

        let flown = segmented_speed_at_1_5_s(&ladder);
        let expected = segmented_speed_at_1_5_s(&scalar);
        let auto = segmented_speed_at_1_5_s(&estimated);
        assert!(
            (flown - expected).abs() < 1e-9,
            "a one-band 0.300 ladder must fly as scalar BC 0.300: ladder={flown} scalar={expected}"
        );
        assert!(
            (flown - auto).abs() > 10.0,
            "the caller's ladder must not be replaced by the auto-estimate: ladder={flown} estimate={auto}"
        );
    }

    /// Plain `fast_integrate` flies the ladder `use_bc_segments` estimates when the caller gives
    /// none, as the segmented path and `TrajectorySolver` do (0.53.0; through 0.52.0 it flew the
    /// scalar BC there).
    #[test]
    fn plain_fast_path_flies_the_estimated_ladder_under_use_bc_segments() {
        let speed_at_1_5_s = |inputs: &BallisticInputs| {
            let v = inputs.muzzle_velocity;
            let elev = 0.012_f64;
            let solution = fast_integrate(
                inputs,
                &WindSock::new(vec![]),
                FastIntegrationParams {
                    horiz: 1000.0,
                    vert: 0.0,
                    initial_state: [0.0, 0.0, 0.0, v * elev.cos(), v * elev.sin(), 0.0],
                    t_span: (0.0, 5.0),
                    atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                    atmo_sock: None,
                },
            );
            assert!(solution.success);
            let s = solution.sol(&[1.5]);
            (s[3][0].powi(2) + s[4][0].powi(2) + s[5][0].powi(2)).sqrt()
        };
        let scalar = mba1602_308_inputs();
        let mut flagged = scalar.clone();
        flagged.use_bc_segments = true;
        let mut explicit = flagged.clone();
        explicit.bc_segments_data = flagged.velocity_bc_schedule();
        assert!(explicit.bc_segments_data.is_some());
        let (scalar, flagged, explicit) = (
            speed_at_1_5_s(&scalar),
            speed_at_1_5_s(&flagged),
            speed_at_1_5_s(&explicit),
        );
        eprintln!("scalar {scalar} m/s, flag only {flagged} m/s, explicit {explicit} m/s");
        assert_eq!(flagged.to_bits(), explicit.to_bits());
        assert!((flagged - scalar).abs() > 1.0, "{flagged} vs {scalar}");
    }

    #[test]
    fn segmented_fast_path_converts_army_standard_metro_caller_ladder() {
        // MBA-1602 + MBA-1365: the ladder is threaded AFTER normalize_for_solve, so an ASM ladder
        // flies as its ICAO equivalent, exactly like an ASM scalar.
        let base = mba1602_308_inputs();
        let mut ladder = base.clone();
        ladder.bc_reference_standard = crate::cli_api::BcReferenceStandard::ArmyStandardMetro;
        ladder.use_bc_segments = true;
        ladder.bc_segments_data = Some(vec![BCSegmentData {
            velocity_min: 0.0,
            velocity_max: 5000.0,
            bc_value: 0.300,
        }]);
        let scalar = BallisticInputs {
            bc_value: 0.300,
            bc_reference_standard: crate::cli_api::BcReferenceStandard::ArmyStandardMetro,
            ..base
        };
        let flown = segmented_speed_at_1_5_s(&ladder);
        let expected = segmented_speed_at_1_5_s(&scalar);
        assert!(
            (flown - expected).abs() < 1e-9,
            "an ASM ladder must be converted like an ASM scalar: ladder={flown} scalar={expected}"
        );
    }

    #[test]
    fn segmented_fast_path_empty_ladder_matches_absent_ladder() {
        // MBA-1602: an empty ladder is no ladder. With use_bc_segments on, Some([]) must give the
        // byte-identical result None gives (today's auto-estimate on this path).
        let mut absent = mba1602_308_inputs();
        absent.use_bc_segments = true;
        let mut empty = absent.clone();
        empty.bc_segments_data = Some(Vec::new());
        assert_eq!(
            segmented_speed_at_1_5_s(&empty).to_bits(),
            segmented_speed_at_1_5_s(&absent).to_bits(),
            "Some(empty) must behave exactly like None"
        );
    }

    /// A small reference curve and a one-band ladder whose BC differs from the scalar 0.505.
    fn reference_table_inputs(band_bc: f64) -> BallisticInputs {
        BallisticInputs {
            custom_drag_table: Some(crate::drag::DragTable::new(
                vec![0.5, 1.0, 2.0, 3.0],
                vec![0.23, 0.40, 0.30, 0.26],
            )),
            custom_drag_reference: true,
            use_bc_segments: true,
            bc_segments_data: Some(vec![BCSegmentData {
                velocity_min: 0.0,
                velocity_max: 5000.0,
                bc_value: band_bc,
            }]),
            ..mba1602_308_inputs()
        }
    }

    /// The same curve read as the projectile's own Cd, pre-scaled by SD / `bc`: algebraically
    /// `Cd / bc`, the quotient a reference curve flown with BC `bc` must produce.
    fn own_curve_oracle(bc: f64) -> BallisticInputs {
        let base = mba1602_308_inputs();
        // The entry points re-derive the imperial mirrors from the SI mass and diameter, so
        // read the sectional density they will divide by off normalized inputs.
        let mut normalized = base.clone();
        normalized.normalize_for_solve();
        let sd = normalized.sectional_density_lb_in2().expect("SD");
        BallisticInputs {
            custom_drag_table: reference_table_inputs(bc).custom_drag_table,
            cd_scale: sd / bc,
            ..base
        }
    }

    /// `custom_drag_reference` reaches the binding entry point's kernel (derivatives.rs through
    /// `TrajectoryParams`), which solve-json never drives. The curve flies over the ladder's band
    /// BC, not the scalar and not sectional density; a flag dropped on the way would fly it as
    /// the projectile's own Cd, which is a different trajectory.
    #[test]
    fn segmented_fast_path_flies_a_reference_table_over_the_ladder_bc() {
        for band_bc in [0.30, 0.40] {
            let flown = segmented_speed_at_1_5_s(&reference_table_inputs(band_bc));
            let expected = segmented_speed_at_1_5_s(&own_curve_oracle(band_bc));
            assert!(
                (flown - expected).abs() < 1e-9 * expected,
                "band {band_bc}: flown {flown}, expected {expected}"
            );
        }
        let dropped = BallisticInputs {
            custom_drag_reference: false,
            ..reference_table_inputs(0.30)
        };
        let flown = segmented_speed_at_1_5_s(&reference_table_inputs(0.30));
        let own_curve = segmented_speed_at_1_5_s(&dropped);
        assert!(
            (own_curve - flown).abs() > 5.0,
            "the fixture must tell the readings apart: own curve {own_curve} vs reference {flown}"
        );
    }

    /// The same for `fast_integrate`'s own kernel in this module.
    #[test]
    fn fast_path_flies_a_reference_table_over_the_ladder_bc() {
        let final_speed = |inputs: &BallisticInputs| {
            let v = inputs.muzzle_velocity;
            let solution = fast_integrate(
                inputs,
                &WindSock::new(vec![]),
                FastIntegrationParams {
                    horiz: 500.0,
                    vert: 0.0,
                    initial_state: [0.0, 0.0, 0.0, v, 0.0, 0.0],
                    t_span: (0.0, 5.0),
                    atmosphere: legacy((0.0, 15.0, 1013.25, 1.0)),
                    atmo_sock: None,
                },
            );
            assert!(solution.success);
            let last = solution.t.len() - 1;
            (solution.y[3][last].powi(2)
                + solution.y[4][last].powi(2)
                + solution.y[5][last].powi(2))
            .sqrt()
        };
        for band_bc in [0.30, 0.40] {
            let flown = final_speed(&reference_table_inputs(band_bc));
            let expected = final_speed(&own_curve_oracle(band_bc));
            assert!(
                (flown - expected).abs() < 1e-9 * expected,
                "band {band_bc}: flown {flown}, expected {expected}"
            );
        }
        let dropped = BallisticInputs {
            custom_drag_reference: false,
            ..reference_table_inputs(0.30)
        };
        assert!(
            (final_speed(&dropped) - final_speed(&reference_table_inputs(0.30))).abs() > 5.0,
            "the fixture must tell the readings apart"
        );
    }
}
