//! A rifle's zero never carries the shot's Coriolis. The CLI's `trajectory --auto-zero` has always
//! solved its zero without it (its zero inputs never set Coriolis), and the browser terminal strips
//! it. Every other engine entry point that solves a zero in order to fly a shot now does the same,
//! so each one is pinned here to the CLI's `--auto-zero` number for the same load: `solve_v1` (and
//! `solve-json`, the bridge's `solve` and the perturbation kernel, which share its zero), the
//! `calculate_zero_angle*` functions, and the C ABI's zero.
//!
//! The load: 2700 ft/s, G1 0.475, 168 gr, 0.308 in, 2 in sight height, zeroed at 100 yd, shot
//! East at 45 degrees north with Coriolis on, ICAO sea-level air.
//!
//! No test here reaches the network: every CLI run has a private, empty `HOME`, stdin closed and
//! every proxy variable pointed at a closed local port, and none of these commands calls the API.

use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

use ballistics_engine::{
    calculate_zero_angle_with_conditions, calculate_zero_angle_with_station_presence, solve_v1,
    AtmosphericConditions, BallisticInputs, DragModel, SolveRequestV1, StationAtmospherePresence,
    WindConditions,
};
use serde_json::{json, Value};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const MV_MPS: f64 = 2700.0 * 0.3048;
const MASS_KG: f64 = 168.0 * 0.00006479891;
const DIAMETER_M: f64 = 0.308 * 0.0254;
const SIGHT_HEIGHT_M: f64 = 2.0 * 0.0254;
const ZERO_M: f64 = 100.0 * 0.9144;
const LATITUDE_DEG: f64 = 45.0;
const SHOT_AZIMUTH_DEG: f64 = 90.0;

fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-zero-without-coriolis-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn cli(args: &[&str], stdin: Option<&str>) -> String {
    let home = private_home();
    let mut command = Command::new(BIN);
    command
        .env("HOME", &home)
        .env_remove("NO_PROXY")
        .env_remove("no_proxy")
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .args(args);
    for proxy in [
        "ALL_PROXY",
        "all_proxy",
        "HTTPS_PROXY",
        "https_proxy",
        "HTTP_PROXY",
        "http_proxy",
    ] {
        command.env(proxy, "http://127.0.0.1:9");
    }
    command.stdin(if stdin.is_some() {
        Stdio::piped()
    } else {
        Stdio::null()
    });
    let mut child = command.spawn().expect("run the CLI");
    if let Some(text) = stdin {
        use std::io::Write;
        child
            .stdin
            .take()
            .unwrap()
            .write_all(text.as_bytes())
            .unwrap();
    }
    let out = child.wait_with_output().expect("CLI output");
    assert!(
        out.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        std::fs::read_dir(&home).unwrap().count(),
        0,
        "{args:?} wrote to HOME"
    );
    String::from_utf8(out.stdout).unwrap()
}

/// The CLI's `trajectory --auto-zero` zero for the load, in degrees, with the given extra flags.
fn cli_auto_zero_deg(extra: &[&str]) -> f64 {
    let mut args = vec![
        "trajectory",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "--drag-model",
        "g1",
        "--sight-height",
        "2",
        "--auto-zero",
        "100",
        "--max-range",
        "600",
        "-o",
        "json",
    ];
    args.extend_from_slice(extra);
    let out: Value = serde_json::from_str(&cli(&args, None)).expect("trajectory JSON");
    out["zero_angle_degrees"]
        .as_f64()
        .expect("zero_angle_degrees")
}

const CORIOLIS_FLAGS: [&str; 5] = [
    "--enable-coriolis",
    "--latitude",
    "45",
    "--shot-direction",
    "90",
];

/// The CLI's zero for the Coriolis shot, after checking that the CLI's own rule holds: the same
/// number with Coriolis off.
fn cli_reference_deg() -> f64 {
    let with = cli_auto_zero_deg(&CORIOLIS_FLAGS);
    let without = cli_auto_zero_deg(&[]);
    assert_eq!(
        with, without,
        "the CLI's auto-zero never carries the shot's Coriolis"
    );
    with
}

fn assert_cli_zero(what: &str, got_deg: f64, cli_deg: f64) {
    // The shot's Coriolis moved this zero by about 3.5e-4 degrees; the paths below now land on
    // the CLI's number to round-off.
    assert!(
        (got_deg - cli_deg).abs() < 1e-9,
        "{what}: zero {got_deg:.12} deg, the CLI's --auto-zero is {cli_deg:.12} deg"
    );
}

/// The solve-json request for the load, with Coriolis on and the zero solved (or, with
/// `muzzle_angle_rad`, supplied).
fn solve_request(zero: Option<f64>, muzzle_angle_rad: Option<f64>) -> Value {
    let mut shot = json!({
        "max_range_m": 600.0,
        "shot_azimuth_rad": SHOT_AZIMUTH_DEG.to_radians(),
    });
    if let Some(zero) = zero {
        shot["zero_distance_m"] = json!(zero);
    }
    if let Some(angle) = muzzle_angle_rad {
        shot["muzzle_angle_rad"] = json!(angle);
    }
    json!({
        "schema_version": 1,
        "projectile": {
            "mass_kg": MASS_KG,
            "diameter_m": DIAMETER_M,
            "drag_model": "G1",
            "ballistic_coefficient": 0.475
        },
        "rifle": {"muzzle_velocity_mps": MV_MPS, "sight_height_m": SIGHT_HEIGHT_M},
        "shot": shot,
        "atmosphere": {"altitude_m": 0.0, "latitude_rad": LATITUDE_DEG.to_radians()},
        "wind": {"speed_mps": 0.0, "direction_from_rad": 0.0},
        "solver": {"method": "rk4", "time_step_s": 0.001},
        "effects": {"coriolis": true},
        "sampling": {"interval_m": 91.44}
    })
}

fn decode(value: &Value) -> SolveRequestV1 {
    serde_json::from_value(value.clone()).expect("a valid solve request")
}

#[test]
fn solve_v1_zeroes_a_coriolis_shot_where_the_cli_does() {
    let cli_deg = cli_reference_deg();
    let success = solve_v1(decode(&solve_request(Some(ZERO_M), None))).expect("solve");
    assert!(success.resolved_request.effects.coriolis);
    assert_cli_zero(
        "solve_v1",
        success.resolved_request.shot.muzzle_angle_rad.to_degrees(),
        cli_deg,
    );
}

#[test]
fn solve_json_on_the_cli_zeroes_a_coriolis_shot_where_trajectory_does() {
    let cli_deg = cli_reference_deg();
    let out: Value = serde_json::from_str(&cli(
        &["solve-json"],
        Some(&solve_request(Some(ZERO_M), None).to_string()),
    ))
    .expect("solve-json output");
    assert_eq!(out["status"], "ok", "{out}");
    assert_eq!(out["resolved_request"]["effects"]["coriolis"], true);
    let angle = out["resolved_request"]["shot"]["muzzle_angle_rad"]
        .as_f64()
        .expect("muzzle_angle_rad");
    assert_cli_zero("solve-json", angle.to_degrees(), cli_deg);
}

#[cfg(feature = "bridge")]
#[test]
fn the_bridge_solve_zeroes_a_coriolis_shot_where_the_cli_does() {
    let cli_deg = cli_reference_deg();
    let request = json!({
        "api_version": 1,
        "command": "solve",
        "request": solve_request(Some(ZERO_M), None),
    });
    let out: Value = serde_json::from_str(&ballistics_engine::bridge::bridge_call(
        &request.to_string(),
    ))
    .expect("bridge JSON");
    assert_eq!(out["ok"], true, "{out}");
    let angle = out["result"]["resolved_request"]["shot"]["muzzle_angle_rad"]
        .as_f64()
        .expect("muzzle_angle_rad");
    assert_cli_zero("bridge solve", angle.to_degrees(), cli_deg);
}

#[test]
fn the_perturbation_kernel_flies_the_coriolis_shot_from_the_clis_zero() {
    // The kernel shares solve_v1's zero but keeps no angle, so compare what it flies: the shot
    // with the zero searched must be the shot launched at the CLI's zero.
    let cli_deg = cli_reference_deg();
    let ranges = [182.88, 365.76, 548.64];
    let searched = ballistics_engine::perturbation::evaluate(
        &decode(&solve_request(Some(ZERO_M), None)),
        &ranges,
    )
    .expect("searched zero");
    let pinned = ballistics_engine::perturbation::evaluate(
        &decode(&solve_request(None, Some(cli_deg.to_radians()))),
        &ranges,
    )
    .expect("the CLI's zero");
    for (s, p) in searched.iter().zip(&pinned) {
        assert!(
            (s.drop_m - p.drop_m).abs() < 1e-6,
            "drop at {} m: searched zero {} m, the CLI's zero {} m",
            s.range_m,
            s.drop_m,
            p.drop_m
        );
        assert!(
            (s.windage_m - p.windage_m).abs() < 1e-9,
            "windage at {} m: searched zero {} m, the CLI's zero {} m",
            s.range_m,
            s.windage_m,
            p.windage_m
        );
    }
}

fn coriolis_inputs() -> BallisticInputs {
    BallisticInputs {
        muzzle_velocity: MV_MPS,
        bc_value: 0.475,
        bc_type: DragModel::G1,
        bullet_mass: MASS_KG,
        bullet_diameter: DIAMETER_M,
        sight_height: SIGHT_HEIGHT_M,
        use_rk4: true,
        enable_coriolis: true,
        latitude: Some(LATITUDE_DEG),
        shot_azimuth: SHOT_AZIMUTH_DEG.to_radians(),
        ..Default::default()
    }
}

fn sea_level() -> AtmosphericConditions {
    AtmosphericConditions {
        temperature: 15.0,
        pressure: 1013.25,
        humidity: 50.0,
        altitude: 0.0,
    }
}

#[test]
fn the_zero_angle_functions_zero_a_coriolis_shot_where_the_cli_does() {
    let cli_deg = cli_reference_deg();
    let conditions = calculate_zero_angle_with_conditions(
        coriolis_inputs(),
        ZERO_M,
        SIGHT_HEIGHT_M,
        WindConditions::default(),
        sea_level(),
    )
    .expect("zero");
    assert_cli_zero(
        "calculate_zero_angle_with_conditions",
        conditions.to_degrees(),
        cli_deg,
    );
    let presence = calculate_zero_angle_with_station_presence(
        coriolis_inputs(),
        ZERO_M,
        SIGHT_HEIGHT_M,
        WindConditions::default(),
        sea_level(),
        StationAtmospherePresence::BOTH,
    )
    .expect("zero");
    assert_cli_zero(
        "calculate_zero_angle_with_station_presence",
        presence.to_degrees(),
        cli_deg,
    );
}

#[test]
fn rifle_zero_inputs_leave_out_only_the_shots_coriolis() {
    let shot = BallisticInputs {
        shooting_angle: 0.1,
        cant_angle: 0.05,
        enable_magnus: true,
        ..coriolis_inputs()
    };
    let zero = shot.rifle_zero_inputs();
    assert!(!zero.enable_coriolis);
    assert_eq!(zero.latitude, None);
    assert_eq!(zero.shot_azimuth, 0.0);
    // Slope, cant and every other effect are the zero search's own business, not this rule's.
    assert_eq!(zero.shooting_angle, shot.shooting_angle);
    assert_eq!(zero.cant_angle, shot.cant_angle);
    assert!(zero.enable_magnus);
    assert_eq!(zero.muzzle_velocity, shot.muzzle_velocity);
}

#[cfg(feature = "ffi")]
#[test]
fn the_c_abi_zeroes_a_coriolis_shot_where_the_cli_does() {
    use ballistics_engine::ffi::{
        ballistics_calculate_zero_angle, FFIAtmosphericConditions, FFIBallisticInputs,
    };
    let cli_deg = cli_reference_deg();
    let inputs = FFIBallisticInputs {
        muzzle_velocity: MV_MPS,
        muzzle_angle: 0.0,
        bc_value: 0.475,
        bullet_mass: MASS_KG,
        bullet_diameter: DIAMETER_M,
        bc_type: 0,
        sight_height: SIGHT_HEIGHT_M,
        target_distance: 548.64,
        temperature: 15.0,
        twist_rate: 12.0,
        is_twist_right: 1,
        shooting_angle: 0.0,
        altitude: 0.0,
        latitude: LATITUDE_DEG,
        azimuth_angle: 0.0,
        use_rk4: 1,
        use_adaptive_rk45: 0,
        enable_wind_shear: 0,
        enable_trajectory_sampling: 0,
        sample_interval: 10.0,
        enable_pitch_damping: 0,
        enable_precession_nutation: 0,
        enable_spin_drift: 0,
        enable_magnus: 0,
        enable_coriolis: 1,
        shot_azimuth: SHOT_AZIMUTH_DEG.to_radians(),
        cant_angle: 0.0,
        zero_poi_vertical: 0.0,
        zero_poi_horizontal: 0.0,
        sight_offset_lateral: 0.0,
    };
    let atmosphere = FFIAtmosphericConditions {
        temperature: 15.0,
        pressure: 1013.25,
        humidity: 50.0,
        altitude: 0.0,
    };
    // SAFETY: both pointers are to live locals; a null wind is calm air.
    let angle =
        unsafe { ballistics_calculate_zero_angle(&inputs, std::ptr::null(), &atmosphere, ZERO_M) };
    assert_cli_zero(
        "ballistics_calculate_zero_angle",
        angle.to_degrees(),
        cli_deg,
    );
}
