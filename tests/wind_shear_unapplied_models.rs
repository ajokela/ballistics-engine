//! A wind shear model is applied or refused, never accepted and left out. `ekman_spiral` and
//! `custom_layers` used to be accepted by the CLI, solve-json and the solver and then flew the
//! wind exactly as entered, bit-identical to `none`. No solver applies them, so every surface
//! refuses them now with one reason ([`unapplied_wind_shear_model_reason`]), and the models it
//! does apply, `logarithmic` and `power_law`, still move the shot.
//!
//! No test here reaches the network: every CLI run has a private, empty `HOME`, stdin closed and
//! every proxy variable pointed at a closed local port, and the online run is refused before any
//! request.

use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

use ballistics_engine::wind_shear::unapplied_wind_shear_model_reason;
use ballistics_engine::{
    AtmosphericConditions, BallisticInputs, DragModel, TrajectorySolver, WindConditions,
};
use serde_json::Value;

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-wind-shear-unapplied-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

struct Run {
    code: Option<i32>,
    stdout: String,
    stderr: String,
}

fn run(args: &[&str]) -> Run {
    let home = private_home();
    let mut command = Command::new(BIN);
    command
        .env("HOME", &home)
        .env_remove("NO_PROXY")
        .env_remove("no_proxy")
        .stdin(Stdio::null())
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
    let out = command.output().expect("run the CLI");
    assert_eq!(
        std::fs::read_dir(&home).unwrap().count(),
        0,
        "{args:?} wrote to HOME"
    );
    Run {
        code: out.status.code(),
        stdout: String::from_utf8(out.stdout).unwrap(),
        stderr: String::from_utf8(out.stderr).unwrap(),
    }
}

const SHOT: [&str; 18] = [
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
    "--angle",
    "2",
    "--wind-speed",
    "10",
    "--wind-direction",
    "90",
    "--ignore-ground-impact",
];

fn with(extra: &[&'static str]) -> Vec<&'static str> {
    let mut args = SHOT.to_vec();
    args.extend_from_slice(extra);
    args
}

#[test]
fn the_cli_refuses_the_models_no_solver_applies_in_the_engines_words() {
    for (typed, canonical) in [
        ("ekman_spiral", "ekman_spiral"),
        ("ekman", "ekman_spiral"),
        ("Ekman-Spiral", "ekman_spiral"),
        ("custom_layers", "custom_layers"),
        ("custom", "custom_layers"),
    ] {
        let reason = unapplied_wind_shear_model_reason(canonical).expect("refused");
        for enable in [true, false] {
            let mut args = with(&["--max-range", "1200", "--wind-shear-model", typed]);
            if enable {
                args.push("--enable-wind-shear");
            }
            let out = run(&args);
            assert_eq!(
                out.code,
                Some(1),
                "{typed} (shear {enable}): {}",
                out.stderr
            );
            assert_eq!(out.stdout, "", "{typed} (shear {enable})");
            assert_eq!(
                out.stderr,
                format!("Error: {reason}\n"),
                "{typed} (shear {enable})"
            );
        }
    }
}

#[cfg(feature = "online")]
#[test]
fn the_cli_refuses_them_before_any_online_request() {
    let reason = unapplied_wind_shear_model_reason("ekman_spiral").unwrap();
    let out = run(&with(&[
        "--max-range",
        "1200",
        "--enable-wind-shear",
        "--wind-shear-model",
        "ekman_spiral",
        "--online",
    ]));
    assert_eq!(out.code, Some(1), "{}", out.stderr);
    assert_eq!(out.stdout, "");
    assert_eq!(out.stderr, format!("Error: {reason}\n"));
}

#[test]
fn the_cli_lists_only_the_applied_models() {
    let out = run(&with(&["--wind-shear-model", "bogus"]));
    assert_eq!(out.code, Some(2), "{}", out.stderr);
    assert!(
        out.stderr
            .contains("[possible values: none, logarithmic, power_law]"),
        "{}",
        out.stderr
    );
}

/// The applied models still move the shot. Lateral at 1200 yd for a .308 168 gr G1 0.475 at
/// 2700 ft/s launched at 2 degrees in a 10 mph full-value crosswind (apex about 22 m): `none`
/// -4.4077 yd, `power_law` -4.6462, `logarithmic` -4.6824.
#[test]
fn the_applied_models_move_the_shot() {
    let lateral_yd = |extra: &[&'static str]| -> f64 {
        let mut args = with(&["--max-range", "1200", "--full", "-o", "json"]);
        args.extend_from_slice(extra);
        let out = run(&args);
        assert_eq!(out.code, Some(0), "{extra:?}: {}", out.stderr);
        let doc: Value = serde_json::from_str(&out.stdout).expect("trajectory JSON");
        doc["trajectory"]
            .as_array()
            .and_then(|points| points.last())
            .and_then(|last| last["x"].as_f64())
            .expect("lateral at the last point")
    };
    let unsheared = lateral_yd(&[]);
    for (extra, expected) in [
        (
            &["--enable-wind-shear", "--wind-shear-model", "none"][..],
            -4.407711517266123,
        ),
        (&["--enable-wind-shear"][..], -4.646234874802387),
        (
            &["--enable-wind-shear", "--wind-shear-model", "logarithmic"][..],
            -4.682414983281403,
        ),
    ] {
        let lateral = lateral_yd(extra);
        assert!(
            (lateral - expected).abs() < 1e-9,
            "{extra:?}: lateral {lateral} yd, expected {expected}"
        );
    }
    assert_eq!(
        lateral_yd(&["--enable-wind-shear", "--wind-shear-model", "none"]),
        unsheared
    );
}

fn shot_inputs(model: &str, enable_wind_shear: bool) -> BallisticInputs {
    BallisticInputs {
        muzzle_velocity: 2700.0 * 0.3048,
        muzzle_angle: 2.0_f64.to_radians(),
        bc_value: 0.475,
        bc_type: DragModel::G1,
        bullet_mass: 168.0 * 0.00006479891,
        bullet_diameter: 0.308 * 0.0254,
        enable_wind_shear,
        wind_shear_model: model.to_string(),
        ..Default::default()
    }
}

fn solve(inputs: BallisticInputs) -> Result<ballistics_engine::TrajectoryResult, String> {
    let mut solver = TrajectorySolver::new(
        inputs,
        WindConditions {
            speed: 4.4704,
            direction: std::f64::consts::FRAC_PI_2,
            vertical_speed: 0.0,
        },
        AtmosphericConditions::default(),
    );
    solver.set_max_range(1097.28);
    solver.solve().map_err(|e| e.to_string())
}

#[test]
fn the_solver_refuses_them_with_shear_on_and_ignores_the_name_with_it_off() {
    for (model, canonical) in [
        ("ekman_spiral", "ekman_spiral"),
        ("ekman", "ekman_spiral"),
        ("custom_layers", "custom_layers"),
        ("custom", "custom_layers"),
    ] {
        assert_eq!(
            solve(shot_inputs(model, true)).unwrap_err(),
            unapplied_wind_shear_model_reason(canonical).unwrap(),
            "{model}"
        );
        // Shear off: no model is read, so the shot flies as an unsheared one.
        let off = solve(shot_inputs(model, false)).expect("shear off solves");
        let none = solve(shot_inputs("none", false)).unwrap();
        assert_eq!(
            off.points.last().unwrap().position,
            none.points.last().unwrap().position,
            "{model}"
        );
    }
    // The applied models solve and move the shot.
    let none = solve(shot_inputs("none", true)).unwrap();
    for model in ["power_law", "logarithmic"] {
        let sheared = solve(shot_inputs(model, true)).unwrap();
        assert_ne!(
            sheared.points.last().unwrap().position.z,
            none.points.last().unwrap().position.z,
            "{model}"
        );
    }
}

#[cfg(feature = "bridge")]
#[test]
fn the_bridge_solve_refuses_them() {
    let request = serde_json::json!({
        "api_version": 1,
        "command": "solve",
        "request": {
            "schema_version": 1,
            "projectile": {"mass_kg": 0.01089, "diameter_m": 0.00782, "drag_model": "G1",
                           "ballistic_coefficient": 0.475},
            "rifle": {"muzzle_velocity_mps": 822.96, "sight_height_m": 0.0508},
            "shot": {"max_range_m": 1000.0, "muzzle_angle_rad": 0.035},
            "atmosphere": {},
            "wind": {"speed_mps": 4.4704, "direction_from_rad": std::f64::consts::FRAC_PI_2},
            "solver": {},
            "effects": {"wind_shear_model": "ekman_spiral"},
            "sampling": {"interval_m": 100.0}
        }
    });
    let out: Value = serde_json::from_str(&ballistics_engine::bridge::bridge_call(
        &request.to_string(),
    ))
    .unwrap();
    assert_eq!(out["ok"], false, "{out}");
    assert_eq!(out["error"]["code"], "command_failed", "{out}");
    let refusal = &out["error"]["details"]["error"];
    assert_eq!(refusal["code"], "invalid_value", "{out}");
    assert_eq!(refusal["path"], "$.effects.wind_shear_model", "{out}");
    assert_eq!(
        refusal["message"].as_str(),
        unapplied_wind_shear_model_reason("ekman_spiral").as_deref(),
        "{out}"
    );
}
