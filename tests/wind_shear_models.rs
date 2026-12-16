//! Every wind shear model is applied: `ekman_spiral` and `custom_layers`, which every surface
//! accepted and then flew exactly as `none` until 0.52.0, are flown on the CLI, the solver and
//! the bridge as `logarithmic` and `power_law` always were, and what they need and are not
//! given is refused, the same way on every surface.
//!
//! No test here reaches the network: every CLI run has a private, empty `HOME`, stdin closed and
//! every proxy variable pointed at a closed local port, and the online run is refused before any
//! request.

use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

use ballistics_engine::wind_shear::{WindLayer, WindShearError};
use ballistics_engine::{
    AtmosphericConditions, BallisticInputs, DragModel, TrajectorySolver, WindConditions,
};
use serde_json::Value;

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-wind-shear-models-{}-{}",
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

const SHOT: [&str; 14] = [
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
    "--ignore-ground-impact",
    "-o",
    "json",
];

/// The 2-degree 1200 yd shot in a 10 mph full-value crosswind: apex about 22 m.
const CROSSWIND: [&str; 8] = [
    "--angle",
    "2",
    "--max-range",
    "1200",
    "--wind-speed",
    "10",
    "--wind-direction",
    "90",
];

/// A 10-degree 2500 yd shot into a 10 mph headwind: apex about 260 m, well above the 104.5 m
/// surface layer of a 10 mph wind at 45 degrees.
const LOFTED: [&str; 8] = [
    "--angle",
    "10",
    "--max-range",
    "2500",
    "--wind-speed",
    "10",
    "--wind-direction",
    "0",
];

fn last_point(geometry: &[&str], extra: &[&str]) -> Value {
    let mut args = SHOT.to_vec();
    args.extend_from_slice(geometry);
    args.extend_from_slice(&["--full"]);
    args.extend_from_slice(extra);
    let out = run(&args);
    assert_eq!(out.code, Some(0), "{extra:?}: {}", out.stderr);
    let doc: Value = serde_json::from_str(&out.stdout).expect("trajectory JSON");
    doc["trajectory"]
        .as_array()
        .and_then(|points| points.last())
        .cloned()
        .expect("a last point")
}

fn lateral_yd(geometry: &[&str], extra: &[&str]) -> f64 {
    last_point(geometry, extra)["x"].as_f64().unwrap()
}

/// Lateral at 1200 yd for a .308 168 gr G1 0.475 at 2700 ft/s launched at 2 degrees in a 10 mph
/// full-value crosswind: `none` -4.4080 yd, `power_law` -4.6465, `logarithmic` -4.6827, and
/// `ekman_spiral` -4.6827 at either latitude: the shot never leaves the surface layer, where the
/// Ekman model is `logarithmic` bit for bit. Before 0.52.0 `ekman_spiral` and `custom_layers`
/// read the unsheared value (-4.4077 yd then).
#[test]
fn every_model_moves_the_crosswind_shot_as_documented() {
    // Re-captured in 0.53.0 for its exact unit constants (m/s to fps is 1 / 0.3048 and the inch of
    // mercury the conventional 33.863 886 403 41 hPa; every old pin held with the rounded factors):
    // 3 pins moved, by +6.0e-07 to +6.1e-07 relative; the largest -4.407711517266123 ->
    // -4.407708841649302. Re-captured again in 0.53.0 when the omitted imperial pressure these
    // runs fly became the standard 1013.25 hPa (it was the rounded 29.92 inHg, 1013.2075 hPa),
    // by -5.4e-5 to -5.5e-5 relative: -4.407708841649302 -> -4.407950153756694 (unsheared),
    // -4.646232079179611 -> -4.646484214906973 (power law), -4.6824121675113535 ->
    // -4.682666120358051 (logarithmic, and the Ekman spiral in the surface layer).
    for (extra, expected) in [
        (&[][..], -4.407950153756694),
        (
            &["--enable-wind-shear", "--wind-shear-model", "none"][..],
            -4.407950153756694,
        ),
        (&["--enable-wind-shear"][..], -4.646484214906973),
        (
            &["--enable-wind-shear", "--wind-shear-model", "power_law"][..],
            -4.646484214906973,
        ),
        (
            &["--enable-wind-shear", "--wind-shear-model", "logarithmic"][..],
            -4.682666120358051,
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "ekman_spiral",
                "--latitude",
                "45",
            ][..],
            -4.682666120358051,
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "ekman",
                "--latitude",
                "-45",
            ][..],
            -4.682666120358051,
        ),
        // Without --enable-wind-shear no model is read.
        (
            &["--wind-shear-model", "logarithmic"][..],
            -4.407950153756694,
        ),
    ] {
        let lateral = lateral_yd(&CROSSWIND, extra);
        assert_eq!(lateral, expected, "{extra:?}");
    }
    // Flat, the whole point is identical to logarithmic's, not just the lateral.
    let log = last_point(
        &CROSSWIND,
        &["--enable-wind-shear", "--wind-shear-model", "logarithmic"],
    );
    let ekman = last_point(
        &CROSSWIND,
        &[
            "--enable-wind-shear",
            "--wind-shear-model",
            "ekman_spiral",
            "--latitude",
            "45",
        ],
    );
    assert_eq!(ekman, log);
}

/// Above the surface layer the Ekman wind turns: north of the equator it veers (clockwise
/// with height), so a headwind aloft comes from the right and pushes the bullet left, 1.2951 yd
/// at 2500 yd; south of the equator it backs, and pushes it right by the same amount. The
/// logarithmic profile, which only scales the wind, leaves it at 0.
#[test]
fn the_ekman_spiral_veers_north_and_backs_south_on_a_lofted_shot() {
    let ekman = |latitude: &'static str| {
        lateral_yd(
            &LOFTED,
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "ekman_spiral",
                "--latitude",
                latitude,
            ],
        )
    };
    assert_eq!(lateral_yd(&LOFTED, &[]), 0.0);
    assert_eq!(
        lateral_yd(
            &LOFTED,
            &["--enable-wind-shear", "--wind-shear-model", "logarithmic"]
        ),
        0.0
    );
    // Above the surface layer the wind comes from exp, sinh and atan2, whose last bits differ
    // between platforms' libm (Linux gave -1.2950905523823875 where macOS gave
    // -1.2950905523823837 before 0.53.0), so these are pinned to 1e-9 yd. Re-captured on macOS in
    // 0.53.0 for its exact unit constants (m/s to fps is 1 / 0.3048; the old pin held with the
    // rounded factors): -1.2950905523823837 -> -1.2950905162340922 (+2.8e-8 relative), and
    // again when the omitted imperial pressure became the standard 1013.25 hPa (the rounded
    // 29.92 inHg, 1013.2075 hPa, before): -> -1.2950937904702946 (-2.5e-6 relative).
    let (north, south) = (ekman("45"), ekman("-45"));
    assert!((north - -1.2950937904702946).abs() < 1e-9, "{north}");
    assert!((south - 1.2950937904702946).abs() < 1e-9, "{south}");
    // The turn grows with latitude's effect on the layer, never flips sign within a hemisphere.
    assert!(ekman("20") < 0.0 && ekman("-70") > 0.0);
}

/// The layers are the wind. One layer is a constant wind at every height: 10 mph from 3
/// o'clock at 33 ft flies as a 10 mph full-value crosswind; two, 10 mph at the ground and 20
/// mph at 100 ft, are interpolated between and held above: -6.4041 yd, in either order.
#[test]
fn custom_layers_are_the_wind() {
    // Re-captured in 0.53.0 for its exact unit constants (m/s to fps is 1 / 0.3048 and the inch of
    // mercury the conventional 33.863 886 403 41 hPa; every old pin held with the rounded factors):
    // 2 pins moved, by +5.9e-07 to +6.1e-07 relative; the largest -4.407711517266123 ->
    // -4.407708841649302. Re-captured again in 0.53.0 when the omitted imperial pressure these
    // runs fly became the standard 1013.25 hPa (it was the rounded 29.92 inHg, 1013.2075 hPa):
    // -4.407708841649302 -> -4.407950153756694 and -6.403752056179446 -> -6.404094002128892
    // (-5.5e-5 and -5.3e-5).
    let layered = |layers: &[&'static str]| {
        let mut extra = vec!["--enable-wind-shear", "--wind-shear-model", "custom_layers"];
        for layer in layers {
            extra.extend_from_slice(&["--wind-layer", layer]);
        }
        lateral_yd(&["--angle", "2", "--max-range", "1200"], &extra)
    };
    assert_eq!(layered(&["10:3oc:33"]), -4.407950153756694);
    assert_eq!(layered(&["10:90:0"]), -4.407950153756694);
    assert_eq!(layered(&["10:90:0", "20:90:100"]), -6.404094002128892);
    assert_eq!(layered(&["20:90:100", "10:90:0"]), -6.404094002128892);
}

#[test]
fn what_the_models_need_is_refused_in_the_flags_words() {
    for (extra, message) in [
        (
            &["--enable-wind-shear", "--wind-shear-model", "ekman_spiral"][..],
            "--wind-shear-model ekman_spiral needs --latitude: the Ekman layer's depth, its \
             geostrophic wind and which way it turns all follow from the Coriolis parameter \
             f = 2 Omega sin(latitude)",
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "ekman",
                "--latitude",
                "3",
            ][..],
            "--latitude: wind shear model ekman_spiral needs a latitude at least 5 degrees \
             from the equator, not 3 degrees: near the equator the Coriolis force vanishes and \
             the geostrophic balance the Ekman layer rests on does not hold",
        ),
        (
            &["--enable-wind-shear", "--wind-shear-model", "custom_layers"][..],
            "--wind-shear-model custom_layers needs at least one --wind-layer \
             SPEED:ANGLE:HEIGHT: the layers are the wind",
        ),
        (
            &["--wind-layer", "10:90:0"][..],
            "--wind-layer is flown only by --enable-wind-shear --wind-shear-model \
             custom_layers; add them, or leave the layers out",
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "logarithmic",
                "--wind-layer",
                "10:90:0",
            ][..],
            "--wind-layer is flown only by --enable-wind-shear --wind-shear-model \
             custom_layers; add them, or leave the layers out",
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "custom",
                "--wind-layer",
                "10:90:0",
                "--wind-speed",
                "5",
            ][..],
            "--wind-layer is the wind: give the layers, or --wind-speed, --wind-direction, \
             --wind-vertical and --wind-segment, not both",
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "custom_layers",
                "--wind-layer",
                "10:90:0",
                "--wind-segment",
                "5:90:600",
            ][..],
            "--wind-layer is the wind: give the layers, or --wind-speed, --wind-direction, \
             --wind-vertical and --wind-segment, not both",
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "custom_layers",
                "--wind-layer",
                "10:90:0",
                "--wind-layer",
                "5:270:0",
            ][..],
            "--wind-layer 10:90:0 and --wind-layer 5:270:0 are at one height: each height can \
             carry one layer",
        ),
        (
            &[
                "--enable-wind-shear",
                "--wind-shear-model",
                "custom_layers",
                "--wind-layer",
                "10:90",
            ][..],
            "invalid wind layer '10:90': expected SPEED:ANGLE:HEIGHT (three colon-separated \
             values: the speed, the direction it blows from, and the height above the ground)",
        ),
    ] {
        let mut args = SHOT.to_vec();
        args.extend_from_slice(&["--max-range", "1200"]);
        args.extend_from_slice(extra);
        let out = run(&args);
        assert_eq!(out.code, Some(1), "{extra:?}: {}", out.stderr);
        assert_eq!(out.stdout, "", "{extra:?}");
        assert_eq!(out.stderr, format!("Error: {message}\n"), "{extra:?}");
    }
}

#[cfg(feature = "online")]
#[test]
fn the_cli_refuses_layers_before_any_online_request() {
    let mut args = SHOT.to_vec();
    args.extend_from_slice(&[
        "--max-range",
        "1200",
        "--enable-wind-shear",
        "--wind-shear-model",
        "custom_layers",
        "--wind-layer",
        "10:90:0",
        "--online",
    ]);
    let out = run(&args);
    assert_eq!(out.code, Some(1), "{}", out.stderr);
    assert_eq!(out.stdout, "");
    assert!(out.stderr.starts_with("Error: "), "{}", out.stderr);
    assert!(out.stderr.contains("--wind-layer"), "{}", out.stderr);
}

#[test]
fn the_cli_lists_every_model() {
    let mut args = SHOT.to_vec();
    args.extend_from_slice(&["--wind-shear-model", "bogus"]);
    let out = run(&args);
    assert_eq!(out.code, Some(2), "{}", out.stderr);
    assert!(
        out.stderr.contains(
            "[possible values: none, logarithmic, power_law, ekman_spiral, custom_layers]"
        ),
        "{}",
        out.stderr
    );
}

fn shot_inputs(angle_deg: f64, model: &str) -> BallisticInputs {
    BallisticInputs {
        muzzle_velocity: 2700.0 * 0.3048,
        muzzle_angle: angle_deg.to_radians(),
        bc_value: 0.475,
        bc_type: DragModel::G1,
        bullet_mass: 168.0 * 0.00006479891,
        bullet_diameter: 0.308 * 0.0254,
        enable_wind_shear: model != "off",
        wind_shear_model: model.to_string(),
        ..Default::default()
    }
}

fn solve(
    inputs: BallisticInputs,
    wind: WindConditions,
    range_m: f64,
) -> Result<ballistics_engine::TrajectoryResult, String> {
    let mut solver = TrajectorySolver::new(inputs, wind, AtmosphericConditions::default());
    solver.set_max_range(range_m);
    solver.solve().map_err(|e| e.to_string())
}

fn mph(speed: f64, direction_deg: f64) -> WindConditions {
    WindConditions {
        speed: speed * 0.44704,
        direction: direction_deg.to_radians(),
        vertical_speed: 0.0,
    }
}

/// `TrajectorySolver` flies the Ekman spiral as the CLI does: flat, it is `logarithmic`
/// exactly; lofted, it veers north of the equator and backs south of it.
#[test]
fn the_solver_flies_the_ekman_spiral() {
    let flat = |model: &str, latitude: Option<f64>| {
        let inputs = BallisticInputs {
            latitude,
            ..shot_inputs(2.0, model)
        };
        solve(inputs, mph(10.0, 90.0), 1097.28).unwrap()
    };
    let log = flat("logarithmic", None);
    for latitude in [45.0, -45.0] {
        let ekman = flat("ekman_spiral", Some(latitude));
        assert_eq!(ekman.points.len(), log.points.len());
        for (a, b) in ekman.points.iter().zip(&log.points) {
            assert_eq!(a.position, b.position, "{latitude}");
        }
    }

    let lofted = |latitude: f64| {
        let inputs = BallisticInputs {
            latitude: Some(latitude),
            ..shot_inputs(10.0, "ekman_spiral")
        };
        solve(inputs, mph(10.0, 0.0), 2286.0)
            .unwrap()
            .points
            .last()
            .unwrap()
            .position
            .z
    };
    let (north, south) = (lofted(45.0), lofted(-45.0));
    assert!(north < -1.0 && south > 1.0, "{north} {south}");
    assert!((north + south).abs() < 1e-9, "{north} {south}");
}

/// ... and refuses it without a latitude, or near the equator, and custom layers without
/// layers or beside an entered wind. With shear off neither name is read.
#[test]
fn the_solver_refuses_what_the_models_cannot_fly() {
    let refused = |inputs: BallisticInputs, wind: WindConditions| {
        solve(inputs, wind, 500.0).expect_err("refused")
    };
    assert_eq!(
        refused(shot_inputs(2.0, "ekman_spiral"), mph(10.0, 90.0)),
        WindShearError::MissingLatitude.to_string()
    );
    assert_eq!(
        refused(
            BallisticInputs {
                latitude: Some(2.0),
                ..shot_inputs(2.0, "ekman")
            },
            mph(10.0, 90.0)
        ),
        WindShearError::LatitudeNearEquator(2.0).to_string()
    );
    assert_eq!(
        refused(shot_inputs(2.0, "custom_layers"), mph(0.0, 0.0)),
        WindShearError::MissingLayers.to_string()
    );
    let layers = vec![WindLayer {
        altitude_m: 10.0,
        speed_mps: 4.4704,
        direction_deg: 90.0,
    }];
    assert_eq!(
        refused(
            BallisticInputs {
                wind_layers: layers.clone(),
                ..shot_inputs(2.0, "custom_layers")
            },
            mph(10.0, 90.0)
        ),
        WindShearError::LayersWithEnteredWind.to_string()
    );
    assert_eq!(
        refused(
            BallisticInputs {
                wind_layers: layers.clone(),
                ..shot_inputs(2.0, "power_law")
            },
            mph(0.0, 0.0)
        ),
        WindShearError::LayersWithoutModel.to_string()
    );
    assert!(refused(shot_inputs(2.0, "bogus"), mph(10.0, 90.0)).contains("'bogus'"));

    // One layer flies as the same constant wind entered as a speed and a direction.
    let layered = solve(
        BallisticInputs {
            wind_layers: layers,
            ..shot_inputs(2.0, "custom_layers")
        },
        mph(0.0, 0.0),
        1097.28,
    )
    .unwrap();
    let constant = solve(shot_inputs(2.0, "off"), mph(10.0, 90.0), 1097.28).unwrap();
    assert_eq!(
        layered.points.last().unwrap().position,
        constant.points.last().unwrap().position
    );

    // Shear off: no model is read.
    for model in ["ekman_spiral", "custom_layers", "bogus"] {
        let inputs = BallisticInputs {
            enable_wind_shear: false,
            ..shot_inputs(2.0, model)
        };
        let off = solve(inputs, mph(10.0, 90.0), 1097.28).expect("shear off solves");
        assert_eq!(
            off.points.last().unwrap().position,
            constant.points.last().unwrap().position,
            "{model}"
        );
    }
}

#[cfg(feature = "bridge")]
fn bridge_solve(effects: Value, wind: Value, atmosphere: Value) -> Value {
    let request = serde_json::json!({
        "api_version": 1,
        "command": "solve",
        "request": {
            "schema_version": 1,
            "projectile": {"mass_kg": 0.01089, "diameter_m": 0.00782, "drag_model": "G1",
                           "ballistic_coefficient": 0.475},
            "rifle": {"muzzle_velocity_mps": 822.96, "sight_height_m": 0.0508},
            "shot": {"max_range_m": 2286.0, "muzzle_angle_rad": 10.0_f64.to_radians(),
                     "ground_threshold_m": -5000.0},
            "atmosphere": atmosphere,
            "wind": wind,
            "solver": {},
            "effects": effects,
            "sampling": {"interval_m": 500.0}
        }
    });
    serde_json::from_str(&ballistics_engine::bridge::bridge_call(
        &request.to_string(),
    ))
    .unwrap()
}

#[cfg(feature = "bridge")]
#[test]
fn the_bridge_flies_and_refuses_them() {
    let headwind = serde_json::json!({"speed_mps": 4.4704, "direction_from_rad": 0.0});
    let windage = |out: &Value| {
        assert_eq!(out["ok"], true, "{out}");
        out["result"]["samples"].as_array().unwrap().last().unwrap()["windage_m"]
            .as_f64()
            .unwrap()
    };
    let north = bridge_solve(
        serde_json::json!({"wind_shear_model": "ekman_spiral"}),
        headwind.clone(),
        serde_json::json!({"latitude_rad": 45.0_f64.to_radians()}),
    );
    let south = bridge_solve(
        serde_json::json!({"wind_shear_model": "ekman"}),
        headwind.clone(),
        serde_json::json!({"latitude_rad": (-45.0_f64).to_radians()}),
    );
    assert!(windage(&north) < -0.5 && windage(&south) > 0.5);

    let refused = bridge_solve(
        serde_json::json!({"wind_shear_model": "ekman_spiral"}),
        headwind,
        serde_json::json!({}),
    );
    assert_eq!(refused["ok"], false, "{refused}");
    let error = &refused["error"]["details"]["error"];
    assert_eq!(error["code"], "invalid_value", "{refused}");
    assert_eq!(error["path"], "$.atmosphere.latitude_rad", "{refused}");
}

/// The Monte Carlo kernel flies the models too: the lofted Ekman shot veers north and backs
/// south, and one layer is the same constant wind. A model it cannot fly is refused with why.
#[test]
fn monte_carlo_flies_and_refuses_them() {
    use ballistics_engine::monte_carlo::solve_trajectory_for_monte_carlo;
    let lofted = |model: &str, latitude: Option<f64>, layers: Vec<WindLayer>, speed: f64| {
        let inputs = BallisticInputs {
            latitude,
            wind_layers: layers,
            wind_speed: speed,
            wind_angle: 0.0,
            target_distance: 2286.0,
            ..shot_inputs(10.0, model)
        };
        solve_trajectory_for_monte_carlo(&inputs)
    };
    let north = lofted("ekman_spiral", Some(45.0), vec![], 4.4704)
        .unwrap()
        .wind_drift;
    let south = lofted("ekman_spiral", Some(-45.0), vec![], 4.4704)
        .unwrap()
        .wind_drift;
    let log = lofted("logarithmic", None, vec![], 4.4704)
        .unwrap()
        .wind_drift;
    assert!(north < -0.5 && south > 0.5, "{north} {south}");
    assert!(
        (north + south).abs() < 1e-9 && log.abs() < 1e-9,
        "{north} {south} {log}"
    );

    // The Monte Carlo kernel takes its constant wind through km/h (m/s x 3.6, then x 1000/3600),
    // which returns 4.4704 m/s one ulp high, so the layer carries the speed the constant wind
    // flies; the two flights then hold the same wind vector to the bit. (They agreed with the
    // layer at 4.4704 before 0.53.0 only by a coincidence of rounding in the drag.)
    let flown_constant_speed = 4.4704 * 3.6 * (1000.0 / 3600.0);
    let headwind_layer = vec![WindLayer {
        altitude_m: 50.0,
        speed_mps: flown_constant_speed,
        direction_deg: 30.0,
    }];
    let layered = lofted("custom_layers", None, headwind_layer, 0.0).unwrap();
    let constant = solve_trajectory_for_monte_carlo(&BallisticInputs {
        wind_speed: 4.4704,
        wind_angle: 30.0_f64.to_radians(),
        target_distance: 2286.0,
        ..shot_inputs(10.0, "off")
    })
    .unwrap();
    assert_eq!(layered.wind_drift, constant.wind_drift);
    assert_eq!(layered.drop, constant.drop);

    assert_eq!(
        lofted("ekman_spiral", None, vec![], 4.4704).unwrap_err(),
        WindShearError::MissingLatitude.to_string()
    );
}
