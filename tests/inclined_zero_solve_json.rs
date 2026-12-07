//! solve-json v1 zeroes an inclined shot the way the CLI does.
//!
//! `ballistics trajectory --auto-zero D --shooting-angle A` zeroes the rifle LEVEL at D (the
//! zero is a property of the rifle and its sight) and then flies the shot at A. solve-json used
//! to search an inclined zero that omitted `shot.target_height_m` in the world-vertical frame,
//! against the world height of a LEVEL line of sight, which cancelled the incline: a .308 zeroed
//! at 100 m with `shooting_angle_rad: 0.3` solved a muzzle angle of -0.2987 rad and reported a
//! drop of 30.9 m at its own zero, and -0.3 solved +0.3013 rad and -30.9 m. Such a request now
//! resolves `zero_frame: "level"` and solves the CLI's zero. A stated `target_height_m` keeps its
//! world-vertical meaning, and a level shot is untouched.

use ballistics_engine::solve_json::{
    decode_solve_request_v1, SolveRequestV1, SolveSuccessV1, ZeroFrameV1,
};
use ballistics_engine::solve_v1;
use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// The request's defaults the coordinator measured the defect on: .308 175 gr G7 0.243 at
/// 2650 fps, a 0.05 m sight and a 100 m zero, in ICAO air with no wind. The muzzle sits 1.5 m
/// above the ground, the CLI's metric bore height, so the CLI's ground and this one agree.
fn request_json(shot_extra: &str) -> String {
    format!(
        r#"{{
            "schema_version": 1,
            "projectile": {{"mass_kg": 0.01134, "diameter_m": 0.00782,
                            "drag_model": "G7", "ballistic_coefficient": 0.243}},
            "rifle": {{"muzzle_velocity_mps": 807.72, "sight_height_m": 0.05,
                       "muzzle_height_m": 1.5}},
            "shot": {{"max_range_m": 500.0, "zero_distance_m": 100.0{shot_extra}}},
            "atmosphere": {{"altitude_m": 0.0, "temperature_k": 288.15, "pressure_pa": 101325.0,
                            "relative_humidity": 0.5}},
            "wind": {{"speed_mps": 0.0, "direction_from_rad": 0.0}},
            "solver": {{"method": "rk4", "time_step_s": 0.001}},
            "effects": {{}},
            "sampling": {{"interval_m": 100.0}}
        }}"#
    )
}

fn decode(json: &str) -> SolveRequestV1 {
    decode_solve_request_v1(json).expect("request must decode")
}

fn solve(json: &str) -> SolveSuccessV1 {
    solve_v1(decode(json)).expect("request must solve")
}

fn drop_at(response: &SolveSuccessV1, distance_m: f64) -> f64 {
    response
        .samples
        .iter()
        .find(|sample| (sample.distance_m - distance_m).abs() < 1e-9)
        .unwrap_or_else(|| panic!("no sample at {distance_m} m"))
        .drop_m
}

/// The CLI's zero angle (radians) and its drop below the line of sight (meters) at each of
/// `ranges_m`, read from `trajectory --full -o json`, whose points are in the shot frame with
/// the line of sight level at bore height + sight height.
fn cli_inclined(shooting_angle_rad: f64, ranges_m: &[f64]) -> (f64, Vec<f64>) {
    let degrees = shooting_angle_rad.to_degrees().to_string();
    let output = Command::new(BIN)
        .args([
            "--units",
            "metric",
            "trajectory",
            "--velocity",
            "807.72",
            "--bc",
            "0.243",
            "--drag-model",
            "g7",
            "--mass",
            "11.34",
            "--diameter",
            "7.82",
            "--sight-height",
            "50",
            "--bore-height",
            "1500",
            "--temperature",
            "15",
            "--pressure",
            "1013.25",
            "--humidity",
            "50",
            "--auto-zero",
            "100",
            "--shooting-angle",
            &degrees,
            "--max-range",
            "500",
            "--ignore-ground-impact",
            "--full",
            "-o",
            "json",
        ])
        .output()
        .expect("run the CLI");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let doc: serde_json::Value = serde_json::from_slice(&output.stdout).expect("json");
    let zero_rad = doc["zero_angle_degrees"]
        .as_f64()
        .expect("zero angle")
        .to_radians();
    let points: Vec<(f64, f64)> = doc["trajectory"]
        .as_array()
        .expect("points")
        .iter()
        .map(|p| (p["z"].as_f64().unwrap(), p["y"].as_f64().unwrap()))
        .collect();
    let line_of_sight_m = 1.5 + 0.05;
    let drops = ranges_m
        .iter()
        .map(|&range| {
            let i = points
                .iter()
                .position(|&(z, _)| z >= range)
                .unwrap_or_else(|| panic!("the CLI's points stop short of {range} m"));
            let (z1, y1) = points[i];
            let (z0, y0) = points[i - 1];
            let y = y0 + (range - z0) / (z1 - z0) * (y1 - y0);
            line_of_sight_m - y
        })
        .collect();
    (zero_rad, drops)
}

const RANGES_M: [f64; 5] = [100.0, 200.0, 300.0, 400.0, 500.0];

/// The zero search stops once a trial lands within 1e-4 m of its target height, about 1e-6 rad
/// at 100 m, and the CLI and solve-json reach that from slightly different trials (the level
/// zeros differ by the same amount). Five times that still sits three orders of magnitude
/// under the 0.3 rad the defect was off by.
const ZERO_ANGLE_TOLERANCE_RAD: f64 = 5e-6;

#[test]
fn an_inclined_zero_matches_the_cli_at_every_range_uphill_and_down() {
    for shooting_angle_rad in [0.3_f64, -0.3, 0.1, -0.1] {
        let response = solve(&request_json(&format!(
            r#", "shooting_angle_rad": {shooting_angle_rad}"#
        )));
        let (cli_zero_rad, cli_drops) = cli_inclined(shooting_angle_rad, &RANGES_M);

        let zero_rad = response.resolved_request.shot.muzzle_angle_rad;
        assert!(
            (zero_rad - cli_zero_rad).abs() < ZERO_ANGLE_TOLERANCE_RAD,
            "{shooting_angle_rad} rad: solve-json zero {zero_rad} rad, the CLI's {cli_zero_rad} rad"
        );
        for (range, cli_drop) in RANGES_M.iter().zip(&cli_drops) {
            let drop = drop_at(&response, *range);
            assert!(
                (drop - cli_drop).abs() < 0.002,
                "{shooting_angle_rad} rad at {range} m: solve-json drop {drop} m, the CLI's \
                 {cli_drop} m"
            );
        }
        // The level zero, flown up or down the slope, still crosses the sight line close to
        // the zero: the shot rises a little above it on the incline (the rifleman's rule).
        assert!(
            drop_at(&response, 100.0).abs() < 0.01,
            "{shooting_angle_rad} rad: {} m off the sight line at the zero",
            drop_at(&response, 100.0)
        );
        assert_eq!(
            response.resolved_request.shot.zero_frame,
            Some(ZeroFrameV1::Level)
        );
    }
}

/// The two numbers the defect was reported with, now the CLI's: before the fix 0.3 rad solved
/// -0.2987 rad and a 30.9 m drop at the zero, and -0.3 solved +0.3013 rad and -30.9 m.
#[test]
fn the_reported_incline_no_longer_cancels_itself() {
    for shooting_angle_rad in [0.3_f64, -0.3] {
        let response = solve(&request_json(&format!(
            r#", "shooting_angle_rad": {shooting_angle_rad}"#
        )));
        let angle = response.resolved_request.shot.muzzle_angle_rad;
        assert!(
            angle > 0.0 && angle < 0.01,
            "{shooting_angle_rad} rad: a level zero's small positive bore angle, got {angle} rad"
        );
        let level = solve(&request_json(""));
        assert_eq!(
            angle.to_bits(),
            level.resolved_request.shot.muzzle_angle_rad.to_bits(),
            "{shooting_angle_rad} rad: the rifle is zeroed level, so its zero is the level one"
        );
    }
}

/// A stated `target_height_m` keeps the world-vertical frame: the search still flies the
/// inclined shot and drives it to that world height, so the documented projection of the
/// inclined sight line still zeroes on the incline itself, and no frame is echoed.
#[test]
fn a_stated_target_height_still_zeroes_in_the_world_frame() {
    for shooting_angle_rad in [0.3_f64, -0.3] {
        let projected = 100.0 * shooting_angle_rad.sin() + (1.5 + 0.05) * shooting_angle_rad.cos();
        let response = solve(&request_json(&format!(
            r#", "shooting_angle_rad": {shooting_angle_rad}, "target_height_m": {projected}"#
        )));
        assert_eq!(response.resolved_request.shot.zero_frame, None);
        assert_eq!(response.resolved_request.shot.target_height_m, projected);
        assert!(
            drop_at(&response, 100.0).abs() < 0.001,
            "{shooting_angle_rad} rad: the stated projection crosses the inclined sight line \
             at the zero; got {} m",
            drop_at(&response, 100.0)
        );
        // `zero_frame: "world"` stated with the default height is the old search, kept
        // reachable: it drives the inclined shot to the level sight line's world height.
        let world = solve(&request_json(&format!(
            r#", "shooting_angle_rad": {shooting_angle_rad}, "zero_frame": "world""#
        )));
        assert_eq!(
            world.resolved_request.shot.zero_frame,
            Some(ZeroFrameV1::World)
        );
        assert!(
            drop_at(&world, 100.0).abs() > 1.0,
            "{shooting_angle_rad} rad: the world frame against the level height does not zero \
             on the sight line"
        );
    }
}

/// A level shot never reads the frame: the default is not echoed, no notice is added, and the
/// response serializes exactly as a level solve always has (the frame is one search at 0 rad,
/// so a stated `"level"` or `"world"` solves bit-identically too).
#[test]
fn a_level_shot_is_untouched() {
    let level = solve(&request_json(""));
    assert_eq!(level.resolved_request.shot.zero_frame, None);
    assert!(
        !serde_json::to_string(&level)
            .unwrap()
            .contains("zero_frame"),
        "a level response carries no zero_frame"
    );
    for frame in ["level", "world"] {
        let stated = solve(&request_json(&format!(r#", "zero_frame": "{frame}""#)));
        assert_eq!(stated.samples, level.samples, "{frame}");
        assert_eq!(stated.summary, level.summary, "{frame}");
    }
    let explicit_zero = solve(&request_json(r#", "shooting_angle_rad": 0.0"#));
    assert_eq!(explicit_zero.samples, level.samples);
    assert_eq!(explicit_zero.resolved_request.shot.zero_frame, None);
}

/// An inclined request with `muzzle_angle_rad` runs no search, so nothing about it changes:
/// no frame is defaulted or echoed and the target height stays the historical `0`.
#[test]
fn an_inclined_request_with_a_muzzle_angle_is_untouched() {
    let response = solve(&request_json(
        r#", "shooting_angle_rad": 0.3, "muzzle_angle_rad": 0.001"#,
    ));
    assert_eq!(response.resolved_request.shot.zero_frame, None);
    assert_eq!(response.resolved_request.shot.target_height_m, 0.0);
    assert_eq!(response.resolved_request.shot.muzzle_angle_rad, 0.001);
}

/// Re-solving the `resolved_request` reproduces the response exactly, and so does a re-zero
/// from it: a perturbation that clears `muzzle_angle_rad` searches again, with the echoed
/// `target_height_m` now stated, and the echoed `zero_frame: "level"` keeps that search level
/// rather than letting the stated height send it back to the world frame.
#[test]
fn the_resolved_request_re_solves_and_re_zeroes_the_same_way() {
    let first = solve(&request_json(r#", "shooting_angle_rad": 0.3"#));
    let rebuilt = SolveRequestV1::from(&first.resolved_request);
    assert_eq!(rebuilt.shot.zero_frame, Some(ZeroFrameV1::Level));
    let second = solve_v1(rebuilt.clone()).expect("re-solve");
    assert_eq!(
        serde_json::to_value(&first.resolved_request).unwrap(),
        serde_json::to_value(&second.resolved_request).unwrap()
    );
    assert_eq!(first.samples, second.samples);
    assert_eq!(first.summary, second.summary);

    let mut rezero = rebuilt;
    rezero.shot.muzzle_angle_rad = None;
    let third = solve_v1(rezero).expect("re-zero");
    assert!(
        (third.resolved_request.shot.muzzle_angle_rad
            - first.resolved_request.shot.muzzle_angle_rad)
            .abs()
            < 1e-9,
        "a re-zero from the echo must find the same level zero"
    );
}

/// The perturbation kernel behind `error-budget`, `tolerance` and `explain` re-zeroes a
/// muzzle-velocity perturbation from the resolved request. Its derivative must be the level
/// zero's: small and smooth, the same as a level shot's to within the incline's effect, not the
/// jump a world-frame re-zero against the level height would make.
#[test]
fn the_perturbation_kernel_re_zeroes_an_inclined_request_level() {
    use ballistics_engine::perturbation::{central_difference, InputAxis};
    let inclined = solve(&request_json(r#", "shooting_angle_rad": 0.3"#));
    let level = solve(&request_json(""));
    let slope = |response: &SolveSuccessV1| {
        central_difference(
            &response.resolved_request,
            InputAxis::MuzzleVelocityMps,
            &[400.0],
            None,
        )
        .expect("muzzle velocity is continuous")[0]
            .d_drop_d_x
    };
    let inclined_slope = slope(&inclined);
    let level_slope = slope(&level);
    assert!(
        inclined_slope < 0.0 && (inclined_slope / level_slope - 1.0).abs() < 0.2,
        "a faster bullet drops less at 400 m on the incline as on the level: inclined \
         {inclined_slope} m per m/s, level {level_slope}"
    );
}

/// The assumption notices say what was done: the target height names the level zero and the
/// incline, and the frame default is announced at its own path.
#[test]
fn the_notices_describe_the_level_zero() {
    let response = solve(&request_json(r#", "shooting_angle_rad": 0.3"#));
    let at = |path: &str| -> Vec<&str> {
        response
            .assumptions
            .iter()
            .filter(|notice| notice.path.as_deref() == Some(path))
            .map(|notice| notice.message.as_str())
            .collect()
    };
    let height = at("$.shot.target_height_m");
    assert_eq!(height.len(), 1, "{height:?}");
    assert!(
        height[0].contains("zeroed level") && height[0].contains("shooting_angle_rad"),
        "{}",
        height[0]
    );
    let frame = at("$.shot.zero_frame");
    assert_eq!(frame.len(), 1, "{frame:?}");
    assert!(frame[0].contains("level"), "{}", frame[0]);
}
