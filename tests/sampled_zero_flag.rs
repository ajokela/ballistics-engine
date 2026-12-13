//! The sampler's zero-crossing flag marks the sample nearest each crossing of the line of sight,
//! in the library's `TrajectorySample::flags` (what the Python and Ruby bindings return) and in
//! the CLI's sampled table, which prints them. The crossings are found on the solver's dense
//! trajectory, so two of them inside one sample interval are both found, and their exact
//! distances are printed under the table (and carried in the JSON and by
//! `TrajectoryResult::line_of_sight_crossings_m`). Up to 0.53.0 they were found from a sign
//! change between neighbouring samples: a 100 yd zero sampled every 100 yd read 0.00 in at
//! 100 yd, flagged `Apex` with no `Zero`. Up to 0.52.0 the flag was on the first sample after
//! the crossing: a 200 yd zero sampled every 100 yd read -0.00 in at 200 yd, unflagged, and
//! flagged the 300 yd sample, 8.25 in low.

use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

#[test]
fn the_zero_row_is_the_row_at_the_zero() {
    let home = std::env::temp_dir().join(format!("bx-sampled-zero-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(
            "trajectory -v 2700 -b 0.462 -m 168 -d 0.308 --auto-zero 200 --sample-trajectory \
             --sample-interval 91.44 --max-range 500"
                .split_whitespace(),
        )
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{out:?}");
    let stdout = String::from_utf8(out.stdout).unwrap();
    let flags: Vec<(String, String)> = stdout
        .lines()
        .filter(|line| line.starts_with('│'))
        .map(|line| {
            let cells: Vec<&str> = line.split('│').map(str::trim).collect();
            (cells[1].to_string(), cells[5].to_string())
        })
        .filter(|(distance, _)| distance.parse::<f64>().is_ok())
        .collect();
    let zero_rows: Vec<&str> = flags
        .iter()
        .filter(|(_, flag)| flag.split(',').any(|f| f == "Zero"))
        .map(|(distance, _)| distance.as_str())
        .collect();
    // The rising crossing, at 37.16 yd on the dense trajectory (0.53.0's straight line between
    // the 0 and 100 yd samples put it at about 53 yd, nearer the 100 yd row), is nearer the
    // muzzle row than the 100 yd one; the falling one is the 200 yd zero itself.
    assert_eq!(zero_rows, ["0.0", "200.0"], "{stdout}");
    assert!(
        stdout.contains("Line-of-sight crossings (exact): 37.16 yd, 200.06 yd"),
        "{stdout}"
    );
}

/// The same rifle and zero through the library: the 200 yd zero sampled every 100 yd flags its
/// muzzle and 200 yd samples (0.53.0: 100 yd and 200 yd; 0.52.0: 100 yd and 300 yd), and the
/// 100 yd sample carries the apex alone.
#[test]
fn the_library_flags_the_sample_at_the_zero() {
    use ballistics_engine::trajectory_sampling::TrajectoryFlag;
    use ballistics_engine::{
        calculate_zero_angle_with_resolved_conditions, AtmosphericConditions, BallisticInputs,
        DragModel, TrajectorySolver, WindConditions,
    };
    const YARD_M: f64 = 0.9144;
    let inputs = BallisticInputs {
        muzzle_velocity: 2700.0 * 0.3048,
        bc_value: 0.462,
        bc_type: DragModel::G1,
        bullet_mass: 168.0 * 6.479891e-5,
        bullet_diameter: 0.308 * 0.0254,
        sight_height: 2.0 * 0.0254,
        enable_trajectory_sampling: true,
        sample_interval: 100.0 * YARD_M,
        ..BallisticInputs::default()
    };
    let air = AtmosphericConditions {
        temperature: 15.0,
        pressure: 1013.25,
        humidity: 50.0,
        altitude: 0.0,
    };
    let angle = calculate_zero_angle_with_resolved_conditions(
        inputs.clone(),
        200.0 * YARD_M,
        inputs.sight_height,
        WindConditions::default(),
        air.clone(),
    )
    .expect("the 200 yd zero solves");
    let mut solver = TrajectorySolver::new_with_resolved_station_atmosphere(
        BallisticInputs {
            muzzle_angle: angle,
            ..inputs
        },
        WindConditions::default(),
        air,
    );
    solver.set_max_range(500.0 * YARD_M);
    let samples = solver
        .solve()
        .expect("the flight solves")
        .sampled_points
        .expect("sampling is on");
    let flags: Vec<(f64, Vec<TrajectoryFlag>)> = samples
        .iter()
        .map(|sample| ((sample.distance_m / YARD_M).round(), sample.flags.clone()))
        .collect();
    let zero_yards: Vec<f64> = flags
        .iter()
        .filter(|(_, flags)| flags.contains(&TrajectoryFlag::ZeroCrossing))
        .map(|(yards, _)| *yards)
        .collect();
    assert_eq!(zero_yards, [0.0, 200.0], "{flags:?}");
    assert_eq!(flags[1].1, [TrajectoryFlag::Apex], "{flags:?}");
}

/// A 100 yd zero sampled every 91.44 m: both crossings of the line of sight (near 77 yd and just
/// short of 100 yd) fall between the same two samples' signs, and the 100 yd row reads 0.00 in.
/// The 100 yd row is the zero, and the exact crossings are printed under the table, in the JSON
/// and in the library result.
#[test]
fn two_crossings_in_one_interval_flag_the_zero_row_and_print_their_distances() {
    let home = std::env::temp_dir().join(format!("bx-sampled-zero-100-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let run = |extra: &[&str]| {
        let out = Command::new(BIN)
            .env("HOME", &home)
            .stdin(Stdio::null())
            .args(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100 --max-range 300 \
                 --sample-trajectory --sample-interval 91.44"
                    .split_whitespace(),
            )
            .args(extra)
            .output()
            .expect("run the CLI");
        assert!(out.status.success(), "{out:?}");
        String::from_utf8(out.stdout).unwrap()
    };

    let table = run(&[]);
    let row = table
        .lines()
        .find(|line| line.starts_with('│') && line.contains("100.0"))
        .expect("the 100 yd row");
    assert!(row.contains("Zero"), "{table}");
    let crossings = table
        .lines()
        .find(|line| line.starts_with("Line-of-sight crossings"))
        .expect("the crossings line");
    assert!(
        crossings.starts_with("Line-of-sight crossings (exact): 77.4"),
        "{crossings}"
    );
    assert!(crossings.ends_with(" yd"), "{crossings}");

    let json: serde_json::Value = serde_json::from_str(&run(&["-o", "json"])).unwrap();
    let block = &json["sampled_trajectory"];
    let exact: Vec<f64> = block["line_of_sight_crossings"]
        .as_array()
        .expect("the crossings")
        .iter()
        .map(|v| v.as_f64().unwrap())
        .collect();
    assert_eq!(exact.len(), 2, "{block}");
    assert!(
        (exact[0] - 77.46).abs() < 0.01 && (exact[1] - 99.66).abs() < 0.01,
        "{exact:?}"
    );
    let zero_rows: Vec<f64> = block["rows"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| {
            r["flags"]
                .as_array()
                .unwrap()
                .iter()
                .any(|f| f == "zero_crossing")
        })
        .map(|r| r["distance"].as_f64().unwrap())
        .collect();
    assert_eq!(zero_rows, [100.0]);

    // A metric run prints metres.
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(
            "--units metric trajectory -v 823 -b 0.475 -m 10.9 -d 7.82 --auto-zero 91 \
             --max-range 274 --sample-trajectory --sample-interval 91.44"
                .split_whitespace(),
        )
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{out:?}");
    let metric = String::from_utf8(out.stdout).unwrap();
    let line = metric
        .lines()
        .find(|line| line.starts_with("Line-of-sight crossings"))
        .expect("the crossings line");
    assert!(line.ends_with(" m"), "{line}");
}

/// The same through the library: the result carries the exact crossings, and each is within
/// half a sample interval of a flagged sample.
#[test]
fn the_library_result_carries_the_exact_crossings() {
    use ballistics_engine::trajectory_sampling::TrajectoryFlag;
    use ballistics_engine::{
        calculate_zero_angle_with_resolved_conditions, AtmosphericConditions, BallisticInputs,
        DragModel, TrajectorySolver, WindConditions,
    };
    const YARD_M: f64 = 0.9144;
    let inputs = BallisticInputs {
        muzzle_velocity: 2700.0 * 0.3048,
        bc_value: 0.475,
        bc_type: DragModel::G1,
        bullet_mass: 168.0 * 6.479891e-5,
        bullet_diameter: 0.308 * 0.0254,
        sight_height: 2.0 * 0.0254,
        enable_trajectory_sampling: true,
        sample_interval: 100.0 * YARD_M,
        ..BallisticInputs::default()
    };
    let air = AtmosphericConditions {
        temperature: 15.0,
        pressure: 1013.25,
        humidity: 50.0,
        altitude: 0.0,
    };
    let angle = calculate_zero_angle_with_resolved_conditions(
        inputs.clone(),
        100.0 * YARD_M,
        inputs.sight_height,
        WindConditions::default(),
        air.clone(),
    )
    .expect("the 100 yd zero solves");
    let mut solver = TrajectorySolver::new_with_resolved_station_atmosphere(
        BallisticInputs {
            muzzle_angle: angle,
            ..inputs
        },
        WindConditions::default(),
        air,
    );
    solver.set_max_range(300.0 * YARD_M);
    let result = solver.solve().expect("the flight solves");
    let samples = result.sampled_points.expect("sampling is on");
    assert_eq!(result.line_of_sight_crossings_m.len(), 2);
    let flagged: Vec<f64> = samples
        .iter()
        .filter(|s| s.flags.contains(&TrajectoryFlag::ZeroCrossing))
        .map(|s| s.distance_m)
        .collect();
    assert_eq!(flagged, [100.0 * YARD_M]);
    for crossing in &result.line_of_sight_crossings_m {
        assert!(
            flagged
                .iter()
                .any(|f| (f - crossing).abs() <= 50.0 * YARD_M),
            "{crossing}"
        );
    }
}

/// A run whose max range is its zero distance ends within the zero search's 0.1 mm of the line
/// of sight, so the end point is a crossing and its row is flagged `Zero` however the last
/// interval's sign falls. The handbook's .338 at 2500 yd flagged the 2500 yd row only with
/// `--wind-shear-model logarithmic` and reported only the 1.33 yd crossing without it.
#[test]
fn a_zero_at_the_end_of_the_flight_is_found_with_and_without_shear() {
    let home = std::env::temp_dir().join(format!("bx-sampled-zero-end-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    for extra in [
        &[][..],
        &["--enable-wind-shear", "--wind-shear-model", "logarithmic"][..],
    ] {
        let out = Command::new(BIN)
            .env("HOME", &home)
            .stdin(Stdio::null())
            .args(
                "trajectory --velocity 2725 --bc 0.421 --mass 300 --diameter 0.338 \
                 --drag-model g7 --auto-zero 2500 --sight-height 2.0 --max-range 2500 \
                 --ignore-ground-impact --wind-speed 10 --wind-direction 90 \
                 --sample-trajectory --sample-interval 2286"
                    .split_whitespace(),
            )
            .args(extra)
            .output()
            .expect("run the CLI");
        assert!(out.status.success(), "{out:?}");
        let stdout = String::from_utf8(out.stdout).unwrap();
        let row = stdout
            .lines()
            .find(|l| l.starts_with('│') && l.contains("2500.0"))
            .expect("the 2500 yd row");
        assert!(row.contains("Zero"), "{extra:?}: {stdout}");
        assert!(
            stdout.contains("Line-of-sight crossings (exact): 1.33 yd, 2500.00 yd"),
            "{extra:?}: {stdout}"
        );
    }
}
