//! The sampler's zero-crossing flag marks the sample nearest each crossing of the line of sight,
//! in the library's `TrajectorySample::flags` (what the Python and Ruby bindings return) and in
//! the CLI's sampled table, which prints them. Up to 0.52.0 it marked the first sample after the
//! crossing: a 200 yd zero sampled every 100 yd read -0.00 in at 200 yd, unflagged, and flagged
//! the 300 yd sample, 8.25 in low.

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
    // The rising crossing, at about 53 yd, is nearer the 100 yd row than the muzzle; the
    // falling one is the 200 yd zero itself.
    assert_eq!(zero_rows, ["100.0", "200.0"], "{stdout}");
}

/// The same rifle and zero through the library: the 200 yd zero sampled every 100 yd flags its
/// 100 yd and 200 yd samples (0.52.0: 100 yd and 300 yd), and the zero flag leads the apex's.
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
    assert_eq!(zero_yards, [100.0, 200.0], "{flags:?}");
    assert_eq!(
        flags[1].1,
        [TrajectoryFlag::ZeroCrossing, TrajectoryFlag::Apex],
        "{flags:?}"
    );
}
