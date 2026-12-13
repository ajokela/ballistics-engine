//! A flight that leaves the atmosphere the engine models is a trajectory failure naming its
//! speeds, on every surface. An absurd muzzle velocity (1e9 m/s) or wind (1e300) carries a step
//! past where the lapse from any realistic station reaches absolute zero (about 183 km), and up
//! to 0.52.0 every surface refused that as the station temperature: `temperature_k = 293.15 K:
//! the air aloft would fall below absolute zero ... (check the temperature and its unit)`, a
//! temperature that was fine. A station cold enough to reach 0 K inside the modelled 84 km keeps
//! that temperature refusal.

use ballistics_engine::trajectory_integration::{
    try_integrate_trajectory, KernelInputError, TrajectoryParams,
};
use ballistics_engine::{
    AtmosphericConditions, BallisticInputs, DragModel, FlightAboveAtmosphere, KernelAtmosphere,
    RelativeHumidity, StationAir, TrajectorySolver, WindConditions,
};
use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const REQUEST: &str = include_str!("fixtures/solve_json_v1/calm-air.request.json");

fn cli(args: &[&str], stdin: Option<&str>) -> (Option<i32>, String, String) {
    let home = std::env::temp_dir().join(format!("bx-flight-above-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let mut child = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .args(args)
        .spawn()
        .expect("run the CLI");
    {
        use std::io::Write as _;
        let mut input = child.stdin.take().unwrap();
        input.write_all(stdin.unwrap_or("").as_bytes()).unwrap();
    }
    let out = child.wait_with_output().unwrap();
    (
        out.status.code(),
        String::from_utf8(out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
    )
}

/// The calm-air fixture with `edit` applied.
fn request(edit: impl FnOnce(&mut serde_json::Value)) -> String {
    let mut request: serde_json::Value = serde_json::from_str(REQUEST).unwrap();
    request["shot"]["max_range_m"] = 1e6.into();
    edit(&mut request);
    request.to_string()
}

#[test]
fn solve_json_reports_a_failed_flight_not_a_bad_temperature() {
    for (what, request, speeds) in [
        (
            "muzzle velocity",
            request(|r| {
                r["rifle"]["muzzle_velocity_mps"] = 1e9.into();
                r["shot"]["muzzle_angle_rad"] = 0.5.into();
            }),
            "at a muzzle velocity of 1.000e9 m/s and a wind of 0.0 m/s",
        ),
        (
            "wind",
            request(|r| r["wind"]["speed_mps"] = 1e300.into()),
            "at a muzzle velocity of 823.0 m/s and a wind of 1.000e300 m/s",
        ),
    ] {
        let (code, stdout, _) = cli(&["solve-json"], Some(&request));
        // Exit status 3: an engine solve failure (docs/SOLVE_JSON_V1.md); 0.52.0 exited 2, a
        // validation failure of the temperature.
        assert_eq!(code, Some(3), "{what}: {stdout}");
        let envelope: serde_json::Value = serde_json::from_str(&stdout).unwrap();
        let error = &envelope["error"];
        assert_eq!(error["code"], "solve_failed", "{what}: {error}");
        assert_eq!(error["path"], serde_json::Value::Null, "{what}: {error}");
        assert_eq!(
            error["message"],
            format!(
                "trajectory failed: {speeds} the flight leaves the modelled atmosphere, which \
                 ends 84000 m above mean sea level (check the muzzle velocity, the wind and \
                 their units)"
            ),
            "{what}"
        );
    }
}

#[test]
fn the_cli_names_the_speeds_in_its_units() {
    let (code, stdout, stderr) = cli(
        &[
            "trajectory",
            "-v",
            "2700",
            "-b",
            "0.462",
            "-m",
            "168",
            "-d",
            "0.308",
            "--wind-speed",
            "1e300",
            "--max-range",
            "1000",
            "--angle",
            "30",
        ],
        None,
    );
    assert_eq!(code, Some(1), "{stdout}");
    assert_eq!(
        stderr,
        "Error: trajectory failed: at a muzzle velocity of 2700.0 fps and a wind of 1.000e300 \
         mph the flight leaves the modelled atmosphere, which ends 275591 ft above mean sea \
         level (check the muzzle velocity, the wind and their units)\n"
    );
}

/// The library error carries the flight, and the checked kernel refuses it by its own variant.
#[test]
fn the_library_says_which_flight_left() {
    let inputs = BallisticInputs {
        muzzle_velocity: 1e9,
        muzzle_angle: 0.5,
        bc_value: 0.243,
        bullet_mass: 0.01134,
        bullet_diameter: 0.00782,
        bc_type: DragModel::G7,
        target_distance: 1e6,
        use_rk4: true,
        use_adaptive_rk45: true,
        ..Default::default()
    };
    let mut solver = TrajectorySolver::new_with_resolved_station_atmosphere(
        inputs,
        WindConditions::default(),
        AtmosphericConditions::default(),
    );
    solver.set_max_range(1e6);
    let error = solver
        .solve()
        .expect_err("the flight leaves the atmosphere");
    assert!(error.atmosphere_error().is_none(), "{error}");
    let flight = error.flight_above_atmosphere().expect("a flight refusal");
    assert_eq!(flight.muzzle_velocity_mps(), 1e9);
    assert_eq!(flight.wind_speed_mps(), 0.0);
    assert_eq!(
        FlightAboveAtmosphere::in_error(&error),
        Some(flight),
        "the refusal is the error's source"
    );

    let params = || TrajectoryParams {
        mass_kg: 0.01134,
        bc: 0.243,
        drag_model: DragModel::G7,
        wind_segments: Vec::new(),
        atmosphere: KernelAtmosphere::Station(
            StationAir::new(
                0.0,
                15.0,
                1013.25,
                RelativeHumidity::try_percent(50.0).unwrap(),
            )
            .unwrap(),
        ),
        omega_vector: None,
        enable_spin_drift: false,
        enable_magnus: false,
        enable_coriolis: false,
        target_distance_m: 1e9,
        enable_wind_shear: false,
        wind_shear_model: "none".into(),
        shooter_altitude_m: 0.0,
        latitude_deg: None,
        wind_layers: Vec::new(),
        is_twist_right: true,
        shooting_angle: 0.0,
        bullet_diameter: 0.00782,
        bullet_length: 0.0,
        plastic_tip_length: 0.0,
        twist_rate: 10.0,
        custom_drag_table: None,
        cd_scale: 1.0,
        custom_drag_reference: false,
        bc_segments: None,
        use_bc_segments: false,
        bc_segments_data: None,
        ground_threshold: -1e9,
        atmo_sock: None,
    };
    let v = 1e9_f64;
    for method in ["RK45", "RK4"] {
        let refused = try_integrate_trajectory(
            [0.0, 0.0, 0.0, v * 0.5_f64.cos(), v * 0.5_f64.sin(), 0.0],
            (0.0, 60.0),
            params(),
            method,
            1e-6,
            0.01,
        );
        match refused {
            Err(KernelInputError::FlightAboveAtmosphere(flight)) => {
                assert_eq!(flight.muzzle_velocity_mps(), v, "{method}");
            }
            other => panic!("{method}: a flight refusal, got {other:?}"),
        }
    }
}
