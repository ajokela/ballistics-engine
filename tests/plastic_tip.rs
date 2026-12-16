//! A plastic tip reaches every surface that computes a Miller stability factor (0.54.0).
//!
//! Courtney & Miller (2012, arXiv 1410.5340): a light plastic tip adds length without the
//! moment of inertia of metal, so the Miller rule's inertia term `(1 + L^2)` takes the metal
//! length while its leading `L` stays the whole length. The engine had the correction only as a
//! standalone helper; no solve could ask for it. Here: solve-json's
//! `projectile.plastic_tip_length_m` (and so the bridge's `solve`), and the CLI's
//! `trajectory --plastic-tip-length` and its `--profile` CSV column `PLASTIC_TIP_LENGTH`, which
//! the CSV reader recognized and never read. A tip is part of a stated bullet length and must
//! be at least 0 and shorter than it; anything else is refused, never ignored.
//!
//! The load: a tipped 178 gr .308, 1.40 in with a 0.12 in tip, 2650 ft/s, 1:10. Sg reads 1.73
//! as an all-metal bullet and 2.05 with its tip.

use ballistics_engine::solve_json::{decode_solve_request_v1, SolveSuccessV1};
use ballistics_engine::solve_v1;

const LENGTH_M: f64 = 1.40 * 0.0254;
const TIP_M: f64 = 0.12 * 0.0254;

fn request_json(projectile_extra: &str) -> String {
    format!(
        r#"{{
            "schema_version": 1,
            "projectile": {{"mass_kg": 0.011534, "diameter_m": 0.0078232{projectile_extra},
                            "drag_model": "G1", "ballistic_coefficient": 0.5}},
            "rifle": {{"muzzle_velocity_mps": 807.72, "sight_height_m": 0.0508,
                       "twist_rate_m_per_turn": 0.254, "twist_direction": "right"}},
            "shot": {{"max_range_m": 500.0, "zero_distance_m": 100.0}},
            "atmosphere": {{"altitude_m": 0.0, "temperature_k": 288.15, "pressure_pa": 101325.0,
                            "relative_humidity": 0.0}},
            "wind": {{"speed_mps": 4.4704, "direction_from_rad": 1.5707963267948966}},
            "solver": {{"method": "rk45"}},
            "effects": {{"enhanced_spin_drift": true, "aerodynamic_jump": true}},
            "sampling": {{"interval_m": 100.0}}
        }}"#
    )
}

fn solve(projectile_extra: &str) -> SolveSuccessV1 {
    let request = decode_solve_request_v1(&request_json(projectile_extra)).expect("decodes");
    solve_v1(request).expect("solves")
}

fn refusal(projectile_extra: &str) -> (String, Option<String>, String) {
    let request = decode_solve_request_v1(&request_json(projectile_extra)).expect("decodes");
    let error = solve_v1(request).expect_err("refused").error;
    let code = serde_json::to_value(error.code).unwrap();
    (
        code.as_str().unwrap().to_string(),
        error.path().map(str::to_string),
        error.message,
    )
}

#[test]
fn solve_json_flies_the_tip_and_echoes_it() {
    let length = format!(r#", "length_m": {LENGTH_M}"#);
    let untipped = solve(&length);
    let tipped = solve(&format!(r#"{length}, "plastic_tip_length_m": {TIP_M}"#));
    let sg = |r: &SolveSuccessV1| r.summary.stability_factor.expect("a twist was stated");
    let (l, lm) = (1.40 / 0.308, 1.28 / 0.308);
    let factor = (1.0 + l * l) / (1.0 + lm * lm);
    assert!(
        (sg(&tipped) / sg(&untipped) - factor).abs() < 1e-9,
        "{} / {}",
        sg(&tipped),
        sg(&untipped)
    );
    assert_eq!((sg(&untipped) * 100.0).round() / 100.0, 1.73);
    assert_eq!((sg(&tipped) * 100.0).round() / 100.0, 2.05);
    // Spin drift and the aerodynamic jump both read that Sg.
    assert!(
        tipped.summary.spin_drift_m.unwrap().abs() > untipped.summary.spin_drift_m.unwrap().abs()
    );
    assert!(
        tipped.summary.aerodynamic_jump_moa.unwrap().abs()
            > untipped.summary.aerodynamic_jump_moa.unwrap().abs()
    );
    assert_eq!(
        tipped.resolved_request.projectile.plastic_tip_length_m,
        Some(TIP_M)
    );
    // Omitted, the key appears nowhere in the response; 0 is no tip, echoed as sent.
    let text = serde_json::to_string(&untipped).unwrap();
    assert!(!text.contains("plastic_tip_length_m"), "{text}");
    let zero = solve(&format!(r#"{length}, "plastic_tip_length_m": 0.0"#));
    assert_eq!(sg(&zero).to_bits(), sg(&untipped).to_bits());
    assert_eq!(
        zero.resolved_request.projectile.plastic_tip_length_m,
        Some(0.0)
    );
}

#[test]
fn solve_json_refuses_a_tip_it_cannot_fly_at_its_path() {
    let length = format!(r#", "length_m": {LENGTH_M}"#);
    for (extra, words) in [
        (
            format!(r#"{length}, "plastic_tip_length_m": -0.001"#),
            "must not be negative",
        ),
        (
            format!(r#"{length}, "plastic_tip_length_m": {LENGTH_M}"#),
            "shorter than the bullet",
        ),
        (
            format!(r#"{length}, "plastic_tip_length_m": 0.05"#),
            "shorter than the bullet",
        ),
        (
            format!(r#", "plastic_tip_length_m": {TIP_M}"#),
            "needs projectile.length_m",
        ),
    ] {
        let (code, path, message) = refusal(&extra);
        assert_eq!(code, "invalid_value", "{extra}");
        assert_eq!(
            path.as_deref(),
            Some("$.projectile.plastic_tip_length_m"),
            "{extra}"
        );
        assert!(message.contains(words), "{extra}: {message}");
    }
    // null is refused at its path, like every other optional number.
    let error = decode_solve_request_v1(&request_json(r#", "plastic_tip_length_m": null"#))
        .expect_err("null refused")
        .error;
    assert_eq!(error.path(), Some("$.projectile.plastic_tip_length_m"));
}

#[cfg(feature = "bridge")]
#[test]
fn the_bridge_solve_carries_the_tip() {
    let call = |extra: &str| -> serde_json::Value {
        let request: serde_json::Value = serde_json::from_str(&request_json(extra)).unwrap();
        let envelope =
            serde_json::json!({"api_version": 1, "command": "solve", "request": request});
        serde_json::from_str(&ballistics_engine::bridge::bridge_call(
            &envelope.to_string(),
        ))
        .unwrap()
    };
    let length = format!(r#", "length_m": {LENGTH_M}"#);
    let tipped = call(&format!(r#"{length}, "plastic_tip_length_m": {TIP_M}"#));
    assert_eq!(tipped["ok"], true, "{tipped}");
    let sg = tipped["result"]["summary"]["stability_factor"]
        .as_f64()
        .unwrap();
    assert_eq!((sg * 100.0).round() / 100.0, 2.05);
    assert_eq!(
        tipped["result"]["resolved_request"]["projectile"]["plastic_tip_length_m"],
        TIP_M
    );
    let refused = call(&format!(r#"{length}, "plastic_tip_length_m": -0.001"#));
    assert_eq!(refused["ok"], false, "{refused}");
    assert!(
        refused.to_string().contains("plastic_tip_length_m"),
        "{refused}"
    );
}

#[cfg(feature = "cli")]
mod cli {
    use std::path::PathBuf;
    use std::process::{Command, Output, Stdio};
    use std::sync::atomic::{AtomicU32, Ordering};

    const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

    /// A private scratch directory (also the run's HOME), removed when the test drops it.
    struct PrivateDir(PathBuf);

    impl Drop for PrivateDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn private_dir() -> PrivateDir {
        static N: AtomicU32 = AtomicU32::new(0);
        let dir = std::env::temp_dir().join(format!(
            "bx-plastic-tip-{}-{}",
            std::process::id(),
            N.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).unwrap();
        PrivateDir(dir)
    }

    fn run(dir: &PrivateDir, args: &[&str]) -> Output {
        Command::new(BIN)
            .env("HOME", &dir.0)
            .stdin(Stdio::null())
            .args(args)
            .output()
            .expect("run the CLI")
    }

    const LOAD: &[&str] = &[
        "trajectory",
        "-v",
        "2650",
        "-b",
        "0.5",
        "-m",
        "178",
        "-d",
        "0.308",
        "--twist-rate",
        "10",
        "--max-range",
        "300",
        "-o",
        "json",
    ];

    fn sg(dir: &PrivateDir, extra: &[&str]) -> f64 {
        sg_of(dir, &LOAD.iter().chain(extra).copied().collect::<Vec<_>>())
    }

    fn sg_of(dir: &PrivateDir, args: &[&str]) -> f64 {
        let out = run(dir, args);
        assert!(
            out.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        let sg = doc["stability_coefficient"].as_f64().unwrap();
        (sg * 100.0).round() / 100.0
    }

    fn csv(dir: &PrivateDir, header: &str, cells: &str) -> String {
        let path = dir.0.join("gun.csv");
        std::fs::write(&path, format!("NAME,{header}\nS1,{cells}\n")).unwrap();
        path.display().to_string()
    }

    #[test]
    fn trajectory_flies_the_tip_from_the_flag_or_the_profile_csv() {
        let dir = private_dir();
        assert_eq!(sg(&dir, &["--bullet-length", "1.40"]), 1.73);
        assert_eq!(
            sg(
                &dir,
                &["--bullet-length", "1.40", "--plastic-tip-length", "0.12"]
            ),
            2.05
        );
        assert_eq!(
            sg_of(
                &dir,
                &[
                    "--units",
                    "metric",
                    "trajectory",
                    "-v",
                    "807.72",
                    "-b",
                    "0.5",
                    "-m",
                    "11.534",
                    "-d",
                    "7.8232",
                    "--twist-rate",
                    "254",
                    "--max-range",
                    "300",
                    "--bullet-length",
                    "35.56",
                    "--plastic-tip-length",
                    "3.048",
                    "-o",
                    "json",
                ]
            ),
            2.05
        );
        // The CSV row's PLASTIC_TIP_LENGTH, which through 0.53.0 was recognized and never read,
        // and its BULLET_LENGTH, which through 0.53.0 reached only the BC tables.
        let profile = csv(&dir, "BULLET_LENGTH,PLASTIC_TIP_LENGTH", "1.40,0.12");
        let row = ["--profile", &profile, "--profile-row", "S1"];
        assert_eq!(sg(&dir, &row), 2.05);
        let length_only = csv(&dir, "BULLET_LENGTH", "1.40");
        assert_eq!(
            sg(&dir, &["--profile", &length_only, "--profile-row", "S1"]),
            1.73
        );
        // The flag wins over the row.
        let tip_flag: Vec<&str> = row
            .iter()
            .copied()
            .chain(["--plastic-tip-length", "0"])
            .collect();
        assert_eq!(sg(&dir, &tip_flag), 1.73);
    }

    #[test]
    fn trajectory_refuses_a_tip_it_cannot_fly() {
        let dir = private_dir();
        for (extra, words) in [
            (
                vec!["--plastic-tip-length", "0.12"],
                "--plastic-tip-length = 0.12 in: a plastic tip length needs the bullet's whole length",
            ),
            (
                vec!["--bullet-length", "1.40", "--plastic-tip-length", "1.40"],
                "the plastic tip must be shorter than the bullet",
            ),
            (
                vec!["--bullet-length", "1.40", "--plastic-tip-length=-0.1"],
                "the plastic tip length must not be negative",
            ),
        ] {
            let args: Vec<&str> = LOAD.iter().copied().chain(extra.clone()).collect();
            let out = run(&dir, &args);
            assert_eq!(out.status.code(), Some(1), "{extra:?}");
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(stderr.contains(words), "{extra:?}: {stderr}");
        }
        let profile = csv(&dir, "PLASTIC_TIP_LENGTH", "0.12");
        let args: Vec<&str> = LOAD
            .iter()
            .copied()
            .chain(["--profile", &profile, "--profile-row", "S1"])
            .collect();
        let out = run(&dir, &args);
        assert_eq!(out.status.code(), Some(1));
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains(
                "--profile CSV column PLASTIC_TIP_LENGTH = 0.12 in: a plastic tip length needs"
            ),
            "{stderr}"
        );
        let unreadable = csv(&dir, "BULLET_LENGTH,PLASTIC_TIP_LENGTH", "1.40,abc");
        let args: Vec<&str> = LOAD
            .iter()
            .copied()
            .chain(["--profile", &unreadable, "--profile-row", "S1"])
            .collect();
        let stderr = String::from_utf8_lossy(&run(&dir, &args).stderr).into_owned();
        assert!(
            stderr.contains("--profile CSV column PLASTIC_TIP_LENGTH = 'abc'"),
            "{stderr}"
        );
    }
}

/// A bullet length is a finite length above 0 on every surface that takes one (0.54.0), and a
/// saved profile keeps a plastic tip beside its length.
#[cfg(feature = "cli")]
mod bullet_length {
    use std::path::PathBuf;
    use std::process::{Command, Output, Stdio};
    use std::sync::atomic::{AtomicU32, Ordering};

    const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

    /// A private scratch directory (also the run's HOME), removed when the test drops it.
    struct PrivateDir(PathBuf);

    impl Drop for PrivateDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn private_dir() -> PrivateDir {
        static N: AtomicU32 = AtomicU32::new(0);
        let dir = std::env::temp_dir().join(format!(
            "bx-bullet-length-{}-{}",
            std::process::id(),
            N.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(dir.join(".ballistics/profiles")).unwrap();
        PrivateDir(dir)
    }

    fn run(dir: &PrivateDir, args: &[&str]) -> Output {
        Command::new(BIN)
            .env("HOME", &dir.0)
            .stdin(Stdio::null())
            .args(args)
            .output()
            .expect("run the CLI")
    }

    /// The tipped 178 gr .308 of this file's other tests, 2650 ft/s, 1:10.
    const LOAD: &[&str] = &[
        "-v",
        "2650",
        "-b",
        "0.5",
        "-m",
        "178",
        "-d",
        "0.308",
        "--twist-rate",
        "10",
    ];

    fn with<'a>(head: &[&'a str], tail: &[&'a str]) -> Vec<&'a str> {
        head.iter().chain(tail).copied().collect()
    }

    fn sg(dir: &PrivateDir, extra: &[&str]) -> f64 {
        let args = with(
            &with(&["trajectory"], LOAD),
            &with(&["--max-range", "300", "-o", "json"], extra),
        );
        let out = run(dir, &args);
        assert!(
            out.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        let sg = doc["stability_coefficient"].as_f64().unwrap();
        (sg * 100.0).round() / 100.0
    }

    fn refused(dir: &PrivateDir, args: &[&str], words: &str) {
        let out = run(dir, args);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{args:?}: {stderr}");
        assert!(stderr.contains(words), "{args:?}: {stderr}");
    }

    fn csv(dir: &PrivateDir, header: &str, cells: &str) -> String {
        let path = dir.0.join("gun.csv");
        std::fs::write(&path, format!("NAME,{header}\nS1,{cells}\n")).unwrap();
        path.display().to_string()
    }

    /// Up to 0.53.0 every one of these ran: a typed 0 or negative length gave a Miller Sg of 0
    /// or below (`trajectory` reported no stability factor and dropped the aerodynamic jump),
    /// `stability -l 0` read "0.0 UNSTABLE", `profile save` stored the 0 for later runs to fly,
    /// and a negative CSV cell fell to the estimate as silently as a 0.
    #[test]
    fn a_length_no_bullet_has_is_refused_on_every_cli_surface() {
        let dir = private_dir();
        for (length, reason) in [
            (
                "0",
                "--bullet-length = 0 in: the bullet length must be greater than 0",
            ),
            (
                "-1.24",
                "--bullet-length = -1.24 in: the bullet length must not be negative",
            ),
            (
                "nan",
                "--bullet-length = NaN in: the bullet length must be a finite number",
            ),
            (
                "inf",
                "--bullet-length = inf in: the bullet length must be a finite number",
            ),
        ] {
            let flag = format!("--bullet-length={length}");
            refused(&dir, &with(&with(&["trajectory"], LOAD), &[&flag]), reason);
            refused(
                &dir,
                &with(
                    &with(&["profile", "save", "bad"], LOAD),
                    &[&flag, "--plastic-tip-length", "0"],
                ),
                reason,
            );
            refused(
                &dir,
                &[
                    "true-velocity",
                    "--measured-drop",
                    "5.0",
                    "--range",
                    "600",
                    "-b",
                    "0.262",
                    "-m",
                    "175",
                    "-d",
                    "0.308",
                    "--offline",
                    &flag,
                ],
                reason,
            );
            let length_flag = format!("--length={length}");
            refused(
                &dir,
                &[
                    "stability",
                    "-m",
                    "178",
                    "-d",
                    "0.308",
                    "-t",
                    "10",
                    &length_flag,
                ],
                &reason.replace("--bullet-length", "--length"),
            );
        }
        assert!(!dir.0.join(".ballistics/profiles/bad.json").exists());
        refused(
            &dir,
            &with(
                &with(&["--units", "metric", "trajectory"], LOAD),
                &["--bullet-length", "0"],
            ),
            "--bullet-length = 0 mm: the bullet length must be greater than 0",
        );

        // A CSV cell of 0 is still no length: the estimate flies, as with no cell.
        let estimated = sg(&dir, &[]);
        let zero = csv(&dir, "BULLET_LENGTH", "0");
        assert_eq!(
            sg(&dir, &["--profile", &zero, "--profile-row", "S1"]),
            estimated
        );
        for (column, words) in [
            (
                "BULLET_LENGTH",
                "--profile CSV column BULLET_LENGTH = '-1.4': the bullet length must not be \
                 negative",
            ),
            (
                "LENGTH",
                "--profile CSV column LENGTH = '-1.4': the bullet length must not be negative",
            ),
        ] {
            let negative = csv(&dir, column, "-1.4");
            refused(
                &dir,
                &with(
                    &with(&["trajectory"], LOAD),
                    &["--profile", &negative, "--profile-row", "S1"],
                ),
                words,
            );
        }
    }

    fn write_profile(dir: &PrivateDir, name: &str, fields: &str) {
        std::fs::write(
            dir.0.join(format!(".ballistics/profiles/{name}.json")),
            format!(
                r#"{{"name": "{name}", "velocity": 2650.0, "bc": 0.5, "mass": 178.0,
                    "diameter": 0.308, "drag_model": "G1", "twist_rate": 10.0{fields}}}"#
            ),
        )
        .unwrap();
    }

    /// `profile save --plastic-tip-length` stores the tip beside the length and `trajectory
    /// --saved-profile` flies it, in either unit system; a profile without the field (every one
    /// saved before 0.54.0) has no tip; a stored length of 0 is no length (it flew Sg 0 up to
    /// 0.53.0); and a stored length or tip no bullet has is refused naming the field.
    #[test]
    fn a_saved_profile_keeps_the_tip_beside_its_length() {
        let dir = private_dir();
        let save = run(
            &dir,
            &with(
                &with(&["profile", "save", "tipped"], LOAD),
                &["--bullet-length", "1.40", "--plastic-tip-length", "0.12"],
            ),
        );
        assert!(
            save.status.success(),
            "{}",
            String::from_utf8_lossy(&save.stderr)
        );
        let stored: serde_json::Value = serde_json::from_slice(
            &std::fs::read(dir.0.join(".ballistics/profiles/tipped.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(stored["bullet_length"], 1.40);
        assert_eq!(stored["plastic_tip_length"], 0.12);
        assert_eq!(sg(&dir, &["--saved-profile", "tipped"]), 2.05);
        let metric = run(
            &dir,
            &[
                "--units",
                "metric",
                "trajectory",
                "--saved-profile",
                "tipped",
                "--max-range",
                "300",
                "-o",
                "json",
            ],
        );
        assert!(
            metric.status.success(),
            "{}",
            String::from_utf8_lossy(&metric.stderr)
        );
        let doc: serde_json::Value = serde_json::from_slice(&metric.stdout).unwrap();
        let metric_sg = doc["stability_coefficient"].as_f64().unwrap();
        assert_eq!((metric_sg * 100.0).round() / 100.0, 2.05);
        // A typed tip, 0 included, wins over the stored one.
        assert_eq!(
            sg(
                &dir,
                &["--saved-profile", "tipped", "--plastic-tip-length", "0"]
            ),
            1.73
        );
        let show = run(&dir, &["profile", "show", "tipped"]);
        assert!(
            String::from_utf8_lossy(&show.stdout).contains("Plastic tip:        0.120 in"),
            "{}",
            String::from_utf8_lossy(&show.stdout)
        );

        write_profile(&dir, "old", r#", "bullet_length": 1.40"#);
        assert_eq!(sg(&dir, &["--saved-profile", "old"]), 1.73);
        write_profile(&dir, "zero", r#", "bullet_length": 0.0"#);
        let estimated = sg(&dir, &[]);
        assert!(estimated > 1.0);
        assert_eq!(sg(&dir, &["--saved-profile", "zero"]), estimated);

        for (fields, words) in [
            (
                r#", "bullet_length": -1.40"#,
                "profile field bullet_length = -1.4 in: the bullet length must not be negative",
            ),
            (
                r#", "bullet_length": 1.40, "plastic_tip_length": 1.40"#,
                "--saved-profile field plastic_tip_length = 1.4 in with a bullet length of 1.4 \
                 in: the plastic tip must be shorter than the bullet",
            ),
            (
                r#", "plastic_tip_length": 0.12"#,
                "--saved-profile field plastic_tip_length = 0.12 in: a plastic tip length needs \
                 the bullet's whole length",
            ),
        ] {
            write_profile(&dir, "bad", fields);
            refused(
                &dir,
                &["trajectory", "--saved-profile", "bad", "--max-range", "300"],
                words,
            );
        }
        refused(
            &dir,
            &with(
                &with(&["profile", "save", "untipped"], LOAD),
                &["--plastic-tip-length", "0.12"],
            ),
            "--plastic-tip-length = 0.12 in: a plastic tip length needs the bullet's whole \
             length, tip included: give --bullet-length",
        );
    }
}
