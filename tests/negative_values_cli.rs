//! Three classes of CLI input fixed together, through the binary as a user runs it:
//!
//! - A negative number typed as its own token (`--temperature -10`) is a value on every flag
//!   that takes a number, exactly as `--temperature=-10` is. clap used to read `-10` as a short
//!   flag, so every cold temperature, downhill angle, southern latitude, left or low offset and
//!   below-sea-level altitude needed the `=` spelling. A flag missing its value still does not
//!   swallow the next flag. (`src/main.rs`'s `flag_value_rule_tests` checks every flag of every
//!   command; this file checks the result end to end.)
//! - A barrel twist of zero or less is refused on every command that takes one, in the one
//!   rule's words. `stability -t 0` used to print an Sg of 0.00, a negative twist an Sg from its
//!   magnitude, and `trajectory` flew either silently with no spin drift.
//! - A default that only made sense in imperial no longer flies its bare number in metric:
//!   `compare --sight-height` (a bare 1.5, flown as 1.5 in or 1.5 mm; now 2 in / 50 mm, as every
//!   other command), `mpbr --vital-zone` (8 in, flown as 8 cm; now 20 cm) and `trajectory`'s
//!   fallback velocity (2800 fps, flown as 2800 m/s; now 853.44 m/s).

use std::process::{Command, Output};

/// The binary cargo built for this test run (tests/cli_binary_path_guard.rs).
fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_ballistics")
}

fn run(args: &[&str]) -> Output {
    Command::new(bin())
        .args(args)
        .output()
        .expect("run the CLI")
}

fn stdout(args: &[&str]) -> String {
    let out = run(args);
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).expect("utf8")
}

/// `base` with `flag value` gives the same stdout as `base` with `flag=value`.
fn same_both_ways(base: &[&str], flag: &str, value: &str) {
    let mut spaced = base.to_vec();
    spaced.extend([flag, value]);
    let equals_form = format!("{flag}={value}");
    let mut equals = base.to_vec();
    equals.push(&equals_form);
    assert_eq!(stdout(&spaced), stdout(&equals), "{base:?} {flag} {value}");
}

const LOAD: [&str; 8] = ["-v", "2700", "-b", "0.475", "-m", "168", "-d", "0.308"];

#[test]
fn a_negative_number_is_a_value_as_its_own_token() {
    let trajectory: Vec<&str> = [&["trajectory"][..], &LOAD, &["--max-range", "300"]].concat();
    for (flag, value) in [
        ("--temperature", "-10"),
        ("--shooting-angle", "-15"),
        ("--altitude", "-200"),
        ("--wind-vertical", "-2"),
        ("--wind-direction", "-90"),
        ("--velocity-adjustment", "-25"),
    ] {
        same_both_ways(&trajectory, flag, value);
    }
    let coriolis: Vec<&str> = [
        &trajectory[..],
        &["--enable-coriolis", "--shot-direction", "90"],
    ]
    .concat();
    same_both_ways(&coriolis, "--latitude", "-33.9");
    let zeroed: Vec<&str> = [&trajectory[..], &["--auto-zero", "100"]].concat();
    same_both_ways(&zeroed, "--zero-poi-up", "-0.5");
    same_both_ways(&zeroed, "--zero-temperature", "-5");

    let zero: Vec<&str> = [&["zero"][..], &LOAD, &["--target-distance", "200"]].concat();
    same_both_ways(&zero, "--temperature", "-20");
    same_both_ways(&zero, "--target-height", "-3");

    for command in ["come-ups", "range-table", "wind-card"] {
        let card: Vec<&str> = [
            &[command][..],
            &LOAD,
            &["--zero-distance", "100", "--end", "300"],
        ]
        .concat();
        same_both_ways(&card, "--temperature", "-10");
        same_both_ways(&card, "--zero-poi-up", "-1");
    }
    same_both_ways(
        &[
            "compare",
            "--load",
            "a:g7:0.243:175:2650",
            "--load",
            "b:g7:0.523:168:2700",
            "--zero-distance",
            "100",
        ],
        "--temperature",
        "-10",
    );
    same_both_ways(
        &[
            "stability",
            "-m",
            "168",
            "-d",
            "0.308",
            "-l",
            "1.215",
            "-t",
            "10",
        ],
        "--temperature",
        "-25",
    );
    same_both_ways(
        &[&["lead"][..], &LOAD, &["--target-speed", "5"]].concat(),
        "--temperature",
        "-5",
    );
    same_both_ways(&[&["mpbr"][..], &LOAD].concat(), "--temperature", "-5");
    same_both_ways(
        &["powder", "-v", "2700", "--temperature", "10"],
        "--powder-temp",
        "-15",
    );
    // Text values that start with a negative temperature.
    same_both_ways(
        &["powder", "-v", "2700", "--temperature", "-5"],
        "--powder-temp-curve",
        "-10:2650,20:2700",
    );
    same_both_ways(&["powder", "-v", "2700"], "--sweep", "-20:40:20");
}

#[test]
fn a_flag_missing_its_value_does_not_swallow_the_next_flag() {
    let out = run(&[
        "trajectory",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "--temperature",
        "--pressure",
        "29",
    ]);
    assert_eq!(out.status.code(), Some(2));
    assert!(
        String::from_utf8_lossy(&out.stderr)
            .contains("a value is required for '--temperature <TEMPERATURE>'"),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn a_twist_of_zero_or_less_is_refused_on_every_command_that_takes_one() {
    let home = std::env::temp_dir().join(format!("ballistics-twist-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    for (args, flag) in [
        (
            vec!["stability", "-m", "168", "-d", "0.308", "-l", "1.215"],
            "-t",
        ),
        (
            [&["trajectory"][..], &LOAD, &["--enable-spin-drift"]].concat(),
            "--twist-rate",
        ),
        (
            [&["true-wind", "--miss", "500:12"][..], &LOAD].concat(),
            "--twist-rate",
        ),
        (
            [&["profile", "save", "twisted"][..], &LOAD].concat(),
            "--twist-rate",
        ),
    ] {
        for value in ["0", "-10"] {
            let mut line = args.clone();
            line.extend([flag, value]);
            let out = Command::new(bin())
                .args(&line)
                .env("HOME", &home)
                .output()
                .expect("run the CLI");
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(2), "{line:?}: {stderr}");
            assert!(
                stderr.contains(&format!(
                    "invalid value '{value}' for '--twist-rate <TWIST_RATE>': twist rate must be \
                     positive and finite"
                )),
                "{line:?}: {stderr}"
            );
        }
    }
    // A slow metric twist is a real barrel (1:48" is 1219 mm); true-wind used to cap a twist
    // at 1000 in either unit system.
    assert!(run(&[
        "--units",
        "metric",
        "stability",
        "-m",
        "15",
        "-d",
        "11.43",
        "-l",
        "30",
        "-t",
        "1219",
    ])
    .status
    .success());
    std::fs::remove_dir_all(&home).ok();
}

#[test]
fn a_metric_default_is_a_metric_value() {
    let compare: serde_json::Value = serde_json::from_str(&stdout(&[
        "--units",
        "metric",
        "compare",
        "--load",
        "a:g7:0.243:11.3:808",
        "--load",
        "b:g1:0.475:10.9:823",
        "--zero-distance",
        "100",
        "-o",
        "json",
    ]))
    .unwrap();
    assert_eq!(compare["compare"]["conditions"]["sight_height"], 50.0);
    let imperial: serde_json::Value = serde_json::from_str(&stdout(&[
        "compare",
        "--load",
        "a:g7:0.243:175:2650",
        "--load",
        "b:g7:0.523:168:2700",
        "--zero-distance",
        "100",
        "-o",
        "json",
    ]))
    .unwrap();
    assert_eq!(imperial["compare"]["conditions"]["sight_height"], 2.0);

    let mpbr: serde_json::Value = serde_json::from_str(&stdout(&[
        "--units", "metric", "mpbr", "-v", "823", "-b", "0.475", "-m", "10.9", "-d", "7.82", "-o",
        "json",
    ]))
    .unwrap();
    assert_eq!(mpbr["vital_zone"], 20.0);
    assert_eq!(mpbr["vital_zone_unit"], "cm");
    let mpbr: serde_json::Value =
        serde_json::from_str(&stdout(&[&["mpbr"][..], &LOAD, &["-o", "json"]].concat())).unwrap();
    assert_eq!(mpbr["vital_zone"], 8.0);

    let trajectory: serde_json::Value = serde_json::from_str(&stdout(&[
        "--units",
        "metric",
        "trajectory",
        "-b",
        "0.5",
        "-m",
        "10.9",
        "-d",
        "7.82",
        "--max-range",
        "10",
        "--full",
        "-o",
        "json",
    ]))
    .unwrap();
    assert_eq!(trajectory["trajectory"][0]["velocity"], 853.44);
    let trajectory: serde_json::Value = serde_json::from_str(&stdout(&[
        "trajectory",
        "-b",
        "0.5",
        "-m",
        "168",
        "-d",
        "0.308",
        "--max-range",
        "10",
        "--full",
        "-o",
        "json",
    ]))
    .unwrap();
    assert_eq!(trajectory["trajectory"][0]["velocity"], 2800.0);
}
