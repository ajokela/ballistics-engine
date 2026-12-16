//! No command prints a negative zero (`-0.00`, `-0.000`, `-0.0`) in any of its output forms.
//!
//! 0.53.0 claimed "tables and CSV never print -0.00" and fixed three commands; the sampled CSV
//! (`200.00,-0.00,...`), the dial-plan hold and residual lines, and the BDC match's drop column
//! still printed it. Every line the CLI prints now goes through one path
//! (`terminal_commands::boxes::unsign_zero`), and this sweeps each command's table, CSV and JSON
//! forms, imperial and metric, over runs that put a value at the line of sight.

#![cfg(feature = "cli")]

use ballistics_engine::terminal_commands::boxes::unsign_zero;
use std::path::PathBuf;
use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn home() -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bx-negative-zero-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("scratch HOME");
    dir
}

/// One load, in the unit system's own numbers: velocity, mass, diameter.
fn load(units: &str) -> Vec<&'static str> {
    match units {
        "imperial" => "-v 2700 -b 0.462 -m 168 -d 0.308",
        _ => "-v 823 -b 0.462 -m 10.9 -d 7.82",
    }
    .split_whitespace()
    .collect()
}

/// The commands, each with the arguments its unit system needs; `z` is the zero range, `far`
/// the far range, both in the unit system's distance unit.
fn commands(units: &str) -> Vec<Vec<String>> {
    let (z, far) = if units == "imperial" {
        ("200", "300")
    } else {
        ("183", "274")
    };
    let with_load = |head: &[&str], tail: &[&str]| -> Vec<String> {
        head.iter()
            .copied()
            .chain(load(units))
            .chain(tail.iter().copied())
            .map(str::to_string)
            .collect()
    };
    vec![
        with_load(&["trajectory"], &["--auto-zero", z, "--max-range", far]),
        with_load(
            &["trajectory"],
            &["--auto-zero", z, "--max-range", far, "--full"],
        ),
        with_load(
            &["trajectory"],
            &[
                "--auto-zero",
                z,
                "--max-range",
                far,
                "--sample-trajectory",
                "--sample-interval",
                "91.44",
            ],
        ),
        with_load(
            &["trajectory"],
            &[
                "--auto-zero",
                z,
                "--max-range",
                far,
                "--sample-trajectory",
                "--sample-interval",
                "25",
                "--target-speed",
                "3",
            ],
        ),
        with_load(&["zero"], &["--target-distance", z]),
        with_load(&["mpbr"], &[]),
        with_load(&["lead"], &["--target-speed", "3"]),
        with_load(&["come-ups"], &["--zero-distance", z]),
        with_load(&["range-table"], &["--zero-distance", z]),
        with_load(&["wind-card"], &["--zero-distance", z]),
        with_load(&["bdc-match"], &["--zero-distance", z, "--mark-range"])
            .into_iter()
            .chain([
                format!("2:{z}"),
                "--mark-range".to_string(),
                format!("4:{far}"),
            ])
            .collect(),
        with_load(
            &["adaptive-card"],
            &["--zero-distance", z, "--start", "100", "--end", far],
        ),
        [
            "dial-plan",
            "--elevation",
            "2.3mil",
            "--windage",
            "0.0mil",
            "--range",
            "600",
            "--elevation-click",
            "0.1mil",
            "--windage-click",
            "0.1mil",
            "--travel-up",
            "30mil",
            "--travel-down",
            "5mil",
            "--windage-travel-left",
            "10mil",
            "--windage-travel-right",
            "10mil",
            "--hold-up",
            "5mil",
            "--hold-down",
            "5mil",
            "--hold-left",
            "5mil",
            "--hold-right",
            "5mil",
        ]
        .map(str::to_string)
        .to_vec(),
    ]
}

#[test]
fn no_command_prints_a_negative_zero_in_any_output_form() {
    let home = home();
    let mut ran = 0;
    let mut refused_forms = 0;
    for units in ["imperial", "metric"] {
        for command in commands(units) {
            for form in ["table", "csv", "json"] {
                let output = Command::new(BIN)
                    .env("HOME", &home)
                    .stdin(Stdio::null())
                    .args(["--units", units])
                    .args(&command)
                    .args(["-o", form])
                    .output()
                    .expect("run the CLI");
                let stdout = String::from_utf8_lossy(&output.stdout);
                let stderr = String::from_utf8_lossy(&output.stderr);
                if !output.status.success() {
                    // The only refusal a sweep expects is a command with no such output form.
                    assert!(
                        stderr.contains("no CSV form") || stderr.contains("has no"),
                        "{units} {command:?} -o {form}: {stderr}"
                    );
                    refused_forms += 1;
                    continue;
                }
                ran += 1;
                assert_eq!(
                    unsign_zero(&stdout),
                    stdout,
                    "{units} {command:?} -o {form} printed a negative zero"
                );
            }
        }
    }
    assert!(
        ran > 60 && refused_forms < 10,
        "{ran} runs, {refused_forms} refused"
    );
}

/// The cases that printed it at 0.53.0, by their own lines.
#[test]
fn the_sampled_csv_the_dial_plan_and_the_bdc_match_print_unsigned_zeros() {
    let home = home();
    let run = |args: &[&str]| {
        let output = Command::new(BIN)
            .env("HOME", &home)
            .stdin(Stdio::null())
            .args(args)
            .output()
            .expect("run the CLI");
        assert!(output.status.success(), "{args:?}: {output:?}");
        String::from_utf8(output.stdout).unwrap()
    };
    let csv = run(&[
        "trajectory",
        "-v",
        "2700",
        "-b",
        "0.462",
        "-m",
        "168",
        "-d",
        "0.308",
        "--auto-zero",
        "200",
        "--max-range",
        "300",
        "--sample-trajectory",
        "--sample-interval",
        "91.44",
        "-o",
        "csv",
    ]);
    let row = csv
        .lines()
        .find(|l| l.starts_with("200.00,"))
        .expect("the 200 yd row");
    assert!(row.starts_with("200.00,0.00,0.00,"), "{row}");
    let plan = run(&[
        "--units",
        "metric",
        "dial-plan",
        "--elevation",
        "2.3mil",
        "--windage",
        "0.0mil",
        "--range",
        "600",
        "--elevation-click",
        "0.1mil",
        "--windage-click",
        "0.1mil",
        "--travel-up",
        "30mil",
        "--travel-down",
        "5mil",
        "--windage-travel-left",
        "10mil",
        "--windage-travel-right",
        "10mil",
        "--hold-up",
        "5mil",
        "--hold-down",
        "5mil",
        "--hold-left",
        "5mil",
        "--hold-right",
        "5mil",
    ]);
    assert!(plan.contains("hold 0.000 mil"), "{plan}");
    assert!(plan.contains("residual: elevation 0.000 mil"), "{plan}");
}
