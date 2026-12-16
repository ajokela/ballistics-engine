//! What the CLI's output forms carry, and what its help says about them.
//!
//! - `trajectory --sample-trajectory`: `-o json` dropped the samples, `-o csv` printed them only
//!   with `--full` and without their flags.
//! - The pitch-damping summary printed the most damped coefficient and called the flight
//!   STABLE through an undamped band; the precession line called an accumulated phase a
//!   "Max Precession".
//! - Tables printed `-0.00` at a zero range.
//! - `come-ups` took wind and sideways offsets and printed no windage.
//! - Help: `-o pdf` needs `--sample-trajectory`; Army Standard Metro is LESS dense than ICAO;
//!   the clicks unit named a click-value flag commands without it.

#![cfg(feature = "cli")]

use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-output-forms-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).expect("scratch HOME");
    dir
}

fn run(args: &[&str]) -> Output {
    let output = Command::new(BIN)
        .args(args)
        .env("HOME", home())
        .output()
        .expect("run the CLI");
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn stdout(args: &[&str]) -> String {
    String::from_utf8(run(args).stdout).expect("utf8")
}

/// 168 gr .308 at 2700 fps, G1 0.462, zeroed at 200 yd, sampled every 100 yd to 300 yd.
const SAMPLED: [&str; 15] = [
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
    "--sample-interval=91.44",
];

fn sampled(extra: &[&str]) -> String {
    let mut args = SAMPLED.to_vec();
    args.extend_from_slice(extra);
    stdout(&args)
}

#[test]
fn sampled_json_carries_the_samples_and_their_flags() {
    let doc: serde_json::Value = serde_json::from_str(&sampled(&["-o", "json"])).unwrap();
    let block = &doc["sampled_trajectory"];
    assert_eq!(block["drop_reference"], "los");
    assert_eq!(block["units"]["distance"], "yd");
    assert_eq!(block["units"]["drop"], "in");
    let rows = block["rows"].as_array().expect("rows");
    assert_eq!(rows.len(), 4, "0, 100, 200 and 300 yd: {block}");
    assert_eq!(rows[1]["distance"].as_f64(), Some(100.0));
    let flags: Vec<&str> = rows
        .iter()
        .flat_map(|r| r["flags"].as_array().unwrap())
        .map(|f| f.as_str().unwrap())
        .collect();
    assert!(flags.contains(&"zero_crossing"), "{flags:?}");
    assert!(flags.contains(&"apex"), "{flags:?}");

    // The CSV carries the same rows, with or without --full.
    let csv = sampled(&["-o", "csv"]);
    assert_eq!(csv, sampled(&["-o", "csv", "--full"]));
    let mut lines = csv.lines();
    assert_eq!(
        lines.next(),
        Some("distance_yd,drop_in,drift_in,velocity_fps,energy_ft-lb,time_s,flags")
    );
    let csv_rows: Vec<&str> = lines.collect();
    assert_eq!(csv_rows.len(), rows.len());
    for (line, row) in csv_rows.iter().zip(rows) {
        let cells: Vec<&str> = line.split(',').collect();
        assert_eq!(cells.len(), 7, "{line}");
        let distance: f64 = cells[0].parse().unwrap();
        assert!((distance - row["distance"].as_f64().unwrap()).abs() < 0.006);
        let flags: Vec<&str> = row["flags"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f.as_str().unwrap())
            .collect();
        assert_eq!(cells[6], flags.join(";"), "{line}");
    }

    // Without --sample-trajectory nothing changes: no block, the summary CSV.
    let mut plain: Vec<&str> = SAMPLED[..13].to_vec();
    plain.extend(["-o", "json"]);
    let doc: serde_json::Value = serde_json::from_str(&stdout(&plain)).unwrap();
    assert!(doc.get("sampled_trajectory").is_none());
    plain.truncate(13);
    plain.extend(["-o", "csv"]);
    assert!(stdout(&plain).starts_with("metric,value,unit\n"));
}

const DAMPED: [&str; 19] = [
    "trajectory",
    "--diameter",
    "0.308",
    "--mass",
    "168",
    "--bc",
    "0.462",
    "--velocity",
    "2700",
    "--auto-zero",
    "100",
    "--twist-rate",
    "10",
    "--enable-pitch-damping",
    "--bullet-length",
    "1.215",
    "--ignore-ground-impact",
    "--max-range",
    "1200",
];

/// The flight passes through the transonic band where the default pitch-damping coefficient
/// is positive (undamped): the summary says so instead of STABLE.
#[test]
fn the_pitch_damping_summary_reports_the_least_damped_point() {
    let table = stdout(&DAMPED);
    assert!(table.contains("Max Pitch Damping:"), "{table}");
    let status = table
        .lines()
        .find(|line| line.contains("Transonic Status:"))
        .expect("a transonic status line");
    assert!(status.contains("UNSTABLE"), "0.52.0 said STABLE: {status}");

    let mut json = DAMPED.to_vec();
    json.extend(["-o", "json"]);
    let doc: serde_json::Value = serde_json::from_str(&stdout(&json)).unwrap();
    let min = doc["min_pitch_damping"].as_f64().unwrap();
    let max = doc["max_pitch_damping"].as_f64().unwrap();
    assert!(min < 0.0 && max > 0.0, "{min} .. {max}");

    let mut precession = DAMPED.to_vec();
    precession.push("--enable-precession");
    let table = stdout(&precession);
    assert!(table.contains("Precession Phase:"), "{table}");
    assert!(!table.contains("Max Precession"), "{table}");
}

/// True when `token` prints a negative zero (`-0`, `-0.00`).
fn is_negative_zero(token: &str) -> bool {
    token.starts_with('-') && token[1..].bytes().all(|b| b == b'0' || b == b'.')
}

fn negative_zeros(text: &str) -> Vec<String> {
    text.split(|c: char| c.is_whitespace() || c == '│' || c == '|')
        .filter(|t| t.len() > 1 && is_negative_zero(t))
        .map(str::to_string)
        .collect()
}

/// Every human table prints a value that rounds to zero unsigned, at the zero range and
/// wherever else.
#[test]
fn no_table_prints_a_negative_zero() {
    let load = ["-v", "2700", "-b", "0.462", "-m", "168", "-d", "0.308"];
    let with = |command: &[&str], rest: &[&str]| {
        let mut args = command.to_vec();
        args.extend(load);
        args.extend_from_slice(rest);
        stdout(&args)
    };
    for text in [
        // Each of these printed -0.00 / -0.000 at the zero range through 0.52.0.
        stdout(&[
            "compare",
            "--load",
            "308 168 SMK:g1:0.462:168:2700:0.308",
            "--load",
            "6.5CM 140 ELD-M:g7:0.326:140:2710:0.264",
            "--zero-distance",
            "100",
            "--end",
            "300",
            "--step",
            "100",
        ]),
        sampled(&[]),
        stdout(&[
            "--units",
            "metric",
            "come-ups",
            "-v",
            "823",
            "-m",
            "10.9",
            "-d",
            "7.82",
            "-b",
            "0.475",
            "--zero-distance",
            "100",
            "--end",
            "300",
            "--step",
            "100",
        ]),
        with(
            &["range-table"],
            &["--zero-distance", "100", "--end", "300", "--step", "100"],
        ),
        with(
            &["wind-card"],
            &[
                "--zero-distance",
                "100",
                "--wind-speeds",
                "1,2,5",
                "--wind-angle",
                "5",
                "--start",
                "100",
                "--end",
                "300",
                "--step",
                "100",
            ],
        ),
        with(
            &["come-ups"],
            &[
                "--zero-distance",
                "100",
                "--end",
                "300",
                "--step",
                "100",
                "--wind-speed",
                "10",
            ],
        ),
    ] {
        assert!(negative_zeros(&text).is_empty(), "{text}");
    }
}

/// Every CSV prints a value that rounds to zero unsigned too: `compare`'s CSV printed
/// `100,-0.00,-0.00,...` at the zero range through the first 0.53.0 build, and `come-ups` and
/// `range-table` format their signed cells the same way.
#[test]
fn no_csv_prints_a_negative_zero() {
    let load = ["-v", "2700", "-b", "0.462", "-m", "168", "-d", "0.308"];
    let span = [
        "--zero-distance",
        "100",
        "--start",
        "100",
        "--end",
        "300",
        "--step",
        "100",
        "--wind-speed",
        "0",
        "-o",
        "csv",
    ];
    let with = |command: &[&str], rest: &[&str]| {
        let mut args = command.to_vec();
        args.extend(load);
        args.extend_from_slice(rest);
        args.extend(span);
        stdout(&args)
    };
    let mut compare = vec![
        "compare",
        "--load",
        "A:G7:0.262:175:2650:0.308",
        "--load",
        "B:G1:0.45:150:2900:0.308",
    ];
    compare.extend(span);
    for text in [
        stdout(&compare),
        with(&["come-ups"], &[]),
        with(
            &["come-ups"],
            &[
                "--adjustment-unit",
                "clicks",
                "--elevation-click-value",
                "0.1mil",
            ],
        ),
        with(&["range-table"], &[]),
        with(&["--units", "metric", "range-table"], &[]),
    ] {
        let cells: Vec<String> = text
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|t| t.len() > 1 && is_negative_zero(t))
            .map(str::to_string)
            .collect();
        assert!(cells.is_empty(), "{cells:?} in\n{text}");
    }
}

/// come-ups prints the windage of whatever moves the bullet sideways, the drift range-table
/// prints for the same load, and keeps its no-wind table as it was.
#[test]
fn come_ups_prints_a_wind_column_when_something_moves_the_bullet_sideways() {
    let load = [
        "-v",
        "2700",
        "-b",
        "0.462",
        "-m",
        "168",
        "-d",
        "0.308",
        "--zero-distance",
        "100",
        "--end",
        "600",
        "--step",
        "100",
    ];
    let wind = ["--wind-speed", "10", "--wind-direction", "90"];
    let mut come_ups = vec!["come-ups"];
    come_ups.extend(load);
    come_ups.extend(wind);
    let mut csv = come_ups.clone();
    csv.extend(["-o", "csv"]);
    let csv = stdout(&csv);
    assert!(
        csv.starts_with(
            "range_yd,drop_mil,come_up_mil,velocity_fps,energy_ft-lb,time_s,wind_mil\n"
        ),
        "{csv}"
    );

    let mut range_table = vec!["range-table"];
    range_table.extend(load);
    range_table.extend(wind);
    range_table.extend(["-o", "csv"]);
    let range_table = stdout(&range_table);
    for (row, reference) in csv.lines().skip(1).zip(range_table.lines().skip(1)) {
        let wind: f64 = row.split(',').nth(6).unwrap().parse().unwrap();
        let drift: f64 = reference.split(',').nth(4).unwrap().parse().unwrap();
        assert!(
            wind < 0.0,
            "a wind from the right drifts the bullet left: {row}"
        );
        assert!((wind - drift).abs() <= 0.006, "{row} vs {reference}");
    }

    let table = stdout(&come_ups);
    assert!(table.contains("│Wind (MIL)│"), "{table}");
    assert!(table.contains("+ = the bullet drifts RIGHT"), "{table}");
    let mut json = come_ups.clone();
    json.extend(["-o", "json"]);
    let doc: serde_json::Value = serde_json::from_str(&stdout(&json)).unwrap();
    assert!(doc["data"][0]["wind"].is_number(), "{doc}");

    // A sideways offset alone prints the column too; nothing sideways prints none.
    let mut offset = vec!["come-ups"];
    offset.extend(load);
    offset.extend(["--sight-offset", "0.5"]);
    assert!(stdout(&offset).contains("Wind (MIL)"));
    let mut calm = vec!["come-ups"];
    calm.extend(load);
    let calm = stdout(&calm);
    assert!(!calm.contains("Wind"), "{calm}");
}

fn help(command: &str) -> String {
    stdout(&[command, "--help"])
}

#[test]
fn trajectory_help_says_pdf_needs_sample_trajectory() {
    let text = help("trajectory");
    let output = &text[text.find("  -o, --output").expect("--output")..];
    let output = &output[..output.find("\n  -").unwrap_or(output.len())];
    assert!(output.contains("requires --sample-trajectory"), "{output}");
    let file = &text[text.find("--output-file <").expect("--output-file")..];
    let file = &file[..file.find("\n  -").unwrap_or(file.len())];
    assert!(file.contains("--sample-trajectory"), "{file}");
}

/// Army Standard Metro air (0.075126 lb/ft^3) is less dense than ICAO's (0.076474).
#[test]
fn bc_reference_help_calls_army_standard_metro_less_dense() {
    for command in ["trajectory", "zero", "monte-carlo"] {
        let text = help(command);
        assert!(!text.contains("denser Army Standard"), "{command}: {text}");
        assert!(text.contains("less dense Army Standard Metro"), "{command}");
    }
    let save = stdout(&["profile", "save", "--help"]);
    assert!(save.contains("less dense Army Standard Metro"), "{save}");
}

/// A command's help names a click-value flag only if the command has it (the clicks unit's
/// help named --elevation-click-value on wind-card, lead and tall-target, which refuse it).
#[test]
fn no_help_names_a_click_value_flag_its_command_lacks() {
    let top = stdout(&["--help"]);
    let commands: Vec<&str> = top
        .split("Commands:\n")
        .nth(1)
        .expect("command list")
        .lines()
        .take_while(|line| !line.trim().is_empty())
        .filter_map(|line| line.split_whitespace().next())
        .filter(|name| *name != "help")
        .collect();
    assert!(commands.contains(&"wind-card"), "{commands:?}");
    for command in commands {
        let text = help(command);
        for flag in ["--elevation-click-value", "--windage-click-value"] {
            let has = text
                .lines()
                .any(|line| line.trim_start().starts_with(&format!("{flag} ")));
            assert!(
                has || !text.contains(flag),
                "`{command} --help` names {flag}, which {command} does not take"
            );
        }
    }
}

/// `monte-carlo --help` says a sight height and a sight offset matter once a zero is solved:
/// "solves no zero" held only before `--auto-zero` (0.53.0), and the help said it flatly.
#[test]
fn monte_carlo_help_says_no_zero_only_without_auto_zero() {
    let text = help("monte-carlo");
    let flat = text.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(!flat.contains(". monte-carlo solves no zero"), "{flat}");
    assert_eq!(
        flat.matches("Without --auto-zero monte-carlo solves no zero")
            .count(),
        2,
        "{flat}"
    );
}

/// `estimate-bc` with no data says the same thing in the browser terminal and the CLI.
#[test]
fn estimate_bc_without_data_names_the_two_point_flags() {
    let output = Command::new(BIN)
        .args(["estimate-bc", "-v", "2700", "-m", "168", "-d", "0.308"])
        .env("HOME", home())
        .output()
        .expect("run the CLI");
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(ballistics_engine::terminal_commands::ESTIMATE_BC_NO_DATA_REFUSAL),
        "{stderr}"
    );
}
