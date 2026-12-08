//! Every box-drawn table and summary box the CLI prints lines up: each line of a box has the
//! same display width, its column edges sit where its top border's junctions do, and every edge
//! is a box character (no ASCII `|`).
//!
//! They did not. `wind-card`'s `5 mph` headers were three columns wider than their drift cells
//! and `come-ups` drew two of its header edges as `|`. Header labels overflowed their columns:
//! `range-table`'s `(ft-lb)`, `(SMOA)` and `(CLICKS)`, `lead`'s `Lead (SMOA)`, and
//! `trajectory --full`'s `Energy(ft-lb)` and `Ring(clicks)`. Most of the double-ruled summary
//! boxes (`trajectory`, `zero`, `mpbr`, `stability`, ...) were one column short of their frame.
//!
//! Each command runs in both unit systems and in every dial unit it takes, so a label that only
//! one unit prints cannot hide. `come-ups`, `range-table` and `stability` print through the
//! library code the browser terminal runs too, and `tests/browser_terminal_parity.rs` holds the
//! two surfaces to the same bytes.

use ballistics_engine::terminal_commands::boxes::misaligned_boxes;
use std::process::Command;
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const LOAD_IMPERIAL: &[&str] = &[
    "--velocity",
    "2650",
    "--bc",
    "0.262",
    "--drag-model",
    "g7",
    "--mass",
    "175",
    "--diameter",
    "0.308",
    "--sight-height",
    "1.5",
];

const LOAD_METRIC: &[&str] = &[
    "--velocity",
    "808",
    "--bc",
    "0.262",
    "--drag-model",
    "g7",
    "--mass",
    "11.3",
    "--diameter",
    "7.82",
    "--sight-height",
    "38",
];

const DIAL_UNITS: [&str; 5] = ["mil", "moa", "smoa", "iphy", "clicks"];

/// A private `HOME`, so no saved profile or config of the machine running the test is read.
fn private_home() -> std::path::PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-table-borders-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Run the CLI and return its stdout, which must hold at least one box.
fn boxed_stdout(home: &std::path::Path, args: &[&str]) -> String {
    let output = Command::new(BIN)
        .env("HOME", home)
        .args(args)
        .output()
        .expect("run the CLI");
    assert!(
        output.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).expect("utf8");
    assert!(
        stdout.contains('┌') || stdout.contains('╔'),
        "{args:?} printed no box:\n{stdout}"
    );
    stdout
}

/// Run every command line, collect every box that does not line up, and fail naming them all.
fn assert_all_line_up(runs: Vec<Vec<String>>) {
    let home = private_home();
    let mut failures = Vec::new();
    for args in &runs {
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let stdout = boxed_stdout(&home, &args);
        for (top, problem) in misaligned_boxes(&stdout) {
            failures.push(format!("{args:?}\n  box {top}\n  {problem}\n{stdout}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

/// `units` ("imperial"/"metric"), `command`, the load for those units, then `extra`.
fn line(units: &str, command: &str, extra: &[&str]) -> Vec<String> {
    let load = if units == "metric" {
        LOAD_METRIC
    } else {
        LOAD_IMPERIAL
    };
    // lead refuses --sight-height (it solves no zero), so its line flies the load without one.
    let load = match (command, load) {
        ("lead", [rest @ .., "--sight-height", _]) => rest,
        _ => load,
    };
    ["--units", units, command]
        .iter()
        .chain(load)
        .chain(extra)
        .map(|s| s.to_string())
        .collect()
}

#[test]
fn card_tables_line_up_in_every_dial_unit() {
    let mut runs = Vec::new();
    for units in ["imperial", "metric"] {
        for unit in DIAL_UNITS {
            let dial = ["--adjustment-unit", unit];
            let span = [
                "--zero-distance",
                "100",
                "--start",
                "100",
                "--end",
                "500",
                "--step",
                "100",
            ];
            let with = |rest: &[&'static str]| -> Vec<&'static str> {
                span.iter().chain(&dial).chain(rest).copied().collect()
            };
            runs.push(line(
                units,
                "come-ups",
                &with(&["--elevation-click-value", "0.1mil"]),
            ));
            runs.push(line(
                units,
                "range-table",
                &with(&["--elevation-click-value", "0.1mil", "--wind-speed", "10"]),
            ));
            runs.push(line(
                units,
                "wind-card",
                &with(&[
                    "--windage-click-value",
                    "0.1mil",
                    "--wind-speeds",
                    "5,10,12.5,40",
                ]),
            ));
            runs.push(line(
                units,
                "wind-card",
                &with(&[
                    "--windage-click-value",
                    "0.1mil",
                    "--wind-speeds",
                    "5,10",
                    "--wind-angles",
                    "45,90",
                ]),
            ));
        }
    }
    assert_all_line_up(runs);
}

#[test]
fn lead_and_trajectory_tables_line_up_in_every_dial_unit() {
    let mut runs = Vec::new();
    for units in ["imperial", "metric"] {
        for unit in DIAL_UNITS {
            let lead = [
                "--start",
                "100",
                "--end",
                "500",
                "--step",
                "100",
                "--target-speed",
                "5",
                "--adjustment-unit",
                unit,
                "--windage-click-value",
                "0.1mil",
            ];
            runs.push(line(units, "lead", &lead));
            let mut bodies = lead.to_vec();
            bodies.extend_from_slice(&["--target-length", "1.5"]);
            runs.push(line(units, "lead", &bodies));
            runs.push(line(
                units,
                "trajectory",
                &[
                    "--max-range",
                    "500",
                    "--full",
                    "--target-speed",
                    "5",
                    "--adjustment-unit",
                    unit,
                    "--elevation-click-value",
                    "0.1mil",
                ],
            ));
        }
        runs.push(line(units, "trajectory", &["--max-range", "500", "--full"]));
        for reference in ["los", "target"] {
            runs.push(line(
                units,
                "trajectory",
                &[
                    "--max-range",
                    "600",
                    "--sample-trajectory",
                    "--sample-interval",
                    "25",
                    "--drops-reference",
                    reference,
                ],
            ));
        }
    }
    assert_all_line_up(runs);
}

#[test]
fn summary_boxes_line_up() {
    let mut runs = Vec::new();
    for units in ["imperial", "metric"] {
        runs.push(line(units, "trajectory", &["--max-range", "500"]));
        runs.push(line(
            units,
            "trajectory",
            &["--max-range", "500", "--twist-rate", "10"],
        ));
        runs.push(line(units, "zero", &["--target-distance", "200"]));
        runs.push(line(units, "zero", &["--from-angle", "0.1"]));
        runs.push(line(units, "mpbr", &[]));
        runs.push(line(
            units,
            "adaptive-card",
            &["--zero-distance", "100", "--start", "100", "--end", "500"],
        ));
        runs.push(line(
            units,
            "adaptive-card",
            &[
                "--zero-distance",
                "100",
                "--start",
                "100",
                "--end",
                "500",
                "--adjustment",
                "moa",
            ],
        ));
    }
    let strings = |args: &[&str]| args.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    runs.push(strings(&[
        "stability",
        "--mass",
        "175",
        "--diameter",
        "0.308",
        "--length",
        "1.24",
        "--twist-rate",
        "10",
    ]));
    runs.push(strings(&[
        "--units",
        "metric",
        "stability",
        "--mass",
        "11.3",
        "--diameter",
        "7.82",
        "--length",
        "31.5",
        "--twist-rate",
        "254",
    ]));
    for units in ["imperial", "metric"] {
        runs.push(strings(&[
            "--units",
            units,
            "generate-bc-segments",
            "--bc",
            "0.262",
            "--mass",
            "175",
            "--diameter",
            "0.308",
            "--drag-model",
            "g7",
        ]));
        runs.push(strings(&[
            "--units",
            units,
            "true-velocity",
            "--offline",
            "--bc",
            "0.262",
            "--mass",
            "175",
            "--diameter",
            "0.308",
            "--range",
            "600",
            "--measured-drop",
            "4.0",
            "--chrono-velocity",
            "2650",
        ]));
        runs.push(strings(&[
            "--units",
            units,
            "monte-carlo",
            "--velocity",
            "2650",
            "--bc",
            "0.262",
            "--mass",
            "175",
            "--diameter",
            "0.308",
            "--num-sims",
            "50",
            "--target-distance",
            "300",
        ]));
        runs.push(strings(&[
            "--units",
            units,
            "monte-carlo",
            "--velocity",
            "2650",
            "--bc",
            "0.262",
            "--mass",
            "175",
            "--diameter",
            "0.308",
            "--num-sims",
            "50",
            "--wez",
            "--wez-start",
            "100",
            "--wez-end",
            "300",
            "--wez-step",
            "100",
            "--target-size",
            "18x30",
        ]));
    }
    assert_all_line_up(runs);
}

/// A saved profile's `profile show` box and the `profile list` table, including a name longer
/// than the list's 18-column default.
#[test]
fn profile_boxes_line_up() {
    let home = private_home();
    for name in ["short", "a-profile-name-longer-than-eighteen"] {
        let output = Command::new(BIN)
            .env("HOME", &home)
            .args(["profile", "save", name])
            .args(LOAD_IMPERIAL)
            .args(["--zero-distance", "100", "--bullet-name", "175 SMK"])
            .output()
            .expect("profile save");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let mut failures = Vec::new();
    for args in [
        vec!["profile", "list"],
        vec!["profile", "show", "short"],
        vec!["profile", "show", "a-profile-name-longer-than-eighteen"],
    ] {
        let stdout = boxed_stdout(&home, &args);
        for (top, problem) in misaligned_boxes(&stdout) {
            failures.push(format!("{args:?}\n  box {top}\n  {problem}\n{stdout}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

/// The two headers this was reported against, pinned as text.
#[test]
fn the_reported_headers_print_box_edges_in_line_with_their_rows() {
    let home = private_home();
    let wind = boxed_stdout(
        &home,
        &[
            "wind-card",
            "--velocity",
            "2650",
            "--bc",
            "0.262",
            "--drag-model",
            "g7",
            "--mass",
            "175",
            "--diameter",
            "0.308",
            "--sight-height",
            "1.5",
            "--zero-distance",
            "100",
            "--start",
            "100",
            "--end",
            "200",
            "--step",
            "100",
            "--wind-speeds",
            "5,10",
        ],
    );
    assert!(
        wind.contains(
            "┌──────────┬──────────┬──────────┐\n\
             │Range (yd)│    5 mph │   10 mph │\n\
             ├──────────┼──────────┼──────────┤\n"
        ),
        "{wind}"
    );
    let come_ups = boxed_stdout(
        &home,
        &[
            "come-ups",
            "--velocity",
            "2650",
            "--bc",
            "0.262",
            "--drag-model",
            "g7",
            "--mass",
            "175",
            "--diameter",
            "0.308",
            "--zero-distance",
            "100",
            "--adjustment-unit",
            "moa",
        ],
    );
    assert!(
        come_ups.contains("│Range (yd)│Drop (MOA)│Come-Up   │ Vel (fps)│Energy    │ Time (s) │"),
        "{come_ups}"
    );
    assert!(!come_ups.contains('|'), "{come_ups}");
}

/// The `trajectory --compare` box (local solve vs the online API), here against a local stand-in
/// for the API that reports a BC confidence and a correction name too long for one line. Its
/// frame was three columns narrower than the grid of drops inside it, whose columns opened with
/// no `╤`; and a long line now continues on the next one instead of pushing the border out.
#[cfg(feature = "online")]
#[test]
fn the_online_comparison_box_lines_up() {
    use std::io::{Read, Write};
    let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let address = listener.local_addr().unwrap();
    let server = std::thread::spawn(move || {
        let (mut stream, _) = listener.accept().unwrap();
        let mut request = Vec::new();
        let mut buffer = [0_u8; 4096];
        while !request.windows(4).any(|window| window == b"\r\n\r\n") {
            let bytes = stream.read(&mut buffer).unwrap();
            if bytes == 0 {
                break;
            }
            request.extend_from_slice(&buffer[..bytes]);
        }
        let body = r#"{
  "results": {"barrel_angle": 0.0},
  "bc_confidence": 0.87,
  "ml_corrections_applied": ["drag", "a-correction-name-much-longer-than-the-box-is-wide"],
  "trajectory": [
    {"distance": {"value": 0.0}, "drop": {"value": -1.5}, "wind_drift": 0.0, "velocity": 2600.0, "energy": 2600.0, "time": 0.0},
    {"distance": {"value": 100.0}, "drop": {"value": 0.0}, "wind_drift": 0.0, "velocity": 2400.0, "energy": 2200.0, "time": 0.12}
  ]
}"#;
        write!(
            stream,
            "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
            body.len(),
            body
        )
        .unwrap();
    });

    let home = private_home();
    let config_dir = home.join(".ballistics");
    std::fs::create_dir_all(&config_dir).unwrap();
    std::fs::write(
        config_dir.join("tos.json"),
        r#"{"accepted": true, "accepted_version": "2026-01-26", "accepted_at": "test", "terms_hash": "test"}"#,
    )
    .unwrap();
    let api_url = format!("http://{address}");
    let mut args: Vec<&str> = vec!["trajectory"];
    args.extend_from_slice(LOAD_IMPERIAL);
    args.extend_from_slice(&[
        "--max-range",
        "200",
        "--compare",
        "--ignore-ground-impact",
        "--api-url",
        &api_url,
    ]);
    let stdout = boxed_stdout(&home, &args);
    server.join().unwrap();

    let problems = misaligned_boxes(&stdout);
    assert!(problems.is_empty(), "{problems:?}\n{stdout}");
    assert!(stdout.contains("COMPARISON: LOCAL vs API"), "{stdout}");
    assert!(
        stdout.contains("╠══════════╤══════════╤══════════╤══════════╣"),
        "{stdout}"
    );
    // The long name is all there, across two lines.
    let joined: String = stdout
        .lines()
        .filter(|line| line.starts_with('║'))
        .map(|line| line.trim_matches('║').trim())
        .collect();
    assert!(
        joined.contains("a-correction-name-much-longer-than-the-box-is-wide"),
        "{stdout}"
    );
}
