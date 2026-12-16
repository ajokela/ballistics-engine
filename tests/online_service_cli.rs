//! The CLI's online paths against a loopback stand-in for the online service, from a private
//! `HOME`: what a request says about the rifle, how an answer that is an HTTP error status is
//! reported, what `--compare` shows, and when the Terms of Service let a run use the service.
//!
//! The stand-in serves the API and, at `/terms.txt`, the Terms of Service (the CLI fetches them
//! from it through `BALLISTICS_TEST_TERMS_URL`, which only a process under this package's test
//! harness reads). It records every request it gets. No test answers the terms prompt with yes.
#![cfg(all(feature = "cli", feature = "online"))]

use std::collections::HashMap;
use std::io::{Read, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::sync::{Arc, Mutex};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// The version the CLI's terms acceptance records name.
const TOS_VERSION: &str = "2026-01-26";

/// The .308 168 gr G1 0.462 load the handbook audit flew online.
const LOAD: &[&str] = &[
    "--velocity",
    "2700",
    "--bc",
    "0.462",
    "--mass",
    "168",
    "--diameter",
    "0.308",
];

/// One request the stand-in got: its request line.
#[derive(Clone, Debug)]
struct Recorded {
    line: String,
}

impl Recorded {
    fn path(&self) -> &str {
        let target = self.line.split(' ').nth(1).unwrap_or_default();
        target.split('?').next().unwrap_or_default()
    }

    fn query(&self) -> HashMap<String, String> {
        let target = self.line.split(' ').nth(1).unwrap_or_default();
        target
            .split_once('?')
            .map(|(_, query)| query)
            .unwrap_or_default()
            .split('&')
            .filter_map(|pair| pair.split_once('='))
            .map(|(name, value)| (name.to_string(), value.to_string()))
            .collect()
    }
}

/// A loopback stand-in: `/terms.txt` answers `terms` (404 when `None`), every other path
/// answers `status` with `body`.
struct StandIn {
    url: String,
    requests: Arc<Mutex<Vec<Recorded>>>,
}

impl StandIn {
    fn new(status: u16, body: &str, terms: Option<&str>) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}", listener.local_addr().unwrap());
        let requests = Arc::new(Mutex::new(Vec::new()));
        let recorded = Arc::clone(&requests);
        let body = body.to_string();
        let terms = terms.map(str::to_string);
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let Ok(mut stream) = stream else { continue };
                let mut request = Vec::new();
                let mut buffer = [0_u8; 4096];
                let head_end = loop {
                    let read = stream.read(&mut buffer).unwrap_or(0);
                    if read == 0 {
                        break None;
                    }
                    request.extend_from_slice(&buffer[..read]);
                    if let Some(end) = request.windows(4).position(|w| w == b"\r\n\r\n") {
                        break Some(end + 4);
                    }
                };
                let Some(head_end) = head_end else { continue };
                let head = String::from_utf8_lossy(&request[..head_end]).into_owned();
                let length: usize = head
                    .lines()
                    .find_map(|line| {
                        let (name, value) = line.split_once(':')?;
                        name.eq_ignore_ascii_case("content-length")
                            .then(|| value.trim().parse().unwrap_or(0))
                    })
                    .unwrap_or(0);
                while request.len() < head_end + length {
                    let read = stream.read(&mut buffer).unwrap_or(0);
                    if read == 0 {
                        break;
                    }
                    request.extend_from_slice(&buffer[..read]);
                }
                let recorded_request = Recorded {
                    line: head.lines().next().unwrap_or_default().to_string(),
                };
                let (code, answer) = if recorded_request.path() == "/terms.txt" {
                    match &terms {
                        Some(text) => (200, text.clone()),
                        None => (404, "not found".to_string()),
                    }
                } else {
                    (status, body.clone())
                };
                recorded.lock().unwrap().push(recorded_request);
                let _ = write!(
                    stream,
                    "HTTP/1.1 {code} Status\r\nContent-Type: application/json\r\n\
                     Content-Length: {}\r\nConnection: close\r\n\r\n{answer}",
                    answer.len()
                );
            }
        });
        StandIn { url, requests }
    }

    fn terms_url(&self) -> String {
        format!("{}/terms.txt", self.url)
    }

    /// The requests that reached the API, not the terms.
    fn api_requests(&self) -> Vec<Recorded> {
        self.requests
            .lock()
            .unwrap()
            .iter()
            .filter(|request| request.path() != "/terms.txt")
            .cloned()
            .collect()
    }
}

/// The CLI's hash of a terms text (FNV-1a, 64 bits, in hex).
fn terms_hash(text: &str) -> String {
    let mut hash: u64 = 0xcbf29ce484222325;
    for &byte in text.as_bytes() {
        hash ^= byte as u64;
        hash = hash.wrapping_mul(0x100000001b3);
    }
    format!("{hash:x}")
}

/// A fresh, empty home inside the temp dir; with `record`, a terms acceptance record.
fn private_home(tag: &str, record: Option<(bool, &str, &str)>) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let home = std::env::temp_dir().join(format!(
        "ballistics-online-{tag}-{}-{nanos}",
        std::process::id()
    ));
    let dir = home.join(".ballistics");
    std::fs::create_dir_all(&dir).unwrap();
    if let Some((accepted, version, hash)) = record {
        std::fs::write(
            dir.join("tos.json"),
            format!(
                r#"{{"accepted": {accepted}, "accepted_version": "{version}", "accepted_at": "0", "terms_hash": "{hash}"}}"#
            ),
        )
        .unwrap();
    }
    home
}

/// A home that has accepted exactly `terms`.
fn accepted_home(tag: &str, terms: &str) -> PathBuf {
    private_home(tag, Some((true, TOS_VERSION, &terms_hash(terms))))
}

fn run(home: &Path, terms_url: &str, args: &[&str]) -> Output {
    Command::new(BIN)
        .env("HOME", home)
        .env("BALLISTICS_TEST_TERMS_URL", terms_url)
        .args(args)
        .stdin(Stdio::null())
        .output()
        .unwrap()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn stdout(output: &Output) -> String {
    String::from_utf8_lossy(&output.stdout).into_owned()
}

/// An API answer with `points` trajectory points every 50 yd, starting at the muzzle 2 in
/// below the line of sight, with the BC confidence as the service sends it: an object.
fn api_answer(points: usize) -> String {
    let trajectory: Vec<String> = (0..points)
        .map(|i| {
            let yards = 50.0 * i as f64;
            let drop = if i == 0 { -2.0 } else { -0.5 * i as f64 };
            format!(
                r#"{{"distance": {{"value": {yards}}}, "drop": {{"value": {drop}}}, "wind_drift": {{"value": 0.0}}, "velocity": {{"value": 2600.0}}, "energy": {{"value": 2500.0}}, "time": {{"value": 0.1}}}}"#
            )
        })
        .collect();
    format!(
        r#"{{"results": {{"barrel_angle": {{"value": 0.07}}}}, "bc_confidence": {{"confidence": 0.66, "lower_bound": 0.93, "upper_bound": 1.07, "source": "stand-in"}}, "trajectory": [{}]}}"#,
        trajectory.join(", ")
    )
}

/// An API answer as the service flies a rifle past the ground: rows every 100 yd with these
/// drops (inches, negative below the line of sight) and velocities 100 fps apart from 2700, and
/// `results` at 1000 yd (a 400 in drop there, positive below, as the service sends it).
fn api_flight(drops_in: &[f64]) -> String {
    let trajectory: Vec<String> = drops_in
        .iter()
        .enumerate()
        .map(|(i, drop)| {
            let yards = 100.0 * i as f64;
            let velocity = 2700.0 - 100.0 * i as f64;
            let time = 0.1 * i as f64;
            format!(
                r#"{{"distance": {{"value": {yards}}}, "drop": {{"value": {drop}}}, "wind_drift": {{"value": 0.0}}, "velocity": {{"value": {velocity}}}, "energy": {{"value": 2000.0}}, "time": {{"value": {time}}}}}"#
            )
        })
        .collect();
    format!(
        r#"{{"results": {{"barrel_angle": {{"value": 0.07}}, "max_range": 1000.0, "drop": {{"value": 400.0}}, "time_of_flight": {{"value": 1.7}}, "final_velocity": {{"value": 1170.0}}, "final_energy": {{"value": 510.0}}}}, "trajectory": [{}]}}"#,
        trajectory.join(", ")
    )
}

/// Crosses the ground 62 in below the line of sight (a 60 in bore, a 2 in sight) between the
/// 300 yd and 400 yd rows: at 326.63 yd on the parabola through those rows and the 200 yd one,
/// 2373.37 fps and 0.32663 s, the rest interpolated in range.
const STRIKES_AT_327_YD: &[f64] = &[-2.0, 1.0, -10.0, -50.0, -98.0, -160.0, -240.0];

/// The four signed-in commands (the online reverse solvers), each with the arguments it
/// requires.
fn signed_in_args(url: &str) -> Vec<Vec<&str>> {
    vec![
        vec![
            "recommend-powder",
            "--cartridge",
            "308 Winchester",
            "--bullet-weight",
            "168",
            "--desired-velocity",
            "2650",
            "--api-url",
            url,
        ],
        vec![
            "recommend-twist",
            "--caliber",
            "0.308",
            "--weight",
            "168",
            "--overall-length",
            "1.24",
            "--nose-length",
            "0.65",
            "--api-url",
            url,
        ],
        vec![
            "recommend-col",
            "--cartridge",
            "308 Winchester",
            "--api-url",
            url,
        ],
        vec![
            "calibrate-bc",
            "--diameter",
            "0.308",
            "--length",
            "1.24",
            "--weight",
            "168",
            "--api-url",
            url,
        ],
    ]
}

fn trajectory_args<'a>(extra: &[&'a str], url: &'a str) -> Vec<&'a str> {
    let mut args = vec!["trajectory"];
    args.extend_from_slice(LOAD);
    args.extend_from_slice(extra);
    args.extend_from_slice(&["--api-url", url]);
    args
}

/// An ordinary `trajectory --online` describes the shot the local solve flies: the CLI's sight
/// height, a typed bullet length, and the zero range `--auto-zero` names (the service zeroes
/// every shot, at 100 yd or 100 m when none is named, and the run says so). The flight is asked
/// for past the ground, which the CLI applies to the answer: the API refuses a flight that
/// strikes its ground short of the target (HTTP 400), and the default 1000 yd from a 60 in bore
/// always does. It sent a ground of 0.0 up to 0.52.0, at the muzzle, so every run without
/// `--ignore-ground-impact` failed; and it sent no sight height, so the API used its own.
#[test]
fn an_online_trajectory_describes_the_rifle_the_local_solve_flies() {
    let terms = "the terms in force";
    let stand_in = StandIn::new(200, &api_answer(3), Some(terms));
    let home = accepted_home("rifle", terms);
    const PAST_THE_GROUND: Option<&str> = Some("-1000000000.0");
    // (the flags typed, the query parameters they must send (None = not sent), and the zero
    // the run's note names, if it prints one)
    type Case<'a> = (
        &'a [&'a str],
        [(&'a str, Option<&'a str>); 4],
        Option<&'a str>,
    );
    let cases: [Case; 5] = [
        (
            &["--max-range", "1000", "--auto-zero", "300", "--online"],
            [
                ("ground_threshold", PAST_THE_GROUND),
                ("sight_height", Some("2.000")),
                ("bullet_length", None),
                ("zero_distance", Some("300.0")),
            ],
            None,
        ),
        (
            &["--max-range", "1000", "--online"],
            [
                ("ground_threshold", PAST_THE_GROUND),
                ("sight_height", Some("2.000")),
                ("bullet_length", None),
                ("zero_distance", Some("100.0")),
            ],
            Some("100 yd"),
        ),
        (
            &[
                "--max-range",
                "1000",
                "--online",
                "--bore-height",
                "48",
                "--sight-height",
                "1.5",
                "--bullet-length",
                "1.215",
            ],
            [
                ("ground_threshold", PAST_THE_GROUND),
                ("sight_height", Some("1.500")),
                ("bullet_length", Some("1.215")),
                ("zero_distance", Some("100.0")),
            ],
            Some("100 yd"),
        ),
        (
            &[
                "--units",
                "metric",
                "--max-range",
                "900",
                "--online",
                "--bore-height",
                "1000",
                "--sight-height",
                "40",
            ],
            [
                ("ground_threshold", PAST_THE_GROUND),
                ("sight_height", Some("1.575")),
                ("bullet_length", None),
                ("zero_distance", Some("109.4")),
            ],
            Some("100 m"),
        ),
        (
            &["--max-range", "1000", "--online", "--ignore-ground-impact"],
            [
                ("ground_threshold", PAST_THE_GROUND),
                ("sight_height", Some("2.000")),
                ("bullet_length", None),
                ("zero_distance", Some("100.0")),
            ],
            Some("100 yd"),
        ),
    ];
    for (extra, expected, zero) in cases {
        let args = trajectory_args(extra, &stand_in.url);
        let output = run(&home, &stand_in.terms_url(), &args);
        assert!(output.status.success(), "{extra:?}: {}", stderr(&output));
        assert!(
            !stderr(&output).contains("Warning"),
            "{extra:?}: {}",
            stderr(&output)
        );
        let note = zero.map(|zero| {
            format!(
                "note: the online service zeroes every shot: it flew this one zeroed at {zero} \
                 (choose the range with --auto-zero RANGE)"
            )
        });
        assert_eq!(
            stderr(&output)
                .lines()
                .find(|line| line.starts_with("note: the online")),
            note.as_deref(),
            "{extra:?}"
        );
        let sent = stand_in.api_requests().pop().expect("a request was sent");
        assert_eq!(sent.path(), "/v1/calculate");
        let query = sent.query();
        for (name, value) in expected {
            assert_eq!(
                query.get(name).map(String::as_str),
                value,
                "{name} for {extra:?}: {}",
                sent.line
            );
        }
    }
    std::fs::remove_dir_all(home).unwrap();
}

/// The flight ends at the ground as a local one does: at the crossing interpolated between the
/// rows that bracket it, with the summary there and the local trajectory's closing line, or
/// its stderr warning and JSON `truncated` block. Up to 0.52.0 a flight that struck the ground
/// short of `--max-range` came back as HTTP 400 and nothing else.
#[test]
fn an_online_flight_ends_at_the_ground_as_a_local_one_does() {
    let terms = "the terms in force";
    let stand_in = StandIn::new(200, &api_flight(STRIKES_AT_327_YD), Some(terms));
    let home = accepted_home("ground", terms);

    let table = run(
        &home,
        &stand_in.terms_url(),
        &trajectory_args(&["--online", "--full"], &stand_in.url),
    );
    assert!(table.status.success(), "{}", stderr(&table));
    let text = stdout(&table);
    assert!(text.contains(" Max Range:           326.63 yd"), "{text}");
    assert!(text.contains(" Time of Flight:       0.327 s"), "{text}");
    assert!(text.contains(" Impact Velocity:    2373.37 fps"), "{text}");
    assert!(
        text.contains("\nBullet struck ground at 327 yd\n"),
        "{text}"
    );
    // The rows stop at the crossing, which is the last.
    assert!(text.contains("│    326.6 │   -62.00 │"), "{text}");
    assert!(!text.contains("│    400.0 │"), "{text}");

    let json = run(
        &home,
        &stand_in.terms_url(),
        &trajectory_args(&["--online", "-o", "json"], &stand_in.url),
    );
    assert!(json.status.success(), "{}", stderr(&json));
    let doc: serde_json::Value = serde_json::from_slice(&json.stdout).unwrap();
    assert!((doc["max_range"].as_f64().unwrap() - 326.62813 * 0.9144).abs() < 1e-4);
    assert_eq!(doc["truncated"]["cause"], "ground");
    assert!((doc["truncated"]["reach"].as_f64().unwrap() - 326.62813).abs() < 1e-4);
    assert!(
        stderr(&json).contains(
            "warning: trajectory ends at 327 yd: 1000 yd was requested, but the bullet strikes \
             the ground there, 60 in below the bore"
        ),
        "{}",
        stderr(&json)
    );

    // Through the ground, as asked: the whole flight, and no strike.
    let through = run(
        &home,
        &stand_in.terms_url(),
        &trajectory_args(&["--online", "--ignore-ground-impact"], &stand_in.url),
    );
    assert!(through.status.success(), "{}", stderr(&through));
    assert!(stdout(&through).contains(" Max Range:          1000.00 yd"));
    assert!(!stdout(&through).contains("struck ground"));
    std::fs::remove_dir_all(home).unwrap();
}

/// A 4xx/5xx answer is reported as the status the API sent, with the reason it gave, and a 401
/// or 402 with its login or subscription hint, on `trajectory --online`, `true-velocity` and the
/// reverse solvers. ureq 3's default turned each into `Network error: http status: N`, so the
/// hints never printed.
#[test]
fn api_statuses_come_back_as_statuses_with_their_hints() {
    let terms = "the terms in force";
    let home = accepted_home("statuses", terms);
    for status in [400_u16, 401, 402, 500] {
        let stand_in = StandIn::new(
            status,
            r#"{"error": "the reason the API gave"}"#,
            Some(terms),
        );
        let trajectory = trajectory_args(&["--max-range", "500", "--online"], &stand_in.url);
        let true_velocity = vec![
            "true-velocity",
            "--measured-drop",
            "4.66",
            "--range",
            "600",
            "--bc",
            "0.462",
            "--mass",
            "168",
            "--diameter",
            "0.308",
            "--api-url",
            &stand_in.url,
        ];
        let mut every = vec![trajectory, true_velocity];
        every.extend(signed_in_args(&stand_in.url));
        for args in every {
            let output = run(&home, &stand_in.terms_url(), &args);
            let stderr = stderr(&output);
            assert_eq!(output.status.code(), Some(1), "{args:?}: {stderr}");
            assert!(
                stderr.contains(&format!("Server error {status}: the reason the API gave")),
                "{} {status}: {stderr}",
                args[0]
            );
            assert!(!stderr.contains("Network error"), "{stderr}");
            assert_eq!(
                stderr.contains("Hint: Unauthorized - run `ballistics login`"),
                status == 401,
                "{} {status}: {stderr}",
                args[0]
            );
            assert_eq!(
                stderr.contains("needs an active Ballistics Insight subscription"),
                status == 402,
                "{} {status}: {stderr}",
                args[0]
            );
        }
    }
    std::fs::remove_dir_all(home).unwrap();
}

/// `--compare` flies the same rifle on both legs and shows the whole range: the request carries
/// the CLI's sight height, every API point is a row (the table stopped after ten), and the BC
/// confidence the service sends as an object is shown.
#[test]
fn the_comparison_shows_every_point_and_the_bc_confidence() {
    let terms = "the terms in force";
    let stand_in = StandIn::new(200, &api_answer(15), Some(terms));
    let home = accepted_home("compare", terms);
    let args = trajectory_args(
        &[
            "--max-range",
            "700",
            "--sample-interval",
            "45.72",
            "--compare",
            "--ignore-ground-impact",
        ],
        &stand_in.url,
    );
    let output = run(&home, &stand_in.terms_url(), &args);
    std::fs::remove_dir_all(home).unwrap();
    assert!(output.status.success(), "{}", stderr(&output));
    let sent = stand_in.api_requests().pop().expect("a request was sent");
    assert_eq!(
        sent.query().get("sight_height").map(String::as_str),
        Some("2.000")
    );

    let table = stdout(&output);
    assert!(
        table.contains(" BC Confidence:         66.0%"),
        "no BC confidence line:\n{table}"
    );
    let rows: Vec<Vec<f64>> = table
        .lines()
        .map(|line| {
            line.split(['║', '│'])
                .filter_map(|cell| cell.trim().parse().ok())
                .collect::<Vec<f64>>()
        })
        .filter(|values| values.len() == 4)
        .collect();
    assert_eq!(rows.len(), 15, "{table}");
    assert_eq!(rows[14][0], 700.0, "{table}");
    // Both legs start 2 in below the line of sight: the same sight height, and a difference
    // of zero printed as one ("+0.00"), never "-0.00".
    assert_eq!(rows[0], vec![0.0, -2.0, -2.0, 0.0], "{table}");
    assert!(!table.contains("-0.00"), "{table}");
}

/// Both legs of `--compare` end at the ground, each where it strikes it, and the table says
/// where. The API leg is asked for past the ground (the API refuses a flight that strikes its
/// ground short of the target) and ended at it here.
#[test]
fn both_comparison_legs_end_at_the_ground() {
    let terms = "the terms in force";
    let stand_in = StandIn::new(200, &api_flight(STRIKES_AT_327_YD), Some(terms));
    let home = accepted_home("compare-ground", terms);
    let output = run(
        &home,
        &stand_in.terms_url(),
        &trajectory_args(&["--compare"], &stand_in.url),
    );
    std::fs::remove_dir_all(home).unwrap();
    assert!(output.status.success(), "{}", stderr(&output));
    let sent = stand_in.api_requests().pop().expect("a request was sent");
    assert_eq!(
        sent.query().get("ground_threshold").map(String::as_str),
        Some("-1000000000.0")
    );
    let table = stdout(&output);
    assert!(table.contains("║    326.6 │   -62.00 │"), "{table}");
    assert!(!table.contains("║    400.0 │"), "{table}");
    assert!(
        table.contains("Bullet struck ground at 327 yd (API)"),
        "{table}"
    );
    // The local leg is the real solve, zeroed at 100 yd like the API's: it strikes the ground
    // a little past 500 yd, beyond this stand-in's rows.
    let local: f64 = table
        .lines()
        .find_map(|line| {
            line.strip_prefix("Bullet struck ground at ")?
                .strip_suffix(" yd (local)")
        })
        .and_then(|yards| yards.parse().ok())
        .unwrap_or_else(|| panic!("no local ground line:\n{table}"));
    assert!((500.0..530.0).contains(&local), "{table}");
    assert!(!table.contains("-0.00"), "{table}");
}

/// No acceptance on file and no terms to accept: the run is refused before any request, in
/// the words the user typed. `trajectory --online` went on ("Proceeding with online mode...")
/// and sent its request, and `true-velocity`, which has no `--online` flag, spoke of one.
#[test]
fn without_an_acceptance_and_without_the_terms_nothing_is_sent() {
    let stand_in = StandIn::new(200, &api_answer(3), None);
    let home = private_home("unavailable", None);
    let true_velocity_args = [
        "true-velocity",
        "--measured-drop",
        "4.66",
        "--range",
        "600",
        "--bc",
        "0.462",
        "--mass",
        "168",
        "--diameter",
        "0.308",
        "--api-url",
        &stand_in.url,
    ];
    let cases: [(Vec<&str>, &str, &str); 3] = [
        (
            trajectory_args(&["--max-range", "500", "--online"], &stand_in.url),
            "--online uses the online service, whose Terms of Service must be accepted first",
            "Hint: omit --online to calculate locally",
        ),
        (
            trajectory_args(
                &["--max-range", "500", "--compare", "--ignore-ground-impact"],
                &stand_in.url,
            ),
            "--compare uses the online service, whose Terms of Service must be accepted first",
            "Hint: omit --compare to calculate locally",
        ),
        (
            true_velocity_args.to_vec(),
            "true-velocity uses the online service, whose Terms of Service must be accepted first",
            "Hint: add --offline to calculate locally",
        ),
    ];
    for (args, refusal, hint) in cases {
        let output = run(&home, &stand_in.terms_url(), &args);
        let stderr = stderr(&output);
        assert_eq!(output.status.code(), Some(1), "{args:?}: {stderr}");
        assert!(stderr.contains(refusal), "{stderr}");
        assert!(stderr.contains(hint), "{stderr}");
        if args[0] == "true-velocity" || args.contains(&"--compare") {
            assert!(!stderr.contains("--online"), "{stderr}");
        }
    }
    // The signed-in commands sent their request without asking up to this release. They run
    // online only, so the refusal points to no local way.
    for args in signed_in_args(&stand_in.url) {
        let output = run(&home, &stand_in.terms_url(), &args);
        let stderr = stderr(&output);
        assert_eq!(output.status.code(), Some(1), "{args:?}: {stderr}");
        assert!(
            stderr.contains(&format!(
                "{} uses the online service, whose Terms of Service must be accepted first",
                args[0]
            )),
            "{stderr}"
        );
        assert!(!stderr.contains("Hint:"), "{stderr}");
        assert!(!stderr.contains("--online"), "{stderr}");
    }
    assert!(stand_in.api_requests().is_empty());
    assert!(!home.join(".ballistics").join("tos.json").exists());
    std::fs::remove_dir_all(home).unwrap();
}

/// A run with no terminal to ask at (standard input closed or not a terminal: a script, cron,
/// CI) is refused, sends nothing and records nothing, so it never withdraws an acceptance on
/// file; it says how to accept. Up to this release it recorded a refusal, so the first
/// scripted run after the terms changed wiped the acceptance of the old ones. Changed terms
/// are still caught by their hash though the record names this release's version.
#[test]
fn a_run_without_a_terminal_is_refused_and_records_nothing() {
    let stand_in = StandIn::new(200, &api_answer(3), Some("the new terms"));
    let true_velocity = vec![
        "true-velocity",
        "--measured-drop",
        "4.66",
        "--range",
        "600",
        "--bc",
        "0.462",
        "--mass",
        "168",
        "--diameter",
        "0.308",
        "--api-url",
        &stand_in.url,
    ];
    let online = trajectory_args(&["--max-range", "500", "--online"], &stand_in.url);
    let compare = trajectory_args(&["--max-range", "500", "--compare"], &stand_in.url);
    let signed_in = signed_in_args(&stand_in.url);
    let mut every = vec![
        (&online, "--online"),
        (&compare, "--compare"),
        (&true_velocity, "true-velocity"),
    ];
    every.extend(signed_in.iter().map(|args| (args, args[0])));
    for (args, what) in every {
        for (record, state) in [
            (
                Some("the old terms"),
                "have changed since you accepted them",
            ),
            (None, "have not been accepted"),
        ] {
            let home = match record {
                Some(old) => accepted_home("no-terminal", old),
                None => private_home("no-terminal", None),
            };
            let tos = home.join(".ballistics").join("tos.json");
            let before = std::fs::read(&tos).ok();
            let output = run(&home, &stand_in.terms_url(), args);
            let stderr = stderr(&output);
            assert_eq!(output.status.code(), Some(1), "{stderr}");
            assert!(
                stderr.contains(&format!(
                    "{what} uses the online service, whose Terms of Service {state}, and they \
                     can only be accepted at a terminal: run the command once in a terminal to \
                     read and accept them ({}). Nothing was sent or recorded.",
                    stand_in.terms_url()
                )),
                "{stderr}"
            );
            assert!(!stderr.contains("Do you accept"), "{stderr}");
            if what != "--online" {
                assert!(!stderr.contains("--online"), "{stderr}");
            }
            assert_eq!(
                std::fs::read(&tos).ok(),
                before,
                "{what}: the record changed"
            );
            std::fs::remove_dir_all(home).unwrap();
        }
    }
    assert!(stand_in.api_requests().is_empty());
}

/// Terms that cannot be fetched, with this release's terms accepted: the run goes on, and says
/// it could not check them.
#[test]
fn unreachable_terms_under_an_acceptance_warn_and_go_on() {
    let stand_in = StandIn::new(200, &api_answer(3), None);
    let home = private_home("unchecked", Some((true, TOS_VERSION, "0")));
    let args = trajectory_args(&["--max-range", "500", "--online"], &stand_in.url);
    let output = run(&home, &stand_in.terms_url(), &args);
    std::fs::remove_dir_all(home).unwrap();
    assert!(output.status.success(), "{}", stderr(&output));
    assert!(
        stderr(&output).contains(
            "Warning: the Terms of Service could not be checked for changes (Failed to fetch \
             Terms of Service: http status: 404); --online goes on under the terms you accepted."
        ),
        "{}",
        stderr(&output)
    );
    assert_eq!(stand_in.api_requests().len(), 1);
}

/// `true-velocity --help` says the command uses the online service and how not to.
#[test]
fn true_velocity_help_says_it_uses_the_online_service() {
    let help = Command::new(BIN)
        .args(["true-velocity", "--help"])
        .output()
        .unwrap();
    let help = stdout(&help);
    assert!(
        help.contains(
            "A single observation (--measured-drop and --range alone) is calculated by the \
             online service"
        ),
        "{help}"
    );
    assert!(
        help.contains(
            "Calculate locally; without it a single observation is calculated by the online \
             service"
        ),
        "{help}"
    );
    let commands = Command::new(BIN).arg("--help").output().unwrap();
    assert!(
        stdout(&commands).contains("via the online service unless --offline"),
        "{}",
        stdout(&commands)
    );
}
