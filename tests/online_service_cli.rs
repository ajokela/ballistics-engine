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

fn trajectory_args<'a>(extra: &[&'a str], url: &'a str) -> Vec<&'a str> {
    let mut args = vec!["trajectory"];
    args.extend_from_slice(LOAD);
    args.extend_from_slice(extra);
    args.extend_from_slice(&["--api-url", url]);
    args
}

/// An ordinary `trajectory --online` describes the shot the local solve flies: the ground
/// `--bore-height` below the muzzle (the API measures it from the muzzle, in the request's
/// yards) and the CLI's sight height. It sent a ground of 0.0, at the muzzle, where no zero can
/// be found, so every run without `--ignore-ground-impact` failed with HTTP 400; and it sent no
/// sight height, so the API used a default of its own.
#[test]
fn an_online_trajectory_describes_the_rifle_the_local_solve_flies() {
    let terms = "the terms in force";
    let stand_in = StandIn::new(200, &api_answer(3), Some(terms));
    let home = accepted_home("rifle", terms);
    // (the flags typed, and the query parameters they must send: None = not sent)
    type Case<'a> = (&'a [&'a str], [(&'a str, Option<&'a str>); 3]);
    let cases: [Case; 4] = [
        (
            &["--max-range", "1000", "--auto-zero", "100", "--online"],
            [
                ("ground_threshold", Some("-1.6667")),
                ("sight_height", Some("2.000")),
                ("bullet_length", None),
            ],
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
                ("ground_threshold", Some("-1.3333")),
                ("sight_height", Some("1.500")),
                ("bullet_length", Some("1.215")),
            ],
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
                ("ground_threshold", Some("-1.0936")),
                ("sight_height", Some("1.575")),
                ("bullet_length", None),
            ],
        ),
        (
            &["--max-range", "1000", "--online", "--ignore-ground-impact"],
            [
                ("ground_threshold", Some("-1000000000.0")),
                ("sight_height", Some("2.000")),
                ("bullet_length", None),
            ],
        ),
    ];
    for (extra, expected) in cases {
        let args = trajectory_args(extra, &stand_in.url);
        let output = run(&home, &stand_in.terms_url(), &args);
        assert!(output.status.success(), "{extra:?}: {}", stderr(&output));
        assert!(
            !stderr(&output).contains("Warning"),
            "{extra:?}: {}",
            stderr(&output)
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
        let recommend_twist = vec![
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
            &stand_in.url,
        ];
        for args in [trajectory, true_velocity, recommend_twist] {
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
    // Both legs start 2 in below the line of sight: the same sight height.
    assert_eq!(rows[0], vec![0.0, -2.0, -2.0, 0.0], "{table}");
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
    assert!(stand_in.api_requests().is_empty());
    assert!(!home.join(".ballistics").join("tos.json").exists());
    std::fs::remove_dir_all(home).unwrap();
}

/// Terms changed since they were accepted are shown and asked again, though the record names
/// this release's version (only the version was compared, so the record was enough). No answer
/// is a refusal, recorded against the new terms; nothing is sent.
#[test]
fn changed_terms_are_asked_again() {
    let stand_in = StandIn::new(200, &api_answer(3), Some("the new terms"));
    for args in [
        trajectory_args(&["--max-range", "500", "--online"], &stand_in.url),
        vec![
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
        ],
    ] {
        let home = accepted_home("changed", "the old terms");
        let output = run(&home, &stand_in.terms_url(), &args);
        let stderr = stderr(&output);
        assert_eq!(output.status.code(), Some(1), "{stderr}");
        assert!(
            stderr.contains("THE TERMS OF SERVICE HAVE CHANGED: ACCEPTANCE REQUIRED"),
            "{stderr}"
        );
        assert!(stderr.contains("the new terms"), "{stderr}");
        assert!(stderr.contains("No answer was read"), "{stderr}");
        let what = if args[0] == "true-velocity" {
            "true-velocity"
        } else {
            "--online"
        };
        assert!(
            stderr.contains(&format!(
                "Terms of Service not accepted: {what} cannot use the online service."
            )),
            "{stderr}"
        );
        if what == "true-velocity" {
            assert!(!stderr.contains("--online"), "{stderr}");
        }
        let record: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(home.join(".ballistics").join("tos.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(record["accepted"], false);
        assert_eq!(record["terms_hash"], terms_hash("the new terms"));
        std::fs::remove_dir_all(home).unwrap();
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
