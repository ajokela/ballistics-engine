//! A `trajectory` whose flight ends short of `--max-range` says so, and why, in every form.
//!
//! The load (2700 fps, G1 0.475, 168 gr, .308, zeroed at 100 yd) strikes the ground 60 in
//! below the default bore at 515 yd of a 1000 yd request. The table always said so; the JSON
//! and CSV said nothing, and `-o pdf` printed rows 109 to 514 yd as if that were the card.

#![cfg(feature = "cli")]

use serde_json::Value;
use std::process::{Command, Output};

#[cfg(feature = "pdf")]
#[path = "support/pdf_text.rs"]
mod pdf_text;

/// The load, zeroed at 100 yd, asked out to `max_range` yd.
fn load(max_range: &'static str) -> Vec<&'static str> {
    vec![
        "trajectory",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "--max-range",
        max_range,
        "--auto-zero",
        "100",
    ]
}

const GROUND_SENTENCE: &str = "trajectory ends at 515 yd: 1000 yd was requested, but the bullet \
     strikes the ground there, 60 in below the bore; raise --bore-height, or pass \
     --ignore-ground-impact to fly on through the ground plane";

/// Run the CLI with a private HOME inside the temp dir.
fn run(name: &str, args: &[&str]) -> Output {
    let home = std::env::temp_dir().join(format!("bx_short_flight_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&home).expect("scratch HOME");
    let output = Command::new(env!("CARGO_BIN_EXE_ballistics"))
        .args(args)
        .env("HOME", &home)
        .output()
        .expect("run the CLI");
    let _ = std::fs::remove_dir_all(&home);
    assert!(
        output.status.success(),
        "{name}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// The 1000 yd request, plus `extra`.
fn short(extra: &[&'static str]) -> Vec<&'static str> {
    load("1000")
        .into_iter()
        .chain(extra.iter().copied())
        .collect()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

fn json(output: &Output) -> Value {
    serde_json::from_slice(&output.stdout).expect("trajectory -o json emits JSON")
}

#[test]
fn the_json_carries_a_truncated_block_and_stderr_says_why() {
    let output = run("json", &short(&["-o", "json"]));
    let document = json(&output);
    let block = &document["truncated"];
    assert_eq!(block["requested_end"], 1000.0, "{block}");
    assert_eq!(block["cause"], "ground", "{block}");
    assert_eq!(block["message"], GROUND_SENTENCE, "{block}");
    // `reach` is the document's own max_range: the two can never disagree.
    assert_eq!(block["reach"], document["max_range"], "{block}");
    assert!(
        stderr(&output).contains(&format!("warning: {GROUND_SENTENCE}")),
        "{}",
        stderr(&output)
    );
}

#[test]
fn the_csv_stays_pure_and_stderr_says_why() {
    for (name, extra) in [
        ("csv", &["-o", "csv"][..]),
        ("csv_points", &["--full", "-o", "csv"][..]),
    ] {
        let output = run(name, &short(extra));
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert!(!stdout.contains("trajectory ends"), "{name}: {stdout}");
        assert!(
            stderr(&output).contains(&format!("warning: {GROUND_SENTENCE}")),
            "{name}: {}",
            stderr(&output)
        );
    }
}

/// The table already said why in its closing line; it gains no stderr repeat.
#[test]
fn the_table_names_the_strike_once() {
    let output = run("table", &short(&[]));
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        stdout
            .trim_end()
            .ends_with("Bullet struck ground at 515 yd"),
        "{stdout}"
    );
    assert!(
        !stderr(&output).contains("trajectory ends"),
        "{}",
        stderr(&output)
    );
}

/// A flight that reaches its range says nothing, in any form, even one that ends below the
/// ground plane under --ignore-ground-impact: the table used to call that a ground strike,
/// from the last point's height.
#[test]
fn a_flight_that_reaches_its_range_says_nothing() {
    for (name, args) in [
        ("reaches", load("400")),
        ("below_ground", short(&["--ignore-ground-impact"])),
    ] {
        let table = run(&format!("{name}_table"), &args);
        let stdout = String::from_utf8_lossy(&table.stdout);
        assert!(!stdout.contains("struck ground"), "{name}: {stdout}");
        let output = run(
            &format!("{name}_json"),
            &args
                .iter()
                .copied()
                .chain(["-o", "json"])
                .collect::<Vec<_>>(),
        );
        assert!(json(&output).get("truncated").is_none(), "{name}");
        for each in [&table, &output] {
            assert!(
                !stderr(each).contains("trajectory ends"),
                "{name}: {}",
                stderr(each)
            );
        }
    }
}

/// With no ground to strike, a steep shot runs out the 100 s integration cap.
#[test]
fn the_time_cap_is_named() {
    let args = [
        "trajectory",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "--angle",
        "45",
        "--ignore-ground-impact",
        "--max-range",
        "30000",
        "-o",
        "json",
    ];
    let output = run("time_cap", &args);
    let block = &json(&output)["truncated"];
    assert_eq!(block["cause"], "time_cap", "{block}");
    assert!(
        block["message"]
            .as_str()
            .unwrap()
            .contains("ran out the 100 s integration time cap"),
        "{block}"
    );
}

#[cfg(feature = "pdf")]
mod pdf {
    use super::*;

    const NOTE: &str = "TRUNCATED at 514 yd: 1000 yd requested, the bullet strikes the ground \
         at 515 yd from a 60 in bore (--bore-height, --ignore-ground-impact)";

    /// The card prints the rows it did, unchanged, and a footer note on every page saying
    /// where it stops and why, inside the margins.
    #[test]
    fn the_card_says_where_it_stops_and_why() {
        let dir = std::env::temp_dir().join(format!("bx_short_flight_pdf_{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("scratch dir");
        let path = dir.join("card.pdf");
        let path_text = path.to_str().expect("utf-8 path").to_string();
        let args: Vec<&str> = load("1000")
            .into_iter()
            .chain([
                "--sample-trajectory",
                "-o",
                "pdf",
                "--output-file",
                &path_text,
            ])
            .collect();
        let output = run("pdf", &args);
        let bytes = std::fs::read(&path).expect("PDF written");
        let _ = std::fs::remove_dir_all(&dir);

        let log = stderr(&output);
        assert!(log.contains("38 ranges from 109 to 514 yards"), "{log}");
        assert!(
            log.contains(&format!("warning: {GROUND_SENTENCE}")),
            "{log}"
        );

        let (pages, runs) = crate::pdf_text::text_runs(&bytes, "short card");
        for page in 0..pages.len() {
            let notes: Vec<&str> = runs
                .iter()
                .filter(|run| run.page == page && run.text.starts_with("TRUNCATED"))
                .map(|run| run.text.as_str())
                .collect();
            assert_eq!(notes, [NOTE], "page {}", page + 1);
        }
        let faults = crate::pdf_text::layout_faults(&pages, &runs, 10.0);
        assert!(faults.is_empty(), "{}", faults.join("\n"));
    }

    /// A card that cannot be made is refused before anything is solved, so the refusal comes
    /// alone: 0.52.0 solved first and printed the short flight's warning ahead of "PDF output
    /// requires --sample-trajectory".
    #[test]
    fn a_card_without_its_samples_is_refused_alone() {
        let dir = std::env::temp_dir().join(format!("bx_short_flight_req_{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("scratch dir");
        let path = dir.join("card.pdf");
        let path_text = path.to_str().expect("utf-8 path").to_string();
        for (extra, refusal) in [
            (
                vec!["-o", "pdf", "--output-file", path_text.as_str()],
                "Error: PDF output requires --sample-trajectory flag for trajectory data\n",
            ),
            (
                vec!["--sample-trajectory", "-o", "pdf"],
                "Error: PDF output requires --output-file\n",
            ),
        ] {
            let args: Vec<&str> = load("1000").into_iter().chain(extra).collect();
            let output = Command::new(env!("CARGO_BIN_EXE_ballistics"))
                .args(&args)
                .env("HOME", &dir)
                .output()
                .expect("run the CLI");
            assert_eq!(output.status.code(), Some(1), "{args:?}");
            assert!(output.stdout.is_empty(), "{args:?}");
            assert_eq!(stderr(&output), refusal, "{args:?}");
            assert!(!path.exists(), "{args:?}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
