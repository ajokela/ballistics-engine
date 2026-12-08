//! `monte-carlo --sight-height`: every command's 2 in / 50 mm when omitted, honoured on every run
//! path (fixed-count, `--adaptive`, `--wez`), and disclosed where it cannot move the answer.
//!
//! monte-carlo solves no zero, and each result is a shot's departure from the unperturbed one, so
//! the sight height cancels for a level shot. It acts through `--cant` (the rifle turns about the
//! line of sight, carrying the bore around it) and through the line of sight a `--wez` sweep
//! centers its target box on.

use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const NOTE: &str = ballistics_engine::terminal_commands::MONTE_CARLO_LEVEL_SIGHT_HEIGHT_NOTE;

/// A private, empty `HOME`, so no saved profile, config or token of the machine is read.
fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-mc-sight-height-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn run(line: &str) -> Output {
    let out = Command::new(BIN)
        .env("HOME", private_home())
        .args(line.split_whitespace())
        .output()
        .expect("run the CLI");
    assert!(
        out.status.success(),
        "{line}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    out
}

fn stdout(line: &str) -> String {
    String::from_utf8(run(line).stdout).unwrap()
}

const LOAD: &str = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308";
const METRIC_LOAD: &str = "--units metric monte-carlo -v 823 -b 0.475 -m 10.9 -d 7.82";

fn canted(load: &str) -> String {
    format!("{load} -n 300 --seed 7 --target-distance 500 --cant 5 -o full")
}

fn adaptive(load: &str) -> String {
    format!("{load} --seed 7 --target-distance 500 --cant 5 --adaptive --max-samples 2000 -o full")
}

fn wez(load: &str) -> String {
    format!(
        "{load} -n 40 -a 0.1 --wez --target-size 18x30 --wez-start 200 --wez-end 400 \
         --wez-step 100 -o full"
    )
}

#[test]
fn an_omitted_sight_height_is_every_commands_2_in_or_50_mm() {
    for line in [canted(LOAD), adaptive(LOAD), wez(LOAD)] {
        assert_eq!(
            stdout(&line),
            stdout(&format!("{line} --sight-height 2")),
            "{line}"
        );
    }
    for line in [canted(METRIC_LOAD), adaptive(METRIC_LOAD), wez(METRIC_LOAD)] {
        assert_eq!(
            stdout(&line),
            stdout(&format!("{line} --sight-height 50")),
            "{line}"
        );
    }
}

#[test]
fn every_run_path_flies_the_typed_sight_height() {
    for line in [canted(LOAD), adaptive(LOAD), wez(LOAD)] {
        assert_ne!(
            stdout(&format!("{line} --sight-height 0")),
            stdout(&format!("{line} --sight-height 10")),
            "{line}"
        );
    }
}

/// A level shot outside `--wez` prints the same results whatever the sight height, so a typed
/// one is disclosed on stderr (stdout, JSON included, stays the results alone), ahead of the
/// note every unzeroed run that falls short of `--target-distance` prints (0.53.0).
#[test]
fn a_level_shot_outside_wez_discloses_that_the_sight_height_moves_nothing() {
    let level = format!("{LOAD} -n 300 --seed 7 --target-distance 500");
    for output in ["", " -o full"] {
        let line = format!("{level}{output}");
        let omitted = run(&line);
        let shortfall = String::from_utf8(omitted.stderr).unwrap();
        assert!(
            shortfall.starts_with("note: ") && shortfall.contains("--auto-zero 500"),
            "{line}: {shortfall}"
        );
        assert!(!shortfall.contains(NOTE), "{line}");
        for typed in ["0", "2", "10"] {
            let out = run(&format!("{line} --sight-height {typed}"));
            assert_eq!(out.stdout, omitted.stdout, "{line} --sight-height {typed}");
            assert_eq!(
                String::from_utf8(out.stderr).unwrap(),
                format!("{NOTE}\n{shortfall}")
            );
        }
        // Zeroed, the sight height moves the zero, so neither note is printed.
        let zeroed = run(&format!("{line} --auto-zero 500 --sight-height 3"));
        assert!(zeroed.stderr.is_empty(), "{line}");
    }
    // Where it does act, no note.
    for line in [canted(LOAD), adaptive(LOAD), wez(LOAD)] {
        let out = run(&format!("{line} --sight-height 3"));
        assert!(
            !String::from_utf8_lossy(&out.stderr).contains(NOTE),
            "{line}"
        );
    }
}

#[test]
fn a_sight_height_that_is_not_a_number_is_refused() {
    for value in ["nan", "inf"] {
        let out = Command::new(BIN)
            .env("HOME", private_home())
            .args(LOAD.split_whitespace())
            .args(["-n", "10", "--sight-height", value])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(1), "{value}");
        assert_eq!(
            String::from_utf8(out.stderr).unwrap(),
            "Error: --sight-height must be a finite number\n",
            "{value}"
        );
    }
}
