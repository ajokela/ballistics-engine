//! `monte-carlo` zeroes the rifle with `--auto-zero`, says why shots fall short without it, and
//! prints its summary in `--units`.
//!
//! Up to 0.52.0 the command had no zero: its default `--angle 0` holds the bore level 1.5 m
//! above the ground, so at `--target-distance 600` (yd) 96.7 % of the shots fell short and the
//! hit probability was 0 with no word of why; and the summary printed metres and m/s under the
//! default `--units imperial`, beside a `--target-radius` read in yards.

use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const SHOT: &str =
    "monte-carlo -v 2700 -b 0.462 -m 168 -d 0.308 --target-distance 600 -n 300 --seed 7";

fn run(args: &str) -> Output {
    static N: AtomicU32 = AtomicU32::new(0);
    let home = std::env::temp_dir().join(format!(
        "bx-mc-auto-zero-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&home).unwrap();
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(args.split_whitespace())
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{args}: {out:?}");
    out
}

fn json(args: &str) -> (serde_json::Value, String) {
    let out = run(&format!("{args} -o json"));
    (
        serde_json::from_slice(&out.stdout).unwrap(),
        String::from_utf8(out.stderr).unwrap(),
    )
}

#[test]
fn auto_zero_brings_the_shots_to_the_target() {
    let (level, level_note) = json(SHOT);
    assert!(
        level["target_shortfall_fraction"].as_f64().unwrap() > 0.9,
        "{level}"
    );
    assert_eq!(level["hit_probability"], 0.0, "{level}");
    assert_eq!(
        level_note,
        "note: 96.7 % of the shots fell short of --target-distance: the bore is held at --angle \
         0 degrees from 4.9 ft above the ground, with no zero solved; --auto-zero 600 zeroes the \
         rifle at the target first, as trajectory --auto-zero does\n"
    );

    // Zeroed at the target, only the default 0.1 degree angle dispersion's low shots fall short.
    let (zeroed, zeroed_note) = json(&format!("{SHOT} --auto-zero 600"));
    assert!(
        zeroed["target_shortfall_fraction"].as_f64().unwrap() < 0.1,
        "{zeroed}"
    );
    assert!(
        zeroed["hit_probability"].as_f64().unwrap() > 0.05,
        "{zeroed}"
    );
    assert_eq!(zeroed_note, "");
    // --auto-zero overrides --angle.
    assert_eq!(json(&format!("{SHOT} --auto-zero 600 --angle 3")).0, zeroed);
    // A metric target is named in metres.
    let (_, metric_note) = json(
        "-u metric monte-carlo -v 823 -b 0.462 -m 10.9 -d 7.82 --target-distance 550 -n 100 \
         --seed 7",
    );
    assert!(
        metric_note.contains("; --auto-zero 550 zeroes the rifle at the target first"),
        "{metric_note}"
    );
}

#[test]
fn auto_zero_reaches_the_adaptive_and_wez_paths() {
    let adaptive = |extra: &str| {
        json(&format!(
            "{SHOT} --adaptive --min-samples 200 --max-samples 400 --mc-batch-size 200 {extra}"
        ))
    };
    let (level, note) = adaptive("");
    assert!(
        level["arrivals"].as_u64().unwrap() < level["samples"].as_u64().unwrap(),
        "{level}"
    );
    assert!(note.contains("fell short of --target-distance"), "{note}");
    let (zeroed, note) = adaptive("--auto-zero 600");
    assert!(
        zeroed["arrivals"].as_u64().unwrap() > level["arrivals"].as_u64().unwrap(),
        "{zeroed}"
    );
    assert_eq!(note, "");

    let wez = |extra: &str| {
        String::from_utf8(
            run(&format!(
                "monte-carlo -v 2700 -b 0.462 -m 168 -d 0.308 --wez --target-size 18x30 -n 100 \
                 --wez-start 600 --wez-end 600 -o statistics {extra}"
            ))
            .stdout,
        )
        .unwrap()
    };
    assert_ne!(wez(""), wez("--auto-zero 600"));
}

#[test]
fn the_summary_is_in_the_runs_units() {
    let imperial = String::from_utf8(run(&format!("{SHOT} --auto-zero 600")).stdout).unwrap();
    for line in [" Mean Range:", " Std Dev Range:", " CEP (arrivals):"] {
        let row = imperial.lines().find(|l| l.contains(line)).unwrap();
        assert!(row.contains(" yd "), "{row}");
    }
    for line in [" Mean Impact Vel:", " Std Dev Velocity:"] {
        let row = imperial.lines().find(|l| l.contains(line)).unwrap();
        assert!(row.contains(" fps "), "{row}");
    }
    // The JSON is SI whatever the units: the same run's mean range in metres, which the
    // summary prints in yards.
    let (si, _) = json(&format!("{SHOT} --auto-zero 600"));
    let mean_range_yd = imperial
        .lines()
        .find(|l| l.contains(" Mean Range:"))
        .and_then(|row| row.split_whitespace().nth(3))
        .unwrap()
        .parse::<f64>()
        .unwrap();
    let mean_range_m = si["mean_range"].as_f64().unwrap();
    assert!(
        (mean_range_yd - mean_range_m / 0.9144).abs() < 0.006,
        "{mean_range_yd} yd vs {mean_range_m} m"
    );

    let adaptive = String::from_utf8(
        run(&format!(
            "{SHOT} --auto-zero 600 --adaptive --min-samples 200 --max-samples 200 \
             --mc-batch-size 200"
        ))
        .stdout,
    )
    .unwrap();
    for (line, unit) in [
        ("hit radius:", " yd"),
        ("target distance:", " yd"),
        ("impact velocity:", " fps"),
        ("drop at target:", " in"),
        ("drift at target:", " in"),
    ] {
        let row = adaptive.lines().find(|l| l.contains(line)).unwrap();
        assert!(row.contains(unit), "{row}");
    }
    let target = adaptive
        .lines()
        .find(|l| l.contains("target distance:"))
        .unwrap();
    assert!(target.contains("600.0000 yd"), "{target}");
}
