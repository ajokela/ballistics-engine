//! `monte-carlo --drag-model`: the G-model `--bc` is referenced to, on every run path
//! (fixed-count, `--adaptive`, `--wez`). Omitted, it is G1, the model every run flew before the
//! flag existed, so an omitted one prints the bytes `--drag-model g1` does.

use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// A private, empty `HOME`, so no saved profile, config or token of the machine is read.
fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-mc-drag-model-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn stdout(line: &str) -> String {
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
    String::from_utf8(out.stdout).unwrap()
}

const LOAD: &str = "monte-carlo -v 2700 -b 0.243 -m 168 -d 0.308";

fn lines() -> [String; 3] {
    [
        format!("{LOAD} -n 300 --seed 7 --target-distance 500 -o full"),
        format!("{LOAD} --seed 7 --target-distance 500 --adaptive --max-samples 2000 -o full"),
        format!(
            "{LOAD} -n 40 -a 0.1 --wez --target-size 18x30 --wez-start 200 --wez-end 400 \
             --wez-step 100 -o full"
        ),
    ]
}

#[test]
fn an_omitted_drag_model_is_g1() {
    for line in lines() {
        assert_eq!(
            stdout(&line),
            stdout(&format!("{line} --drag-model g1")),
            "{line}"
        );
    }
}

#[test]
fn every_run_path_flies_the_typed_drag_model() {
    for line in lines() {
        assert_ne!(
            stdout(&line),
            stdout(&format!("{line} --drag-model g7")),
            "{line}"
        );
    }
}

/// A G7 BC flown as G7 carries much farther than the same number flown as G1, which is what a
/// G7 BC typed with no way to say so used to fly.
#[test]
fn a_g7_bc_flies_as_g7() {
    let mean_range = |line: &str| -> f64 {
        let json: serde_json::Value = serde_json::from_str(&stdout(line)).expect("JSON");
        json["mean_range"].as_f64().expect("mean_range")
    };
    let line = format!("{LOAD} -n 300 --seed 7 --target-distance 500 -o full");
    let g1 = mean_range(&line);
    let g7 = mean_range(&format!("{line} --drag-model g7"));
    assert!(g7 > g1 + 20.0, "g1 {g1} m, g7 {g7} m");
}
