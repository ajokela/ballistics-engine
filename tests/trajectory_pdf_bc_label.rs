//! `trajectory -o pdf`'s footer names the drag the rows flew (0.53.0), as `adaptive-card`'s
//! does: the BC range of a ladder (`--bc-segment`, `--use-bc-segments`), widened by the scalar
//! when the ladder leaves a speed uncovered between its bands, or `drag curve` under
//! `--drag-table`. Through 0.52.0 it printed the scalar BC whatever flew.

#![cfg(feature = "pdf")]

#[path = "support/pdf_text.rs"]
mod pdf_text;

use std::path::PathBuf;
use std::process::Command;

use ballistics_engine::bc_estimation::BCSegmentEstimator;
use pdf_text::{contains_phrase, tokens};

/// A .308 168 gr load on G1 0.475.
const LOAD: &[&str] = &[
    "trajectory",
    "-v",
    "2700",
    "-b",
    "0.475",
    "--drag-model",
    "g1",
    "-m",
    "168",
    "-d",
    "0.308",
    "--max-range",
    "300",
    "--auto-zero",
    "100",
    "--sample-trajectory",
];

fn scratch(label: &str, extension: &str) -> PathBuf {
    std::env::temp_dir().join(format!(
        "bx_trajectory_bc_label_{}_{label}.{extension}",
        std::process::id()
    ))
}

/// The PDF `trajectory` writes for `LOAD` plus `extra`.
fn card(label: &str, extra: &[&str]) -> Vec<u8> {
    let out = scratch(label, "pdf");
    let output = Command::new(env!("CARGO_BIN_EXE_ballistics"))
        .args(LOAD)
        .args(extra)
        .args(["-o", "pdf", "--output-file", out.to_str().unwrap()])
        .output()
        .expect("run the ballistics CLI");
    assert!(
        output.status.success(),
        "{label}: the CLI failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let bytes = std::fs::read(&out).unwrap_or_else(|_| panic!("{label}: no PDF written"));
    let _ = std::fs::remove_file(&out);
    bytes
}

fn assert_footer_says(label: &str, extra: &[&str], phrase: &str) {
    let bytes = card(label, extra);
    assert!(
        contains_phrase(&bytes, label, phrase),
        "{label}: the footer must read {phrase:?}: {:?}",
        tokens(&bytes, label)
    );
}

#[test]
fn the_scalar_prints_as_before() {
    assert_footer_says("scalar", &[], "BC:0.475 (g1)");
}

#[test]
fn a_typed_ladder_prints_its_range() {
    assert_footer_says(
        "ladder",
        &[
            "--bc-segment",
            "0:2000:0.450",
            "--bc-segment",
            "2000:5000:0.470",
        ],
        "BC:0.450-0.470 (g1 ladder)",
    );
}

#[test]
fn a_ladder_with_a_gap_includes_the_scalar_that_flies_there() {
    assert_footer_says(
        "gap",
        &[
            "--bc-segment",
            "0:1500:0.450",
            "--bc-segment",
            "1800:5000:0.470",
        ],
        "BC:0.450-0.475 (g1 ladder+gap)",
    );
}

#[test]
fn the_estimated_ladder_prints_its_range() {
    let estimate = BCSegmentEstimator::estimate_bc_segments(0.475, 0.308, 168.0, "", "G1");
    let (lo, hi) = estimate
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), s| {
            (lo.min(s.bc_value), hi.max(s.bc_value))
        });
    assert!(hi - lo > 0.001, "the estimate is one figure: {estimate:?}");
    assert_footer_says(
        "estimated",
        &["--use-bc-segments"],
        &format!("BC:{lo:.3}-{hi:.3} (g1 ladder)"),
    );
}

#[test]
fn a_drag_table_prints_drag_curve() {
    let table = scratch("table", "csv");
    std::fs::write(&table, "mach,cd\n0.5,0.23\n1.0,0.40\n2.0,0.30\n3.0,0.26\n").unwrap();
    assert_footer_says(
        "curve",
        &["--drag-table", table.to_str().unwrap()],
        "BC:drag curve",
    );
    let _ = std::fs::remove_file(&table);
}
