//! The sampled table's `Zero` flag marks the row nearest each crossing of the line of sight.
//! Up to 0.52.0 it marked the first row after the crossing: a 200 yd zero sampled every
//! 100 yd read -0.00 in at 200 yd, unflagged, and flagged the 300 yd row, 8.25 in low.

use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

#[test]
fn the_zero_row_is_the_row_at_the_zero() {
    let home = std::env::temp_dir().join(format!("bx-sampled-zero-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(
            "trajectory -v 2700 -b 0.462 -m 168 -d 0.308 --auto-zero 200 --sample-trajectory \
             --sample-interval 91.44 --max-range 500"
                .split_whitespace(),
        )
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{out:?}");
    let stdout = String::from_utf8(out.stdout).unwrap();
    let flags: Vec<(String, String)> = stdout
        .lines()
        .filter(|line| line.starts_with('│'))
        .map(|line| {
            let cells: Vec<&str> = line.split('│').map(str::trim).collect();
            (cells[1].to_string(), cells[5].to_string())
        })
        .filter(|(distance, _)| distance.parse::<f64>().is_ok())
        .collect();
    let zero_rows: Vec<&str> = flags
        .iter()
        .filter(|(_, flag)| flag.split(',').any(|f| f == "Zero"))
        .map(|(distance, _)| distance.as_str())
        .collect();
    // The rising crossing, at about 53 yd, is nearer the 100 yd row than the muzzle; the
    // falling one is the 200 yd zero itself.
    assert_eq!(zero_rows, ["100.0", "200.0"], "{stdout}");
}
