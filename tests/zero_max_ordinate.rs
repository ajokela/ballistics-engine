//! `zero`'s Max Ordinate is the path's highest point above the line of sight, as `mpbr`'s is.
//! Up to 0.52.0 it was the highest point above the bore, a sight height more: a 200 yd zero with
//! a 1.5 in sight reported 0.100 yd (3.6 in) where the path rises 2.1 in over the sight line.

use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const ZERO: &str = "zero --velocity 2700 --bc 0.462 --mass 168 --diameter 0.308 --sight-height 1.5";

fn stdout(args: &str) -> String {
    let home = std::env::temp_dir().join(format!("bx-zero-max-ord-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(args.split_whitespace())
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{args}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn json(args: &str) -> serde_json::Value {
    serde_json::from_str(&stdout(&format!("{args} -o json"))).unwrap()
}

#[test]
fn the_max_ordinate_is_measured_from_the_line_of_sight() {
    let doc = json(&format!("{ZERO} --target-distance 200"));
    assert_eq!(doc["max_ordinate_reference"], "line_of_sight");
    let above_sight_line = doc["max_ordinate"].as_f64().unwrap();
    // The same apex 0.52.0 measured from the bore, less the 1.5 in sight height: on a level line
    // of sight the peak is the same point. Re-captured in 0.53.0 for its exact unit constants
    // (m/s to fps is 1 / 0.3048) and the standard 1013.25 hPa an omitted imperial pressure now
    // flies (the rounded 29.92 inHg, 1013.2075 hPa, before); with both put back the old apex
    // held: 0.09986860182664767 -> 0.09986837390511509 yd from the bore (-2.3e-6 relative),
    // 0.058201935159981004 -> 0.058201707238448426 yd above the line of sight (-3.9e-6).
    assert!(
        (above_sight_line - (0.09986837390511509 - 1.5 / 36.0)).abs() < 1e-12,
        "{above_sight_line}"
    );
    let table = stdout(&format!("{ZERO} --target-distance 200"));
    assert!(
        table.contains(&format!(" Max Ord. above LOS:{:>8.3} yd", above_sight_line)),
        "{table}"
    );
}

#[test]
fn zero_and_mpbr_report_one_max_ordinate() {
    // mpbr's own zero for an 8 in vital zone, and its max ordinate above the sight line.
    let mpbr = json(
        "mpbr --velocity 2700 --bc 0.462 --mass 168 --diameter 0.308 --sight-height 1.5 \
         --vital-zone 8",
    );
    let zero_range = mpbr["zero_range"]
        .as_f64()
        .or_else(|| mpbr["optimal_zero"].as_f64())
        .unwrap_or_else(|| panic!("{mpbr}"));
    let mpbr_in = mpbr["max_ordinate"].as_f64().unwrap();
    let zero = json(&format!("{ZERO} --target-distance {zero_range}"));
    let zero_in = zero["max_ordinate"].as_f64().unwrap() * 36.0;
    assert!(
        (zero_in - mpbr_in).abs() < 0.1,
        "zero {zero_in} in, mpbr {mpbr_in} in"
    );
}
