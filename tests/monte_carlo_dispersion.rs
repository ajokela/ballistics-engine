//! `monte-carlo` reports its group's miss radii about the group's own center (0.53.0): the
//! measured mean radius and R50/R90/R95/R99 beside the Rayleigh (circular normal) figures and
//! sigma, in the summary box and as the JSON `dispersion` object.
//!
//! A measured percentile R_p rests on the roughly n(1 - p) shots beyond it, so one with fewer
//! than 10 is marked `*` and a footnote says the Rayleigh figure is the better estimate. Only the
//! shots that reach the target plane count.

use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const LOAD: &str = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --seed 7";

const FOOTNOTE: &str =
    "* Rests on fewer than 10 shots beyond it: the Rayleigh figure is the better estimate.";

fn run(args: &str) -> Output {
    static N: AtomicU32 = AtomicU32::new(0);
    let home = std::env::temp_dir().join(format!(
        "bx-mc-dispersion-{}-{}",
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

fn table(args: &str) -> String {
    String::from_utf8(run(args).stdout).unwrap()
}

fn json(args: &str) -> serde_json::Value {
    serde_json::from_slice(&run(&format!("{args} -o json")).stdout).unwrap()
}

/// The box's text lines from the dispersion heading on, without the borders.
fn dispersion_rows(table: &str) -> Vec<String> {
    table
        .lines()
        .skip_while(|line| !line.contains("Radii about mean point of impact"))
        .take_while(|line| line.starts_with('║'))
        .map(|line| {
            line.trim_start_matches('║')
                .trim_end_matches('║')
                .trim_end()
                .to_string()
        })
        .collect()
}

/// 40 simulations at a 300 yd target zeroed there: every shot arrives, enough for R50 (20 needed)
/// but not R90, R95 or R99 (100, 200, 1000), which are marked and footnoted.
#[test]
fn a_small_run_marks_the_measured_radii_too_few_shots_support() {
    let out = table(&format!(
        "{LOAD} -n 40 --auto-zero 300 --target-distance 300"
    ));
    assert_eq!(
        dispersion_rows(&out),
        [
            " Radii about mean point of impact (yd)",
            " 40 shots           Measured  Rayleigh",
            " R50:                   0.32      0.41",
            " Mean Radius:           0.40      0.43",
            " R90:                   0.75*     0.74",
            " R95:                   0.87*     0.85",
            " R99:                   1.15*     1.05",
            " Sigma:                           0.35",
            " Sigma 90% CI:             0.30 - 0.40",
        ],
        "{out}"
    );
    // The footnote follows the box, before the hit probability's interval line.
    let after_box: Vec<&str> = out.lines().skip_while(|l| !l.starts_with('╚')).collect();
    assert_eq!(after_box[1], FOOTNOTE, "{out}");
    assert!(after_box[2].starts_with("Hit probability 95% CI:"), "{out}");

    let dispersion = &json(&format!(
        "{LOAD} -n 40 --auto-zero 300 --target-distance 300"
    ))["dispersion"];
    assert_eq!(dispersion["n"], 40);
    assert_eq!(
        dispersion["measured_supported"],
        serde_json::json!({"r50": true, "r90": false, "r95": false, "r99": false})
    );
}

/// At the default 1000 simulations only the shots that reach the target count. Zeroed at 300 yd
/// all 1000 arrive and every measured radius is supported: no mark, no footnote. Zeroed at 600
/// yd, 61 fall short, and the 939 left support R95 but not R99.
#[test]
fn the_default_run_marks_only_what_its_arrivals_cannot_support() {
    let all_arrive = table(&format!("{LOAD} --auto-zero 300 --target-distance 300"));
    let rows = dispersion_rows(&all_arrive);
    assert_eq!(
        rows[1], " 1000 shots         Measured  Rayleigh",
        "{all_arrive}"
    );
    assert!(!all_arrive.contains('*'), "{all_arrive}");
    assert!(!all_arrive.contains(FOOTNOTE), "{all_arrive}");

    let some_short = table(&format!("{LOAD} --auto-zero 600 --target-distance 600"));
    assert!(
        some_short.contains("║ Target Shortfall:       6.1 %"),
        "{some_short}"
    );
    let rows = dispersion_rows(&some_short);
    assert_eq!(
        rows[1], " 939 shots          Measured  Rayleigh",
        "{some_short}"
    );
    let marked: Vec<&str> = rows
        .iter()
        .filter(|row| row.contains('*'))
        .map(|row| row.split(':').next().unwrap().trim())
        .collect();
    assert_eq!(marked, ["R99"], "{some_short}");
    assert!(some_short.contains(FOOTNOTE), "{some_short}");
}

/// The JSON carries every figure in metres, the support flags, and the arrivals' count; the
/// table prints the same figures in --units.
#[test]
fn json_carries_the_same_radii_in_metres() {
    let args = format!("{LOAD} -n 300 --auto-zero 600 --target-distance 600");
    let d = json(&args)["dispersion"].clone();
    let n = d["n"].as_u64().unwrap();
    assert!(n < 300 && n > 250, "{d}");
    for key in [
        "center_x",
        "center_y",
        "mean_radius",
        "r50",
        "r90",
        "r95",
        "r99",
        "rayleigh_sigma",
        "rayleigh_mean_radius",
        "rayleigh_r50",
        "rayleigh_r90",
        "rayleigh_r95",
        "rayleigh_r99",
        "rayleigh_sigma_lower",
        "rayleigh_sigma_upper",
    ] {
        assert!(d[key].as_f64().unwrap().is_finite(), "{key}: {d}");
    }
    assert_eq!(
        d["measured_supported"],
        serde_json::json!({"r50": true, "r90": true, "r95": true, "r99": false})
    );
    let sigma = d["rayleigh_sigma"].as_f64().unwrap();
    let r99 = d["rayleigh_r99"].as_f64().unwrap();
    assert!((r99 / sigma - 3.03485).abs() < 1e-5);
    // The 90% interval brackets the estimate and the table prints it in yards.
    assert_eq!(d["sigma_confidence"], 0.9);
    let lo = d["rayleigh_sigma_lower"].as_f64().unwrap();
    let hi = d["rayleigh_sigma_upper"].as_f64().unwrap();
    assert!(lo < sigma && sigma < hi, "{lo} {sigma} {hi}");

    // The table's yards are the JSON's metres over 0.9144.
    let yd = |key: &str| format!("{:.2}", d[key].as_f64().unwrap() / 0.9144);
    let imperial = dispersion_rows(&table(&args));
    assert_eq!(
        imperial[6],
        format!(" {:<19}{:>8}*{:>9}", "R99:", yd("r99"), yd("rayleigh_r99"))
    );
    assert_eq!(
        imperial[3],
        format!(
            " {:<19}{:>8} {:>9}",
            "Mean Radius:",
            yd("mean_radius"),
            yd("rayleigh_mean_radius")
        )
    );

    // Under --units metric the same rows are in metres.
    let metric_args = format!("--units metric {LOAD} -n 300 --auto-zero 549 --target-distance 549");
    let metric_json = json(&metric_args)["dispersion"].clone();
    let m = |key: &str| format!("{:.2}", metric_json[key].as_f64().unwrap());
    let metric = dispersion_rows(&table(&metric_args));
    assert_eq!(metric[0], " Radii about mean point of impact (m)");
    assert_eq!(
        metric[2],
        format!(" {:<19}{:>8} {:>9}", "R50:", m("r50"), m("rayleigh_r50"))
    );
    assert_eq!(
        metric[7],
        format!(" {:<19}{:>8} {:>9}", "Sigma:", "", m("rayleigh_sigma"))
    );
    assert_eq!(
        metric[8],
        format!(
            " {:<19}{:>18}",
            "Sigma 90% CI:",
            format!(
                "{} - {}",
                m("rayleigh_sigma_lower"),
                m("rayleigh_sigma_upper")
            )
        )
    );
}

/// With fewer than two arrivals there is no group: the box says N/A and the JSON is null.
#[test]
fn no_group_without_two_arrivals() {
    let args = format!("{LOAD} -n 20 --target-distance 2000");
    let out = table(&args);
    assert!(out.contains("║ Target Shortfall:     100.0 %"), "{out}");
    assert!(
        out.contains("║ Radii about mean point of impact:  N/A ║"),
        "{out}"
    );
    assert!(!out.contains(FOOTNOTE));
    assert!(json(&args)["dispersion"].is_null());
}
