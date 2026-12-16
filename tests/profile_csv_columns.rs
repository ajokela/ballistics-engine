//! Every `--profile` CSV column the reader recognizes is read (0.54.0).
//!
//! Through 0.53.0 `TWIST_RATE`, `BARREL_TWIST`, `TWIST`, `BULLET_WEIGHT`, `CALIBER`,
//! `SIGHT_HEIGHT`, `WIND_SPEED`, `WIND_ANGLE`, `TARGET_SPEED`, `LATITUDE`, `LONGITUDE`,
//! `RANGE_MAX` and `SPIN_DRIFT` were recognized and never read: a row with `TWIST_RATE` 10 flew
//! the synthesized 1:12 twist. Each now flies as the flag of the same quantity does, in the run's
//! units, with a typed flag winning over the row. The columns of the old format that no flag
//! corresponds to are ignored, with a warning.
#![cfg(feature = "cli")]

use std::path::PathBuf;
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// A private scratch directory (also the run's HOME), removed when the test drops it.
struct PrivateDir(PathBuf);

impl Drop for PrivateDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn private_dir() -> PrivateDir {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-profile-csv-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    PrivateDir(dir)
}

fn run(dir: &PrivateDir, args: &[&str]) -> Output {
    Command::new(BIN)
        .env("HOME", &dir.0)
        .stdin(Stdio::null())
        .args(args)
        .output()
        .expect("run the CLI")
}

/// The load every case flies: a 175 gr .308, 2700 ft/s.
const LOAD: &[&str] = &["-v", "2700", "-b", "0.45", "--bullet-length", "1.2"];

/// The run's JSON (`--full`), flown with `extra` flags and, when `header` is given, a profile
/// row with those columns and `cells`.
fn fly(dir: &PrivateDir, row: Option<(&str, &str)>, extra: &[&str]) -> serde_json::Value {
    let out = fly_raw(dir, row, extra);
    assert!(
        out.status.success(),
        "{row:?} {extra:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

fn fly_raw(dir: &PrivateDir, row: Option<(&str, &str)>, extra: &[&str]) -> Output {
    let path = dir.0.join("gun.csv");
    let mut args: Vec<&str> = vec!["trajectory"];
    args.extend(LOAD);
    let path_text = path.display().to_string();
    if let Some((header, cells)) = row {
        std::fs::write(&path, format!("NAME,{header}\nR,{cells}\n")).unwrap();
        args.extend(["--profile", &path_text, "--profile-row", "R"]);
    }
    args.extend(extra);
    args.extend(["--full", "-o", "json"]);
    run(dir, &args)
}

/// Flags every case adds: a mass, a diameter and a range, unless the row carries them.
const BASE: &[&str] = &[
    "-m",
    "175",
    "-d",
    "0.308",
    "--max-range",
    "300",
    "--ignore-ground-impact",
];
const SPIN: &[&str] = &["--twist-rate", "10", "--enable-spin-drift"];

fn cat<'a>(parts: &[&[&'a str]]) -> Vec<&'a str> {
    parts.iter().flat_map(|part| part.iter().copied()).collect()
}

fn last(doc: &serde_json::Value) -> &serde_json::Value {
    doc["trajectory"].as_array().unwrap().last().unwrap()
}

/// The document reads the same as the flag run's (every number, exactly).
fn same(row: &serde_json::Value, flag: &serde_json::Value, what: &str) {
    assert_eq!(row["stability_coefficient"], flag["stability_coefficient"]);
    assert_eq!(row["spin_drift"], flag["spin_drift"], "{what}");
    assert_eq!(row["max_range"], flag["max_range"], "{what}");
    assert_eq!(last(row), last(flag), "{what}");
}

#[test]
fn every_twist_name_flies_as_twist_rate() {
    let dir = private_dir();
    let base = cat(&[BASE, &["--enable-spin-drift"]]);
    let flag = fly(&dir, None, &cat(&[&base, &["--twist-rate", "10"]]));
    let sg = |doc: &serde_json::Value| doc["stability_coefficient"].as_f64().unwrap();
    let default_twist = sg(&fly(&dir, None, &base));
    assert!(sg(&flag) > default_twist + 0.3, "{flag}");
    for column in ["TWIST_RATE", "BARREL_TWIST", "TWIST"] {
        let row = fly(&dir, Some((column, "10")), &base);
        same(&row, &flag, column);
    }
    // A typed flag wins over the row.
    let typed = fly(
        &dir,
        Some(("TWIST_RATE", "10")),
        &cat(&[&base, &["--twist-rate", "12"]]),
    );
    let twelve = fly(&dir, None, &cat(&[&base, &["--twist-rate", "12"]]));
    assert_eq!(sg(&typed), sg(&twelve));
    assert_ne!(sg(&typed), sg(&flag));
    // Metric: the row is in mm per turn, as the flag is.
    let metric = |extra: &[&str], row: Option<(&str, &str)>| {
        let path = dir.0.join("metric.csv");
        let path_text = path.display().to_string();
        let mut args = vec![
            "--units",
            "metric",
            "trajectory",
            "-v",
            "823",
            "-b",
            "0.45",
            "--bullet-length",
            "30.5",
            "-m",
            "11.34",
            "-d",
            "7.82",
            "--max-range",
            "400",
        ];
        if let Some((header, cells)) = row {
            std::fs::write(&path, format!("NAME,{header}\nR,{cells}\n")).unwrap();
            args.extend(["--profile", &path_text, "--profile-row", "R"]);
        }
        args.extend(extra);
        args.extend(["-o", "json"]);
        let out = run(&dir, &args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        sg(&serde_json::from_slice(&out.stdout).unwrap())
    };
    assert_eq!(
        metric(&[], Some(("TWIST_RATE", "254"))),
        metric(&["--twist-rate", "254"], None)
    );
}

#[test]
fn bullet_weight_and_caliber_supply_the_mass_and_diameter() {
    let dir = private_dir();
    let flag = fly(
        &dir,
        None,
        &cat(&[
            &["--max-range", "300"],
            SPIN,
            &["-m", "175", "-d", "0.308"],
            &["--ignore-ground-impact"],
        ]),
    );
    let rows = cat(&[&["--max-range", "300"], SPIN, &["--ignore-ground-impact"]]);
    // Through 0.53.0: `Error: --mass is required (or use --saved-profile)`.
    let row = fly(&dir, Some(("BULLET_WEIGHT,CALIBER", "175,0.308")), &rows);
    same(&row, &flag, "BULLET_WEIGHT,CALIBER");
    // A typed -m wins over the row.
    let typed = fly(
        &dir,
        Some(("BULLET_WEIGHT,CALIBER", "250,0.308")),
        &cat(&[&rows, &["-m", "175"]]),
    );
    same(&typed, &flag, "typed -m");
}

#[test]
fn sight_height_flies_as_the_flag() {
    let dir = private_dir();
    let zeroed = cat(&[BASE, SPIN, &["--auto-zero", "100"]]);
    let flag = fly(&dir, None, &cat(&[&zeroed, &["--sight-height", "3.5"]]));
    let plain = fly(&dir, None, &zeroed);
    assert_ne!(last(&plain), last(&flag));
    let row = fly(&dir, Some(("SIGHT_HEIGHT", "3.5")), &zeroed);
    same(&row, &flag, "SIGHT_HEIGHT");
}

#[test]
fn wind_speed_and_angle_fly_as_the_wind_flags() {
    let dir = private_dir();
    let base = cat(&[BASE, SPIN]);
    let flag = fly(
        &dir,
        None,
        &cat(&[&base, &["--wind-speed", "10", "--wind-direction", "90"]]),
    );
    assert_ne!(last(&flag), last(&fly(&dir, None, &base)));
    let row = fly(&dir, Some(("WIND_SPEED,WIND_ANGLE", "10,90")), &base);
    same(&row, &flag, "WIND_SPEED,WIND_ANGLE");
    // The location's WIND_DIR wins over the profile's WIND_ANGLE; a typed flag wins over both.
    let site = dir.0.join("site.csv");
    std::fs::write(&site, "NAME,WIND_DIR\nHome,270\n").unwrap();
    let site_text = site.display().to_string();
    let with_site = fly(
        &dir,
        Some(("WIND_SPEED,WIND_ANGLE", "10,90")),
        &cat(&[&base, &["--location", &site_text, "--site", "Home"]]),
    );
    let flag_270 = fly(
        &dir,
        None,
        &cat(&[&base, &["--wind-speed", "10", "--wind-direction", "270"]]),
    );
    same(&with_site, &flag_270, "WIND_DIR over WIND_ANGLE");
    let typed = fly(
        &dir,
        Some(("WIND_SPEED,WIND_ANGLE", "10,90")),
        &cat(&[&base, &["--wind-speed", "0"]]),
    );
    assert_eq!(last(&typed), last(&fly(&dir, None, &base)));
}

#[test]
fn range_max_flies_as_max_range() {
    let dir = private_dir();
    let no_range = ["-m", "175", "-d", "0.308", "--ignore-ground-impact"];
    let base = cat(&[&no_range, SPIN]);
    let flag = fly(&dir, None, &cat(&[&base, &["--max-range", "200"]]));
    let row = fly(&dir, Some(("RANGE_MAX", "200")), &base);
    same(&row, &flag, "RANGE_MAX");
    assert_eq!(row["max_range"], 200.0);
    // A typed --max-range wins.
    let typed = fly(
        &dir,
        Some(("RANGE_MAX", "200")),
        &cat(&[&base, &["--max-range", "300"]]),
    );
    assert_eq!(typed["max_range"], 300.0);
}

#[test]
fn latitude_and_longitude_fly_as_the_flags() {
    let dir = private_dir();
    let base = cat(&[
        &[
            "-m",
            "175",
            "-d",
            "0.308",
            "--max-range",
            "800",
            "--ignore-ground-impact",
        ],
        &["--enable-coriolis", "--shot-direction", "90"],
    ]);
    // Through 0.53.0 the row's LATITUDE did not satisfy --enable-coriolis.
    let flag = fly(&dir, None, &cat(&[&base, &["--latitude", "45"]]));
    let row = fly(&dir, Some(("LATITUDE,LONGITUDE", "45,-100")), &base);
    same(&row, &flag, "LATITUDE");
}

#[test]
fn spin_drift_enables_the_effect() {
    let dir = private_dir();
    let base = cat(&[BASE, &["--twist-rate", "10"]]);
    let off = fly(&dir, None, &base);
    assert!(off["spin_drift"].is_null(), "{off}");
    let flag = fly(&dir, None, &cat(&[&base, &["--enable-spin-drift"]]));
    for cell in ["1", "true", "YES", "on"] {
        same(&fly(&dir, Some(("SPIN_DRIFT", cell)), &base), &flag, cell);
    }
    assert!(fly(&dir, Some(("SPIN_DRIFT", "0")), &base)["spin_drift"].is_null());
}

#[test]
fn target_speed_flies_as_the_flag() {
    let dir = private_dir();
    let base = cat(&[BASE, SPIN]);
    let flag = fly(&dir, None, &cat(&[&base, &["--target-speed", "10"]]));
    let ring = |doc: &serde_json::Value| last(doc)["mover_ring_m"].clone();
    assert!(ring(&flag).as_f64().unwrap() > 0.0);
    assert_eq!(
        ring(&fly(&dir, Some(("TARGET_SPEED", "10")), &base)),
        ring(&flag)
    );
}

#[test]
fn a_cell_that_cannot_be_read_is_refused_naming_its_column() {
    let dir = private_dir();
    let base = cat(&[BASE, SPIN]);
    for (column, cell, words) in [
        (
            "TWIST_RATE",
            "abc",
            "--profile CSV column TWIST_RATE = 'abc': not a number",
        ),
        (
            "TWIST",
            "-3",
            "--profile CSV column TWIST = '-3': twist rate must be positive",
        ),
        (
            "LATITUDE",
            "95",
            "--profile CSV column LATITUDE = '95': must be from -90 to 90",
        ),
        (
            "LONGITUDE",
            "x",
            "--profile CSV column LONGITUDE = 'x': not a number",
        ),
        (
            "BULLET_WEIGHT",
            "0",
            "--profile CSV column BULLET_WEIGHT = '0'",
        ),
        (
            "CALIBER",
            ".308 Win",
            "--profile CSV column CALIBER = '.308 Win': not a number",
        ),
        ("RANGE_MAX", "-5", "--profile CSV column RANGE_MAX = '-5'"),
        (
            "SPIN_DRIFT",
            "maybe",
            "--profile CSV column SPIN_DRIFT = 'maybe': not a yes/no value",
        ),
        (
            "TARGET_SPEED",
            "400",
            "--profile CSV column TARGET_SPEED = '400'",
        ),
        (
            "WIND_SPEED",
            "abc",
            "--profile CSV column WIND_SPEED = 'abc': not a number",
        ),
        (
            "WIND_ANGLE",
            "abc",
            "--profile CSV column WIND_ANGLE = 'abc': not a number",
        ),
        (
            "SIGHT_HEIGHT",
            "abc",
            "--profile CSV column SIGHT_HEIGHT = 'abc': not a number",
        ),
    ] {
        let out = fly_raw(&dir, Some((column, cell)), &base);
        assert_eq!(out.status.code(), Some(1), "{column}");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(words), "{column}: {stderr}");
    }
}

#[test]
fn columns_no_flag_corresponds_to_are_ignored_with_a_warning() {
    let dir = private_dir();
    let base = cat(&[BASE, SPIN]);
    let plain = fly(&dir, None, &base);
    let out = fly_raw(
        &dir,
        Some((
            "RANGE_MIN,RANGE_INCR,GUN_MPH,COA,POWDER_CHARGE,JBM_BULLET_ID,CHART_TYPE,REGENERATE",
            "100,50,3,1,42,7,ballistic,1",
        )),
        &base,
    );
    assert!(out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    for column in [
        "RANGE_MIN",
        "RANGE_INCR",
        "GUN_MPH",
        "COA",
        "POWDER_CHARGE",
        "JBM_BULLET_ID",
        "CHART_TYPE",
        "REGENERATE",
    ] {
        assert!(
            stderr.contains(&format!("CSV column {column} is not read by any command")),
            "{column}: {stderr}"
        );
    }
    // None of them was mistaken for a column that is read (RANGE_MIN is two letters from
    // RANGE_MAX), and the flight is the plain one.
    assert!(!stderr.contains("did you mean"), "{stderr}");
    let doc: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    same(&doc, &plain, "ignored columns");
}
