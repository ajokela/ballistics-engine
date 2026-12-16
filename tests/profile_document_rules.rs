//! A profile document reads the same through the library, the JSON bridge and the CLI.
//!
//! - Omitted air is the standard air of the profile's own units, never imperial numbers read as
//!   metric ones.
//! - The library's turret/hold refusals name the profile's fields; the CLI names its flags.
//! - A refusal names no command of one surface on another.
//! - An `.a7p` export says each rounding once.
//!
//! Hermetic: every CLI run gets a private `HOME` (saved profiles live under it).

#![cfg(feature = "bridge")]

use ballistics_engine::bridge::{bridge_call, BRIDGE_API_VERSION};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::process::Command;

fn call(command: &str, request: Value) -> Value {
    let envelope =
        json!({"api_version": BRIDGE_API_VERSION, "command": command, "request": request});
    serde_json::from_str(&bridge_call(&envelope.to_string())).expect("bridge output is JSON")
}

/// A metric profile with no stored temperature or pressure.
fn metric_without_air() -> Value {
    json!({
        "name": "m65", "velocity": 826.0, "bc": 0.326, "mass": 9.07, "diameter": 6.71,
        "drag_model": "G7", "units": "metric"
    })
}

fn home(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bx_profile_rules_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join(".ballistics/profiles")).expect("scratch HOME");
    dir
}

fn cli(home: &PathBuf, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_ballistics"))
        .env("HOME", home)
        .args(args)
        .output()
        .expect("run the CLI")
}

/// The air a metric document omits is 15 °C and 1013.25 hPa, not a reading: through 0.52.0 it
/// was 59 °C and 29.92 hPa, air no flight could fly, so the bridge refused the profile and the
/// CLI refused to fly it.
#[test]
fn omitted_air_is_the_standard_air_of_the_profiles_units() {
    let normalized = call("profile.normalize", metric_without_air());
    assert_eq!(normalized["ok"], true, "{normalized}");
    let profile = &normalized["result"]["profile"];
    assert_eq!(profile["temperature"], json!(15.0), "{normalized}");
    assert_eq!(profile["pressure"], json!(1013.25), "{normalized}");
    // Not a reading: the supplied markers stay off (and so out of the document).
    assert!(
        profile.get("temperature_supplied").is_none(),
        "{normalized}"
    );
    assert!(profile.get("pressure_supplied").is_none(), "{normalized}");

    let validated = call("profile.validate", metric_without_air());
    assert_eq!(validated["ok"], true, "{validated}");
    let warnings = validated["result"]["warnings"]
        .as_array()
        .expect("warnings");
    assert!(warnings.is_empty(), "{validated}");

    // An imperial document (and one naming no units) keeps 59 °F and 29.92 inHg.
    let mut imperial = metric_without_air();
    imperial["units"] = json!("imperial");
    let normalized = call("profile.normalize", imperial);
    let text = normalized.to_string();
    assert!(text.contains("\"temperature\":59.0"), "{text}");
    assert!(text.contains("\"pressure\":29.92"), "{text}");

    // The CLI flies the stored profile as it flies the same profile with that air written out,
    // and at a real altitude as standard air there.
    let home = home("air");
    let profiles = home.join(".ballistics/profiles");
    let mut written = metric_without_air();
    written["name"] = json!("m65std");
    written["temperature"] = json!(15.0);
    written["pressure"] = json!(1013.25);
    let mut high = metric_without_air();
    high["name"] = json!("m65high");
    high["altitude"] = json!(1500.0);
    let mut high_written = written.clone();
    high_written["name"] = json!("m65highstd");
    high_written["altitude"] = json!(1500.0);
    for (name, doc) in [
        ("m65", metric_without_air()),
        ("m65std", written),
        ("m65high", high),
        ("m65highstd", high_written),
    ] {
        std::fs::write(profiles.join(format!("{name}.json")), doc.to_string()).unwrap();
    }
    let fly = |name: &str| {
        let out = cli(
            &home,
            &[
                "-u",
                "metric",
                "trajectory",
                "--saved-profile",
                name,
                "--max-range",
                "500",
                "-o",
                "json",
            ],
        );
        assert!(
            out.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let doc: Value = serde_json::from_slice(&out.stdout).expect("JSON");
        doc["impact_velocity"].as_f64().expect("impact_velocity")
    };
    assert_eq!(fly("m65"), fly("m65std"));
    assert_eq!(fly("m65high"), fly("m65highstd"));
    assert!(fly("m65high") > fly("m65"), "thinner air at 1500 m");

    // And it exports: 1013.25 hPa is a pressure .a7p holds.
    let mut exportable = metric_without_air();
    exportable["bullet_length"] = json!(34.0); // mm: the format requires a length
    exportable["sight_height"] = json!(40.0); // mm, a sight height and a zero
    exportable["zero_distance"] = json!(100.0);
    let export = call("profile.export_a7p", exportable);
    assert_eq!(export["ok"], true, "{export}");
    let _ = std::fs::remove_dir_all(&home);
}

/// `optic_profile()` is the library's: its refusals name the profile fields a bridge or
/// binding caller sets. The CLI's `profile save` names the flags its user typed.
#[test]
fn turret_refusals_name_the_fields_and_the_cli_its_flags() {
    let mut doc = metric_without_air();
    doc["elevation_click"] = json!("0.1mil");
    doc["elevation_travel_up_mil"] = json!(10.0);
    let validated = call("profile.validate", doc.clone());
    let text = validated["result"]["warnings"].to_string();
    assert!(
        text.contains("elevation_travel_up_mil") && text.contains("elevation_travel_down_mil"),
        "{validated}"
    );
    assert!(
        !text.contains("--"),
        "a flag in a library message: {validated}"
    );

    let mut holds = metric_without_air();
    holds["elevation_click"] = json!("0.1mil");
    holds["hold_bound_up_mil"] = json!(5.0);
    let text = call("profile.validate", holds)["result"]["warnings"].to_string();
    assert!(text.contains("hold_bound_down_mil"), "{text}");
    assert!(!text.contains("--"), "{text}");

    let mut no_click = metric_without_air();
    no_click["clicks_per_revolution"] = json!(100);
    let text = call("profile.validate", no_click)["result"]["warnings"].to_string();
    assert!(text.contains("elevation_click"), "{text}");
    assert!(!text.contains("--"), "{text}");

    let home = home("optic");
    let load = ["-v", "2700", "-b", "0.462", "-m", "168", "-d", "0.308"];
    let save = |extra: &[&str]| {
        let mut args = vec!["profile", "save", "t"];
        args.extend(load);
        args.extend_from_slice(extra);
        let out = cli(&home, &args);
        assert!(!out.status.success(), "{extra:?} must be refused");
        String::from_utf8_lossy(&out.stderr).into_owned()
    };
    let err = save(&["--elevation-click", "0.1mil", "--travel-up", "10mil"]);
    assert!(
        err.contains("--travel-up") && err.contains("--travel-down"),
        "{err}"
    );
    assert!(!err.contains("elevation_travel_up_mil"), "{err}");
    let err = save(&["--elevation-click", "0.1mil", "--hold-up", "5mil"]);
    assert!(err.contains("--hold-down"), "{err}");
    assert!(!err.contains("hold_bound_down_mil"), "{err}");
    let err = save(&["--travel-up", "10mil", "--travel-down", "10mil"]);
    assert!(
        err.contains("--elevation-click") && err.contains("--clear-turret"),
        "{err}"
    );
    let _ = std::fs::remove_dir_all(&home);
}

/// A DSF point observed above the ceiling is refused in words every surface can act on: through
/// 0.52.0 it said "use true.fit", a bridge command the CLI and the bindings do not have.
#[test]
fn the_supersonic_dsf_refusal_names_no_bridge_command() {
    let model = json!({
        "muzzle_velocity_fps": 2700.0, "ballistic_coefficient": 0.243, "drag_model": "g7",
        "mass_gr": 168.0, "diameter_in": 0.308, "zero_distance_yd": 100.0,
        "sight_height_in": 2.0, "temperature_f": 59.0, "pressure_inhg": 29.92,
        "humidity_pct": 50.0, "altitude_ft": 0.0
    });
    let out = call(
        "true.dsf",
        json!({"model": model, "range_yd": 200.0, "observed_drop": 1.0, "drop_unit": "mil"}),
    );
    assert_eq!(out["ok"], false, "{out}");
    let message = out["error"]["message"].as_str().unwrap_or_default();
    assert!(message.contains("supersonic"), "{out}");
    assert!(!message.contains("true.fit"), "{out}");
    assert!(
        message.contains("calibrate the muzzle velocity first")
            && message.contains("Mach 1.20 or below"),
        "{out}"
    );
}

/// The muzzle velocity is written twice into an `.a7p` (the muzzle-velocity field and, for a
/// scalar BC, its coefficient row), and through 0.52.0 its rounding was reported twice.
#[test]
fn a7p_export_reports_a_rounded_velocity_once() {
    let mut doc = metric_without_air();
    doc["units"] = json!("imperial");
    doc["velocity"] = json!(2700.0); // 822.96 m/s: off the file's 0.1 m/s grid
    doc["mass"] = json!(140.0);
    doc["diameter"] = json!(0.264);
    doc["bullet_length"] = json!(1.36); // in
    doc["sight_height"] = json!(1.5); // in
    doc["zero_distance"] = json!(100.0);
    let out = call("profile.export_a7p", doc);
    assert_eq!(out["ok"], true, "{out}");
    let warnings: Vec<&str> = out["result"]["warnings"]
        .as_array()
        .expect("warnings")
        .iter()
        .filter_map(Value::as_str)
        .collect();
    let velocity: Vec<&&str> = warnings
        .iter()
        .filter(|w| w.starts_with("velocity:"))
        .collect();
    assert_eq!(velocity.len(), 1, "{warnings:#?}");
    let mut unique = warnings.clone();
    unique.sort_unstable();
    unique.dedup();
    assert_eq!(unique.len(), warnings.len(), "{warnings:#?}");
}
