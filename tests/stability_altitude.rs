//! `stability` flies the air `trajectory` flies at its station. A temperature or pressure that
//! was not given is the ICAO standard value at `--altitude`, so `--altitude` alone moves the
//! Miller stability factor as it moves trajectory's. Up to 0.52.0 an omitted reading was the
//! sea-level default at any altitude: `stability --altitude 10000` printed Sg 2.47, the
//! sea-level number, where `trajectory --altitude 10000` printed 3.35.

use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn json(args: &str) -> serde_json::Value {
    static N: AtomicU32 = AtomicU32::new(0);
    let home = std::env::temp_dir().join(format!(
        "bx-stability-altitude-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&home).unwrap();
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(args.split_whitespace())
        .args(["-o", "json"])
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{args}: {out:?}");
    serde_json::from_slice(&out.stdout).unwrap()
}

fn stability_sg(units: &str, air: &str) -> f64 {
    let bullet = if units == "metric" {
        "--mass 10.89 --diameter 7.82 --length 30.86 --twist-rate 254 --velocity 823"
    } else {
        "--mass 168 --diameter 0.308 --length 1.215 --twist-rate 10 --velocity 2700"
    };
    json(&format!("-u {units} stability {bullet} {air}"))["stability_factor"]
        .as_f64()
        .unwrap()
}

#[test]
fn altitude_alone_moves_stability_as_it_moves_trajectory() {
    let sea = stability_sg("imperial", "");
    let high = stability_sg("imperial", "--altitude 10000");
    assert_eq!(sea, 2.47);
    assert_eq!(high, 3.35);
    let trajectory = json(
        "trajectory -v 2700 -b 0.462 -m 168 -d 0.308 --twist-rate 10 --bullet-length 1.215 \
         --max-range 100 --altitude 10000",
    );
    let flown = trajectory["stability_coefficient"].as_f64().unwrap();
    assert_eq!((flown * 100.0).round() / 100.0, high);
}

#[test]
fn an_omitted_reading_is_icao_air_at_the_altitude_and_a_typed_one_flies_as_typed() {
    // ICAO air at 3048 m: -4.812 C and 696.82 hPa.
    let omitted = stability_sg("metric", "--altitude 3048");
    assert_eq!(
        omitted,
        stability_sg(
            "metric",
            "--altitude 3048 --temperature -4.812 --pressure 696.82"
        )
    );
    // Sea-level readings typed at altitude fly as typed: the 0.52.0 number.
    assert_eq!(
        stability_sg(
            "metric",
            "--altitude 3048 --temperature 15 --pressure 1013.25"
        ),
        stability_sg("metric", "")
    );
    assert_ne!(omitted, stability_sg("metric", ""));
    // Only the omitted reading moves.
    let only_pressure = stability_sg("metric", "--altitude 3048 --temperature 15");
    assert!(only_pressure != omitted && only_pressure != stability_sg("metric", ""));
}
