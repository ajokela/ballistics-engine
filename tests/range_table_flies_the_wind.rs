//! `range-table` and `compare` fly the wind for every column. Up to 0.52.0 their Drop, Vel,
//! Energy and ToF came from a second, windless flight, so a head- or tailwind moved nothing
//! (a 20 mph headwind and tailwind printed the same 398.9 in at 1000 yd as no wind), and the
//! header called every wind a crosswind.

use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const LOAD: &str = "-v 2700 -b 0.462 -m 168 -d 0.308 --zero-distance 100";

fn json(args: &str) -> serde_json::Value {
    let home = std::env::temp_dir().join(format!("bx-range-table-wind-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let out = Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(args.split_whitespace())
        .output()
        .expect("run the CLI");
    assert!(out.status.success(), "{args}: {out:?}");
    serde_json::from_slice(&out.stdout).unwrap()
}

/// The 1000 yd row's drop, velocity and time of flight with a 20 mph wind from `direction`.
fn far_row(direction: &str) -> [f64; 3] {
    let doc = json(&format!(
        "range-table {LOAD} --start 1000 --end 1000 --step 100 --wind-speed 20 \
         --wind-direction {direction} -o json"
    ));
    let row = &doc["data"][0];
    assert_eq!(row["range"], 1000.0);
    ["drop", "velocity", "time"].map(|key| row[key].as_f64().unwrap())
}

#[test]
fn a_head_or_tailwind_moves_the_drop_velocity_and_time() {
    let [head_drop, head_velocity, head_time] = far_row("0");
    let [tail_drop, tail_velocity, tail_time] = far_row("180");
    // A headwind slows the bullet: more drop, less speed, more time; a tailwind the reverse.
    assert!(head_drop > tail_drop, "{head_drop} {tail_drop}");
    assert!(
        head_velocity < tail_velocity,
        "{head_velocity} {tail_velocity}"
    );
    assert!(head_time > tail_time, "{head_time} {tail_time}");
    let calm = json(&format!(
        "range-table {LOAD} --start 1000 --end 1000 --step 100 --wind-speed 0 -o json"
    ));
    let calm_drop = calm["data"][0]["drop"].as_f64().unwrap();
    assert!(head_drop > calm_drop && calm_drop > tail_drop);
}

#[test]
fn compare_flies_the_wind_too() {
    let drop = |direction: &str| {
        json(&format!(
            "compare --load A:g1:0.462:168:2700:0.308 --load B:g1:0.5:175:2650:0.308 \
             --zero-distance 100 --start 900 --end 1000 --step 100 --wind-speed 20 \
             --wind-direction {direction} -o json"
        ))
    };
    let (head, tail) = (drop("0"), drop("180"));
    assert_ne!(head["compare"], tail["compare"]);
}

#[test]
fn the_header_names_a_wind_that_is_not_a_crosswind() {
    let home = std::env::temp_dir().join(format!("bx-range-table-hdr-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    let header = |direction: &str| {
        let out = Command::new(BIN)
            .env("HOME", &home)
            .stdin(Stdio::null())
            .args(
                format!(
                    "range-table {LOAD} --end 300 --step 100 --wind-speed 20 \
                     --wind-direction {direction}"
                )
                .split_whitespace(),
            )
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .find(|line| line.starts_with("Range Table"))
            .unwrap()
            .to_string()
    };
    assert_eq!(header("90"), "Range Table (zero: 100 yd, 20 mph crosswind)");
    assert_eq!(
        header("0"),
        "Range Table (zero: 100 yd, 20 mph from 0\u{b0})"
    );
    assert_eq!(
        header("180"),
        "Range Table (zero: 100 yd, 20 mph from 180\u{b0})"
    );
}
