//! One grammar for every target size (0.52.0): `WIDTHxHEIGHT` or `rect:WIDTHxHEIGHT` for a
//! rectangle, `circle:DIAMETER` for a circle, and a bare number refused.
//!
//! Up to 0.51.0 `monte-carlo --wez --target-size 12` read a bare number as a circle's RADIUS,
//! while `--target circle:12` on hold-corridor/error-budget/tolerance meant a DIAMETER. These
//! tests pin the shared reading at the CLI: `circle:D` gives exactly the P(hit) the old bare
//! `D/2` gave (against output captured before the change), the two rectangle spellings are one
//! target on both flags, and a bare number is refused with its conversion. The browser
//! terminal's refusal is a case in tests/golden/browser_parity/cases.rs.

use std::process::Command;

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn run(args: &[&str]) -> (String, String, bool) {
    let out = Command::new(BIN)
        .args(args)
        .output()
        .expect("run ballistics");
    (
        String::from_utf8(out.stdout).expect("utf8 stdout"),
        String::from_utf8(out.stderr).expect("utf8 stderr"),
        out.status.success(),
    )
}

fn run_ok(args: &[&str]) -> String {
    let (stdout, stderr, ok) = run(args);
    assert!(ok, "{args:?} failed: {stderr}");
    stdout
}

/// The WEZ sweep the golden was captured with, minus its target size.
fn wez(target_size: &str, output: &str) -> Vec<String> {
    [
        "monte-carlo",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "-a",
        "0.1432",
        "-n",
        "200",
        "--angle-std",
        "0.02",
        "--wind-std",
        "2",
        "--velocity-std",
        "10",
        "--wez",
        "--target-size",
        target_size,
        "--wez-start",
        "100",
        "--wez-end",
        "300",
        "--wez-step",
        "100",
        // The 0.05 m every sweep flew when the golden was captured (in inches, converting to
        // 0.05 m exactly); the default is 2 in since 0.52.0, which moves these rows.
        "--sight-height",
        "1.968503937007874",
        "-o",
        output,
    ]
    .iter()
    .map(|s| s.to_string())
    .collect()
}

fn run_wez(target_size: &str, output: &str) -> String {
    let args = wez(target_size, output);
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    run_ok(&args)
}

/// `circle:10` is the 5 in radius the bare `--target-size 5` was: every row, P(hit) included,
/// is the captured pre-0.52.0 output (exactly, but for the error-budget shares 0.53.0 moved in
/// the ninth digit), and the echo keeps `radius_m` and adds the diameter.
#[test]
fn circle_diameter_gives_exactly_the_old_bare_radius_result() {
    let before: serde_json::Value = serde_json::from_str(include_str!(
        "golden/wez_bare_target_size_5_before_0_52.json"
    ))
    .expect("golden json");
    let now: serde_json::Value = serde_json::from_str(&run_wez("circle:10", "full")).expect("json");

    // Every row field is the captured output exactly except the error-budget shares, which the
    // 0.53.0 exact unit constants (m/s to fps is 1 / 0.3048; the capture held exactly with the
    // rounded factors) moved by at most 9.2e-9 relative: row 2's mv_sd_share
    // 0.00210029775927359 -> 0.0021002977401056422. P(hit), the target's reading, is exact.
    let (now_rows, before_rows) = (
        now["rows"].as_array().unwrap(),
        before["rows"].as_array().unwrap(),
    );
    assert_eq!(now_rows.len(), before_rows.len());
    for (now_row, before_row) in now_rows.iter().zip(before_rows) {
        let (now_row, before_row) = (
            now_row.as_object().unwrap(),
            before_row.as_object().unwrap(),
        );
        assert_eq!(
            now_row.keys().collect::<Vec<_>>(),
            before_row.keys().collect::<Vec<_>>()
        );
        for (key, was) in before_row {
            if key == "mv_sd_share" || key == "other_share" {
                let (is, was) = (now_row[key].as_f64().unwrap(), was.as_f64().unwrap());
                assert!((is - was).abs() <= 1e-8 * was.abs(), "{key}: {is} vs {was}");
            } else {
                assert_eq!(&now_row[key], was, "{key}");
            }
        }
    }
    let p_hits: Vec<f64> = now["rows"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| row["p_hit"].as_f64().unwrap())
        .collect();
    assert!(
        p_hits.iter().any(|p| *p > 0.0 && *p < 1.0),
        "the pin must discriminate: {p_hits:?}"
    );
    let radius = before["target_size"]["radius_m"].as_f64().unwrap();
    assert_eq!(now["target_size"]["radius_m"].as_f64().unwrap(), radius);
    assert_eq!(
        now["target_size"]["diameter_m"].as_f64().unwrap(),
        2.0 * radius
    );
    assert_eq!(radius, 5.0 * 0.0254);
}

/// The rectangle spellings are one target, and a rectangle's echo carries no circle fields.
#[test]
fn rect_prefix_and_bare_wxh_are_one_target_size() {
    let bare = run_wez("18x30", "full");
    assert_eq!(run_wez("rect:18x30", "full"), bare);
    let json: serde_json::Value = serde_json::from_str(&bare).unwrap();
    assert!(json["target_size"].get("radius_m").is_none(), "{bare}");
    assert!(json["target_size"].get("diameter_m").is_none(), "{bare}");
}

/// A bare number is refused, naming the conversion from its old radius meaning; nothing runs.
#[test]
fn a_bare_target_size_is_refused_with_the_conversion() {
    for (bare, circle) in [("12", "circle:24"), ("2.5", "circle:5")] {
        let args = wez(bare, "summary");
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let (stdout, stderr, ok) = run(&args);
        assert!(!ok, "{bare} must be refused");
        assert!(stdout.is_empty(), "{stdout}");
        assert!(
            stderr.contains(&format!(
                "--target-size: '{bare}' is a single number, which is ambiguous: give \
                 circle:DIAMETER or WIDTHxHEIGHT (before 0.52.0, --target-size {bare} meant a \
                 circle of radius {bare}, which is {circle})"
            )),
            "{stderr}"
        );
    }
}

/// `--target` takes the bare `WIDTHxHEIGHT` as `rect:WIDTHxHEIGHT` (here on `tolerance`; the
/// other `--target` flags share the parser) and refuses a bare number the same way.
#[test]
fn target_takes_bare_wxh_as_rect_and_refuses_a_bare_number() {
    let dir = std::env::temp_dir().join(format!("bx-target-grammar-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let request = dir.join("a.json");
    std::fs::write(
        &request,
        r#"{"schema_version": 1,
 "projectile": {"mass_kg": 0.0113, "diameter_m": 0.00782, "drag_model": "G7", "ballistic_coefficient": 0.243},
 "rifle": {"muzzle_velocity_mps": 823.0, "sight_height_m": 0.05},
 "shot": {"max_range_m": 900.0, "zero_distance_m": 100.0},
 "atmosphere": {}, "wind": {"speed_mps": 3.0, "direction_from_rad": 1.5707963267948966},
 "solver": {}, "effects": {}, "sampling": {"interval_m": 25.0}}"#,
    )
    .unwrap();
    let request = request.to_str().unwrap();
    let tolerance = |target: &str| {
        run(&[
            "tolerance",
            "--request",
            request,
            "--range",
            "600",
            "--units",
            "imperial",
            "--target",
            target,
            "--axis",
            "wind-speed",
            "--domain",
            "wind-speed=0:12",
            "-o",
            "json",
        ])
    };
    let (rect, stderr, ok) = tolerance("rect:10x15");
    assert!(ok, "{stderr}");
    let (bare, stderr, ok) = tolerance("10x15");
    assert!(ok, "{stderr}");
    assert_eq!(bare, rect);

    // `--target` never took a bare number, so the refusal cites no `--target-size` history
    // (0.52.0 said "before 0.52.0, --target-size 10 meant a circle of radius 10").
    let (_, stderr, ok) = tolerance("10");
    assert!(!ok);
    assert_eq!(
        stderr,
        "Error: invalid target: '10' is a single number, which is ambiguous: give \
         circle:DIAMETER or WIDTHxHEIGHT\n"
    );
    let _ = std::fs::remove_dir_all(&dir);
}
