//! Tests for multi-variant BC estimation: G1 / G7 drag models, fit against either a
//! drop curve or a velocity-retention curve.
//!
//! The library-level tests are round-trips: generate synthetic data from a *known* BC with
//! the engine's own forward model, then confirm the estimator recovers that BC — for both
//! drag models and both fit bases. The CLI test exercises the wired-up `estimate-bc` command
//! end to end.

use ballistics_engine::{
    calculate_zero_angle_with_conditions, estimate_bc_fit, AtmosphericConditions, BallisticInputs,
    BcEstimate, BcFitMode, DragModel, TrajectoryPoint, TrajectorySolver, WindConditions,
};

// 77 gr .224 at 2650 fps, expressed in SI (m/s, kg, m).
const V: f64 = 2650.0 * 0.3048;
const M: f64 = 77.0 * 0.00006479891;
const D: f64 = 0.224 * 0.0254;
// 300 / 500 / 700 yd in meters.
const RANGES_M: [f64; 3] = [300.0 * 0.9144, 500.0 * 0.9144, 700.0 * 0.9144];
const SIGHT_H: f64 = 0.05;
const ZERO_M: f64 = 100.0 * 0.9144;

/// Bore-referenced fit at ICAO-standard atmosphere — the default reference frame.
fn bore(data: &[(f64, f64)], model: DragModel, mode: BcFitMode) -> BcEstimate {
    estimate_bc_fit(
        V,
        M,
        D,
        data,
        model,
        mode,
        AtmosphericConditions::default(),
        None,
        0.05,
    )
    .unwrap()
}

/// Forward model: solve a flat-fire trajectory for a known BC and drag model.
fn solve_ref(bc: f64, model: DragModel) -> Vec<TrajectoryPoint> {
    let inputs = BallisticInputs {
        muzzle_velocity: V,
        bc_value: bc,
        bc_type: model,
        bullet_mass: M,
        bullet_diameter: D,
        ..BallisticInputs::default()
    };
    let mut solver = TrajectorySolver::new(inputs, Default::default(), Default::default());
    solver.set_max_range(RANGES_M[2] * 1.5);
    solver.solve().expect("reference solve").points
}

/// Interpolate drop (m, `-y`) or speed (m/s) at a downrange distance (`position.x`).
fn interp(pts: &[TrajectoryPoint], target: f64, drop: bool) -> f64 {
    let val = |p: &TrajectoryPoint| {
        if drop {
            -p.position.y
        } else {
            p.velocity_magnitude
        }
    };
    for i in 1..pts.len() {
        if pts[i].position.x >= target {
            let p1 = &pts[i - 1];
            let p2 = &pts[i];
            let t = (target - p1.position.x) / (p2.position.x - p1.position.x);
            return val(p1) + t * (val(p2) - val(p1));
        }
    }
    val(pts.last().unwrap())
}

fn drop_data(bc: f64, model: DragModel) -> Vec<(f64, f64)> {
    let pts = solve_ref(bc, model);
    RANGES_M
        .iter()
        .map(|&r| (r, interp(&pts, r, true)))
        .collect()
}

fn velocity_data(bc: f64, model: DragModel) -> Vec<(f64, f64)> {
    let pts = solve_ref(bc, model);
    RANGES_M
        .iter()
        .map(|&r| (r, interp(&pts, r, false)))
        .collect()
}

/// A G7 BC must be recovered from a drop curve it generated.
#[test]
fn g7_recovered_from_drop() {
    let data = drop_data(0.19, DragModel::G7);
    let est = bore(&data, DragModel::G7, BcFitMode::Drop);
    assert!(
        (est.bc - 0.19).abs() < 0.01,
        "G7 drop-fit should recover ~0.19, got {}",
        est.bc
    );
}

/// A G7 BC must also be recovered from a velocity-retention curve it generated.
#[test]
fn g7_recovered_from_velocity() {
    let data = velocity_data(0.19, DragModel::G7);
    let est = bore(&data, DragModel::G7, BcFitMode::Velocity);
    assert!(
        (est.bc - 0.19).abs() < 0.01,
        "G7 velocity-fit should recover ~0.19, got {}",
        est.bc
    );
}

/// A G1 BC must be recovered from its own drop curve.
#[test]
fn g1_recovered_from_drop() {
    let data = drop_data(0.372, DragModel::G1);
    let est = bore(&data, DragModel::G1, BcFitMode::Drop);
    assert!(
        (est.bc - 0.372).abs() < 0.01,
        "G1 drop-fit should recover ~0.372, got {}",
        est.bc
    );
}

/// Fitting G7-generated data with the *wrong* model (G1) yields a different, larger BC —
/// G1 BCs run roughly 2x the G7 BC for a boat-tail. This guards against the two drag models
/// being silently conflated.
#[test]
fn g1_and_g7_fits_differ() {
    let data = drop_data(0.19, DragModel::G7);
    let g7 = bore(&data, DragModel::G7, BcFitMode::Drop).bc;
    let g1 = bore(&data, DragModel::G1, BcFitMode::Drop).bc;
    assert!(
        g1 > g7 * 1.5,
        "G1 fit ({g1}) should be markedly larger than G7 fit ({g7})"
    );
}

/// Drop-fit and velocity-fit of the same bullet must agree on the BC.
#[test]
fn drop_and_velocity_fits_agree() {
    let drop = bore(
        &drop_data(0.22, DragModel::G7),
        DragModel::G7,
        BcFitMode::Drop,
    )
    .bc;
    let vel = bore(
        &velocity_data(0.22, DragModel::G7),
        DragModel::G7,
        BcFitMode::Velocity,
    )
    .bc;
    assert!(
        (drop - vel).abs() < 0.01,
        "drop-fit ({drop}) and velocity-fit ({vel}) should agree"
    );
}

// ---- Zeroed (dope-card) drop fitting + boundary detection ----

/// Generate a dope card zeroed at 100 yd (standard atmosphere) for `bc`.
fn zeroed_points(bc: f64, model: DragModel) -> Vec<TrajectoryPoint> {
    let mut inputs = BallisticInputs {
        muzzle_velocity: V,
        bc_value: bc,
        bc_type: model,
        bullet_mass: M,
        bullet_diameter: D,
        sight_height: SIGHT_H,
        ..Default::default()
    };
    // MBA-1130: a real dope card is zeroed to the LINE OF SIGHT (y = sight_height) at the
    // zero range, not the bore line (y = 0) — and drop is then measured below the LOS
    // (`zeroed_drop_at` uses SIGHT_H - y). Generate the synthetic card the same way so it is
    // a faithful dope card and the corrected estimate_bc_fit (which now also zeros to LOS)
    // round-trips exactly.
    let za = calculate_zero_angle_with_conditions(
        inputs.clone(),
        ZERO_M,
        SIGHT_H,
        WindConditions::default(),
        AtmosphericConditions::default(),
    )
    .unwrap();
    inputs.muzzle_angle = za;
    let mut s = TrajectorySolver::new(
        inputs,
        WindConditions::default(),
        AtmosphericConditions::default(),
    );
    s.set_max_range(1400.0 * 0.9144 * 1.2);
    s.solve().unwrap().points
}

/// Dope-card drop (below horizontal LOS) at a downrange distance.
fn zeroed_drop_at(pts: &[TrajectoryPoint], target_m: f64) -> f64 {
    for i in 1..pts.len() {
        if pts[i].position.x >= target_m {
            let (p1, p2) = (&pts[i - 1], &pts[i]);
            let t = (target_m - p1.position.x) / (p2.position.x - p1.position.x);
            return SIGHT_H - (p1.position.y + t * (p2.position.y - p1.position.y));
        }
    }
    SIGHT_H - pts.last().unwrap().position.y
}

/// A zeroed dope card, fit WITH `--zero-range`, recovers the exact source BC — including a
/// point with ~0 drop at the zero range (which is unfittable bore-referenced).
#[test]
fn zeroed_drop_fit_roundtrips() {
    let pts = zeroed_points(0.19, DragModel::G7);
    let card: Vec<(f64, f64)> = (1..=14)
        .map(|k| {
            let dm = (k as f64) * 100.0 * 0.9144;
            (dm, zeroed_drop_at(&pts, dm))
        })
        .collect();
    let est = estimate_bc_fit(
        V,
        M,
        D,
        &card,
        DragModel::G7,
        BcFitMode::Drop,
        AtmosphericConditions::default(),
        Some(ZERO_M),
        SIGHT_H,
    )
    .unwrap();
    assert!(!est.at_bound, "a clean card should give an interior fit");
    assert!(
        (est.bc - 0.19).abs() < 0.005,
        "zeroed drop fit should recover 0.19, got {}",
        est.bc
    );
}

/// A zeroed card fit as BORE-referenced (the mistake Bero hit): sparse + short-range with a
/// ~0-drop point is unfittable, so the fit runs to the BC ceiling and MUST flag `at_bound`
/// rather than silently returning a bogus value.
#[test]
fn sparse_zeroed_data_as_bore_flags_at_bound() {
    let pts = zeroed_points(0.19, DragModel::G7);
    let three: Vec<(f64, f64)> = [1u32, 3, 4]
        .iter()
        .map(|&k| {
            let dm = (k as f64) * 100.0 * 0.9144;
            (dm, zeroed_drop_at(&pts, dm))
        })
        .collect();
    let est = bore(&three, DragModel::G7, BcFitMode::Drop);
    assert!(
        est.at_bound,
        "sparse zeroed-data bore fit should flag at_bound, got bc={}",
        est.bc
    );
}

// ---- CLI end-to-end ----

use std::process::Command;

/// The binary cargo built for this test run. A path built by hand under `target/` ignores
/// `CARGO_TARGET_DIR` and can run a stale build (tests/cli_binary_path_guard.rs).
fn cli() -> &'static str {
    env!("CARGO_BIN_EXE_ballistics")
}

/// `estimate-bc --drag-model both` on drop data prints both a G1 and a G7 variant, with the
/// G7 BC smaller than the G1 BC (Bero's data: a 77 gr .224 fits ~0.19 G7 / ~0.37 G1).
#[test]
fn cli_estimate_bc_both_models_json() {
    let out = Command::new(cli())
        .args([
            "estimate-bc",
            "-v",
            "2650",
            "-m",
            "77",
            "-d",
            "0.224",
            "--data",
            "300,29.0;500,89.9;700,204.6",
            "--drag-model",
            "both",
            "-o",
            "json",
        ])
        .output()
        .expect("run estimate-bc");
    assert!(
        out.status.success(),
        "estimate-bc should succeed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let json: serde_json::Value = serde_json::from_slice(&out.stdout).expect("valid JSON");
    let variants = json["variants"].as_array().expect("variants array");
    assert_eq!(variants.len(), 2, "G1 + G7 = two variants");

    let bc_of = |model: &str| -> f64 {
        variants
            .iter()
            .find(|v| v["drag_model"] == model)
            .and_then(|v| v["estimated_bc"].as_f64())
            .unwrap_or_else(|| panic!("no {model} variant"))
    };
    let g1 = bc_of("G1");
    let g7 = bc_of("G7");
    assert!(
        (0.34..0.40).contains(&g1),
        "G1 BC for this bullet should be ~0.37, got {g1}"
    );
    assert!(
        (0.17..0.21).contains(&g7),
        "G7 BC for this bullet should be ~0.19, got {g7}"
    );
    assert!(g1 > g7, "G1 BC ({g1}) should exceed G7 BC ({g7})");
}

/// 0.28.1 sweep: BC-fit reporting used to label anything past G1/G7 with a generic "G?"
/// wildcard. `--drag-model` now accepts any single family (MBA-1386 widened `DragModel` to
/// the full G1/G2/G5/G6/G7/G8/GI/GS/RA4 set), and the report must name the ACTUAL family --
/// covering an RA4 and a G5 case, both of which used to fall into the wildcard.
#[test]
fn cli_estimate_bc_names_the_actual_family_not_a_wildcard() {
    for model in ["RA4", "G5"] {
        let out = Command::new(cli())
            .args([
                "estimate-bc",
                "-v",
                "2650",
                "-m",
                "77",
                "-d",
                "0.224",
                "--data",
                "300,29.0;500,89.9;700,204.6",
                "--drag-model",
                model,
                "-o",
                "json",
            ])
            .output()
            .expect("run estimate-bc");
        assert!(
            out.status.success(),
            "{model}: estimate-bc should succeed: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        let json: serde_json::Value = serde_json::from_slice(&out.stdout).expect("valid JSON");
        let variants = json["variants"].as_array().expect("variants array");
        assert_eq!(
            variants.len(),
            1,
            "{model}: a single family should yield one variant"
        );
        assert_eq!(
            variants[0]["drag_model"], model,
            "{model}: must be labeled by its actual family, not a wildcard: {json}"
        );

        // Table output must show the same name, not "G?".
        let table_out = Command::new(cli())
            .args([
                "estimate-bc",
                "-v",
                "2650",
                "-m",
                "77",
                "-d",
                "0.224",
                "--data",
                "300,29.0;500,89.9;700,204.6",
                "--drag-model",
                model,
            ])
            .output()
            .expect("run estimate-bc (table)");
        assert!(
            table_out.status.success(),
            "{model}: table run should succeed"
        );
        let table = String::from_utf8_lossy(&table_out.stdout);
        assert!(
            !table.contains("G?"),
            "{model}: table must not contain the G? wildcard: {table}"
        );
        assert!(
            table.contains(model),
            "{model}: table must name the family: {table}"
        );
    }
}

/// `estimate-bc` without `--sight-height` fits a zeroed card with the 2 in (50 mm metric) sight
/// height its help and every other command use. Imperial used to fit 0.05 m (1.9685 in): the
/// CLI's own 2 in card for a G1 0.475 load (`range-table`'s 200/300/400 yd drops, zeroed at
/// 100 yd) fitted G1 0.480 instead of 0.475.
#[test]
fn cli_estimate_bc_defaults_to_the_2_in_sight_height_its_help_states() {
    let fit = |args: &[&str]| -> serde_json::Value {
        let out = Command::new(cli())
            .args(args)
            .output()
            .expect("run estimate-bc");
        assert!(
            out.status.success(),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        serde_json::from_slice(&out.stdout).expect("valid JSON")
    };
    let imperial = [
        "estimate-bc",
        "-v",
        "2700",
        "-m",
        "168",
        "-d",
        "0.308",
        "--zero-range",
        "100",
        "--data",
        "200,3.527;300,13.476;400,30.937",
        "-o",
        "json",
    ];
    let omitted = fit(&imperial);
    assert_eq!(
        omitted,
        fit(&[&imperial[..], &["--sight-height", "2"]].concat())
    );
    assert_ne!(
        omitted,
        fit(&[&imperial[..], &["--sight-height", "1.9685"]].concat())
    );
    let g1 = omitted["variants"]
        .as_array()
        .expect("variants")
        .iter()
        .find(|v| v["drag_model"] == "G1")
        .expect("a G1 variant");
    assert_eq!(g1["estimated_bc"], 0.475);

    let metric = [
        "--units",
        "metric",
        "estimate-bc",
        "-v",
        "823",
        "-m",
        "10.9",
        "-d",
        "7.82",
        "--zero-range",
        "100",
        "--data",
        "200,0.12012;300,0.44123;400,1.00113",
        "-o",
        "json",
    ];
    assert_eq!(
        fit(&metric),
        fit(&[&metric[..], &["--sight-height", "50"]].concat())
    );
}
