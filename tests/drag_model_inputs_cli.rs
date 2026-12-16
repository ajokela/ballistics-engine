//! Where a load's drag model comes from, and the drag-model inputs that were silently ignored.
//!
//! - A `--profile` CSV row's `BC_TYPE` / `DRAG_MODEL` columns were recognized and never read,
//!   so a G7 row flew its BC on G1; CLI_USAGE.md's own example commented its header out, so the
//!   first data row was read as the header and the run flew defaults.
//! - A saved profile's drag model applied only while `--velocity` (and on `trajectory` `--bc`)
//!   was left untyped, so typing the day's velocity flew a G7 profile's BC on G1, and a typed
//!   `--drag-model` lost to the profile's.
//! - `--use-cluster-bc` was a silent no-op for every model but G7, and with BC segments.
//! - A `drag_tables/` folder in the working directory or up to three parents above it silently
//!   replaced the built-in G6 and G8 tables.
//!
//! Hermetic: every run gets a private `HOME` (saved profiles live under it) and, where it
//! matters, a private working directory.

#![cfg(feature = "cli")]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// A fresh, empty directory for one test.
fn scratch(tag: &str) -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-drag-model-inputs-{}-{tag}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("scratch dir");
    dir
}

fn run_in(home: &Path, cwd: &Path, args: &[&str]) -> Output {
    Command::new(BIN)
        .args(args)
        .env("HOME", home)
        .current_dir(cwd)
        .output()
        .expect("run the CLI")
}

fn ok(output: Output, what: &str) -> Output {
    assert!(
        output.status.success(),
        "{what} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// `trajectory ... -o json`'s impact velocity.
fn impact_velocity(home: &Path, cwd: &Path, args: &[&str]) -> f64 {
    let mut all = vec!["trajectory", "-o", "json"];
    all.extend_from_slice(args);
    let output = ok(run_in(home, cwd, &all), "trajectory");
    let doc: serde_json::Value = serde_json::from_slice(&output.stdout).expect("json");
    doc["impact_velocity"].as_f64().expect("impact_velocity")
}

/// A 6.5 mm 140 gr bullet, G7 BC 0.326, at 2710 fps, out to 500 yd.
const LOAD_FLAGS: [&str; 10] = [
    "-v",
    "2710",
    "-b",
    "0.326",
    "-m",
    "140",
    "-d",
    "0.264",
    "--max-range",
    "500",
];

fn flown_on(model: &str) -> f64 {
    let dir = scratch("flags");
    let mut args = LOAD_FLAGS.to_vec();
    args.extend(["--drag-model", model]);
    impact_velocity(&dir, &dir, &args)
}

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).expect("write fixture");
    path
}

/// A CSV row's drag model, from either column, flies its BC.
#[test]
fn a_csv_rows_bc_type_or_drag_model_column_flies_its_bc() {
    let g7 = flown_on("g7");
    let g1 = flown_on("g1");
    assert!((g7 - g1).abs() > 100.0, "G7 {g7} vs G1 {g1}");

    for column in ["BC_TYPE", "DRAG_MODEL", "bc_type"] {
        for cell in ["G7", "g7"] {
            let dir = scratch("csv");
            let csv = write(
                &dir,
                "guns.csv",
                &format!("RIFLE_NAME,VELOCITY,BC,{column}\nR700,2710,0.326,{cell}\n"),
            );
            let csv = csv.to_str().unwrap();
            let got = impact_velocity(
                &dir,
                &dir,
                &[
                    "--profile",
                    csv,
                    "--profile-row",
                    "R700",
                    "-m",
                    "140",
                    "-d",
                    "0.264",
                    "--max-range",
                    "500",
                ],
            );
            assert_eq!(
                got, g7,
                "{column}={cell} must fly the BC on G7 (G1 gives {g1})"
            );
        }
    }
}

/// A typed --drag-model still wins over the row's, and a typed --bc leaves the row's model
/// behind (the model qualifies the BC it came with).
#[test]
fn a_typed_drag_model_or_bc_beats_the_csv_rows_model() {
    let dir = scratch("csv-typed");
    let csv = write(
        &dir,
        "guns.csv",
        "RIFLE_NAME,VELOCITY,BC,BC_TYPE\nR700,2710,0.326,G7\n",
    );
    let csv = csv.to_str().unwrap();
    let base = [
        "--profile",
        csv,
        "--profile-row",
        "R700",
        "-m",
        "140",
        "-d",
        "0.264",
        "--max-range",
        "500",
    ];
    let mut typed_model = base.to_vec();
    typed_model.extend(["--drag-model", "g1"]);
    assert_eq!(impact_velocity(&dir, &dir, &typed_model), flown_on("g1"));

    let mut typed_bc = base.to_vec();
    typed_bc.extend(["-b", "0.326"]);
    assert_eq!(impact_velocity(&dir, &dir, &typed_bc), flown_on("g1"));
    let mut args = vec!["trajectory"];
    args.extend(&typed_bc);
    let note = stderr(&ok(run_in(&dir, &dir, &args), "typed bc"));
    assert!(
        note.contains("the typed --bc flies on G1") && note.contains("--drag-model g7"),
        "a typed --bc replacing a G7 row's BC says it flies on G1: {note}"
    );
}

#[test]
fn a_csv_drag_model_that_cannot_be_read_or_disagrees_stops_the_run() {
    for (header, row, words) in [
        (
            "RIFLE_NAME,VELOCITY,BC,BC_TYPE",
            "R700,2710,0.326,G4",
            "--profile CSV column BC_TYPE = 'G4': not a drag model",
        ),
        (
            "RIFLE_NAME,VELOCITY,BC,DRAG_MODEL,BC_TYPE",
            "R700,2710,0.326,G7,G1",
            "DRAG_MODEL = G7 and BC_TYPE = G1 disagree",
        ),
    ] {
        let dir = scratch("csv-bad");
        let csv = write(&dir, "guns.csv", &format!("{header}\n{row}\n"));
        let output = run_in(
            &dir,
            &dir,
            &[
                "trajectory",
                "--profile",
                csv.to_str().unwrap(),
                "--profile-row",
                "R700",
                "-m",
                "140",
                "-d",
                "0.264",
            ],
        );
        assert!(!output.status.success(), "{row} must be refused");
        assert!(stderr(&output).contains(words), "{}", stderr(&output));
    }
}

/// A header line commented out leaves a data row as the header; that is refused, not flown.
#[test]
fn a_commented_out_csv_header_is_refused() {
    let dir = scratch("csv-header");
    let csv = write(
        &dir,
        "guns.csv",
        "#RIFLE_NAME,VELOCITY,BC,BC_TYPE\nAR22,1115,0.138,G1\nR700,2710,0.326,G7\n",
    );
    let output = run_in(
        &dir,
        &dir,
        &[
            "trajectory",
            "--profile",
            csv.to_str().unwrap(),
            "--profile-row",
            "R700",
            "-m",
            "140",
            "-d",
            "0.264",
        ],
    );
    assert!(!output.status.success());
    let err = stderr(&output);
    assert!(
        err.contains("the first row is not a header: its cell '1115' is a number"),
        "{err}"
    );
    assert!(!err.contains("not recognized"), "{err}");
}

/// The gun-profile CSV CLI_USAGE.md shows runs as written, and flies its G7 row on G7.
#[test]
fn the_documented_gun_profile_csv_runs_and_flies_its_drag_model() {
    let usage = include_str!("../CLI_USAGE.md");
    let start = usage
        .find("**Gun Profile CSV Format** (`gun_profiles.csv`):\n```csv\n")
        .expect("the documented gun profile CSV");
    let body = &usage[start..];
    let body = &body[body.find("```csv\n").unwrap() + 7..];
    let csv_text = &body[..body.find("```").unwrap()];
    assert!(
        !csv_text.starts_with('#'),
        "the header must not be a comment"
    );

    let dir = scratch("doc-csv");
    let csv = write(&dir, "gun_profiles.csv", csv_text);
    let as_written = [
        "--profile",
        csv.to_str().unwrap(),
        "--profile-row",
        "R700_65CM",
        "-m",
        "140",
        "-d",
        "0.264",
        "--max-range",
        "300",
    ];
    let mut args = vec!["trajectory"];
    args.extend(&as_written);
    let output = ok(run_in(&dir, &dir, &args), "the documented CSV");
    assert!(
        !stderr(&output).contains("not recognized"),
        "{}",
        stderr(&output)
    );

    // The row's BC_TYPE is G7: typing it changes nothing; typing G1 does.
    let documented = impact_velocity(&dir, &dir, &as_written);
    let mut g7 = as_written.to_vec();
    g7.extend(["--drag-model", "g7"]);
    let mut g1 = as_written.to_vec();
    g1.extend(["--drag-model", "g1"]);
    assert_eq!(documented, impact_velocity(&dir, &dir, &g7));
    assert!((documented - impact_velocity(&dir, &dir, &g1)).abs() > 50.0);
}

fn save_g7_profile(home: &Path) {
    ok(
        run_in(
            home,
            home,
            &[
                "profile",
                "save",
                "p65",
                "--velocity",
                "2710",
                "--bc",
                "0.326",
                "--drag-model",
                "g7",
                "--mass",
                "140",
                "--diameter",
                "0.264",
            ],
        ),
        "profile save",
    );
}

/// Whether `got` is the flight `want` (a saved profile flies its stored air, which can differ
/// from the default air in the last digits; G1 and G7 differ by hundreds of fps here).
fn same_flight(got: f64, want: f64) -> bool {
    (got - want).abs() < 0.5
}

/// The saved profile's model travels with its BC: typing the velocity keeps it, a typed
/// --drag-model beats it, a typed --bc leaves it behind.
#[test]
fn a_saved_profiles_drag_model_travels_with_its_bc_on_trajectory() {
    let home = scratch("saved");
    save_g7_profile(&home);
    let g7 = flown_on("g7");
    let g1 = flown_on("g1");
    let traj = |extra: &[&str]| {
        let mut args = vec!["--saved-profile", "p65", "--max-range", "500"];
        args.extend_from_slice(extra);
        impact_velocity(&home, &home, &args)
    };
    for (extra, want, why) in [
        (&[][..], g7, "the profile alone"),
        (&["-v", "2710"][..], g7, "typing the velocity flew G1"),
        (&["--drag-model", "g1"][..], g1, "the typed model lost"),
        (&["-b", "0.326"][..], g1, "a typed BC is G1's"),
        (
            &["-b", "0.326", "--drag-model", "g7"][..],
            g7,
            "typed BC and model",
        ),
    ] {
        let got = traj(extra);
        assert!(
            same_flight(got, want),
            "{why}: {got} vs {want} (G7 {g7}, G1 {g1})"
        );
    }
}

/// The same rule on the saved-profile commands, read through come-ups' CSV.
#[test]
fn a_saved_profiles_drag_model_travels_with_its_bc_on_come_ups() {
    let home = scratch("saved-come-ups");
    save_g7_profile(&home);
    // The 500 yd row's drop, mil.
    let row = |extra: &[&str]| -> f64 {
        let mut args = vec![
            "come-ups",
            "--zero-distance",
            "100",
            "--start",
            "500",
            "--end",
            "500",
            "-o",
            "csv",
        ];
        args.extend_from_slice(extra);
        let output = ok(run_in(&home, &home, &args), "come-ups");
        let text = String::from_utf8(output.stdout).unwrap();
        let last = text.lines().last().unwrap();
        last.split(',').nth(1).unwrap().parse().unwrap()
    };
    let flags_g7 = row(&[
        "-v",
        "2710",
        "-b",
        "0.326",
        "-m",
        "140",
        "-d",
        "0.264",
        "--drag-model",
        "g7",
    ]);
    let flags_g1 = row(&["-v", "2710", "-b", "0.326", "-m", "140", "-d", "0.264"]);
    assert!(
        (flags_g7 - flags_g1).abs() > 0.5,
        "{flags_g7} vs {flags_g1}"
    );
    for (extra, want) in [
        (&["--profile", "p65"][..], flags_g7),
        (&["--profile", "p65", "-v", "2710"][..], flags_g7),
        (&["--profile", "p65", "--drag-model", "G1"][..], flags_g1),
        (&["--profile", "p65", "-b", "0.326"][..], flags_g1),
    ] {
        let got = row(extra);
        assert!((got - want).abs() < 0.01, "{extra:?}: {got} vs {want}");
    }
}

/// --use-cluster-bc corrects a single G7 BC; anything else is refused instead of ignored.
#[test]
fn use_cluster_bc_flies_a_g7_bc_and_refuses_what_it_cannot_correct() {
    let dir = scratch("cluster");
    let base = [
        "-v",
        "2700",
        "-b",
        "0.462",
        "-m",
        "168",
        "-d",
        "0.308",
        "--auto-zero",
        "100",
        "--max-range",
        "1000",
        "--ignore-ground-impact",
    ];
    let with = |extra: &[&str]| {
        let mut args = base.to_vec();
        args.extend_from_slice(extra);
        impact_velocity(&dir, &dir, &args)
    };
    assert_ne!(
        with(&["--drag-model", "g7", "--use-cluster-bc"]),
        with(&["--drag-model", "g7"]),
        "the ladder moves a G7 flight"
    );

    let table = write(&dir, "cd.csv", "mach,cd\n0.5,0.30\n1.0,0.45\n2.5,0.30\n");
    for (extra, words) in [
        (vec![], "this load flies on G1"),
        (vec!["--drag-model", "g1"], "this load flies on G1"),
        (vec!["--drag-model", "ra4"], "this load flies on RA4"),
        (
            vec!["--drag-model", "g7", "--bc-segment", "0:5000:0.462"],
            "BC segments already vary its BC",
        ),
        (
            vec![
                "--drag-model",
                "g7",
                "--drag-table",
                table.to_str().unwrap(),
            ],
            "a drag table replaces BC-based drag",
        ),
    ] {
        let mut args = vec!["trajectory"];
        args.extend(base);
        args.extend(&extra);
        args.push("--use-cluster-bc");
        let output = run_in(&dir, &dir, &args);
        assert!(!output.status.success(), "{extra:?} must be refused");
        assert!(stderr(&output).contains(words), "{}", stderr(&output));
    }
}

/// A `drag_tables/` folder near the working directory no longer replaces the built-in G6 or
/// G8 table.
#[test]
fn a_drag_tables_folder_near_the_working_directory_changes_nothing() {
    for model in ["g6", "g8"] {
        let args = [
            "-v",
            "2700",
            "-b",
            "0.3",
            "-m",
            "168",
            "-d",
            "0.308",
            "--drag-model",
            model,
            "--auto-zero",
            "100",
            "--max-range",
            "1000",
            "--ignore-ground-impact",
        ];
        let clean = scratch("clean");
        let built_in = impact_velocity(&clean, &clean, &args);

        // A flat Cd 0.5 table where the old lookup searched: the working directory itself
        // and two levels above it.
        let root = scratch("tables");
        let tables = root.join("drag_tables");
        std::fs::create_dir_all(&tables).unwrap();
        std::fs::write(
            tables.join(format!("{model}.csv")),
            "mach,cd\n0.0,0.5\n1.0,0.5\n5.0,0.5\n",
        )
        .unwrap();
        let deep = root.join("a").join("b");
        std::fs::create_dir_all(&deep).unwrap();
        for cwd in [&root, &deep] {
            assert_eq!(
                impact_velocity(&clean, cwd, &args),
                built_in,
                "{model} from {}",
                cwd.display()
            );
        }
    }
}
