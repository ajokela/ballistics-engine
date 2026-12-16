//! `trajectory`'s fallback load is documented where it flies. With no `-v` or `-b` (and no CSV
//! or saved profile to supply one) it flies 2800 fps and a BC of 0.5, on the CLI and in the
//! browser terminal. Up to 0.52.0 `--help` documented the velocity's fallback but said only
//! "Ballistic coefficient" for `-b`, so a run without `-b` silently flew 0.5.

use std::process::{Command, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn stdout(args: &str) -> String {
    let home = std::env::temp_dir().join(format!("bx-fallback-load-{}", std::process::id()));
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

#[test]
fn the_help_states_each_fallback_the_run_flies() {
    let help = stdout("trajectory --help");
    let unwrapped = help.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        unwrapped.contains(
            "-b, --bc <BC> Ballistic coefficient, referenced to --drag-model. Omitted: the CSV \
             profile's or saved profile's, else 0.5"
        ),
        "{help}"
    );
    assert!(unwrapped.contains("else 2800 fps (853.44 m/s)"), "{help}");
}

#[test]
fn an_omitted_bc_flies_the_documented_one() {
    let load = "trajectory -m 168 -d 0.308 --max-range 300 -o json";
    assert_eq!(stdout(load), stdout(&format!("{load} -b 0.5 -v 2800")));
}
