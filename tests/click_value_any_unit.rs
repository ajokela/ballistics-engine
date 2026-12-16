//! A malformed turret click graduation is refused whatever the adjustment unit, as the clicks
//! path refuses it and as the card service refuses one. Up to 0.52.0 one beside another unit
//! was silently ignored: `range-table ... --adjustment-unit mil --elevation-click-value bogus`
//! printed its table and exited 0. A well-formed one beside another unit still changes nothing.

use std::process::{Command, Output, Stdio};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

const LOAD: &str = "-v 2700 -b 0.462 -m 168 -d 0.308";

fn run(args: &str) -> Output {
    let home = std::env::temp_dir().join(format!("bx-click-any-unit-{}", std::process::id()));
    std::fs::create_dir_all(&home).unwrap();
    Command::new(BIN)
        .env("HOME", &home)
        .stdin(Stdio::null())
        .args(args.split_whitespace())
        .output()
        .expect("run the CLI")
}

#[test]
fn a_malformed_click_value_is_refused_on_every_command() {
    let commands = [
        format!("trajectory {LOAD} --max-range 300"),
        format!("come-ups {LOAD} --zero-distance 100 --end 300"),
        format!("range-table {LOAD} --zero-distance 100 --end 300 --step 100"),
        "compare --load A:g1:0.462:168:2700:0.308 --load B:g1:0.5:175:2650:0.308 \
         --zero-distance 100 --end 300"
            .to_string(),
    ];
    for command in &commands {
        for flag in ["--elevation-click-value", "--windage-click-value"] {
            for unit in ["mil", "moa"] {
                let line = format!("{command} --adjustment-unit {unit} {flag} bogus");
                let out = run(&line);
                assert_eq!(out.status.code(), Some(1), "{line}");
                assert!(out.stdout.is_empty(), "{line}");
                assert_eq!(
                    String::from_utf8(out.stderr).unwrap(),
                    "error: click value 'bogus' needs a unit suffix: mil, moa, smoa, or iphy \
                     (e.g. 0.1mil, 0.25moa)\n",
                    "{line}"
                );
            }
        }
    }
    for command in [
        format!("lead {LOAD} --target-speed 5"),
        format!("wind-card {LOAD} --zero-distance 100"),
    ] {
        let line = format!("{command} --adjustment-unit mil --windage-click-value 0");
        let out = run(&line);
        assert_eq!(out.status.code(), Some(1), "{line}");
        assert!(
            String::from_utf8(out.stderr)
                .unwrap()
                .starts_with("error: click value '0'"),
            "{line}"
        );
    }
}

#[test]
fn a_well_formed_click_value_beside_another_unit_changes_nothing() {
    let table = format!("range-table {LOAD} --zero-distance 100 --end 300 --step 100");
    let plain = run(&table);
    let with = run(&format!("{table} --elevation-click-value 0.1mil"));
    assert!(plain.status.success() && with.status.success());
    assert_eq!(plain.stdout, with.stdout);
}
