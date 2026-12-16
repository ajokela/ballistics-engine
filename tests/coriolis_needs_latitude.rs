//! `trajectory --enable-coriolis` needs `--latitude`. Up to 0.52.0 the flag alone flew no
//! Coriolis at all and said nothing, though its help said it required a latitude: a 1000 yd
//! shot drifted 0.00 in where `--latitude 40` drifts 2.52 in. It is refused now, in the words the
//! browser terminal uses, and a latitude still flies.

use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-coriolis-latitude-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn run(extra: &str) -> std::process::Output {
    Command::new(BIN)
        .env("HOME", private_home())
        .stdin(Stdio::null())
        .args(
            "trajectory -v 2700 -b 0.462 -m 168 -d 0.308 --auto-zero 100 --max-range 1000 \
             --ignore-ground-impact -o json"
                .split_whitespace(),
        )
        .args(extra.split_whitespace())
        .output()
        .expect("run the CLI")
}

#[test]
fn enable_coriolis_without_a_latitude_is_refused() {
    let mut lines = vec!["--enable-coriolis", "--enable-coriolis --shot-direction 90"];
    // Refused before any request is sent (stdin is closed, so no terms prompt can answer).
    if cfg!(feature = "online") {
        lines.push("--enable-coriolis --online");
    }
    for extra in lines {
        let out = run(extra);
        assert_eq!(out.status.code(), Some(1), "{extra}");
        assert!(out.stdout.is_empty(), "{extra}");
        assert_eq!(
            String::from_utf8(out.stderr).unwrap(),
            "Error: --enable-coriolis needs --latitude: the Coriolis deflection follows from \
             the latitude, which has no default; add --latitude <DEGREES> (and \
             --shot-direction <DEGREES>, else the shot is taken as due north)\n",
            "{extra}"
        );
    }
}

#[test]
fn a_latitude_flies_and_a_latitude_alone_is_no_coriolis() {
    let drift = |extra: &str| -> f64 {
        let out = run(&format!("{extra} --full"));
        assert!(out.status.success(), "{extra}: {out:?}");
        let json: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        // The JSON's `x` is the lateral axis (its `z` is downrange).
        let last = &json["trajectory"].as_array().unwrap().last().unwrap();
        assert_eq!(last["z"], 1000.0, "{last}");
        last["x"].as_f64().unwrap()
    };
    let none = drift("");
    // A latitude without --enable-coriolis is the latitude of other models, not Coriolis.
    assert_eq!(drift("--latitude 40"), none);
    let with = drift("--enable-coriolis --latitude 40");
    assert!(
        with != none,
        "Coriolis at 40 N moved nothing: {with} vs {none}"
    );
}
