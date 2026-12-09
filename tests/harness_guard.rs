//! The guard that keeps this suite off the network and out of the user's home directory
//! (`src/harness_guard.rs`) is on in every test, without any test asking for it.
//!
//! Cargo marks this package's integration tests with `CARGO_BIN_EXE_ballistics` in their
//! environment, and every `ballistics` process they spawn inherits it. While it is set, the CLI
//! and the library refuse every host but loopback, and use a home or cache directory only inside
//! the temp dir. So a test that forgets `--offline`, an `--api-url` mock or a private `HOME`
//! fails here instead of calling the live service with the user's saved token.
#![cfg(feature = "cli")]

#[cfg(feature = "online")]
use std::path::Path;
use std::path::PathBuf;
use std::process::{Command, Output};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// The phrase every refused host carries.
#[cfg(feature = "online")]
const REFUSED_HOST: &str = "under the test harness: a test may reach only a loopback server";

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

/// A fresh, empty home inside the temp dir.
#[cfg(feature = "online")]
fn private_home(tag: &str) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let home = std::env::temp_dir().join(format!(
        "ballistics-harness-guard-{tag}-{}-{nanos}",
        std::process::id()
    ));
    std::fs::create_dir_all(&home).unwrap();
    home
}

/// Writes an accepted Terms of Service record and a planted token into `home`.
#[cfg(feature = "online")]
fn furnish(home: &Path) {
    let dir = home.join(".ballistics");
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(
        dir.join("tos.json"),
        r#"{"accepted": true, "accepted_version": "2026-01-26", "accepted_at": "test", "terms_hash": "test"}"#,
    )
    .unwrap();
    std::fs::write(dir.join("credentials.toml"), "token = \"bpat_planted\"\n").unwrap();
}

/// A loopback listener a CLI run must not reach, and its URL.
#[cfg(feature = "online")]
fn untouched_listener() -> (std::net::TcpListener, String) {
    let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    listener.set_nonblocking(true).unwrap();
    let url = format!("http://{}", listener.local_addr().unwrap());
    (listener, url)
}

#[cfg(feature = "online")]
fn assert_untouched(listener: &std::net::TcpListener) {
    match listener.accept() {
        Err(error) if error.kind() == std::io::ErrorKind::WouldBlock => {}
        Ok(_) => panic!("the run connected to the loopback listener"),
        Err(error) => panic!("{error}"),
    }
}

#[test]
fn cargo_marks_every_test_process_so_the_guard_is_on() {
    assert_eq!(
        std::env::var_os("CARGO_BIN_EXE_ballistics").as_deref(),
        Some(std::ffi::OsStr::new(BIN)),
        "Cargo no longer sets CARGO_BIN_EXE_ballistics at run time, so the harness guard is off"
    );
    assert!(ballistics_engine::harness_guard::under_test_harness());
}

/// A home outside the temp dir is the user's own: the CLI neither reads nor creates anything in
/// it, and says what to do instead.
#[test]
fn a_home_outside_the_temp_dir_is_never_touched() {
    let home = PathBuf::from(format!(
        "/nonexistent-ballistics-harness-home-{}",
        std::process::id()
    ));
    let output = Command::new(BIN)
        .env("HOME", &home)
        .args(["profile", "list"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(
        stderr(&output).contains("give the command a temporary HOME"),
        "{}",
        stderr(&output)
    );
    assert!(!home.exists());
}

/// The original fault: `true-velocity` without `--offline` called the live service, from the
/// real home, with the saved token. From a home outside the temp dir that has accepted the terms
/// and holds a token, it now reads neither: it finds no acceptance, is refused the terms
/// download, and so is refused the service; nothing reaches even a loopback service.
#[cfg(feature = "online")]
#[test]
fn the_users_terms_and_token_are_never_read() {
    let home = PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("harness-guard-users-home-{}", std::process::id()));
    let temp = std::env::temp_dir();
    if home.starts_with(&temp) || temp.canonicalize().is_ok_and(|t| home.starts_with(t)) {
        eprintln!("the target dir is inside the temp dir; nothing to check from here");
        return;
    }
    furnish(&home);
    let (listener, url) = untouched_listener();
    let output = Command::new(BIN)
        .env("HOME", &home)
        .env("BALLISTICS_API_TOKEN", "bpat_from_the_environment")
        .args([
            "true-velocity",
            "--measured-drop",
            "5.1",
            "--range",
            "600",
            "--bc",
            "0.27",
            "--drag-model",
            "g7",
            "--mass",
            "140",
            "--diameter",
            "0.264",
            "--api-url",
            &url,
        ])
        .stdin(std::process::Stdio::null())
        .output()
        .unwrap();
    std::fs::remove_dir_all(&home).unwrap();
    assert!(!output.status.success());
    let stderr = stderr(&output);
    assert!(
        stderr.contains(
            "true-velocity uses the online service, whose Terms of Service must be accepted first"
        ),
        "{stderr}"
    );
    assert!(stderr.contains(REFUSED_HOST), "{stderr}");
    assert_untouched(&listener);
}

/// From a private home, every way out of the machine is refused before it connects: the default
/// service, an `--api-url` that is not loopback, the reverse solvers and the BC table download.
/// The planted and exported tokens are never sent anywhere.
#[cfg(feature = "online")]
#[test]
fn no_command_reaches_a_remote_host() {
    let home = private_home("remote");
    furnish(&home);
    let load = [
        "--velocity",
        "2700",
        "--bc",
        "0.475",
        "--mass",
        "168",
        "--diameter",
        "0.308",
        "--max-range",
        "300",
    ];
    let true_velocity = [
        "true-velocity",
        "--measured-drop",
        "5.1",
        "--range",
        "600",
        "--bc",
        "0.27",
        "--drag-model",
        "g7",
        "--mass",
        "140",
        "--diameter",
        "0.264",
    ];
    let runs: Vec<Vec<&str>> = vec![
        true_velocity.to_vec(),
        [&["trajectory"][..], &load, &["--online"]].concat(),
        [&["trajectory"][..], &load, &["--compare"]].concat(),
        [
            &["trajectory"][..],
            &load,
            &["--online", "--api-url", "http://192.0.2.1:9"],
        ]
        .concat(),
        [&["trajectory"][..], &load, &["--bc-table-auto"]].concat(),
        [&true_velocity[..], &["--bc-table-auto", "--offline"]].concat(),
        vec![
            "recommend-powder",
            "--cartridge",
            "308 Winchester",
            "--bullet-weight",
            "168",
            "--desired-velocity",
            "2650",
        ],
        vec![
            "recommend-twist",
            "--caliber",
            "0.308",
            "--weight",
            "168",
            "--overall-length",
            "1.215",
            "--nose-length",
            "0.7",
        ],
        vec!["recommend-col", "--cartridge", "308 Winchester"],
        vec![
            "calibrate-bc",
            "--diameter",
            "0.308",
            "--length",
            "1.215",
            "--weight",
            "168",
        ],
    ];
    for args in &runs {
        let output = Command::new(BIN)
            .env("HOME", &home)
            .env("BALLISTICS_API_TOKEN", "bpat_from_the_environment")
            .args(args)
            .stdin(std::process::Stdio::null())
            .output()
            .unwrap();
        assert!(
            stderr(&output).contains(REFUSED_HOST),
            "{args:?}: {}",
            stderr(&output)
        );
    }
    std::fs::remove_dir_all(&home).unwrap();
}

/// The library refuses too, in the process that calls it.
#[cfg(feature = "online")]
#[test]
fn the_library_client_refuses_a_remote_host() {
    let error = ballistics_engine::api_client::ApiClient::new("https://example.com", 1)
        .health_check()
        .unwrap_err()
        .to_string();
    assert!(
        error.contains("refusing to contact 'example.com'"),
        "{error}"
    );
}
