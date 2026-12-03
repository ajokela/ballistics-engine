//! The native half of the browser-terminal parity pins for `come-ups`, `range-table`, `compare`
//! and `stability`.
//!
//! `tests/golden/browser_parity/cases.rs` lists command lines with the native CLI's output for
//! each. This file runs every one through the native binary and holds its stdout and stderr to
//! those goldens; `src/wasm_tests.rs` runs the same command lines through the browser terminal
//! (`wasm-pack test --headless --chrome -- --no-default-features --features wasm-terminal`) and
//! holds it to the same goldens. With both green, the same flags print the same bytes on both
//! surfaces, and a refusal says the same words.

use std::process::Command;

include!("golden/browser_parity/cases.rs");

/// The binary cargo built for this test run (tests/cli_binary_path_guard.rs).
fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_ballistics")
}

/// A command line split as the browser terminal splits it: on whitespace, with a "double
/// quoted" value kept whole.
fn split(command: &str) -> Vec<String> {
    let mut args = Vec::new();
    let mut current = String::new();
    let mut quoted = false;
    for c in command.chars() {
        match c {
            '"' => quoted = !quoted,
            c if c.is_whitespace() && !quoted => {
                if !current.is_empty() {
                    args.push(std::mem::take(&mut current));
                }
            }
            c => current.push(c),
        }
    }
    if !current.is_empty() {
        args.push(current);
    }
    args
}

#[test]
fn the_split_keeps_a_quoted_value_whole() {
    assert_eq!(
        split(r#"compare --load "175 SMK:g7:0.243:175:2650" -o json"#),
        [
            "compare",
            "--load",
            "175 SMK:g7:0.243:175:2650",
            "-o",
            "json"
        ]
    );
}

#[test]
fn the_cli_prints_every_parity_golden() {
    for case in PARITY_CASES {
        let out = Command::new(bin())
            .args(split(case.command))
            .output()
            .expect("run the CLI");
        assert!(
            out.status.success(),
            "{}: {}",
            case.name,
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            String::from_utf8(out.stdout).expect("utf8"),
            case.stdout,
            "{}: stdout",
            case.name
        );
        assert_eq!(
            String::from_utf8(out.stderr).expect("utf8"),
            case.stderr,
            "{}: stderr",
            case.name
        );
    }
}

#[test]
fn the_cli_refuses_every_parity_refusal_in_its_words() {
    for case in REFUSAL_CASES {
        let out = Command::new(bin())
            .args(split(case.command))
            .output()
            .expect("run the CLI");
        assert_eq!(out.status.code(), Some(1), "{}", case.command);
        assert!(out.stdout.is_empty(), "{}", case.command);
        let stderr = String::from_utf8(out.stderr).expect("utf8");
        assert!(
            stderr == format!("Error: {}\n", case.message)
                || stderr == format!("error: {}\n", case.message),
            "{}: {stderr}",
            case.command
        );
        // A recorded difference is the CLI pointing at a saved profile, which the browser
        // refuses; the browser's words name no profile flag.
        if let Some(browser) = case.browser_message {
            assert!(
                case.message.contains("profile") && !browser.contains("--profile"),
                "{}",
                case.command
            );
        }
    }
}

#[test]
fn the_cases_cover_every_command_and_format() {
    for command in ["come-ups", "range-table", "compare", "stability"] {
        for format in ["", "-o json", "-o csv"] {
            assert!(
                PARITY_CASES.iter().any(|case| {
                    let words = split(case.command);
                    let has_format = match format {
                        "" => !words.iter().any(|w| w == "-o"),
                        f => case.command.contains(f),
                    };
                    words.iter().any(|w| w == command) && has_format
                }),
                "no parity case for {command} {format}"
            );
        }
        assert!(
            REFUSAL_CASES
                .iter()
                .any(|case| split(case.command).iter().any(|w| w == command)),
            "no refusal case for {command}"
        );
    }
}
