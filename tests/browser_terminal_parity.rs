//! The native half of the browser-terminal parity pins for `come-ups`, `range-table`, `compare`
//! and `stability`.
//!
//! `tests/golden/browser_parity/cases.rs` lists command lines with the native CLI's output for
//! each. This file runs every one through the native binary and holds its stdout and stderr to
//! those goldens; `src/wasm_tests.rs` runs the same command lines through the browser terminal
//! (`wasm-pack test --headless --chrome -- --no-default-features --features wasm-terminal`) and
//! holds it to the same goldens. With both green, the same flags print the same bytes on both
//! surfaces, and a refusal says the same words. The usage cases and value options hold every
//! browser command's refusal of a command line the CLI's parser refuses to the same words.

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

#[test]
fn the_cli_refuses_every_usage_case_in_its_words() {
    for case in USAGE_CASES {
        let out = Command::new(bin())
            .args(split(case.command))
            .output()
            .expect("run the CLI");
        assert_eq!(out.status.code(), Some(2), "{}", case.command);
        assert!(out.stdout.is_empty(), "{}", case.command);
        let stderr = String::from_utf8(out.stderr).expect("utf8");
        // The message is the refusal's first line, or the lines naming the required arguments
        // left out: either way the whole of it, then a line break.
        assert!(
            stderr.starts_with(&format!("error: {}\n", case.message)),
            "{}: {stderr}",
            case.command
        );
    }
}

/// Each option the browser terminal takes with a value, given last with none, is refused by the
/// CLI in the words `terminal_commands::usage::value_required` gives, which the browser terminal
/// throws (`src/wasm_tests.rs`): its long flag and value placeholder, from a short flag or an
/// alias too.
#[test]
fn the_cli_refuses_every_value_option_given_no_value_in_the_shared_words() {
    use ballistics_engine::terminal_commands::usage::value_required;
    let lines: Vec<(&str, &str)> = VALUE_OPTIONS
        .iter()
        .flat_map(|(command, options)| {
            options
                .split_whitespace()
                .map(move |option| (*command, option))
        })
        .collect();
    std::thread::scope(|scope| {
        for chunk in lines.chunks(lines.len().div_ceil(8)) {
            scope.spawn(move || {
                for &(command, option) in chunk {
                    let out = Command::new(bin())
                        .args(command.split_whitespace())
                        .arg(option)
                        .output()
                        .expect("run the CLI");
                    let line = format!("{command} {option}");
                    assert_eq!(out.status.code(), Some(2), "{line}");
                    let stderr = String::from_utf8(out.stderr).expect("utf8");
                    assert_eq!(
                        stderr.lines().next(),
                        Some(format!("error: {}", value_required(command, option)).as_str()),
                        "{line}"
                    );
                }
            });
        }
    });
}

/// The browser terminal's hand-rolled parsers once dropped what they did not take: a
/// value-taking flag given last (an `if i + 1 < args.len() { .. }` with no else) and any other
/// word (a `_ => {}` arm). Neither shape may come back; `require_value` and
/// `unexpected_argument` refuse them in the CLI's words.
#[test]
fn the_browser_parsers_drop_nothing() {
    let source = include_str!("../src/wasm.rs");
    assert!(
        !source.contains("if i + 1 < args.len() {"),
        "src/wasm.rs drops a value-taking flag given last; use require_value"
    );
    let lines: Vec<&str> = source.lines().map(str::trim).collect();
    for (n, window) in lines.windows(3).enumerate() {
        assert!(
            window != ["_ => {}", "}", "i += 1;"],
            "src/wasm.rs:{}: an argument loop drops what it does not take; refuse it with \
             unexpected_argument",
            n + 1
        );
    }
}

/// The CLI fits every `FIT_CASES` command to the BCs the browser half of the case pins.
#[test]
fn the_cli_fits_every_fit_case() {
    for case in FIT_CASES {
        let mut args = split(case.command);
        args.extend(["-o".to_string(), "json".to_string()]);
        let out = Command::new(bin())
            .args(&args)
            .output()
            .expect("run the CLI");
        assert!(
            out.status.success(),
            "{}: {}",
            case.command,
            String::from_utf8_lossy(&out.stderr)
        );
        let json: serde_json::Value = serde_json::from_slice(&out.stdout).expect("JSON");
        let variants = json["variants"].as_array().expect("variants");
        assert_eq!(variants.len(), case.fits.len(), "{}", case.command);
        for (model, _, bc) in case.fits {
            let variant = variants
                .iter()
                .find(|v| v["drag_model"] == *model)
                .unwrap_or_else(|| panic!("{}: no {model}", case.command));
            assert_eq!(
                variant["estimated_bc"].as_f64(),
                Some(*bc),
                "{} {model}",
                case.command
            );
        }
    }
}
