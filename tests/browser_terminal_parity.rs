//! The native half of the browser-terminal parity pins for `come-ups`, `range-table`, `compare`,
//! `stability` and `monte-carlo`.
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
        let stdout = String::from_utf8(out.stdout).expect("utf8");
        if let Err(parted) = matches_golden(case.command, case.stdout, &stdout) {
            panic!("{}: stdout: {parted}", case.name);
        }
        assert_eq!(
            String::from_utf8(out.stderr).expect("utf8"),
            case.stderr,
            "{}: stderr",
            case.name
        );
    }
}

/// [`matches_golden`] lets a `monte-carlo` JSON number land a last bit or so from its golden,
/// and nothing else: not a number further off, not a changed byte between numbers, not a
/// table, and not the digits inside a key or a string.
#[test]
fn a_monte_carlo_json_golden_allows_a_last_bit_and_nothing_else() {
    let json = "monte-carlo -n 100 --seed 42 -o json";
    let golden = "{\n  \"r50\": 43.3441844648504,\n  \"cep\": -0.5,\n  \"n\": 56\n}\n";
    let last_bit = "{\n  \"r50\": 43.34418446485039,\n  \"cep\": -0.5,\n  \"n\": 56\n}\n";
    assert_eq!(matches_golden(json, golden, golden), Ok(()));
    assert_eq!(matches_golden(json, golden, last_bit), Ok(()));
    assert_eq!(
        matches_golden("monte-carlo -n 100 --seed 42 -o full", golden, last_bit),
        Ok(())
    );
    for refused in [
        "{\n  \"r50\": 43.3441844649504,\n  \"cep\": -0.5,\n  \"n\": 56\n}\n",
        "{\n  \"r50\": 43.3441844648504,\n  \"cep\": 0.5,\n  \"n\": 56\n}\n",
        "{\n  \"r50\": 43.3441844648504,\n  \"cep\": -0.5,\n  \"n\": 57\n}\n",
        "{\n  \"r51\": 43.3441844648504,\n  \"cep\": -0.5,\n  \"n\": 56\n}\n",
        "{\n  \"r50\": 43.3441844648504,\n  \"cep\": -0.5,\n  \"n\": 56\n}",
        "{\n  \"r50\": 43.3441844648504,\n  \"cep\": -0.5\n}\n",
    ] {
        assert!(matches_golden(json, golden, refused).is_err(), "{refused}");
    }
    assert!(matches_golden("monte-carlo -n 100 --seed 42", golden, last_bit).is_err());
    assert!(matches_golden("come-ups -o json", golden, last_bit).is_err());
}

/// The CLI half of [`DRAG_TABLE_CASE`]: the table read from a file.
#[test]
fn the_cli_prints_the_drag_table_golden() {
    let dir = std::env::temp_dir().join(format!("bx-browser-parity-table-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("table.csv");
    std::fs::write(&table, DRAG_TABLE_CSV).unwrap();
    let mut args = split(DRAG_TABLE_CASE.command);
    args.push("--drag-table".to_string());
    args.push(table.display().to_string());
    let (code, stdout, stderr) = isolated(&args);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(code, Some(0), "{stderr}");
    assert_eq!(stdout, DRAG_TABLE_CASE.stdout);
    assert_eq!(stderr, DRAG_TABLE_CASE.stderr);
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

/// The native half of `SAMPLED_CASES`: the CLI's sampled CSV (`-o csv --full`) holds a row every
/// `--sample-interval` meters with the drop column the case records, which the browser
/// terminal's CSV prints too (`src/wasm_tests.rs`).
#[test]
fn the_cli_samples_every_sampled_case() {
    for case in SAMPLED_CASES {
        let out = Command::new(bin())
            .args(split(case.command))
            .args(["-o", "csv", "--full"])
            .output()
            .expect("run the CLI");
        assert!(out.status.success(), "{}", case.command);
        let stdout = String::from_utf8(out.stdout).expect("utf8");
        let mut lines = stdout.lines();
        assert_eq!(
            lines.next(),
            Some("distance_yd,drop_in,drift_in,velocity_fps,energy_ft-lb,time_s,flags")
        );
        let rows: Vec<Vec<&str>> = lines.map(|line| line.split(',').collect()).collect();
        let drops: Vec<&str> = rows.iter().map(|row| row[1]).collect();
        assert_eq!(drops, case.drops, "{stdout}");
        let ranges: Vec<f64> = rows.iter().map(|row| row[0].parse().unwrap()).collect();
        let browser: Vec<f64> = case.ranges.iter().map(|r| r.parse().unwrap()).collect();
        assert_eq!(ranges.len(), browser.len(), "{stdout}");
        for (cli, browser) in ranges.iter().zip(&browser) {
            assert!((cli - browser).abs() < 0.05, "{cli} vs {browser}");
        }
    }
}

/// `--version` and `-V` print the line the browser terminal prints for them
/// (`src/wasm_tests.rs`).
#[test]
fn the_cli_prints_the_version_line_the_browser_prints() {
    for flag in ["--version", "-V"] {
        let out = Command::new(bin()).arg(flag).output().expect("run the CLI");
        assert!(out.status.success(), "{flag}");
        assert_eq!(
            String::from_utf8(out.stdout).expect("utf8"),
            format!("ballistics {}\n", env!("CARGO_PKG_VERSION")),
            "{flag}"
        );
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
    // `monte-carlo` has no CSV: its formats are the summary, JSON and statistics, each seeded.
    for format in ["", "-o json", "-o statistics"] {
        assert!(
            PARITY_CASES.iter().any(|case| {
                let words = split(case.command);
                let has_format = match format {
                    "" => !words.iter().any(|w| w == "-o"),
                    f => case.command.contains(f),
                };
                words.iter().any(|w| w == "monte-carlo")
                    && words.iter().any(|w| w == "--seed")
                    && !words.iter().any(|w| w == "--wez" || w == "--adaptive")
                    && has_format
            }),
            "no seeded parity case for monte-carlo {format}"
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

/// The CLI run on `args` with a private, empty `HOME` (no saved profile, token or terms) and
/// every proxy variable pointed at a closed local port, so a line that reached the network would
/// fail on this machine rather than leave it. Returns the exit status, stdout and stderr.
fn isolated(args: &[String]) -> (Option<i32>, String, String) {
    use std::sync::atomic::{AtomicU32, Ordering};
    static N: AtomicU32 = AtomicU32::new(0);
    let home = std::env::temp_dir().join(format!(
        "bx-browser-parity-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&home).unwrap();
    let mut command = Command::new(bin());
    command
        .env("HOME", &home)
        .env_remove("NO_PROXY")
        .env_remove("no_proxy")
        .stdin(std::process::Stdio::null())
        .args(args);
    for proxy in [
        "ALL_PROXY",
        "all_proxy",
        "HTTPS_PROXY",
        "https_proxy",
        "HTTP_PROXY",
        "http_proxy",
    ] {
        command.env(proxy, "http://127.0.0.1:9");
    }
    let out = command.output().expect("run the CLI");
    let _ = std::fs::remove_dir_all(&home);
    (
        out.status.code(),
        String::from_utf8(out.stdout).expect("utf8"),
        String::from_utf8(out.stderr).expect("utf8"),
    )
}

/// Each option the browser terminal takes with a value, given twice, is refused by the CLI at
/// the second in the words `usage::used_multiple_times` gives, which the browser terminal throws
/// (`src/wasm_tests.rs`), unless the command takes it as a list (`usage::repeatable`), which the
/// CLI takes again.
#[test]
fn the_cli_refuses_every_option_given_twice_unless_it_is_a_list() {
    use ballistics_engine::terminal_commands::usage::{repeatable, used_multiple_times};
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
                    let value = sample_value(option);
                    let line = format!("{command} {option} {value} {option} {value}");
                    let (code, _, stderr) = isolated(&split(&line));
                    let first = stderr.lines().next().unwrap_or_default();
                    if repeatable(command, option) {
                        assert!(
                            !first.contains("cannot be used multiple times"),
                            "{line}: {first}"
                        );
                    } else {
                        assert_eq!(code, Some(2), "{line}: {stderr}");
                        assert_eq!(
                            first,
                            format!("error: {}", used_multiple_times(command, option)),
                            "{line}"
                        );
                    }
                }
            });
        }
    });
}

/// The CLI reads every value of every option with a fixed set in any case: with the value in
/// capitals, each case's line prints and refuses exactly what it does with the value in lower
/// case, as the browser terminal's does (`src/wasm_tests.rs`).
#[test]
fn the_cli_reads_every_enumerated_value_in_any_case() {
    let lines: Vec<(&CaseCase, &str)> = CASE_CASES
        .iter()
        .flat_map(|case| {
            case.values
                .split_whitespace()
                .map(move |value| (case, value))
        })
        .collect();
    std::thread::scope(|scope| {
        for chunk in lines.chunks(lines.len().div_ceil(8)) {
            scope.spawn(move || {
                for &(case, value) in chunk {
                    let typed = |value: &str| {
                        let mut args = split(case.line);
                        args.push(case.option.to_string());
                        args.push(value.to_string());
                        isolated(&args)
                    };
                    let lower = typed(value);
                    assert!(
                        !lower.2.contains("invalid value"),
                        "{} {} {value}: {}",
                        case.line,
                        case.option,
                        lower.2
                    );
                    assert_eq!(
                        typed(&value.to_uppercase()),
                        lower,
                        "{} {} {}",
                        case.line,
                        case.option,
                        value.to_uppercase()
                    );
                }
            });
        }
    });
}

/// The case cases cover every option of every browser-terminal command whose values the CLI
/// lists as a fixed set, with every value but `pdf`.
#[test]
fn the_case_cases_cover_every_option_with_a_fixed_set() {
    for (command, options) in VALUE_OPTIONS {
        for option in options.split_whitespace() {
            if !option.starts_with("--") || (*command, option) == ("reticle hold", "--output") {
                continue;
            }
            let (_, _, stderr) = isolated(&split(&format!("{command} {option} zzzz")));
            let Some(listed) = stderr
                .split("[possible values: ")
                .nth(1)
                .and_then(|rest| rest.split(']').next())
            else {
                continue;
            };
            let mut expected: Vec<&str> =
                listed.split(", ").filter(|value| *value != "pdf").collect();
            expected.sort_unstable();
            let case = CASE_CASES
                .iter()
                .find(|case| {
                    case.option == option
                        && (case.line == *command || case.line.starts_with(&format!("{command} ")))
                })
                .unwrap_or_else(|| panic!("no case case for {command} {option}"));
            let mut covered: Vec<&str> = case.values.split_whitespace().collect();
            covered.sort_unstable();
            assert_eq!(covered, expected, "{command} {option}");
        }
    }
}
