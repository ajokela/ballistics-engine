//! The browser terminal runs exactly the CLI commands its list says it runs.
//!
//! `terminal_commands::CLI_COMMANDS` names every subcommand of the installed `ballistics` CLI and
//! marks each as run by the browser terminal (under a `wasm-*` feature) or by the CLI only; the
//! CLI's own tests hold that list to its command enum. This guard holds the browser terminal to
//! the list. `src/wasm.rs` only compiles for wasm32, so it reads the source, as
//! `tests/wasm_help_drift.rs` does:
//!
//! - every browser command has a dispatch arm in `WasmBallistics::run_command`, gated on its
//!   feature, and a line in the help's command index under the same gate;
//! - no CLI-only command has a dispatch arm, so it reaches the fallthrough that answers it as a
//!   CLI command rather than an unknown word;
//! - every browser feature is checked on its own in CI and verified in the built module by
//!   `scripts/build-wasm.sh`.

use ballistics_engine::terminal_commands::{CommandAvailability, CLI_COMMANDS};

const SOURCE: &str = include_str!("../src/wasm.rs");
const BUILD_WASM: &str = include_str!("../scripts/build-wasm.sh");
const CI: &str = include_str!("../.github/workflows/ci.yml");

/// The body of `run_command`'s `match args[0] {`, up to the end of the function.
fn dispatch() -> &'static str {
    let start = SOURCE
        .find("pub fn run_command(")
        .expect("wasm.rs has run_command");
    let body = &SOURCE[start..];
    let matched = body
        .find("match args[0] {")
        .expect("run_command dispatches on args[0]");
    let end = body[matched..]
        .find("\n    fn ")
        .expect("another method follows run_command");
    &body[matched..matched + end]
}

/// `(cfg feature or None, command word)` for every `"word" =>` / `"word" | "alias" =>` arm of
/// the dispatch, with the feature of a `#[cfg(feature = "...")]` line directly above it.
fn dispatch_arms() -> Vec<(Option<String>, String)> {
    let mut arms = Vec::new();
    let mut gate: Option<String> = None;
    for line in dispatch().lines() {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("#[cfg(feature = \"") {
            gate = rest.split('"').next().map(str::to_string);
            continue;
        }
        if trimmed.starts_with('"') && trimmed.contains("=>") {
            let pattern = trimmed.split("=>").next().unwrap_or_default();
            for word in pattern.split('|') {
                arms.push((gate.clone(), word.trim().trim_matches('"').to_string()));
            }
        }
        gate = None;
    }
    arms
}

#[test]
fn every_browser_command_is_dispatched_under_its_feature() {
    let arms = dispatch_arms();
    for command in CLI_COMMANDS {
        let CommandAvailability::Browser { feature } = command.availability else {
            continue;
        };
        let arm = arms.iter().find(|(_, word)| word == command.name);
        assert_eq!(
            arm.map(|(gate, _)| gate.as_deref()),
            Some(feature),
            "`{}` must be dispatched in run_command{}",
            command.name,
            feature
                .map(|f| format!(" under #[cfg(feature = \"{f}\")]"))
                .unwrap_or_default()
        );
    }
}

#[test]
fn no_cli_only_command_is_dispatched() {
    let arms = dispatch_arms();
    for command in CLI_COMMANDS {
        if command.availability == CommandAvailability::CliOnly {
            assert!(
                !arms.iter().any(|(_, word)| word == command.name),
                "`{}` is listed as CLI-only but run_command dispatches it; mark it Browser",
                command.name
            );
        }
    }
    // The fallthrough answers a listed command from the list, and only an unlisted word as
    // unknown.
    let dispatch = dispatch();
    assert!(dispatch.contains("crate::terminal_commands::cli_command(other)"));
    assert!(dispatch.contains("not_in_browser_message(command)"));
    assert!(dispatch.contains("usage::unrecognized_subcommand(other)"));
}

#[test]
fn every_browser_command_is_in_the_help_index_under_its_feature() {
    for command in CLI_COMMANDS {
        let CommandAvailability::Browser {
            feature: Some(feature),
        } = command.availability
        else {
            continue;
        };
        let entry = format!(
            "#[cfg(feature = \"{feature}\")]\n        help.push_str(\n            r#\"\n  {} ",
            command.name
        );
        assert!(
            SOURCE.contains(&entry),
            "the help index has no `{}` line gated on {feature}",
            command.name
        );
    }
}

#[test]
fn every_browser_feature_is_checked_alone_and_verified_in_the_built_module() {
    let loop_line = CI
        .split("for f in ")
        .nth(1)
        .and_then(|rest| rest.split("; do").next())
        .expect("ci.yml checks each wasm feature in a loop");
    let mut features: Vec<&str> = CLI_COMMANDS
        .iter()
        .filter_map(|command| match command.availability {
            CommandAvailability::Browser { feature } => feature,
            CommandAvailability::CliOnly => None,
        })
        .collect();
    features.dedup();
    for feature in features {
        assert!(
            loop_line.split_whitespace().any(|word| word == feature),
            "ci.yml does not check {feature} on its own"
        );
        let header = BUILD_WASM
            .lines()
            .find_map(|line| {
                line.trim()
                    .strip_prefix(&format!("\"{feature}:"))
                    .map(|rest| rest.trim_end_matches('"').to_string())
            })
            .unwrap_or_else(|| panic!("scripts/build-wasm.sh does not verify {feature}"));
        assert!(
            SOURCE.contains(&format!("\n{header}\n")),
            "build-wasm.sh looks for {header:?}, which wasm.rs's help does not print"
        );
    }
}
