//! The CLI's words for a command line it refuses before running anything: an argument the
//! command does not take, an option given without its value or given twice (unless the command
//! takes it as a list, [`repeatable`]), a value outside an option's fixed set, or a required
//! argument left out.
//!
//! The CLI's parser (clap) writes these; the browser terminal parses its own argv and throws the
//! same words through these functions, so both surfaces refuse the same command line alike.
//! `tests/browser_terminal_parity.rs` holds them to the installed CLI's stderr and
//! `src/wasm_tests.rs` to the browser terminal's refusals, for every option the browser terminal
//! takes. Only the refusal's first line is reproduced: clap may follow it with a hint (the
//! option's possible values, a similarly named option, the usage line), which the browser
//! terminal leaves to its `help`.

/// The refusal of an argument the command does not take: an option it has no such flag for, or
/// a word where it takes none. `argument` is the argument as typed.
pub fn unexpected_argument(argument: &str) -> String {
    format!("unexpected argument '{argument}' found")
}

/// The refusal of a word where the command takes a subcommand and has none by that name, as
/// `reticle bogus` and `reticle generate bogus` are refused.
pub fn unrecognized_subcommand(word: &str) -> String {
    format!("unrecognized subcommand '{word}'")
}

/// The refusal of `option` (as typed: a short flag, a long flag or an alias) given without its
/// value, under `command` (the subcommand's words, e.g. `trajectory` or `reticle generate tree`).
/// Like the CLI, it names the option's long flag and value placeholder: `-v` under `trajectory`
/// is refused as `a value is required for '--velocity <VELOCITY>' but none was supplied`.
pub fn value_required(command: &str, option: &str) -> String {
    let long = long_flag(command, option);
    format!(
        "a value is required for '{long} <{}>' but none was supplied",
        placeholder(command, long)
    )
}

/// The refusal of a value-taking `option` given a second time where the command takes it once.
pub fn used_multiple_times(command: &str, option: &str) -> String {
    let long = long_flag(command, option);
    format!(
        "the argument '{long} <{}>' cannot be used multiple times",
        placeholder(command, long)
    )
}

/// The refusal of a flag that takes no value (`--full`) given a second time.
pub fn flag_used_multiple_times(command: &str, option: &str) -> String {
    format!(
        "the argument '{}' cannot be used multiple times",
        long_flag(command, option)
    )
}

/// Whether `command` takes `option` (as typed) more than once, each time adding to a list, as the
/// CLI takes `--load`, `--miss` or `--bc-segment`. The CLI refuses every other option given
/// twice. `trajectory --dsf-point` is the browser terminal's own list, so it repeats too.
pub fn repeatable(command: &str, option: &str) -> bool {
    matches!(
        (command, long_flag(command, option)),
        (
            "trajectory",
            "--bc-segment" | "--wind-segment" | "--wind-layer" | "--dsf-point"
        ) | ("true-velocity", "--observed")
            | ("true-wind", "--miss")
            | ("bc-convert", "--bc-segment")
            | ("reticle generate bdc", "--drop")
            | ("compare", "--load")
    )
}

/// The refusal of a command line that leaves out arguments the command requires, as the CLI
/// lists them: each missing argument's long flag and value placeholder on a line of its own, in
/// the order given (the CLI's: `missing` holds the options as typed or as long flags). A group
/// of which one argument is required (`zero`'s `--target-distance` or `--from-angle`) is listed
/// whole when none of it is given. This is the one refusal reproduced past its first line, since
/// the first line alone names nothing.
pub fn required_arguments_missing(command: &str, missing: &[&str]) -> String {
    let mut message = String::from("the following required arguments were not provided:");
    for option in missing {
        let long = long_flag(command, option);
        message.push_str(&format!("\n  {long} <{}>", placeholder(command, long)));
    }
    message
}

/// The refusal of `value` for `option` where the option takes one of a fixed set, as
/// `--units bogus` is refused.
pub fn invalid_value(command: &str, option: &str, value: &str) -> String {
    let long = long_flag(command, option);
    format!(
        "invalid value '{value}' for '{long} <{}>'",
        placeholder(command, long)
    )
}

/// The long flag the CLI names for `option`: a short flag or an alias resolves to its long
/// flag; a long flag is itself.
pub fn long_flag<'a>(command: &str, option: &'a str) -> &'a str {
    match option {
        "-a" => "--angle",
        "-b" if command == "recoil" => "--bullet-weight",
        "-b" => "--bc",
        "-c" => "--charge-weight",
        "-d" => "--diameter",
        "-f" => "--firearm-weight",
        "-l" => "--length",
        "-m" => "--mass",
        "-n" => "--num-sims",
        "-o" => "--output",
        "-t" => "--twist-rate",
        "-u" => "--units",
        "-v" => "--velocity",
        "-w" => "--weight",
        "--cant-angle" => "--cant",
        "--muzzle-height" => "--bore-height",
        "--wind-dir-std" => "--wind-direction-std",
        other => other,
    }
}

/// The value placeholder the CLI prints for `long`: the flag's name in capitals with `_` for
/// `-` (`--max-range` is `<MAX_RANGE>`), unless the option names its value.
fn placeholder(command: &str, long: &str) -> String {
    let named = match (command, long) {
        ("monte-carlo", "--shot-direction") => Some("DEG"),
        ("trajectory", "--profile") => Some("FILE"),
        (_, "--profile" | "--profile-row" | "--saved-profile" | "--site" | "--zero-set") => {
            Some("NAME")
        }
        (_, "--location" | "--drag-table" | "--bc-table" | "--output-file" | "--reticle-json") => {
            Some("FILE")
        }
        (_, "--bc-table-dir") => Some("DIR"),
        (_, "--wind-segment") => Some("SPEED:ANGLE:DIST[:VERTICAL]"),
        (_, "--wind-layer") => Some("SPEED:ANGLE:HEIGHT"),
        (_, "--bc-segment") => Some("VMIN:VMAX:BC"),
        (_, "--zero-poi-up" | "--zero-poi-right" | "--sight-offset") => Some("OFFSET"),
        (_, "--cd-scale" | "--elevation-cf" | "--windage-cf") => Some("FACTOR"),
        (_, "--cant" | "--from-angle") => Some("DEGREES"),
        (_, "--powder-temp-curve") => Some("TEMP:VEL,..."),
        (_, "--font-preset") => Some("SIZE"),
        (_, "--target-size") => Some("WxH|circle:D"),
        (_, "--observed") => Some("RANGE:DROP"),
        (_, "--observation-sigma" | "--prediction-sigma") => Some("SIGMA"),
        (_, "--mv-prior" | "--bc-prior") => Some("MEAN:SIGMA"),
        (_, "--predict-range") => Some("RANGE"),
        (_, "--chrono-distance") => Some("DISTANCE"),
        (_, "--miss") => Some("RANGE:RIGHT[:SIGMA]"),
        (_, "--called-wind") => Some("SPEED"),
        (_, "--sweep") => Some("START:END:STEP"),
        (_, "--load") => Some("SPEC"),
        (_, "--drop-mil" | "--wind-mil") => Some("MIL"),
        (_, "--drop") => Some("RANGE:DROP_MIL"),
        _ => None,
    };
    match named {
        Some(name) => name.to_string(),
        None => long
            .trim_start_matches('-')
            .replace('-', "_")
            .to_ascii_uppercase(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_short_flag_is_named_by_its_long_flag_and_placeholder() {
        assert_eq!(
            value_required("trajectory", "-v"),
            "a value is required for '--velocity <VELOCITY>' but none was supplied"
        );
        assert_eq!(
            value_required("recoil", "-b"),
            "a value is required for '--bullet-weight <BULLET_WEIGHT>' but none was supplied"
        );
        assert_eq!(
            value_required("trajectory", "--cant-angle"),
            "a value is required for '--cant <DEGREES>' but none was supplied"
        );
        assert_eq!(
            invalid_value("trajectory", "-u", "bogus"),
            "invalid value 'bogus' for '--units <UNITS>'"
        );
        assert_eq!(
            unexpected_argument("--bogus"),
            "unexpected argument '--bogus' found"
        );
        assert_eq!(
            required_arguments_missing("true-wind", &["-m", "--miss"]),
            "the following required arguments were not provided:\n  --mass <MASS>\n  \
             --miss <RANGE:RIGHT[:SIGMA]>"
        );
    }
}
