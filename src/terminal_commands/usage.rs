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
/// whole when none of it is given. A flag that takes no value, required because another flag
/// needs it (`monte-carlo --target-size` needs `--wez`), is listed bare, as the CLI lists it.
/// This is the one refusal reproduced past its first line, since the first line alone names
/// nothing.
pub fn required_arguments_missing(command: &str, missing: &[&str]) -> String {
    let mut message = String::from("the following required arguments were not provided:");
    for option in missing {
        let long = long_flag(command, option);
        if takes_no_value(command, long) {
            message.push_str(&format!("\n  {long}"));
        } else {
            message.push_str(&format!("\n  {long} <{}>", placeholder(command, long)));
        }
    }
    message
}

/// Whether `long` is a flag of `command` that takes no value and that another flag can require,
/// so a refusal lists it without a placeholder.
fn takes_no_value(command: &str, long: &str) -> bool {
    matches!((command, long), ("monte-carlo", "--wez" | "--adaptive"))
}

/// The refusal of `value` for `option` that the option's own parser turned down for `reason`,
/// as the CLI words it: `invalid value 'abc' for '--angle <ANGLE>': invalid float literal`.
pub fn invalid_value_because(command: &str, option: &str, value: &str, reason: &str) -> String {
    format!("{}: {reason}", invalid_value(command, option, value))
}

/// `raw` as a number within `min..=max`, or the CLI's refusal of it: the CLI's bounded number
/// options (`monte-carlo -v`, `--auto-zero`, `-b`, `-m`, `-d`, `--wind-vertical`) name the
/// option by its argument id (`velocity`, `auto_zero`) and put the reason where the value goes:
/// `invalid value '7000 is not in range 0.000000..=6000.000000' for 'velocity'`.
pub fn bounded_number(id: &str, raw: &str, min: f64, max: f64) -> Result<f64, String> {
    let value: f64 = raw
        .parse()
        .map_err(|_| format!("invalid value ''{raw}' is not a valid number' for '{id}'"))?;
    if !value.is_finite() || value < min || value > max {
        return Err(format!(
            "invalid value '{value} is not in range {min:.6}..={max:.6}' for '{id}'"
        ));
    }
    Ok(value)
}

/// Whether the CLI's parser reads `word`, typed where an option expects a number, as a negative
/// number (a value) rather than as a flag: a `-` then digits, at most one `.` after the first
/// digit, and at most one `e` exponent with digits after it (`-5`, `-0.5`, `-1e3`; not `-inf`,
/// `-.5` or `-1e`). A word it does not read so is a flag: the option is left without its value
/// when the command takes that flag, and the word is one the command does not take when not.
pub fn is_negative_number(word: &str) -> bool {
    let Some(digits) = word.strip_prefix('-') else {
        return false;
    };
    let mut seen_dot = false;
    let mut exponent_at = None;
    for (i, byte) in digits.bytes().enumerate() {
        match byte {
            b'0'..=b'9' => {}
            b'.' if !seen_dot && exponent_at.is_none() && i > 0 => seen_dot = true,
            b'e' if exponent_at.is_none() && i > 0 => exponent_at = Some(i),
            _ => return false,
        }
    }
    !digits.is_empty() && exponent_at != Some(digits.len() - 1)
}

/// The refusal of two options that cannot be given together, `first` the one typed first, as
/// the CLI words it: `the argument '--adaptive' cannot be used with '--wez'`.
pub fn cannot_be_used_with(first: &str, second: &str) -> String {
    format!("the argument '{first}' cannot be used with '{second}'")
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
            required_arguments_missing("monte-carlo", &["-d", "--wez"]),
            "the following required arguments were not provided:\n  --diameter <DIAMETER>\n  \
             --wez"
        );
        assert_eq!(
            invalid_value_because("monte-carlo", "-a", "abc", "invalid float literal"),
            "invalid value 'abc' for '--angle <ANGLE>': invalid float literal"
        );
        assert_eq!(
            bounded_number("velocity", "7000", 0.0, 6000.0),
            Err(
                "invalid value '7000 is not in range 0.000000..=6000.000000' for 'velocity'".into()
            )
        );
        assert_eq!(
            bounded_number("velocity", "abc", 0.0, 6000.0),
            Err("invalid value ''abc' is not a valid number' for 'velocity'".into())
        );
        assert_eq!(bounded_number("bc", "0.5", 0.001, 2.0), Ok(0.5));
        for word in ["-5", "-0.5", "-1e3", "-10"] {
            assert!(is_negative_number(word), "{word}");
        }
        for word in ["-inf", "-.5", "-1e", "-x", "5", "-", "-1.2.3", "--5"] {
            assert!(!is_negative_number(word), "{word}");
        }
        assert_eq!(
            required_arguments_missing("true-wind", &["-m", "--miss"]),
            "the following required arguments were not provided:\n  --mass <MASS>\n  \
             --miss <RANGE:RIGHT[:SIGMA]>"
        );
    }
}
