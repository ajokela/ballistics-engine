// Command lines the native CLI and the browser terminal both run, with the native CLI's output.
//
// Included by tests/browser_terminal_parity.rs, which runs each command line through the native
// binary and holds its stdout and stderr to these goldens, and by src/wasm_tests.rs, which runs
// the same command line through the browser terminal (`WasmBallistics::run_command`) and holds
// it to the same goldens. Both passing means the two surfaces print the same bytes for the same
// flags: JSON and CSV are the native stdout exactly; a table is the native stdout with the
// lines the CLI writes to stderr where its terminal shows them (`stderr_first`: ahead of the
// card, else after it). A refusal is the native message, which the CLI prints after its
// `Error: ` (or `error: `) and the browser terminal throws, except where `browser_message`
// records a deliberate difference. One allowance, `matches_golden`: a `monte-carlo` run's JSON
// holds each number to a part in 10^12 rather than to its last bit.
//
// The goldens are the native CLI's output, captured from the binary. The first nine cases reuse
// tests/golden/'s card pins (tests/card_golden_cli.rs). To re-capture one after an intended
// change, run its command line through the native binary and say so in the commit message.
// Command lines are split on whitespace, with "double quotes" around a value holding spaces,
// as the browser terminal splits them.

/// How far apart a number in a `monte-carlo` run's JSON may land from its golden: a part in
/// 10^12 of the number, or 10^-12 for a number under 1. Such a run prints every bit of statistics
/// over its shots, each flown through `sin`, `cos`, `exp` and `powf`, and the libm a wasm32 build
/// links (as Linux's does) rounds some of those a last bit apart from the macOS libm the goldens
/// were captured on: the browser printed `std_impact_velocity` 43.34418446485039 where the
/// golden says 43.3441844648504. Every byte between the numbers is still held exactly, and the
/// summary box and `-o statistics`, which round, are held byte for byte.
pub const MONTE_CARLO_JSON_TOLERANCE: f64 = 1e-12;

/// `Ok` when `actual` is the golden `expected` for `command`: byte for byte, except that a
/// `monte-carlo` run's JSON (`-o json` or `-o full`) holds each number to
/// [`MONTE_CARLO_JSON_TOLERANCE`]. `Err` says where they part.
pub fn matches_golden(command: &str, expected: &str, actual: &str) -> Result<(), String> {
    if actual == expected {
        return Ok(());
    }
    let parted = || format!("expected:\n{expected}\nactual:\n{actual}");
    let monte_carlo_json = command.split_whitespace().any(|word| word == "monte-carlo")
        && (command.contains("-o json") || command.contains("-o full"));
    if !monte_carlo_json {
        return Err(parted());
    }
    let (expected_text, expected_numbers) = json_numbers(expected);
    let (actual_text, actual_numbers) = json_numbers(actual);
    if expected_text != actual_text || expected_numbers.len() != actual_numbers.len() {
        return Err(parted());
    }
    for (want, got) in expected_numbers.iter().zip(&actual_numbers) {
        let (Ok(want_value), Ok(got_value)) = (want.parse::<f64>(), got.parse::<f64>()) else {
            return Err(format!("{want} or {got} is no number\n{}", parted()));
        };
        let scale = want_value.abs().max(got_value.abs()).max(1.0);
        if (want_value - got_value).abs() > MONTE_CARLO_JSON_TOLERANCE * scale {
            return Err(format!("{got} is not {want}\n{}", parted()));
        }
    }
    Ok(())
}

/// `json` with each number outside a string replaced by `#`, and the numbers in order.
fn json_numbers(json: &str) -> (String, Vec<&str>) {
    let mut text = String::new();
    let mut numbers = Vec::new();
    let mut in_string = false;
    let mut escaped = false;
    let mut chars = json.char_indices().peekable();
    while let Some((at, c)) = chars.next() {
        if in_string {
            text.push(c);
            match (escaped, c) {
                (true, _) => escaped = false,
                (false, '\\') => escaped = true,
                (false, '"') => in_string = false,
                _ => {}
            }
        } else if c == '-' || c.is_ascii_digit() {
            let mut end = at + c.len_utf8();
            while let Some(&(next_at, next)) = chars.peek() {
                if !(next.is_ascii_digit() || matches!(next, '.' | 'e' | 'E' | '+' | '-')) {
                    break;
                }
                end = next_at + next.len_utf8();
                chars.next();
            }
            numbers.push(&json[at..end]);
            text.push('#');
        } else {
            in_string = c == '"';
            text.push(c);
        }
    }
    (text, numbers)
}

/// One command line and the native CLI's output for it.
pub struct ParityCase {
    /// A name for failure messages.
    pub name: &'static str,
    /// The command line, without the program name.
    pub command: &'static str,
    /// The native CLI's stdout.
    pub stdout: &'static str,
    /// The native CLI's stderr ("" for none).
    pub stderr: &'static str,
    /// Whether the CLI writes its stderr before the card (else after it).
    pub stderr_first: bool,
}

/// A drag table both terminals fly: the CLI reads it from a file (`--drag-table <FILE>`), the
/// browser terminal has it loaded (`loadDragTable`).
pub const DRAG_TABLE_CSV: &str =
    "mach,cd\n0.0,0.5\n0.5,0.5\n1.0,0.5\n1.5,0.5\n2.0,0.5\n3.0,0.5\n";

/// `monte-carlo` flying [`DRAG_TABLE_CSV`], with every line the CLI writes to stderr before the
/// box, in its order: the sight height it cannot use, the `--cd-scale` range warning, and the
/// inert `--bc-reference`. `command` leaves out `--drag-table <FILE>`, which the CLI's half
/// adds.
pub const DRAG_TABLE_CASE: ParityCase = ParityCase {
    name: "monte_carlo_drag_table_notes_table",
    command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --seed 1 --cd-scale 3 --bc-reference army-standard-metro --sight-height 3",
    stdout: include_str!("monte_carlo_drag_table_notes_table.txt"),
    stderr: include_str!("monte_carlo_drag_table_notes_table.stderr.txt"),
    stderr_first: true,
};

/// One command line both surfaces refuse, and the refusal's words.
pub struct RefusalCase {
    /// The command line, without the program name.
    pub command: &'static str,
    /// The refusal, without the CLI's `Error: ` prefix.
    pub message: &'static str,
    /// The browser terminal's words, where they deliberately differ from the CLI's: the browser
    /// refuses `--profile` and `--zero-set` (a saved profile is a file on disk), so its refusals
    /// never point at them. `None`: the same words.
    pub browser_message: Option<&'static str>,
}

/// Every command line both surfaces print.
pub const PARITY_CASES: &[ParityCase] = &[
    ParityCase {
        name: "monte_carlo_wez_g7_table",
        command: "monte-carlo -v 2700 -b 0.243 -m 168 -d 0.308 --drag-model g7 -n 40 -a 0.1 --wez --target-size 18x30 --wez-start 200 --wez-end 400 --wez-step 100",
        stdout: include_str!("monte_carlo_wez_g7_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_wez_sight_height_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 40 -a 0.1 --wez --target-size 18x30 --wez-start 200 --wez-end 400 --wez-step 100 --sight-height 6",
        stdout: include_str!("monte_carlo_wez_sight_height_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_wez_metric_sight_height_full",
        command: "--units metric monte-carlo -v 823 -b 0.475 -m 10.9 -d 7.82 -n 40 -a 0.1 --wez --target-size 45x75 --wez-start 200 --wez-end 400 --wez-step 100 --sight-height 150 -o full",
        stdout: include_str!("monte_carlo_wez_metric_sight_height_full.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_wez_auto_zero_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 40 --wez --target-size 18x30 --wez-start 200 --wez-end 400 --wez-step 100 --auto-zero 300",
        stdout: include_str!("monte_carlo_wez_auto_zero_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_seeded_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42",
        stdout: include_str!("monte_carlo_seeded_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_seeded_json",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42 -o json",
        stdout: include_str!("monte_carlo_seeded_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_seeded_statistics",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42 -o statistics",
        stdout: include_str!("monte_carlo_seeded_statistics.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_auto_zero_target_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42 --auto-zero 300 --target-distance 300",
        stdout: include_str!("monte_carlo_auto_zero_target_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_auto_zero_target_json",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42 --auto-zero 300 --target-distance 300 -o json",
        stdout: include_str!("monte_carlo_auto_zero_target_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_small_run_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 40 --seed 7",
        stdout: include_str!("monte_carlo_small_run_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_shortfall_note_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42 --target-distance 600",
        stdout: include_str!("monte_carlo_shortfall_note_table.txt"),
        stderr: include_str!("monte_carlo_shortfall_note_table.stderr.txt"),
        stderr_first: true,
    },
    ParityCase {
        name: "monte_carlo_sight_height_note_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --seed 1 --sight-height 3",
        stdout: include_str!("monte_carlo_sight_height_note_table.txt"),
        stderr: include_str!("monte_carlo_sight_height_note_table.stderr.txt"),
        stderr_first: true,
    },
    ParityCase {
        name: "monte_carlo_metric_wind_table",
        command: "--units metric monte-carlo -v 823 -b 0.475 -m 10.9 -d 7.82 -n 60 --seed 9 --wind-speed 4 --wind-direction 3oc --wind-direction-std 10 --cant 1 --sight-offset 5 --target-distance 300 --auto-zero 300 --target-radius 0.2 --confidence 90 --drag-model g7 --humidity 80",
        stdout: include_str!("monte_carlo_metric_wind_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_compass_json",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50 --seed 3 --wind-speed 10 --wind-direction 45 --wind-ref compass --shot-direction 90 --wind-vertical 2 --bc-reference army-standard-metro --target-distance 300 -o json",
        stdout: include_str!("monte_carlo_compass_json.txt"),
        stderr: include_str!("monte_carlo_compass_json.stderr.txt"),
        stderr_first: true,
    },
    ParityCase {
        name: "monte_carlo_adaptive_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --adaptive --seed 5 --auto-zero 300 --target-distance 300 --target-ci-half-width 0.05 --min-samples 100 --max-samples 1000 --mc-batch-size 100",
        stdout: include_str!("monte_carlo_adaptive_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "monte_carlo_adaptive_json",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --adaptive --seed 5 --target-distance 300 --target-ci-half-width 0.08 --min-samples 100 --max-samples 1000 --mc-batch-size 100 --confidence 99 -o json",
        stdout: include_str!("monte_carlo_adaptive_json.txt"),
        stderr: include_str!("monte_carlo_adaptive_json.stderr.txt"),
        stderr_first: true,
    },
    ParityCase {
        name: "monte_carlo_wez_seed_note_table",
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --target-size 18x30 -n 20 --wez-start 200 --wez-end 300 --seed 3 --confidence 90",
        stdout: include_str!("monte_carlo_wez_seed_note_table.txt"),
        stderr: include_str!("monte_carlo_wez_seed_note_table.stderr.txt"),
        stderr_first: true,
    },
    ParityCase {
        name: "come_ups_table",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --start 100 --end 300 --step 100",
        stdout: include_str!("../come_ups_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_csv",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --start 100 --end 300 --step 100 -o csv",
        stdout: include_str!("../come_ups_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_json",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --start 100 --end 300 --step 100 -o json",
        stdout: include_str!("../come_ups_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_table",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 300 --step 100",
        stdout: include_str!("../range_table_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_csv",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 300 --step 100 -o csv",
        stdout: include_str!("../range_table_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_json",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 300 --step 100 -o json",
        stdout: include_str!("../range_table_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_table",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --end 300 --step 100",
        stdout: include_str!("../compare_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_csv",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --end 300 --step 100 -o csv",
        stdout: include_str!("../compare_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_json",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --end 300 --step 100 -o json",
        stdout: include_str!("../compare_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_table",
        command: "stability -m 168 -d 0.308 -l 1.215 -t 10",
        stdout: include_str!("stability_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_json",
        command: "stability -m 77 -d 0.224 -l 0.995 -t 9 -v 2750 -o json",
        stdout: include_str!("stability_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_metric_csv",
        command: "--units metric stability -m 10.9 -d 7.82 -l 31 -t 254 -o csv",
        stdout: include_str!("stability_metric_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_qnh_json",
        command: "stability -m 230 -d 0.308 -l 1.7 -t 12 --pressure 30.2 --pressure-type qnh --altitude 7000 -o json",
        stdout: include_str!("stability_qnh_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_cold_table",
        command: "--units metric stability -m 15 -d 8.59 -l 40 -t 250 --temperature=-20 --pressure 900 --altitude 1000",
        stdout: include_str!("stability_cold_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    // 0.54.0: a plastic tip (Courtney & Miller) moves Sg from 1.73 to 2.05 and is named.
    ParityCase {
        name: "stability_plastic_tip_table",
        command: "stability -m 178 -d 0.308 -l 1.40 --plastic-tip-length 0.12 -t 10 -v 2650",
        stdout: include_str!("stability_plastic_tip_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_plastic_tip_json",
        command: "stability -m 178 -d 0.308 -l 1.40 --plastic-tip-length 0.12 -t 10 -v 2650 -o json",
        stdout: include_str!("stability_plastic_tip_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_metric_plastic_tip_csv",
        command: "--units metric stability -m 11.53 -d 7.82 -l 35.56 --plastic-tip-length 3.05 -t 254 -v 808 -o csv",
        stdout: include_str!("stability_metric_plastic_tip_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    // 0.54.0: below 1120 ft/s the Miller velocity factor holds its 1120 ft/s value (Sg 2.05;
    // 1.97 through 0.53.0).
    ParityCase {
        name: "stability_subsonic_json",
        command: "stability -m 220 -d 0.308 -l 1.5 -t 8 -v 1000 -o json",
        stdout: include_str!("stability_subsonic_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_metric_table",
        command: "--units metric come-ups -v 823 -m 10.9 -d 7.82 -b 0.475 --zero-distance 100 --end 800 --step 100",
        stdout: include_str!("come_ups_metric_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_metric_json",
        command: "--units metric come-ups -v 823 -m 10.9 -d 7.82 -b 0.475 --zero-distance 100 --end 800 --step 100 -o json",
        stdout: include_str!("come_ups_metric_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_pdf_is_the_table",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 200 --end 600 --step 100 -o pdf",
        stdout: include_str!("come_ups_pdf_is_the_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_moa_g7_table",
        command: "come-ups -v 2650 -m 175 -d 0.308 -b 0.243 --drag-model g7 --zero-distance 200 --end 1000 --step 100 --adjustment-unit moa",
        stdout: include_str!("come_ups_moa_g7_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_clicks_csv",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 600 --step 100 --adjustment-unit clicks --elevation-click-value 0.25moa -o csv",
        stdout: include_str!("come_ups_clicks_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_air_json",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 500 --step 100 --temperature=-10 --pressure 25.5 --humidity 90 --altitude 5000 -o json",
        stdout: include_str!("come_ups_air_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_offsets_table",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 600 --step 100 --elevation-cf 0.95 --zero-poi-up 0.5 --sight-height 1.8 --sight-offset 0.4 --wind-speed 10 --wind-direction 3oc",
        stdout: include_str!("come_ups_offsets_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_windage_click_warning_table",
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 300 --step 100 --windage-click-value 0.1mil",
        stdout: include_str!("come_ups_windage_click_warning_table.txt"),
        stderr: include_str!("come_ups_windage_click_warning_table.stderr.txt"),
        stderr_first: true,
    },
    ParityCase {
        name: "come_ups_truncated_table",
        command: "come-ups -v 1050 -m 40 -d 0.224 -b 0.13 --zero-distance 50",
        stdout: include_str!("come_ups_truncated_table.txt"),
        stderr: include_str!("come_ups_truncated_table.stderr.txt"),
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_truncated_json",
        command: "come-ups -v 1050 -m 40 -d 0.224 -b 0.13 --zero-distance 50 -o json",
        stdout: include_str!("come_ups_truncated_json.txt"),
        stderr: include_str!("come_ups_truncated_json.stderr.txt"),
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_metric_csv",
        command: "--units metric range-table -v 823 -m 10.9 -d 7.82 -b 0.475 --zero-distance 100 --end 800 --step 100 -o csv",
        stdout: include_str!("range_table_metric_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_qnh_json",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 600 --step 100 --wind-direction 10:30 --pressure 29.92 --pressure-type qnh --altitude 8000 -o json",
        stdout: include_str!("range_table_qnh_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_units_table",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 600 --step 100 --adjustment-unit moa --windage-unit iphy",
        stdout: include_str!("range_table_units_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_clicks_table",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 600 --step 100 --adjustment-unit clicks --elevation-click-value 0.25moa --windage-click-value 0.1mil",
        stdout: include_str!("range_table_clicks_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_cf_offsets_csv",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 600 --step 100 --elevation-cf 1.05 --windage-cf 0.97 --zero-poi-right 0.5 --sight-offset 1.2 -o csv",
        stdout: include_str!("range_table_cf_offsets_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_truncated_table",
        command: "range-table -v 1050 -m 40 -d 0.224 -b 0.13 --zero-distance 50",
        stdout: include_str!("range_table_truncated_table.txt"),
        stderr: include_str!("range_table_truncated_table.stderr.txt"),
        stderr_first: false,
    },
    ParityCase {
        name: "compare_metric_json",
        command: "--units metric compare --load a:g7:0.243:11.3:808 --load b:g1:0.475:10.9:823:7.82 --zero-distance 100 --end 600 -o json",
        stdout: include_str!("compare_metric_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_three_table",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --load \"55gr FMJ:g1:0.255:55:3240:0.224\" --zero-distance 100 --end 800",
        stdout: include_str!("compare_three_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_windage_unit_table",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --end 600 --adjustment-unit moa --windage-unit mil",
        stdout: include_str!("compare_windage_unit_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_clicks_csv",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --end 600 --adjustment-unit clicks --elevation-click-value 0.25moa -o csv",
        stdout: include_str!("compare_clicks_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_air_json",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --end 600 --temperature 20 --pressure 29.5 --pressure-type qnh --altitude 3000 --humidity 80 -o json",
        stdout: include_str!("compare_air_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_truncated_table",
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"22lr:g1:0.13:40:1050:0.224\" --zero-distance 50 --end 1200",
        stdout: include_str!("compare_truncated_table.txt"),
        stderr: include_str!("compare_truncated_table.stderr.txt"),
        stderr_first: false,
    },
    ParityCase {
        name: "come_ups_negative_tokens_json",
        command: "--units metric come-ups -v 823 -m 10.9 -d 7.82 -b 0.475 --zero-distance 100 --end 500 --step 100 --temperature -15 --altitude -200 --zero-poi-up -1.5 --wind-speed 4 --wind-direction -45 -o json",
        stdout: include_str!("come_ups_negative_tokens_json.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "range_table_negative_tokens_csv",
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 500 --step 100 --temperature -20 --sight-offset -0.5 --zero-poi-right -0.3 -o csv",
        stdout: include_str!("range_table_negative_tokens_csv.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "compare_metric_default_sight_table",
        command: "--units metric compare --load a:g7:0.243:11.3:808 --load b:g1:0.475:10.9:823:7.82 --zero-distance 100 --end 600",
        stdout: include_str!("compare_metric_default_sight_table.txt"),
        stderr: "",
        stderr_first: false,
    },
    ParityCase {
        name: "stability_negative_temperature_json",
        command: "stability -m 168 -d 0.308 -l 1.215 -t 10 --temperature -25 --altitude -100 -o json",
        stdout: include_str!("stability_negative_temperature_json.txt"),
        stderr: "",
        stderr_first: false,
    },
];

/// Every command line both surfaces refuse.
pub const REFUSAL_CASES: &[RefusalCase] = &[
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-wind-shear --wind-shear-model ekman_spiral",
        message: "--wind-shear-model ekman_spiral needs --latitude: the Ekman layer's depth, its geostrophic wind and which way it turns all follow from the Coriolis parameter f = 2 Omega sin(latitude)",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-wind-shear --wind-shear-model Ekman --latitude -4",
        message: "--latitude: wind shear model ekman_spiral needs a latitude at least 5 degrees from the equator, not -4 degrees: near the equator the Coriolis force vanishes and the geostrophic balance the Ekman layer rests on does not hold",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-wind-shear --wind-shear-model Custom",
        message: "--wind-shear-model custom_layers needs at least one --wind-layer SPEED:ANGLE:HEIGHT: the layers are the wind",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --wind-shear-model custom_layers --wind-layer 10:90:0",
        message: "--wind-layer is flown only by --enable-wind-shear --wind-shear-model custom_layers; add them, or leave the layers out",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:0 --wind-direction 90",
        message: "--wind-layer is the wind: give the layers, or --wind-speed, --wind-direction, --wind-vertical and --wind-segment, not both",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:30 --wind-layer 4:3oc:30",
        message: "--wind-layer 10:90:30 and --wind-layer 4:3oc:30 are at one height: each height can carry one layer",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90",
        message: "invalid wind layer '10:90': expected SPEED:ANGLE:HEIGHT (three colon-separated values: the speed, the direction it blows from, and the height above the ground)",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 400 --wind-ref compass --shot-direction 0 --wind-speed 10 --wind-direction 3oc",
        message: "clock positions are shooter-relative by definition; use degrees with --wind-ref compass",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 400 --wind-ref compass --shot-direction 0 --wind-segment 10:3oc:400",
        message: "clock positions are shooter-relative by definition; use degrees with --wind-ref compass",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 400 --wind-ref compass --wind-speed 10 --wind-direction 90",
        message: "--wind-ref compass requires --shot-direction (earth-fixed wind bearings are re-referenced against the shot azimuth; omitting it would silently treat bearings as shooter-relative)",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 400 --wind-ref compass --wind-segment 10:90:400",
        message: "--wind-ref compass requires --shot-direction (earth-fixed wind bearings are re-referenced against the shot azimuth; omitting it would silently treat bearings as shooter-relative)",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wind-ref compass",
        message: "--wind-ref compass requires --shot-direction (earth-fixed wind bearings are re-referenced against the shot azimuth; omitting it would silently treat bearings as shooter-relative)",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wind-direction 3oc --wind-ref compass --shot-direction 0",
        message: "clock positions are shooter-relative by definition; use degrees with --wind-ref compass",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --adaptive --min-samples 500 --max-samples 100",
        message: "--max-samples (100) must be at least --min-samples (500)",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --adaptive --min-samples 100 --max-samples 100 --mc-batch-size 100 -o statistics",
        message: "--output statistics is not supported with --adaptive (the adaptive driver retains no per-trial data to tabulate); use --output summary or --output full/json instead",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 0",
        message: "No successful simulations",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --cd-scale 1.1",
        message: "--cd-scale requires --drag-table",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --sight-height nan",
        message: "--sight-height must be a finite number",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --auto-zero 5000",
        message: "--auto-zero 5000: Cannot find zero angle: trajectory cannot reach target distance at any angle",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wez",
        message: "--target-size is required with --wez (e.g. --target-size 18x30)",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wez --target-size 18x30 --wez-start 400 --wez-end 200",
        message: "--wez-end must be finite and >= --wez-start",
        browser_message: None,
    },
    RefusalCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wez --target-size 12",
        message: "--target-size: '12' is a single number, which is ambiguous: give circle:DIAMETER or WIDTHxHEIGHT (before 0.52.0, --target-size 12 meant a circle of radius 12, which is circle:24)",
        browser_message: None,
    },
    RefusalCase {
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --pressure=-1",
        message: "--pressure -1 inHg is at or below zero",
        browser_message: None,
    },
    RefusalCase {
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --humidity 100 --temperature 212",
        message: "--humidity = 100 at 212 °F and 29.92 inHg: no such air exists: at this temperature and pressure the humidity needs a water-vapour mole fraction of 1 or more (more vapour pressure than the total), or the air is humid above water's critical point, or too hot or too dense to have a density",
        browser_message: None,
    },
    RefusalCase {
        command: "--units metric come-ups -v 823 -m 10.9 -d 7.82 -b 0.475 --zero-distance 100 --temperature=-300",
        message: "--temperature -300 C is at or below absolute zero (-273.15 C)",
        browser_message: None,
    },
    RefusalCase {
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --elevation-cf 1.6",
        message: "--elevation-cf must be a tracking correction factor strictly between 0.5 and 1.5 (got 1.6); derive it from a tall-target test with `ballistics tall-target`",
        browser_message: None,
    },
    RefusalCase {
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --adjustment-unit clicks",
        message: "--adjustment-unit clicks requires a turret elevation graduation: pass --elevation-click-value <SIZE><UNIT> (e.g. 0.25moa or 0.1mil), or save one on the profile with `profile save --elevation-click`",
        browser_message: Some("--adjustment-unit clicks requires a turret elevation graduation: pass --elevation-click-value <SIZE><UNIT> (e.g. 0.25moa or 0.1mil)"),
    },
    RefusalCase {
        command: "come-ups -v 2700 -b 0.5 -m 168 --zero-distance 100",
        message: "--diameter is required (or use --profile)",
        browser_message: Some("--diameter is required"),
    },
    RefusalCase {
        command: "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --zero-set cold",
        message: "--zero-set 'cold' requires a profile to look the set up in (pass the command's profile flag)",
        browser_message: Some("--zero-set picks a zero set out of a saved profile, which the browser terminal cannot read: saved profiles and their zero sets are in the installed `ballistics` CLI"),
    },
    RefusalCase {
        command: "range-table -v 2700 -b 0.5 -d 0.308 --zero-distance 100",
        message: "--mass is required (or use --profile)",
        browser_message: Some("--mass is required"),
    },
    RefusalCase {
        command: "come-ups -v 1050 -m 40 -d 0.224 -b 0.13 --zero-distance 50 --start 2000 --end 2100",
        message: "no trajectory sample at 2000 yd: this load's solved flight reaches only 1014 yd",
        browser_message: None,
    },
    RefusalCase {
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --windage-unit clicks",
        message: "--windage-unit clicks requires --adjustment-unit clicks (turret click output needs the resolved elevation graduation)",
        browser_message: None,
    },
    RefusalCase {
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --windage-cf 0.2",
        message: "--windage-cf must be a tracking correction factor strictly between 0.5 and 1.5 (got 0.2); derive it from a tall-target test with `ballistics tall-target`",
        browser_message: None,
    },
    RefusalCase {
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --adjustment-unit clicks --elevation-click-value 0.25",
        message: "click value '0.25' needs a unit suffix: mil, moa, smoa, or iphy (e.g. 0.1mil, 0.25moa)",
        browser_message: None,
    },
    RefusalCase {
        command: "range-table -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --adjustment-unit mil --windage-click-value 0.25",
        message: "click value '0.25' needs a unit suffix: mil, moa, smoa, or iphy (e.g. 0.1mil, 0.25moa)",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2700 -b 0.462 -m 168 -d 0.308 --enable-coriolis --shot-direction 90",
        message: "--enable-coriolis needs --latitude: the Coriolis deflection follows from the latitude, which has no default; add --latitude <DEGREES> (and --shot-direction <DEGREES>, else the shot is taken as due north)",
        browser_message: None,
    },
    RefusalCase {
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --zero-distance 100",
        message: "compare needs at least 2 loads (via --load and/or --profile)",
        browser_message: Some("compare needs at least 2 loads (via --load)"),
    },
    RefusalCase {
        command: "compare --load bad:g9:0.2:100:2000 --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100",
        message: "invalid --load 'bad:g9:0.2:100:2000': DRAG 'g9' is not a recognized drag model (g1, g2, g5, g6, g7, g8, gi, gs, ra4)",
        browser_message: None,
    },
    RefusalCase {
        command: "compare --load x:g7:0.2:100 --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100",
        message: "invalid --load 'x:g7:0.2:100': expected NAME:DRAG:BC:MASS:VELOCITY[:DIAMETER] (5 or 6 colon-separated fields; NAME must not contain ':')",
        browser_message: None,
    },
    RefusalCase {
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 -o pdf",
        message: "PDF output is not supported for compare (use the card commands)",
        browser_message: None,
    },
    RefusalCase {
        command: "compare --load \"175 SMK:g7:0.243:175:2650\" --load \"168 ELD-M:g7:0.523:168:2700\" --zero-distance 100 --start 500 --end 100",
        message: "--start must be less than --end",
        browser_message: None,
    },
    RefusalCase {
        command: "stability -m 168 -d 0.308 -l 1.215 -t 10 --pressure 0",
        message: "--pressure 0 inHg is at or below zero",
        browser_message: None,
    },
    RefusalCase {
        command: "stability -m 168 -d 0.308 -l 1.215 -t 10 --temperature=-470",
        message: "--temperature -470 F is at or below absolute zero (-459.67 F)",
        browser_message: None,
    },
    RefusalCase {
        command: "stability -d 0.308 -l 1.215 -t 10",
        message: "--mass is required (or use --profile)",
        browser_message: Some("--mass is required"),
    },
    RefusalCase {
        command: "stability -m 178 -d 0.308 -l 1.40 --plastic-tip-length 1.40 -t 10",
        message: "--plastic-tip-length = 1.4 in with --length = 1.4 in: the plastic tip must be shorter than the bullet (its length includes the tip)",
        browser_message: None,
    },
    RefusalCase {
        command: "stability -m 178 -d 0.308 -l 1.40 --plastic-tip-length=-0.1 -t 10",
        message: "--plastic-tip-length = -0.1 in with --length = 1.4 in: the plastic tip length must not be negative",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2650 -b 0.5 -m 178 -d 0.308 --plastic-tip-length 0.12",
        message: "--plastic-tip-length = 0.12 in: a plastic tip length needs the bullet's whole length, tip included: give --bullet-length (or a --profile CSV's BULLET_LENGTH, or a saved profile's bullet_length)",
        browser_message: Some("--plastic-tip-length = 0.12 in: a plastic tip length needs the bullet's whole length, tip included: give --bullet-length"),
    },
    RefusalCase {
        command: "trajectory -v 2650 -b 0.5 -m 178 -d 0.308 --bullet-length 1.4 --plastic-tip-length 1.5",
        message: "--plastic-tip-length = 1.5 in with a bullet length of 1.4 in: the plastic tip must be shorter than the bullet (its length includes the tip)",
        browser_message: None,
    },
    RefusalCase {
        command: "--units metric trajectory -v 808 -b 0.5 -m 11.53 -d 7.82 --bullet-length 35.56 --plastic-tip-length=-1",
        message: "--plastic-tip-length = -1 mm with a bullet length of 35.56 mm: the plastic tip length must not be negative",
        browser_message: None,
    },
    // 0.54.0: a bullet length must be a finite length above 0; a 0 or negative one flew a
    // Miller Sg of 0 or below through 0.53.0 (omitting the flag asks for the estimate).
    RefusalCase {
        command: "trajectory -v 2650 -b 0.5 -m 178 -d 0.308 --bullet-length 0",
        message: "--bullet-length = 0 in: the bullet length must be greater than 0",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 2650 -b 0.5 -m 178 -d 0.308 --bullet-length=-1.24",
        message: "--bullet-length = -1.24 in: the bullet length must not be negative",
        browser_message: None,
    },
    RefusalCase {
        command: "--units metric trajectory -v 808 -b 0.5 -m 11.53 -d 7.82 --bullet-length inf",
        message: "--bullet-length = inf mm: the bullet length must be a finite number",
        browser_message: None,
    },
    RefusalCase {
        command: "stability -m 178 -d 0.308 -l 0 -t 10",
        message: "--length = 0 in: the bullet length must be greater than 0",
        browser_message: None,
    },
    RefusalCase {
        command: "stability -m 178 -d 0.308 --length=-1.4 -t 10",
        message: "--length = -1.4 in: the bullet length must not be negative",
        browser_message: None,
    },
    RefusalCase {
        command: "lead --target-speed 5",
        message: "--velocity is required (or use --profile)",
        browser_message: Some("--velocity is required"),
    },
    RefusalCase {
        command: "lead --target-speed 5 -v 2700 -b 0.475 -m 168",
        message: "--diameter is required (or use --profile)",
        browser_message: Some("--diameter is required"),
    },
    RefusalCase {
        command: "lead --target-speed 5 -v 2700 -b 0.475 -m 168 -d 0.308 --sight-height 2",
        message: "lead solves no zero, so a sight height cannot change its answer; leave --sight-height off",
        browser_message: None,
    },
    RefusalCase {
        command: "--units metric lead --target-speed 5 -v 823 -b 0.475 -m 10.9 -d 7.82 --sight-height 50",
        message: "lead solves no zero, so a sight height cannot change its answer; leave --sight-height off",
        browser_message: None,
    },
    RefusalCase {
        command: "zero -v 900 -b 0.2 -m 168 -d 0.308 --target-distance 3000",
        message: "Cannot find zero angle: trajectory cannot reach target distance at any angle",
        browser_message: None,
    },
    RefusalCase {
        command: "trajectory -v 900 -b 0.2 -m 168 -d 0.308 --auto-zero 3000",
        message: "Cannot find zero angle: trajectory cannot reach target distance at any angle",
        browser_message: None,
    },
];

/// One command line the CLI's parser refuses before running anything (exit status 2), and the
/// first line of the refusal without its `error: ` prefix. The browser terminal throws the same
/// line, through `terminal_commands::usage`.
pub struct UsageCase {
    /// The command line, without the program name.
    pub command: &'static str,
    /// The refusal's first line, or, for required arguments left out, the lines that name
    /// them (everything before the CLI's blank line and usage hint).
    pub message: &'static str,
}

/// Every command line both surfaces refuse as a usage error: an argument the command does not
/// take (every browser command, a flag and a word), a reticle layout's flag given to another,
/// the browser's former aliases the CLI never had (`-z`, `--wind-speed-std`, `true-wind
/// --offline`), a `--units` or `-o` value outside its set, an option given twice or with no
/// value, and required arguments left out (every browser command that has any). An option given
/// twice is refused at its second occurrence, under any of its spellings (`-v` and `--velocity`,
/// `--cant` and `--cant-angle`), unless its value is missing there.
pub const USAGE_CASES: &[UsageCase] = &[
    UsageCase {
        command: "trajectory --wind-shear-model bogus",
        message: "invalid value 'bogus' for '--wind-shear-model <WIND_SHEAR_MODEL>'",
    },
    UsageCase {
        command: "trajectory bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "trajectory --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "zero bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "zero --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "monte-carlo bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "monte-carlo --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "true-velocity bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "true-velocity --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "true-wind bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "true-wind --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "bc-convert bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "bc-convert --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "estimate-bc bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "estimate-bc --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "lead bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "lead --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "powder bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "powder --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "recoil bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "recoil --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "drag-curve bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "drag-curve --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "power-factor bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "power-factor --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "come-ups bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "come-ups --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "range-table bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "range-table --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "compare bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "compare --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "stability bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "stability --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "reticle hold bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "reticle hold --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "reticle generate mil-grid bogus",
        message: "unexpected argument 'bogus' found",
    },
    UsageCase {
        command: "reticle generate mil-grid --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "reticle bogus",
        message: "unrecognized subcommand 'bogus'",
    },
    UsageCase {
        command: "reticle --bogus",
        message: "unexpected argument '--bogus' found",
    },
    UsageCase {
        command: "reticle generate bogus",
        message: "unrecognized subcommand 'bogus'",
    },
    UsageCase {
        command: "reticle generate --rows 5 tree",
        message: "unexpected argument '--rows' found",
    },
    UsageCase {
        command: "reticle generate tree --spacing 1",
        message: "unexpected argument '--spacing' found",
    },
    UsageCase {
        command: "reticle generate bdc --rows 5",
        message: "unexpected argument '--rows' found",
    },
    UsageCase {
        command: "trajectory -z 100",
        message: "unexpected argument '-z' found",
    },
    UsageCase {
        command: "monte-carlo --wind-speed-std 3",
        message: "unexpected argument '--wind-speed-std' found",
    },
    UsageCase {
        command: "true-wind --offline",
        message: "unexpected argument '--offline' found",
    },
    UsageCase {
        command: "trajectory --units bogus",
        message: "invalid value 'bogus' for '--units <UNITS>'",
    },
    UsageCase {
        command: "trajectory --units",
        message: "a value is required for '--units <UNITS>' but none was supplied",
    },
    UsageCase {
        command: "trajectory -o bogus",
        message: "invalid value 'bogus' for '--output <OUTPUT>'",
    },
    UsageCase {
        command: "bc-convert --bc 0.4 --bc 0.5",
        message: "the argument '--bc <BC>' cannot be used multiple times",
    },
    UsageCase {
        command: "lead --target-speed 5 300",
        message: "unexpected argument '300' found",
    },
    UsageCase {
        command: "zero --target-distance 300 --velocity",
        message: "a value is required for '--velocity <VELOCITY>' but none was supplied",
    },
    UsageCase {
        command: "zero",
        message: "the following required arguments were not provided:\n  --velocity <VELOCITY>\n  --bc <BC>\n  --mass <MASS>\n  --diameter <DIAMETER>\n  --target-distance <TARGET_DISTANCE>\n  --from-angle <DEGREES>",
    },
    UsageCase {
        command: "zero -v 2700 -b 0.475 -m 168 -d 0.308",
        message: "the following required arguments were not provided:\n  --target-distance <TARGET_DISTANCE>\n  --from-angle <DEGREES>",
    },
    UsageCase {
        command: "zero -b 0.475 -m 168 -d 0.308 --target-distance 100",
        message: "the following required arguments were not provided:\n  --velocity <VELOCITY>",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168",
        message: "the following required arguments were not provided:\n  --diameter <DIAMETER>",
    },
    UsageCase {
        command: "true-velocity --range 300 --measured-drop 1.8 --bc 0.475",
        message: "the following required arguments were not provided:\n  --mass <MASS>\n  --diameter <DIAMETER>",
    },
    UsageCase {
        command: "true-wind",
        message: "the following required arguments were not provided:\n  --miss <RANGE:RIGHT[:SIGMA]>\n  --velocity <VELOCITY>\n  --bc <BC>\n  --mass <MASS>\n  --diameter <DIAMETER>\n  --twist-rate <TWIST_RATE>",
    },
    UsageCase {
        command: "true-wind --miss 600:1 -v 2700 -b 0.475 -m 168 -d 0.308",
        message: "the following required arguments were not provided:\n  --twist-rate <TWIST_RATE>",
    },
    UsageCase {
        command: "bc-convert --source-model g1 --target-model g7",
        message: "the following required arguments were not provided:\n  --bc <BC>\n  --bc-segment <VMIN:VMAX:BC>",
    },
    UsageCase {
        command: "bc-convert --bc 0.475 --target-model g7",
        message: "the following required arguments were not provided:\n  --source-model <SOURCE_MODEL>",
    },
    UsageCase {
        command: "estimate-bc -v 2700 -m 168 --data 100,2.5;200,10.2;300,23.5",
        message: "the following required arguments were not provided:\n  --diameter <DIAMETER>",
    },
    UsageCase {
        command: "lead",
        message: "the following required arguments were not provided:\n  --target-speed <TARGET_SPEED>",
    },
    UsageCase {
        command: "recoil -b 168 -c 44 -v 2700",
        message: "the following required arguments were not provided:\n  --firearm-weight <FIREARM_WEIGHT>",
    },
    UsageCase {
        command: "power-factor -w 168",
        message: "the following required arguments were not provided:\n  --velocity <VELOCITY>",
    },
    UsageCase {
        command: "stability -m 168 -d 0.308",
        message: "the following required arguments were not provided:\n  --length <LENGTH>\n  --twist-rate <TWIST_RATE>",
    },
    UsageCase {
        command: "come-ups -v 2700 -b 0.475 -m 168 -d 0.308",
        message: "the following required arguments were not provided:\n  --zero-distance <ZERO_DISTANCE>",
    },
    UsageCase {
        command: "range-table -v 2700 -b 0.475 -m 168 -d 0.308",
        message: "the following required arguments were not provided:\n  --zero-distance <ZERO_DISTANCE>",
    },
    UsageCase {
        command: "compare",
        message: "the following required arguments were not provided:\n  --zero-distance <ZERO_DISTANCE>",
    },
    UsageCase {
        command: "reticle generate bdc",
        message: "the following required arguments were not provided:\n  --drop <RANGE:DROP_MIL>",
    },
    UsageCase {
        command: "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100 -o bogus",
        message: "invalid value 'bogus' for '--output <OUTPUT>'",
    },
    UsageCase {
        command: "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8 -o bogus",
        message: "invalid value 'bogus' for '--output <OUTPUT>'",
    },
    UsageCase {
        command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --full --full",
        message: "the argument '--full' cannot be used multiple times",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --adaptive --wez",
        message: "the argument '--adaptive' cannot be used with '--wez'",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --adaptive --target-size 18x30",
        message: "the argument '--wez' cannot be used with '--adaptive'",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --target-size 18x30",
        message: "the following required arguments were not provided:\n  --wez",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 --wez-step 50 --min-samples 5",
        message: "the following required arguments were not provided:\n  --diameter <DIAMETER>\n  --wez\n  --adaptive",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 --min-samples 5 --wez-step 50",
        message: "the following required arguments were not provided:\n  --diameter <DIAMETER>\n  --adaptive\n  --wez",
    },
    UsageCase {
        command: "monte-carlo -m 168 --target-size 1x1 --adaptive",
        message: "the following required arguments were not provided:\n  --velocity <VELOCITY>\n  --bc <BC>\n  --diameter <DIAMETER>\n  --wez",
    },
    UsageCase {
        command: "monte-carlo -v 7000",
        message: "invalid value '7000 is not in range 0.000000..=6000.000000' for 'velocity'",
    },
    UsageCase {
        command: "monte-carlo -v abc",
        message: "invalid value ''abc' is not a valid number' for 'velocity'",
    },
    UsageCase {
        command: "monte-carlo --auto-zero inf",
        message: "invalid value 'inf is not in range 0.001000..=100000.000000' for 'auto_zero'",
    },
    UsageCase {
        command: "monte-carlo --wind-vertical nan",
        message: "invalid value 'NaN is not in range -100.000000..=100.000000' for 'wind_vertical'",
    },
    UsageCase {
        command: "monte-carlo --angle abc",
        message: "invalid value 'abc' for '--angle <ANGLE>': invalid float literal",
    },
    UsageCase {
        command: "monte-carlo --seed abc",
        message: "invalid value 'abc' for '--seed <SEED>': invalid digit found in string",
    },
    UsageCase {
        command: "monte-carlo --seed 99999999999999999999",
        message: "invalid value '99999999999999999999' for '--seed <SEED>': number too large to fit in target type",
    },
    UsageCase {
        command: "monte-carlo -n 1.5",
        message: "invalid value '1.5' for '--num-sims <NUM_SIMS>': invalid digit found in string",
    },
    UsageCase {
        command: "monte-carlo -n -5",
        message: "unexpected argument '-5' found",
    },
    UsageCase {
        command: "monte-carlo -n -v",
        message: "a value is required for '--num-sims <NUM_SIMS>' but none was supplied",
    },
    UsageCase {
        command: "monte-carlo --drag-model -x",
        message: "unexpected argument '-x' found",
    },
    UsageCase {
        command: "monte-carlo --angle -1 --angle-std -x",
        message: "unexpected argument '-x' found",
    },
    UsageCase {
        command: "monte-carlo --max-samples 0",
        message: "invalid value '0' for '--max-samples <MAX_SAMPLES>': 0 is not in 1..18446744073709551615",
    },
    UsageCase {
        command: "monte-carlo --mc-batch-size 0",
        message: "invalid value '0' for '--mc-batch-size <MC_BATCH_SIZE>': 0 is not in 1..18446744073709551615",
    },
    UsageCase {
        command: "monte-carlo --confidence 80",
        message: "invalid value '80' for '--confidence <CONFIDENCE>': confidence level '80' must be one of: 90, 95, 99",
    },
    UsageCase {
        command: "monte-carlo --target-ci-half-width 0",
        message: "invalid value '0' for '--target-ci-half-width <TARGET_CI_HALF_WIDTH>': half-width '0' must be a finite value greater than zero (probability units, e.g. 0.02 = +-2 percentage points)",
    },
    UsageCase {
        command: "monte-carlo --target-ci-half-width abc",
        message: "invalid value 'abc' for '--target-ci-half-width <TARGET_CI_HALF_WIDTH>': half-width 'abc' is not a valid number",
    },
    UsageCase {
        command: "monte-carlo --wind-direction bogus",
        message: "invalid value 'bogus' for '--wind-direction <WIND_DIRECTION>': invalid wind direction 'bogus': expected degrees (e.g. 90) or a clock position like 3oc or 10h30 (12oc = headwind)",
    },
    UsageCase {
        command: "monte-carlo --wind-ref bogus",
        message: "invalid value 'bogus' for '--wind-ref <WIND_REF>'",
    },
    UsageCase {
        command: "monte-carlo --drag-model bogus",
        message: "invalid value 'bogus' for '--drag-model <DRAG_MODEL>'",
    },
    UsageCase {
        command: "monte-carlo --bc-reference asm",
        message: "invalid value 'asm' for '--bc-reference <BC_REFERENCE>'",
    },
    UsageCase {
        command: "monte-carlo -o table",
        message: "invalid value 'table' for '--output <OUTPUT>'",
    },
    UsageCase {
        command: "monte-carlo --humidity 2e2",
        message: "invalid value '200' for '--humidity <HUMIDITY>': relative humidity must be a percent from 0 to 100 (a sensor reading from -5 to 105 is read as 0 or 100)",
    },
    UsageCase {
        command: "monte-carlo --humidity abc",
        message: "invalid value 'abc' for '--humidity <HUMIDITY>': not a number; relative humidity is a percent from 0 to 100 (a sensor reading from -5 to 105 is read as 0 or 100)",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --adaptive --adaptive",
        message: "the argument '--adaptive' cannot be used multiple times",
    },
    UsageCase {
        command: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --wez",
        message: "the argument '--wez' cannot be used multiple times",
    },
    UsageCase {
        command: "trajectory -v 2700 --velocity 2600",
        message: "the argument '--velocity <VELOCITY>' cannot be used multiple times",
    },
    UsageCase {
        command: "trajectory --cant 1 --cant-angle 2",
        message: "the argument '--cant <DEGREES>' cannot be used multiple times",
    },
    UsageCase {
        command: "trajectory -v 2700 -v",
        message: "a value is required for '--velocity <VELOCITY>' but none was supplied",
    },
    UsageCase {
        command: "trajectory -u metric -u imperial",
        message: "the argument '--units <UNITS>' cannot be used multiple times",
    },
    UsageCase {
        command: "-u metric --units imperial trajectory",
        message: "the argument '--units <UNITS>' cannot be used multiple times",
    },
    UsageCase {
        command: "trajectory --wind-direction bogus",
        message: "invalid value 'bogus' for '--wind-direction <WIND_DIRECTION>': invalid wind direction 'bogus': expected degrees (e.g. 90) or a clock position like 3oc or 10h30 (12oc = headwind)",
    },
    UsageCase {
        command: "lead --wind-direction bogus",
        message: "invalid value 'bogus' for '--wind-direction <WIND_DIRECTION>': invalid wind direction 'bogus': expected degrees (e.g. 90) or a clock position like 3oc or 10h30 (12oc = headwind)",
    },
    UsageCase {
        command: "trajectory --wind-ref bogus",
        message: "invalid value 'bogus' for '--wind-ref <WIND_REF>'",
    },
    UsageCase {
        command: "come-upz",
        message: "unrecognized subcommand 'come-upz'",
    },
    UsageCase {
        command: "--bogus",
        message: "unexpected argument '--bogus' found",
    },
];

/// Every option each browser-terminal command takes with a value (space-separated), under the
/// CLI's words for the command. Given last with no value, both surfaces refuse it in the words
/// `terminal_commands::usage::value_required` gives (the CLI's: `a value is required for
/// '--velocity <VELOCITY>' but none was supplied`), never dropping it. The browser terminal's
/// refusals of `--profile`, `--zero-set` and `reticle hold --range` say why it has no such
/// option and are not listed.
pub const VALUE_OPTIONS: &[(&str, &str)] = &[
    (
        "trajectory",
        "--adjustment-unit --altitude --angle --auto-zero --bc --bc-reference --bc-segment --bore-height --bullet-length --cant --cant-angle --cd-scale --density-altitude --diameter --drag-model --drops-reference --elevation-cf --elevation-click-value --humidity --latitude --mass --max-range --muzzle-height --output --plastic-tip-length --powder-temp --powder-temp-curve --powder-temp-sensitivity --pressure --pressure-type --sample-interval --shooting-angle --shot-direction --sight-height --sight-offset --target-speed --temperature --time-step --twist-rate --velocity --wind-direction --wind-layer --wind-ref --wind-segment --wind-shear-model --wind-speed --wind-vertical --windage-cf --windage-click-value --zero-altitude --zero-density-altitude --zero-humidity --zero-poi-right --zero-poi-up --zero-powder-temp --zero-pressure --zero-pressure-type --zero-temperature --zero-velocity -a -b -d -m -o -v",
    ),
    (
        "zero",
        "--altitude --bc --bc-reference --cd-scale --density-altitude --diameter --drag-model --elevation-cf --from-angle --humidity --mass --pressure --pressure-type --sight-height --target-distance --temperature --velocity -b -d -m -v",
    ),
    (
        "monte-carlo",
        "--angle --angle-std --auto-zero --bc --bc-reference --bc-std --cant --cant-angle --cd-scale --confidence --diameter --drag-model --humidity --mass --max-samples --mc-batch-size --min-samples --num-sims --output --seed --shot-direction --sight-height --sight-offset --target-ci-half-width --target-distance --target-radius --target-size --velocity --velocity-std --wez-end --wez-start --wez-step --wind-call-error --wind-dir-std --wind-direction --wind-direction-std --wind-ref --wind-speed --wind-std --wind-vertical -a -b -d -m -n -o -v",
    ),
    (
        "true-velocity",
        "--altitude --bc --chrono-distance --chrono-velocity --diameter --drag-model --drop-unit --elevation-cf --humidity --mass --measured-drop --observed --output --pressure --pressure-type --range --sight-height --temperature --zero-distance -b -d -m -o",
    ),
    (
        "true-wind",
        "--altitude --bc --called-wind --diameter --drag-model --humidity --latitude --mass --miss --output --pressure --pressure-type --shot-direction --sight-height --temperature --twist-rate --velocity --zero-distance -b -d -m -o -v",
    ),
    (
        "bc-convert",
        "--bc --bc-segment --mach --output --source-model --speed-of-sound --target-model --velocity -b -o",
    ),
    (
        "estimate-bc",
        "--altitude --data --diameter --drag-model --humidity --mass --pressure --pressure-type --sight-height --temperature --velocity --velocity-data --zero-range -d -m -v",
    ),
    (
        "lead",
        "--adjustment-unit --altitude --bc --diameter --drag-model --humidity --mass --output --powder-temp --powder-temp-curve --powder-temp-sensitivity --pressure --pressure-type --sight-height --target-angle --target-speed --temperature --velocity --wind-direction --wind-speed --windage-cf --windage-click-value -b -d -m -o -v",
    ),
    (
        "powder",
        "--mass --output --powder-temp --powder-temp-curve --powder-temp-sensitivity --sweep --temperature --velocity -m -o -v",
    ),
    (
        "recoil",
        "--bullet-weight --charge-weight --firearm-type --firearm-weight --gas-velocity --gas-velocity-factor --output --velocity -b -c -f -o -v",
    ),
    (
        "drag-curve",
        "--drag-model --output -o",
    ),
    (
        "power-factor",
        "--organization --output --velocity --weight -o -v -w",
    ),
    (
        "come-ups",
        "--adjustment-unit --altitude --bc --diameter --drag-model --elevation-cf --elevation-click-value --end --humidity --mass --output --pressure --pressure-type --sight-height --sight-offset --start --step --temperature --velocity --wind-direction --wind-speed --windage-cf --windage-click-value --zero-distance --zero-poi-right --zero-poi-up -b -d -m -o -v",
    ),
    (
        "range-table",
        "--adjustment-unit --altitude --bc --diameter --drag-model --elevation-cf --elevation-click-value --end --humidity --mass --output --pressure --pressure-type --sight-height --sight-offset --start --step --temperature --velocity --wind-direction --wind-speed --windage-cf --windage-click-value --windage-unit --zero-distance --zero-poi-right --zero-poi-up -b -d -m -o -v",
    ),
    (
        "stability",
        "--altitude --diameter --length --mass --output --plastic-tip-length --pressure --pressure-type --temperature --twist-rate --velocity -d -l -m -o -t -v",
    ),
    (
        "reticle generate mil-grid",
        "--extent --focal-plane --name --output --reference-mag --spacing -o",
    ),
    (
        "reticle hold",
        "--drop-mil --mag --output --reticle-json --wind-mil -o",
    ),
    (
        "reticle generate tree",
        "--rows --row-spacing --spread-step",
    ),
    (
        "reticle generate bdc",
        "--drop",
    ),
    (
        "compare",
        "--adjustment-unit --altitude --elevation-cf --elevation-click-value --end --humidity --load --output --pressure --pressure-type --sight-height --sight-offset --start --step --temperature --wind-direction --wind-speed --windage-cf --windage-click-value --windage-unit --zero-distance --zero-poi-right --zero-poi-up -o",
    ),
];

/// A command line both terminals' `estimate-bc` fit, and the BC each must report per variant.
/// The two print different reports (the browser keeps its own table), so the parity pinned here
/// is the fitted number, not the bytes.
pub struct FitCase {
    /// The command line, without the program name.
    pub command: &'static str,
    /// `(drag model, the browser's fit-basis label, BC)` for every variant the CLI prints.
    pub fits: &'static [(&'static str, &'static str, f64)],
}

/// Captured from the CLI's `-o json`.
pub const FIT_CASES: &[FitCase] = &[
    // A metric drop is in metres on both surfaces (the browser read it as mm until 0.52.0,
    // and fitted these drops as G1 1.200, at its search limit).
    FitCase {
        command: "--units metric estimate-bc -v 823 -m 10.9 -d 7.82 --zero-range 100 \
                  --data 200,0.12012;300,0.44123;400,1.00113",
        fits: &[("G1", "drop (3 pts)", 0.475), ("G7", "drop (3 pts)", 0.239)],
    },
    FitCase {
        command: "estimate-bc -v 2700 -m 168 -d 0.308 --zero-range 100 \
                  --data 200,3.527;300,13.476;400,30.937",
        fits: &[("G1", "drop (3 pts)", 0.475), ("G7", "drop (3 pts)", 0.239)],
    },
];

/// A value a browser-terminal command takes for `option`, valid on both surfaces wherever the
/// option is: given twice, the first is parsed before the second is refused, or, for an option
/// the command takes as a list, added to.
pub fn sample_value(option: &str) -> &'static str {
    match option {
        "--adjustment-unit" | "--windage-unit" | "--drop-unit" => "mil",
        "--bc-reference" => "icao",
        "--drag-model" | "--source-model" => "g1",
        "--target-model" => "g7",
        "--drops-reference" => "los",
        "--output" | "-o" => "json",
        "--pressure-type" | "--zero-pressure-type" => "absolute",
        "--wind-ref" => "shooter",
        "--wind-shear-model" => "power_law",
        "--firearm-type" => "rifle",
        "--focal-plane" => "ffp",
        "--organization" => "uspsa",
        "--units" | "-u" => "imperial",
        "--bc-segment" => "1500:2500:0.4",
        "--wind-segment" => "10:90:100",
        "--wind-layer" => "10:90:100",
        "--observed" => "600:5.1",
        "--miss" => "500:12.4",
        "--load" => "a:g7:0.243:175:2650",
        "--target-size" => "18x30",
        "--powder-temp-curve" => "59:2700",
        "--drop" => "300:1.5",
        "--data" => "100,2.1",
        "--velocity-data" => "100,2600",
        "--elevation-click-value" | "--windage-click-value" => "0.1mil",
        "--time-step" => "0.001",
        "--humidity" | "--zero-humidity" => "50",
        "--num-sims" | "-n" => "10",
        "--confidence" => "95",
        _ => "1",
    }
}

/// An option whose values are a fixed set, on a line that runs without it.
pub struct CaseCase {
    /// The command line, without the option.
    pub line: &'static str,
    /// The option.
    pub option: &'static str,
    /// Its values in lower case, space-separated. `pdf` is left out: the CLI writes a file.
    pub values: &'static str,
}

/// Every option with a fixed set of values each browser-terminal command takes (`reticle hold`'s
/// `-o` aside: its reticle is a file on the CLI and text in the browser, so no one line runs on
/// both). Both surfaces read a value in any case: with the value in capitals, a line prints, and
/// refuses, exactly what it does with the value in lower case.
pub const CASE_CASES: &[CaseCase] = &[
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--adjustment-unit",
        values: "mil moa smoa iphy clicks",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--bc-reference",
        values: "icao army-standard-metro",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--drops-reference",
        values: "los target",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --angle 2 --max-range 600 --wind-speed 10 --wind-direction 90 --enable-wind-shear --latitude 45",
        option: "--wind-shear-model",
        values: "custom_layers ekman_spiral logarithmic none power_law",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--wind-ref",
        values: "shooter compass",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--zero-pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--units",
        values: "imperial metric",
    },
    CaseCase {
        line: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300",
        option: "--plot",
        values: "braille ascii",
    },
    CaseCase {
        line: "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100",
        option: "--bc-reference",
        values: "icao army-standard-metro",
    },
    CaseCase {
        line: "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 -a 0.1 --wez --target-size 18x30 --wez-start 100 --wez-end 200 --wez-step 100",
        option: "--bc-reference",
        values: "icao army-standard-metro",
    },
    CaseCase {
        line: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 -a 0.1 --wez --target-size 18x30 --wez-start 100 --wez-end 200 --wez-step 100",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 -a 0.1 --wez --target-size 18x30 --wez-start 100 --wez-end 200 --wez-step 100",
        option: "--output",
        values: "summary json statistics",
    },
    CaseCase {
        line: "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --seed 1 --wind-speed 5 --wind-direction 45 --shot-direction 90",
        option: "--wind-ref",
        values: "shooter compass",
    },
    CaseCase {
        line: "true-velocity --offline --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308",
        option: "--drag-model",
        values: "g1 g7",
    },
    CaseCase {
        line: "true-velocity --offline --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308",
        option: "--drop-unit",
        values: "mil moa in",
    },
    CaseCase {
        line: "true-velocity --offline --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "true-velocity --offline --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "true-wind --miss 500:12.4 --miss 700:26.8 -v 2700 -b 0.475 -m 168 -d 0.308 --twist-rate 11",
        option: "--drag-model",
        values: "g1 g7",
    },
    CaseCase {
        line: "true-wind --miss 500:12.4 --miss 700:26.8 -v 2700 -b 0.475 -m 168 -d 0.308 --twist-rate 11",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "true-wind --miss 500:12.4 --miss 700:26.8 -v 2700 -b 0.475 -m 168 -d 0.308 --twist-rate 11",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "bc-convert --target-model g7 -b 0.475 --velocity 2700",
        option: "--source-model",
        values: "g1 g7",
    },
    CaseCase {
        line: "bc-convert --source-model g1 -b 0.475 --velocity 2700",
        option: "--target-model",
        values: "g1 g7",
    },
    CaseCase {
        line: "bc-convert --source-model g1 --target-model g7 -b 0.475 --velocity 2700",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8",
        option: "--drag-model",
        values: "both all g1,g7 g1g7 g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10",
        option: "--adjustment-unit",
        values: "mil moa smoa iphy clicks",
    },
    CaseCase {
        line: "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "powder -v 2800 --temperature 40",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "recoil -b 168 -c 43 -v 2700 -f 8.5",
        option: "--firearm-type",
        values: "rifle pistol shotgun-average shotgun-long",
    },
    CaseCase {
        line: "recoil -b 168 -c 43 -v 2700 -f 8.5",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "drag-curve",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "drag-curve",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "power-factor -w 147 -v 900",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "power-factor -w 147 -v 900",
        option: "--organization",
        values: "uspsa idpa sass",
    },
    CaseCase {
        line: "come-ups -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--adjustment-unit",
        values: "mil moa smoa iphy clicks",
    },
    CaseCase {
        line: "come-ups -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "come-ups -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "come-ups -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "range-table -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--adjustment-unit",
        values: "mil moa smoa iphy clicks",
    },
    CaseCase {
        line: "range-table -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--drag-model",
        values: "g1 g2 g5 g6 g7 g8 gi gs ra4",
    },
    CaseCase {
        line: "range-table -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "range-table -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "range-table -v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance 100 --end 300",
        option: "--windage-unit",
        values: "mil moa smoa iphy clicks",
    },
    CaseCase {
        line: "stability -m 168 -d 0.308 -l 1.215 -t 10",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "stability -m 168 -d 0.308 -l 1.215 -t 10",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "reticle generate mil-grid",
        option: "--focal-plane",
        values: "ffp sfp",
    },
    CaseCase {
        line: "reticle generate mil-grid",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "compare --load a:g7:0.243:175:2650 --load b:g7:0.523:168:2700 --zero-distance 100 --end 300",
        option: "--adjustment-unit",
        values: "mil moa smoa iphy clicks",
    },
    CaseCase {
        line: "compare --load a:g7:0.243:175:2650 --load b:g7:0.523:168:2700 --zero-distance 100 --end 300",
        option: "--output",
        values: "json csv table",
    },
    CaseCase {
        line: "compare --load a:g7:0.243:175:2650 --load b:g7:0.523:168:2700 --zero-distance 100 --end 300",
        option: "--pressure-type",
        values: "absolute qnh",
    },
    CaseCase {
        line: "compare --load a:g7:0.243:175:2650 --load b:g7:0.523:168:2700 --zero-distance 100 --end 300",
        option: "--windage-unit",
        values: "mil moa smoa iphy clicks",
    },
];

/// A trajectory both terminals sample with `--sample-trajectory --sample-interval`, and the drop
/// column (inches, as printed) of the CLI's sampled CSV (`-o csv --full`), one row per interval.
/// The browser's CSV holds the same samples under its own header, so its drop column is the same
/// text; its table prints the same rows. The interval is meters on both, as on the CLI: 91.44 m
/// is 100 yd.
pub struct SampledCase {
    /// The command line, without the program name or an output format.
    pub command: &'static str,
    /// Each row's distance as the browser's CSV prints it (yards, one decimal).
    pub ranges: &'static [&'static str],
    /// Each row's drop as both CSVs print it (inches, two decimals).
    pub drops: &'static [&'static str],
}

/// Every sampled trajectory both terminals print.
///
/// Re-captured in 0.53.0 for its exact unit constants (m/s to fps is 1 / 0.3048, an inch
/// 0.0254 m exactly) and the standard 1013.25 hPa an omitted imperial pressure now flies (the
/// rounded 29.92 inHg, 1013.2075 hPa, before); with both put back the old drops held. One printed
/// drop moved, the 300 yd: 13.474930174236025 -> 13.475094446973552 in (+1.2e-5), 13.47 -> 13.48.
pub const SAMPLED_CASES: &[SampledCase] = &[SampledCase {
    command: "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100 --max-range 500 --sample-trajectory --sample-interval 91.44",
    ranges: &["0.0", "100.0", "200.0", "300.0", "400.0", "500.0"],
    drops: &["2.00", "0.00", "3.53", "13.48", "30.94", "57.22"],
}];
