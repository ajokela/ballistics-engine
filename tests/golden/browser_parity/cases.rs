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
// records a deliberate difference.
//
// The goldens are the native CLI's output, captured from the binary. The first nine cases reuse
// tests/golden/'s card pins (tests/card_golden_cli.rs). To re-capture one after an intended
// change, run its command line through the native binary and say so in the commit message.
// Command lines are split on whitespace, with "double quotes" around a value holding spaces,
// as the browser terminal splits them.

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
];
