//! The PDF dope card states the sign of its Drop, Wind and Lead columns in one legend line
//! under the table, on every page.
//!
//! Wind (positive = the bullet drifts right, so the shooter holds left) and Lead (positive =
//! hold ahead of the target) sat side by side with nothing on the paper saying which way
//! either went, so a printed card could be read either way. The legend is the whole change:
//! every other string the card draws, the numbers included, is pinned here byte for byte
//! against the card as it printed before the legend, read back out of the PDF in draw order
//! (`tests/golden/dope_card_text/`). The one exception is header line 1 of the library and
//! bridge cards, which a 77-character cut used to end before its wind reading (`Alt:0...`,
//! `Alt:0 Wind...`) and which now prints it whole, since the header shortens only names
//! (`tests/dope_card_layout.rs`). The adaptive and bridge cards' headers, whose pressure is
//! omitted, read `DA:0 ft` since 0.53.0, when an omitted imperial pressure became the standard
//! 1013.25 hPa (the rounded 29.92 inHg, 1013.2075 hPa, they flew before read `DA:1 ft`). The
//! adaptive card's rows did not move in the digits it prints; four of the bridge card's moved
//! by 0.1 in their last printed digit, each a little larger (-25.2 -> -25.3, 219.6 -> 219.7,
//! 292.8 -> 292.9 and 102.0 -> 102.1): the air is 0.04 hPa denser.
//!
//! The cards cover every surface that prints one (`trajectory -o pdf`, `adaptive-card -o pdf`,
//! the bridge's `card.pdf` the apps print through, and the library call), both range units,
//! every dial unit (MIL, MOA, SMOA, IPHY and clicks, and the two axes in different units), the
//! font presets and the ends of the font-scale range, bold data, a Lead column with no data,
//! and a truncated card's extra footer line, at 2.92: the scale that leaves the least room
//! under the table.

#![cfg(feature = "pdf")]

#[path = "support/pdf_text.rs"]
mod pdf_text;

use ballistics_engine::card::CardRow;
use ballistics_engine::hold_curve::CardTruncation;
use ballistics_engine::pdf_dope_card::{generate_dope_card_pdf, DopeCardConfig, RangeUnit};
use pdf_text::{contains_phrase, layout_faults, text_runs, TextRun};
use std::sync::OnceLock;

/// The legend as the card draws it: one run per column, in the column's colour, left to right.
const LEGEND: [&str; 3] = [
    "Drop + = the bullet is BELOW the line of sight (dial UP)",
    "Wind + = it drifts RIGHT (hold LEFT)",
    "Lead + = hold AHEAD of the target",
];

/// The card's side margins, in mm (`pdf_dope_card::MARGIN`).
const MARGIN_MM: f32 = 10.0;

/// A .308 load out to 1000 yd in 25 m samples (36 rows), with a full-value 10 mph wind from
/// the right and a 10 mph crossing target, so the Drop, Wind and Lead columns all carry
/// numbers.
#[cfg(feature = "cli")]
const IMPERIAL: &[&str] = &[
    "trajectory",
    "-v",
    "2700",
    "-b",
    "0.475",
    "-m",
    "168",
    "-d",
    "0.308",
    "--auto-zero",
    "100",
    "--max-range",
    "1000",
    "--ignore-ground-impact",
    "--sample-trajectory",
    "--sample-interval",
    "25",
    "--temperature",
    "59",
    "--pressure",
    "29.92",
    "--humidity",
    "0",
    "--wind-speed",
    "10",
    "--wind-direction",
    "90",
    "--target-speed",
    "10",
    "--location-name",
    "Test Range",
];

/// The same kind of card in metric: a Range column in metres.
#[cfg(feature = "cli")]
const METRIC: &[&str] = &[
    "--units",
    "metric",
    "trajectory",
    "-v",
    "823",
    "-b",
    "0.475",
    "-m",
    "10.9",
    "-d",
    "7.82",
    "--auto-zero",
    "100",
    "--max-range",
    "1000",
    "--ignore-ground-impact",
    "--sample-trajectory",
    "--sample-interval",
    "25",
    "--temperature",
    "15",
    "--pressure",
    "1013.25",
    "--humidity",
    "0",
    "--wind-speed",
    "4.5",
    "--wind-direction",
    "90",
    "--target-speed",
    "4.5",
    "--location-name",
    "Test Range",
];

/// `adaptive-card`, whose rows carry no lead: its Lead column is all em dashes.
#[cfg(feature = "cli")]
const ADAPTIVE: &[&str] = &[
    "adaptive-card",
    "-v",
    "2700",
    "-b",
    "0.475",
    "-m",
    "168",
    "-d",
    "0.308",
    "--zero-distance",
    "100",
    "--humidity",
    "0",
    "--wind-speed",
    "10",
    "--wind-direction",
    "90",
    "--start",
    "100",
    "--end",
    "1000",
];

/// The CLI's card for `args`, run under an empty HOME so no saved profile, token or font
/// override can reach it.
#[cfg(feature = "cli")]
fn cli_card(name: &str, args: &[&str]) -> Vec<u8> {
    let dir = std::env::temp_dir().join(format!("bx_card_legend_{}_{name}", std::process::id()));
    let home = dir.join("home");
    std::fs::create_dir_all(&home).expect("scratch HOME");
    let out = dir.join("card.pdf");
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_ballistics"))
        .args(args)
        .args(["-o", "pdf", "--output-file"])
        .arg(&out)
        .env("HOME", &home)
        .output()
        .expect("run the CLI");
    assert!(
        output.status.success(),
        "{name}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let pdf = std::fs::read(&out).unwrap_or_else(|e| panic!("{name}: no PDF written: {e}"));
    let _ = std::fs::remove_dir_all(&dir);
    pdf
}

/// The bridge's `card.pdf`, the path the apps print through: a .22-class load asked out to
/// 1200 yd that flies about 872, so the card is truncated and carries its red footer note,
/// at the tightest font scale. Its golden was re-captured in 0.53.0, when the range table's
/// drop and time of flight came to be read from the flight through its 10 mph crosswind:
/// twelve Drop and Lead cells moved by 0.1 (the 550 yd lead 82.7 -> 82.8), nothing else.
#[cfg(feature = "bridge")]
fn bridge_card() -> Vec<u8> {
    use serde_json::{json, Value};
    let request = json!({
        "units": "imperial",
        "muzzle_velocity": 900.0,
        "ballistic_coefficient": 0.1,
        "mass": 40.0,
        "diameter": 0.224,
        "drag_model": "g1",
        "sight_height": 1.5,
        "zero_distance": 100.0,
        "wind_speed": 10.0,
        "wind_direction_deg": 90.0,
        "start": 100.0,
        "end": 1200.0,
        "step": 25.0,
        "adjustment_unit": "moa",
        "pdf": {
            "title": "Bridge Card",
            "location": "Test Range",
            "target_speed": 10.0,
            "font_scale": 2.92
        }
    });
    let envelope = json!({"api_version": 1, "command": "card.pdf", "request": request});
    let out: Value = serde_json::from_str(&ballistics_engine::bridge::bridge_call(
        &envelope.to_string(),
    ))
    .expect("bridge JSON");
    assert_eq!(out["ok"], true, "{out}");
    assert!(
        out["result"]["truncation"].is_object(),
        "the card must be truncated: {out}"
    );
    decode_base64(out["result"]["pdf_base64"].as_str().expect("pdf_base64"))
}

#[cfg(feature = "bridge")]
fn decode_base64(text: &str) -> Vec<u8> {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let (mut acc, mut bits, mut out) = (0u32, 0u32, Vec::new());
    for c in text.bytes().filter(|&c| c != b'=') {
        let v = ALPHABET.iter().position(|&a| a == c).expect("base64") as u32;
        acc = (acc << 6) | v;
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((acc >> bits) as u8);
        }
    }
    out
}

/// The library call with every optional line: a truncation note, bold data and fractional
/// ranges, at the tightest font scale, over three pages.
fn library_card() -> Vec<u8> {
    let rows: Vec<CardRow> = (1..=80)
        .map(|i| {
            let range = f64::from(i) * 12.5;
            CardRow {
                range,
                drop_linear: None,
                drop_adj: Some(range * range / 40_000.0 - 0.3),
                come_up: None,
                wind_linear: None,
                wind_adj: Some(-range / 250.0),
                velocity: None,
                energy: None,
                time: None,
                lead_adj: Some(range / 150.0),
                wind_columns: Vec::new(),
            }
        })
        .collect();
    let config = DopeCardConfig {
        rifle_name: "Library Rifle".into(),
        location: "Test Range".into(),
        density_altitude_ft: 1234.0,
        pressure_inhg: 29.92,
        pressure_hpa: 1013.0,
        temperature_f: 59.0,
        altitude_ft: 0.0,
        wind_speed_mph: 10.0,
        target_speed_mph: 10.0,
        solver_mode: "RK4".into(),
        powder: "Varget".into(),
        bullet: "SMK".into(),
        weight_gr: 168.0,
        bc: 0.475,
        drag_model: "G1".into(),
        bc_label: String::new(),
        velocity_fps: 2700.0,
        font_scale: 2.92,
        bold_data: true,
        elevation_unit_label: "MIL".into(),
        windage_unit_label: "MOA".into(),
        engine_version: "0.0.0-test".into(),
        table_version: "test-table".into(),
        truncation_note: CardTruncation {
            requested_end: 1200.0,
            last_row: 1000.0,
            reach: 1003.4,
        }
        .printed_note("yd"),
    };
    generate_dope_card_pdf(&config, &rows, RangeUnit::Yards).expect("library card")
}

/// Every card this file checks, by golden name, generated once.
fn cards() -> &'static [(&'static str, Vec<u8>)] {
    static CARDS: OnceLock<Vec<(&'static str, Vec<u8>)>> = OnceLock::new();
    CARDS.get_or_init(|| {
        #[allow(unused_mut)]
        let mut cards: Vec<(&'static str, Vec<u8>)> =
            vec![("library_note_scale_2_92", library_card())];
        #[cfg(feature = "cli")]
        {
            let with = |base: &[&str], extra: &[&'static str]| -> Vec<String> {
                base.iter().chain(extra).map(|s| s.to_string()).collect()
            };
            let variants: Vec<(&'static str, Vec<String>)> = vec![
                ("mil", with(IMPERIAL, &[])),
                (
                    "moa_small",
                    with(
                        IMPERIAL,
                        &["--adjustment-unit", "moa", "--font-preset", "small"],
                    ),
                ),
                (
                    "smoa_large_bold",
                    with(
                        IMPERIAL,
                        &[
                            "--adjustment-unit",
                            "smoa",
                            "--font-preset",
                            "large",
                            "--bold-data",
                        ],
                    ),
                ),
                (
                    "iphy_scale_0_5",
                    with(
                        IMPERIAL,
                        &["--adjustment-unit", "iphy", "--font-scale", "0.5"],
                    ),
                ),
                (
                    "clicks_two_graduations",
                    with(
                        IMPERIAL,
                        &[
                            "--adjustment-unit",
                            "clicks",
                            "--elevation-click-value",
                            "0.1mil",
                            "--windage-click-value",
                            "0.25moa",
                        ],
                    ),
                ),
                (
                    "mil_moa_scale_3",
                    with(IMPERIAL, &["--windage-unit", "moa", "--font-scale", "3"]),
                ),
                ("metric_scale_2_92", with(METRIC, &["--font-scale", "2.92"])),
                (
                    "metric_clicks",
                    with(
                        METRIC,
                        &[
                            "--adjustment-unit",
                            "clicks",
                            "--elevation-click-value",
                            "0.1mil",
                        ],
                    ),
                ),
                ("adaptive", with(ADAPTIVE, &[])),
            ];
            for (name, args) in variants {
                let args: Vec<&str> = args.iter().map(String::as_str).collect();
                cards.push((name, cli_card(name, &args)));
            }
        }
        #[cfg(feature = "bridge")]
        cards.push(("bridge_truncated_scale_2_92", bridge_card()));
        cards
    })
}

/// A run's text with what changes from run to run masked: the footer's generation timestamp
/// (`Mon Dec 07 12:34:56 PM UTC 2026`) and the engine version, which moves every release.
/// The `Solver:` word is not masked: every card is solved on the device, so it reads
/// `offline` on every build (it used to read `online` on a build with the `online` feature).
fn masked(text: &str) -> String {
    const DAYS: [&str; 7] = ["Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"];
    let words: Vec<&str> = text.split(' ').collect();
    let words: Vec<&str> = if words.len() >= 7 && DAYS.contains(&words[0]) && words[5] == "UTC" {
        std::iter::once("<timestamp>")
            .chain(words[7..].iter().copied())
            .collect()
    } else {
        words
    };
    words
        .iter()
        .map(|w| {
            if w.starts_with("Engine:") {
                "Engine:<version>"
            } else {
                w
            }
        })
        .collect::<Vec<&str>>()
        .join(" ")
}

/// The card's runs as golden lines: `p<page> <text>`.
fn golden_lines(runs: &[TextRun]) -> Vec<String> {
    runs.iter()
        .map(|r| format!("p{} {}", r.page + 1, masked(&r.text)))
        .collect()
}

fn golden_path(name: &str) -> String {
    format!(
        "{}/tests/golden/dope_card_text/{name}.txt",
        env!("CARGO_MANIFEST_DIR")
    )
}

/// Every string each card drew before the legend still draws, byte for byte and in the same
/// order and page, and the legend's three runs sit between the table and the footer on every
/// page: the golden with the legend inserted before each page's `Powder:` line IS the card.
#[test]
fn the_legend_is_the_only_text_the_card_gained() {
    for (name, pdf) in cards() {
        let (_, runs) = text_runs(pdf, name);
        let actual = golden_lines(&runs);
        let path = golden_path(name);
        let golden = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut expected = Vec::new();
        for line in golden.lines() {
            let (page, text) = line.split_once(' ').expect("p<page> <text>");
            if text.starts_with("Powder:") {
                expected.extend(LEGEND.iter().map(|l| format!("{page} {l}")));
            }
            expected.push(line.to_string());
        }
        let differences: Vec<String> = (0..actual.len().max(expected.len()))
            .filter(|&i| actual.get(i) != expected.get(i))
            .map(|i| {
                format!(
                    "line {}\n   card: {:?}\n golden: {:?}",
                    i + 1,
                    actual.get(i),
                    expected.get(i)
                )
            })
            .collect();
        assert!(
            differences.is_empty(),
            "{name}: {} lines differ\n{}",
            differences.len(),
            differences.join("\n")
        );
        // Two header lines, sixteen column headings and two footer lines are 20: anything
        // under twice that carries too few rows to pin.
        assert!(
            golden.lines().count() > 40,
            "{name}: a golden this short pins too few rows"
        );
    }
}

/// The legend reads back under either extractor, and on every page.
#[test]
fn every_page_states_the_signs() {
    for (name, pdf) in cards() {
        for phrase in LEGEND {
            assert!(contains_phrase(pdf, name, phrase), "{name}: {phrase:?}");
        }
        let (pages, runs) = text_runs(pdf, name);
        for page in 0..pages.len() {
            let legend: Vec<&str> = runs
                .iter()
                .filter(|r| r.page == page && LEGEND.contains(&r.text.as_str()))
                .map(|r| r.text.as_str())
                .collect();
            assert_eq!(legend, LEGEND, "{name}: page {}", page + 1);
        }
    }
}

/// Nothing a card draws leaves its page, and the legend sits on one baseline inside the side
/// margins and above the bottom one, clear of every other run on the page, at every scale,
/// unit and surface above. Extents come from the embedded font's own advances and its
/// ascender and descender, not from the generator's width estimate.
#[test]
fn the_legend_fits_and_nothing_leaves_the_page() {
    for (name, pdf) in cards() {
        let (pages, runs) = text_runs(pdf, name);
        for run in &runs {
            let (width, height) = pages[run.page];
            let b = run.bbox();
            assert!(
                run.width_mm > 0.0 || run.text.is_empty(),
                "{name}: {:?} measured no width",
                run.text
            );
            assert!(
                b.left >= 0.0 && b.right <= width && b.bottom >= 0.0 && b.top <= height,
                "{name}: page {}: {:?} at {b:?} leaves the {width} x {height} mm page",
                run.page + 1,
                run.text
            );
        }
        for (page, &(width, _)) in pages.iter().enumerate() {
            let (legend, others): (Vec<&TextRun>, Vec<&TextRun>) = runs
                .iter()
                .filter(|r| r.page == page)
                .partition(|r| LEGEND.contains(&r.text.as_str()));
            assert_eq!(legend.len(), LEGEND.len(), "{name}: page {}", page + 1);
            for run in &legend {
                let b = run.bbox();
                assert_eq!(run.y_mm, legend[0].y_mm, "{name}: one baseline");
                assert_eq!(run.size_pt, 8.0, "{name}: the footer's size, unscaled");
                assert!(
                    b.left >= MARGIN_MM && b.right <= width - MARGIN_MM,
                    "{name}: page {}: {:?} at {b:?} is outside the side margins",
                    page + 1,
                    run.text
                );
                assert!(
                    b.bottom >= MARGIN_MM,
                    "{name}: page {}: {:?} at {b:?} is in the bottom margin",
                    page + 1,
                    run.text
                );
                for other in &others {
                    assert!(
                        !b.overlaps(&other.bbox()),
                        "{name}: page {}: {:?} overlaps {:?}",
                        page + 1,
                        run.text,
                        other.text
                    );
                }
            }
            for pair in legend.windows(2) {
                assert!(
                    pair[0].bbox().right < pair[1].bbox().left,
                    "{name}: the legend's runs overlap: {:?}",
                    pair.iter().map(|r| r.bbox()).collect::<Vec<_>>()
                );
            }
        }
    }
}

/// Every run on every card sits wholly inside the 10 mm margins, and no two runs on a page
/// touch: the header lines, the column headings and their unit line, every cell, the legend
/// and every footer line, at every scale, unit and surface above.
/// `tests/dope_card_layout.rs` sweeps the whole font-scale range and long names.
#[test]
fn every_run_sits_inside_the_margins_clear_of_every_other() {
    for (name, pdf) in cards() {
        let (pages, runs) = text_runs(pdf, name);
        let faults = layout_faults(&pages, &runs, MARGIN_MM);
        assert!(faults.is_empty(), "{name}:\n{}", faults.join("\n"));
    }
}
