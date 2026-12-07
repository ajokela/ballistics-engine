//! The PDF dope card fits its page at every font scale it accepts, with any names.
//!
//! Every text run sits wholly inside the 10 mm margins and no two runs on a page touch, their
//! boxes measured in the face that draws them (advance width, ascender, descender), for every
//! `font_scale` from 0.50 to 3.00 in steps of 0.01, plus the presets and the scales where a
//! full page has the least room under the table. Two cards are swept: one with long names
//! (rifle, location, powder, bullet, solver, engine and table versions), click columns with
//! the widest figures and labels, bold data and a truncation note; one plain, in MIL and MOA.
//!
//! The layout may move text but never changes what it says: every cell prints, byte for byte,
//! what the rows format to, on the page `dope_card_rows_per_page` puts it on; the readings in
//! the header and the load line print whole however long the names around them are; the note
//! prints whole.

#![cfg(feature = "pdf")]

#[path = "support/pdf_text.rs"]
mod pdf_text;

use ballistics_engine::card::CardRow;
use ballistics_engine::hold_curve::CardTruncation;
use ballistics_engine::pdf_dope_card::{
    dope_card_page_count, dope_card_rows_per_page, generate_dope_card_pdf, DopeCardConfig,
    RangeUnit, FONT_SCALE_RANGE,
};
use pdf_text::{layout_faults, text_runs, TextRun};

const MARGIN_MM: f32 = 10.0;

/// Runs a page draws before its first cell: two header lines, then a heading and a unit line
/// for each of the eight columns.
const RUNS_BEFORE_CELLS: usize = 2 + 16;

/// Every scale the sweep generates a card at.
fn scales() -> Vec<f32> {
    let mut scales: Vec<f32> = (50..=300).map(|c| c as f32 / 100.0).collect();
    // The presets, and scales inside the bands where a full page leaves the least room.
    scales.extend([
        0.8, 1.4, 2.155, 2.246, 2.346, 2.455, 2.574, 2.705, 2.851, 2.92, 2.995,
    ]);
    assert_eq!(scales.first(), Some(FONT_SCALE_RANGE.start()));
    assert_eq!(scales[250], *FONT_SCALE_RANGE.end());
    scales
}

fn row(range: f64, drop: f64, wind: f64, lead: Option<f64>) -> CardRow {
    CardRow {
        range,
        drop_linear: None,
        drop_adj: Some(drop),
        come_up: None,
        wind_linear: None,
        wind_adj: Some(wind),
        velocity: None,
        energy: None,
        time: None,
        lead_adj: lead,
        wind_columns: Vec::new(),
    }
}

/// The card's base config; each sweep overrides what it tests.
fn base_config() -> DopeCardConfig {
    DopeCardConfig {
        rifle_name: "Rifle".into(),
        location: "Range".into(),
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
        font_scale: 1.0,
        bold_data: false,
        elevation_unit_label: "MIL".into(),
        windage_unit_label: "MOA".into(),
        engine_version: "0.0.0-test".into(),
        table_version: String::new(),
        truncation_note: String::new(),
    }
}

/// Long names in wide capitals, click columns (the widest unit label) with five- and six-
/// character figures, fractional ranges, a Lead column with gaps, bold data and a note.
fn crowded_card() -> (DopeCardConfig, Vec<CardRow>) {
    let rows = (1..=90)
        .map(|i| {
            let range = f64::from(i) * 22.5;
            let lead = (i % 3 != 0).then_some(range / 50.0);
            row(range, -(range * range / 400.0), range / 7.0, lead)
        })
        .collect();
    let config = DopeCardConfig {
        rifle_name: "WWW REMINGTON 700 LONG RANGE CUSTOM BUILD WITH A VERY LONG NAME".into(),
        location: "MMM SOME EXTREMELY LONG SHOOTING RANGE NAME FAR OUT IN THE DESERT".into(),
        solver_mode: "WWWW A SOLVER LABEL FAR LONGER THAN ANY BUILD PRINTS ON A CARD".into(),
        powder: "HODGDON VARGET EXTREME EXTRUDED RIFLE POWDER LOT 1234567890 WWWW".into(),
        bullet: "SIERRA MATCHKING HOLLOW POINT BOAT TAIL 168 GRAIN COMPETITION WWW".into(),
        bold_data: true,
        elevation_unit_label: "CLICKS".into(),
        windage_unit_label: "CLICKS".into(),
        engine_version: "WWWWWWWWWWWWWWWWWWWWWWWWWWWWWW".into(),
        table_version: "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMM".into(),
        truncation_note: CardTruncation {
            requested_end: 2500.0,
            last_row: 2025.0,
            reach: 2031.7,
        }
        .printed_note("yd"),
        ..base_config()
    };
    (config, rows)
}

/// A plain card in MIL and MOA, regular data, no note.
fn plain_card() -> (DopeCardConfig, Vec<CardRow>) {
    let rows = (1..=70)
        .map(|i| {
            let range = f64::from(i) * 25.0;
            row(
                range,
                range * range / 100_000.0 - 0.3,
                -range / 80.0,
                Some(range / 60.0),
            )
        })
        .collect();
    (base_config(), rows)
}

/// A cell as the card prints it: a whole range bare and a fractional one to a tenth, an
/// angular value to a tenth, a click count whole, a missing value as an em dash.
fn cell(value: Option<f64>, unit: &str) -> String {
    match value {
        None => "—".to_string(),
        Some(v) if unit == "CLICKS" => format!("{v:.0}"),
        Some(v) => format!("{v:.1}"),
    }
}

fn range_cell(range: f64) -> String {
    if (range - range.round()).abs() < 0.05 {
        format!("{:.0}", range.round())
    } else {
        format!("{range:.1}")
    }
}

/// The cells each page must print, in draw order: the page's rows split into a left and a
/// right half, each visual row its left row's four cells, then its right row's.
fn expected_cells(config: &DopeCardConfig, rows: &[CardRow], scale: f32) -> Vec<Vec<String>> {
    let cells = |r: &CardRow| {
        [
            range_cell(r.range),
            cell(r.drop_adj, &config.elevation_unit_label),
            cell(r.wind_adj, &config.windage_unit_label),
            cell(r.lead_adj, &config.windage_unit_label),
        ]
    };
    rows.chunks(dope_card_rows_per_page(scale))
        .map(|page| {
            let (left, right) = page.split_at(page.len().div_ceil(2));
            left.iter()
                .enumerate()
                .flat_map(|(i, l)| {
                    let mut visual = cells(l).to_vec();
                    if let Some(r) = right.get(i) {
                        visual.extend(cells(r));
                    }
                    visual
                })
                .collect()
        })
        .collect()
}

/// Generates the card at `scale` and returns every fault found in it.
fn faults_at(name: &str, config: &DopeCardConfig, rows: &[CardRow], scale: f32) -> Vec<String> {
    let config = DopeCardConfig {
        font_scale: scale,
        ..config.clone()
    };
    let label = format!("{name} at {scale}");
    let pdf = generate_dope_card_pdf(&config, rows, RangeUnit::Yards).expect("card");
    let (pages, runs) = text_runs(&pdf, &label);
    let mut faults = layout_faults(&pages, &runs, MARGIN_MM);

    let expected = expected_cells(&config, rows, scale);
    if pages.len() != dope_card_page_count(rows.len(), scale) || pages.len() != expected.len() {
        faults.push(format!("{} pages", pages.len()));
        return faults;
    }
    let footer_runs = 3 + 2 + usize::from(!config.truncation_note.is_empty());
    for (page, expected) in expected.iter().enumerate() {
        let on_page: Vec<&TextRun> = runs.iter().filter(|r| r.page == page).collect();
        let text = |i: usize| on_page[i].text.as_str();
        let cells: Vec<&str> = on_page[RUNS_BEFORE_CELLS..on_page.len() - footer_runs]
            .iter()
            .map(|r| r.text.as_str())
            .collect();
        if cells != *expected {
            faults.push(format!("page {}: cells {cells:?}", page + 1));
        }
        let header1 = text(0);
        if !header1.ends_with(" DA:1234 ft Pressure:29.92/1013 Temp:59 Alt:0 Wind:10 Mph") {
            faults.push(format!("page {}: header {header1:?}", page + 1));
        }
        let header2 = text(1);
        if !(header2.starts_with("TargetSpeed:10 Solver: ")
            && header2.ends_with(&format!(" - Pg {}", page + 1)))
        {
            faults.push(format!("page {}: header {header2:?}", page + 1));
        }
        let footer1 = text(on_page.len() - footer_runs + 3);
        if !(footer1.starts_with("Powder:")
            && footer1.ends_with(" Weight:168gr BC:0.475 (g1) Vel:2700fps"))
        {
            faults.push(format!("page {}: footer {footer1:?}", page + 1));
        }
        if !config.truncation_note.is_empty() && text(on_page.len() - 1) != config.truncation_note {
            faults.push(format!(
                "page {}: note {:?}",
                page + 1,
                text(on_page.len() - 1)
            ));
        }
    }
    faults
}

/// Sweeps `card` across every scale on as many threads as the machine has, and fails with
/// every fault found.
fn sweep(name: &str, card: (DopeCardConfig, Vec<CardRow>)) {
    let (config, rows) = card;
    let scales = scales();
    let threads = std::thread::available_parallelism().map_or(4, |n| n.get());
    let chunk = scales.len().div_ceil(threads);
    let faults: Vec<String> = std::thread::scope(|scope| {
        let handles: Vec<_> = scales
            .chunks(chunk)
            .map(|chunk| {
                let (config, rows) = (&config, &rows);
                scope.spawn(move || {
                    chunk
                        .iter()
                        .flat_map(|&scale| {
                            faults_at(name, config, rows, scale)
                                .into_iter()
                                .map(move |fault| format!("{name} at {scale}: {fault}"))
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|handle| handle.join().unwrap())
            .collect()
    });
    assert!(
        faults.is_empty(),
        "{} faults:\n{}",
        faults.len(),
        faults
            .iter()
            .take(40)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn a_crowded_card_fits_at_every_scale() {
    sweep("crowded", crowded_card());
}

#[test]
fn a_plain_card_fits_at_every_scale() {
    sweep("plain", plain_card());
}

/// The names give way, and only the names: each long one is cut and marked with `...`, and
/// every reading around them prints.
#[test]
fn long_names_are_shortened_and_marked() {
    let (config, rows) = crowded_card();
    let pdf = generate_dope_card_pdf(&config, &rows, RangeUnit::Yards).expect("card");
    let (_, runs) = text_runs(&pdf, "crowded");
    let first_page: Vec<&str> = runs
        .iter()
        .filter(|r| r.page == 0)
        .map(|r| r.text.as_str())
        .collect();
    let header1 = first_page[0];
    let (rifle, rest) = header1.split_once(" Loc: ").expect(header1);
    assert!(rifle.ends_with("...") && config.rifle_name.starts_with(rifle.trim_end_matches('.')));
    assert!(rest.contains("... DA:1234 ft"), "{header1}");
    let footer1 = first_page[first_page.len() - 3];
    assert!(footer1.starts_with("Powder:HODGDON"), "{footer1}");
    assert!(footer1.contains("... Bullet:SIERRA"), "{footer1}");
    assert!(footer1.contains("... Weight:168gr"), "{footer1}");
    let footer2 = first_page[first_page.len() - 2];
    assert!(footer2.contains(" Engine:WWW"), "{footer2}");
    assert!(footer2.contains("... Table:MMM"), "{footer2}");
}
