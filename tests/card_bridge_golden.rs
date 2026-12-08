//! Golden cross-check: the bridge's card commands must agree row-for-row with the
//! CLI card commands they mirror. The CLI is the reference implementation; any
//! divergence here means `card_service` drifted from `main.rs` and one of them
//! is lying to shooters.
//!
//! Requires both the `bridge` and `cli` features (the default set), because it
//! executes the actual `ballistics` binary via CARGO_BIN_EXE.

#![cfg(all(feature = "bridge", feature = "cli"))]

use serde_json::{json, Value};
use std::process::Command;

const TOL: f64 = 1e-9;

fn cli(args: &[&str]) -> Value {
    let out = Command::new(env!("CARGO_BIN_EXE_ballistics"))
        .args(args)
        .output()
        .expect("run ballistics CLI");
    assert!(
        out.status.success(),
        "CLI failed: {}\n{}",
        String::from_utf8_lossy(&out.stderr),
        String::from_utf8_lossy(&out.stdout)
    );
    serde_json::from_slice(&out.stdout).expect("CLI -o json output must parse")
}

fn bridge(command: &str, request: Value) -> Value {
    let envelope = json!({"api_version": 1, "command": command, "request": request});
    let raw = ballistics_engine::bridge::bridge_call(&envelope.to_string());
    let out: Value = serde_json::from_str(&raw).expect("bridge output parses");
    assert_eq!(out["ok"], true, "bridge {command} failed: {out}");
    out["result"].clone()
}

fn assert_close(a: &Value, b: &Value, label: &str) {
    match (a.as_f64(), b.as_f64()) {
        (Some(x), Some(y)) => {
            let scale = x.abs().max(y.abs()).max(1.0);
            assert!(
                (x - y).abs() <= TOL * scale,
                "{label}: CLI {x} vs bridge {y}"
            );
        }
        _ => assert_eq!(a, b, "{label}: non-numeric mismatch"),
    }
}

/// The shared fixture load: a 175gr .308 at 2600 fps, G7 0.243, 100 yd zero,
/// full-value 10 mph wind, 100-600 yd in 100s, MIL adjustments.
fn fixture_request() -> Value {
    json!({
        "units": "imperial",
        "muzzle_velocity": 2600.0,
        "ballistic_coefficient": 0.243,
        "mass": 175.0,
        "diameter": 0.308,
        "drag_model": "g7",
        "sight_height": 1.5,
        "zero_distance": 100.0,
        "wind_speed": 10.0,
        "wind_direction_deg": 90.0,
        "start": 100.0,
        "end": 600.0,
        "step": 100.0,
        "adjustment_unit": "mil"
    })
}

fn fixture_cli_args<'a>(extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = vec![
        "-v",
        "2600",
        "-b",
        "0.243",
        "-m",
        "175",
        "-d",
        "0.308",
        "--drag-model",
        "g7",
        "--sight-height",
        "1.5",
        "--wind-speed",
        "10",
        "--wind-direction",
        "90",
        "--start",
        "100",
        "--end",
        "600",
        "--step",
        "100",
        "--adjustment-unit",
        "mil",
        "-o",
        "json",
    ];
    args.extend_from_slice(extra);
    args
}

#[test]
fn come_ups_matches_cli() {
    let cli_out = cli(&[
        &["come-ups", "--zero-distance", "100"][..],
        &fixture_cli_args(&[])[..],
    ]
    .concat());
    let bridge_out = bridge("card.come_ups", fixture_request());

    let cli_rows = cli_out["data"].as_array().expect("CLI data rows");
    let bridge_rows = bridge_out["rows"].as_array().expect("bridge rows");
    assert_eq!(cli_rows.len(), bridge_rows.len(), "row count");
    assert!(!cli_rows.is_empty(), "fixture must produce rows");

    for (c, b) in cli_rows.iter().zip(bridge_rows) {
        assert_close(&c["range"], &b["range"], "range");
        assert_close(&c["drop"], &b["drop_adj"], "drop_adj");
        assert_close(&c["come_up"], &b["come_up"], "come_up");
        assert_close(&c["velocity"], &b["velocity"], "velocity");
        assert_close(&c["energy"], &b["energy"], "energy");
        assert_close(&c["time"], &b["time"], "time");
    }
}

#[test]
fn range_table_matches_cli() {
    let cli_out = cli(&[
        &["range-table", "--zero-distance", "100"][..],
        &fixture_cli_args(&[])[..],
    ]
    .concat());
    let bridge_out = bridge("card.range_table", fixture_request());

    let cli_rows = cli_out["data"].as_array().expect("CLI data rows");
    let bridge_rows = bridge_out["rows"].as_array().expect("bridge rows");
    assert_eq!(cli_rows.len(), bridge_rows.len(), "row count");
    assert!(!cli_rows.is_empty(), "fixture must produce rows");

    for (c, b) in cli_rows.iter().zip(bridge_rows) {
        assert_close(&c["range"], &b["range"], "range");
        assert_close(&c["drop"], &b["drop_linear"], "drop_linear");
        assert_close(&c["drop_adj"], &b["drop_adj"], "drop_adj");
        assert_close(&c["wind_drift"], &b["wind_linear"], "wind_linear");
        assert_close(&c["wind_adj"], &b["wind_adj"], "wind_adj");
        assert_close(&c["velocity"], &b["velocity"], "velocity");
        assert_close(&c["energy"], &b["energy"], "energy");
        assert_close(&c["time"], &b["time"], "time");
    }
}

#[test]
fn wind_card_matches_cli() {
    let cli_out = cli(&[
        "wind-card",
        "--zero-distance",
        "100",
        "-v",
        "2600",
        "-b",
        "0.243",
        "-m",
        "175",
        "-d",
        "0.308",
        "--drag-model",
        "g7",
        "--sight-height",
        "1.5",
        "--start",
        "100",
        "--end",
        "600",
        "--step",
        "100",
        "--wind-speeds",
        "5,10,15",
        "--adjustment-unit",
        "mil",
        "-o",
        "json",
    ]);
    let mut request = fixture_request();
    request["wind_speeds"] = json!([5.0, 10.0, 15.0]);
    let bridge_out = bridge("card.wind", request);

    // CLI wind-card JSON: {"cards":[{"wind_direction":..,"data":[{"range":..,"drifts":[..]}]}]}
    // or a flat {"data": ...} shape for the single default angle — accept either.
    let cli_rows = cli_out["data"]
        .as_array()
        .or_else(|| cli_out["cards"][0]["data"].as_array())
        .expect("CLI wind-card rows");
    let bridge_rows = bridge_out["rows"].as_array().expect("bridge rows");
    assert_eq!(cli_rows.len(), bridge_rows.len(), "row count");
    assert!(!cli_rows.is_empty(), "fixture must produce rows");

    // The CLI emits one "wind_<speed>" key per swept speed; the bridge emits an
    // ordered wind_columns array aligned with the request's wind_speeds.
    let speeds = [5.0_f64, 10.0, 15.0];
    for (c, b) in cli_rows.iter().zip(bridge_rows) {
        assert_close(&c["range"], &b["range"], "range");
        let bridge_drifts = b["wind_columns"].as_array().expect("bridge wind_columns");
        assert_eq!(speeds.len(), bridge_drifts.len(), "column count");
        for (i, speed) in speeds.iter().enumerate() {
            let key = format!("wind_{speed}");
            let cli_cell = &c[&key];
            assert!(!cli_cell.is_null(), "CLI row missing {key}: {c}");
            assert_close(cli_cell, &bridge_drifts[i], &format!("drift col {key}"));
        }
    }
}

// ---------------------------------------------------------------------------------------
// One load, every card kind, against the CLI's own come-ups / range-table / wind-card: a
// 175 gr .308 at 2650 fps, G7 0.262, 1.5 in sight, 100 yd zero, 100-500 yd in 100s. Run in
// each angular unit, in clicks, and in an angular unit WITH a click value, which the CLI
// ignores and the card service used to quantize into whole clicks under the angular label.
// ---------------------------------------------------------------------------------------

/// The load as a card request, `adjustment_unit` and click values added by each case.
fn parity_load() -> Value {
    json!({
        "units": "imperial",
        "muzzle_velocity": 2650.0,
        "ballistic_coefficient": 0.262,
        "mass": 175.0,
        "diameter": 0.308,
        "drag_model": "g7",
        "sight_height": 1.5,
        "zero_distance": 100.0,
        "wind_speed": 10.0,
        "wind_direction_deg": 90.0,
        "start": 100.0,
        "end": 500.0,
        "step": 100.0
    })
}

/// The load as CLI flags, `extra` appended (the unit and any click flag, then `-o json`).
fn parity_load_args<'a>(command: &'a str, extra: &[&'a str]) -> Vec<&'a str> {
    let mut args = vec![
        command,
        "--velocity",
        "2650",
        "--bc",
        "0.262",
        "--drag-model",
        "g7",
        "--mass",
        "175",
        "--diameter",
        "0.308",
        "--sight-height",
        "1.5",
        "--zero-distance",
        "100",
        "--start",
        "100",
        "--end",
        "500",
        "--step",
        "100",
    ];
    if command != "wind-card" {
        args.extend_from_slice(&["--wind-speed", "10", "--wind-direction", "90"]);
    }
    args.extend_from_slice(extra);
    args.extend_from_slice(&["-o", "json"]);
    args
}

/// One parity case: the unit both surfaces print in, and the click value each is given (the
/// CLI's flag for that command; the card's `elevation_click_value`, which windage falls back
/// to).
struct ParityCase {
    unit: &'static str,
    click: Option<&'static str>,
}

const PARITY_CASES: [ParityCase; 7] = [
    ParityCase {
        unit: "mil",
        click: None,
    },
    ParityCase {
        unit: "moa",
        click: None,
    },
    ParityCase {
        unit: "smoa",
        click: None,
    },
    ParityCase {
        unit: "clicks",
        click: Some("0.1mil"),
    },
    ParityCase {
        unit: "clicks",
        click: Some("0.25moa"),
    },
    // An angular unit with a click value: the CLI ignores the value; so must the card.
    ParityCase {
        unit: "mil",
        click: Some("0.1mil"),
    },
    ParityCase {
        unit: "moa",
        click: Some("0.25moa"),
    },
];

fn parity_request(case: &ParityCase) -> Value {
    let mut request = parity_load();
    request["adjustment_unit"] = json!(case.unit);
    if let Some(click) = case.click {
        request["elevation_click_value"] = json!(click);
    }
    request
}

fn parity_cli_extra(case: &ParityCase, click_flag: &'static str) -> Vec<&'static str> {
    let mut extra = vec!["--adjustment-unit", case.unit];
    if let Some(click) = case.click {
        extra.extend_from_slice(&[click_flag, click]);
    }
    extra
}

#[test]
fn the_2650_load_come_ups_match_the_cli_in_every_unit() {
    for case in &PARITY_CASES {
        let label = format!("{} {:?}", case.unit, case.click);
        let cli_out = cli(&parity_load_args(
            "come-ups",
            &parity_cli_extra(case, "--elevation-click-value"),
        ));
        let card = bridge("card.come_ups", parity_request(case));
        let cli_rows = cli_out["data"].as_array().expect("CLI rows");
        let card_rows = card["rows"].as_array().expect("card rows");
        assert_eq!(cli_rows.len(), 5, "{label}");
        assert_eq!(cli_rows.len(), card_rows.len(), "{label}: row count");
        for (c, b) in cli_rows.iter().zip(card_rows) {
            assert_close(&c["range"], &b["range"], &format!("{label} range"));
            assert_close(&c["drop"], &b["drop_adj"], &format!("{label} drop_adj"));
            assert_close(&c["come_up"], &b["come_up"], &format!("{label} come_up"));
            assert_close(&c["velocity"], &b["velocity"], &format!("{label} velocity"));
            assert_close(&c["energy"], &b["energy"], &format!("{label} energy"));
            assert_close(&c["time"], &b["time"], &format!("{label} time"));
        }
    }
}

#[test]
fn the_2650_load_range_table_matches_the_cli_in_every_unit() {
    for case in &PARITY_CASES {
        let label = format!("{} {:?}", case.unit, case.click);
        let cli_out = cli(&parity_load_args(
            "range-table",
            &parity_cli_extra(case, "--elevation-click-value"),
        ));
        let card = bridge("card.range_table", parity_request(case));
        let cli_rows = cli_out["data"].as_array().expect("CLI rows");
        let card_rows = card["rows"].as_array().expect("card rows");
        assert_eq!(cli_rows.len(), 5, "{label}");
        assert_eq!(cli_rows.len(), card_rows.len(), "{label}: row count");
        for (c, b) in cli_rows.iter().zip(card_rows) {
            assert_close(&c["range"], &b["range"], &format!("{label} range"));
            assert_close(&c["drop"], &b["drop_linear"], &format!("{label} drop"));
            assert_close(&c["drop_adj"], &b["drop_adj"], &format!("{label} drop_adj"));
            assert_close(
                &c["wind_drift"],
                &b["wind_linear"],
                &format!("{label} wind"),
            );
            assert_close(&c["wind_adj"], &b["wind_adj"], &format!("{label} wind_adj"));
            assert_close(&c["velocity"], &b["velocity"], &format!("{label} velocity"));
            assert_close(&c["energy"], &b["energy"], &format!("{label} energy"));
            assert_close(&c["time"], &b["time"], &format!("{label} time"));
        }
    }
}

#[test]
fn the_2650_load_wind_card_matches_the_cli_in_every_unit() {
    let speeds = [5.0_f64, 10.0];
    for case in &PARITY_CASES {
        let label = format!("{} {:?}", case.unit, case.click);
        let mut extra = parity_cli_extra(case, "--windage-click-value");
        extra.extend_from_slice(&["--wind-speeds", "5,10"]);
        let cli_out = cli(&parity_load_args("wind-card", &extra));
        let mut request = parity_request(case);
        request["wind_speeds"] = json!(speeds);
        let card = bridge("card.wind", request);
        let cli_rows = cli_out["data"].as_array().expect("CLI rows");
        let card_rows = card["rows"].as_array().expect("card rows");
        assert_eq!(cli_rows.len(), 5, "{label}");
        assert_eq!(cli_rows.len(), card_rows.len(), "{label}: row count");
        for (c, b) in cli_rows.iter().zip(card_rows) {
            assert_close(&c["range"], &b["range"], &format!("{label} range"));
            let columns = b["wind_columns"].as_array().expect("wind_columns");
            assert_eq!(columns.len(), speeds.len(), "{label}");
            for (i, speed) in speeds.iter().enumerate() {
                let key = format!("wind_{speed}");
                assert_close(&c[&key], &columns[i], &format!("{label} {key}"));
            }
        }
    }
}

/// Every row value of a card response, in order, for an exact comparison of two cards.
fn row_values(card: &Value) -> Vec<Value> {
    let mut values = Vec::new();
    for row in card["rows"].as_array().expect("rows") {
        for key in [
            "range",
            "drop_linear",
            "drop_adj",
            "come_up",
            "wind_linear",
            "wind_adj",
            "velocity",
            "energy",
            "time",
            "wind_columns",
        ] {
            values.push(row[key].clone());
        }
    }
    values
}

/// A click value sent with an angular unit is ignored, on both axes and on every card kind:
/// the card equals, value for value, the same request without it. It used to be applied, so a
/// MIL card with `"elevation_click_value": "0.1mil"` printed 6, 14, 23 ... under "MIL".
#[test]
fn a_click_value_with_an_angular_unit_changes_no_card() {
    for unit in ["mil", "moa", "smoa", "iphy"] {
        for command in ["card.come_ups", "card.range_table", "card.wind"] {
            let mut plain = parity_load();
            plain["adjustment_unit"] = json!(unit);
            plain["wind_speeds"] = json!([5.0, 10.0]);
            let mut with_clicks = plain.clone();
            with_clicks["elevation_click_value"] = json!("0.1mil");
            with_clicks["windage_click_value"] = json!("0.25moa");
            let a = bridge(command, plain);
            let b = bridge(command, with_clicks);
            assert_eq!(row_values(&a), row_values(&b), "{command} {unit}");
            assert_eq!(a["units"], b["units"], "{command} {unit}");
        }
    }
    // An angular elevation axis beside a clicks windage axis: the elevation graduation (which
    // the windage axis also falls back to) quantizes the Wind column only.
    let mut mixed = parity_load();
    mixed["adjustment_unit"] = json!("mil");
    mixed["windage_unit"] = json!("clicks");
    mixed["elevation_click_value"] = json!("0.1mil");
    let mut mil_only = parity_load();
    mil_only["adjustment_unit"] = json!("mil");
    let mixed = bridge("card.range_table", mixed);
    let mil_only = bridge("card.range_table", mil_only);
    for (m, a) in mixed["rows"]
        .as_array()
        .unwrap()
        .iter()
        .zip(mil_only["rows"].as_array().unwrap())
    {
        assert_eq!(m["drop_adj"], a["drop_adj"], "elevation stays angular");
        let wind_clicks = m["wind_adj"].as_f64().unwrap();
        assert_eq!(wind_clicks, wind_clicks.round(), "windage counts clicks");
        let wind_mil = a["wind_adj"].as_f64().unwrap();
        assert_eq!(wind_clicks, (wind_mil / 0.1).round(), "{wind_mil} mil");
    }
}

/// The bridge's raw envelope, `ok` or not.
fn bridge_envelope(command: &str, request: Value) -> Value {
    let envelope = json!({"api_version": 1, "command": command, "request": request});
    serde_json::from_str(&ballistics_engine::bridge::bridge_call(
        &envelope.to_string(),
    ))
    .expect("bridge output parses")
}

/// A wind card prints only drift, so in clicks it is quantized with the windage graduation,
/// as the CLI's `wind-card --windage-click-value` is, and takes that graduation alone: it was
/// refused with "adjustment_unit 'clicks' requires elevation_click_value". Given only
/// `elevation_click_value` it falls back to it, the card it always printed; given both, the
/// windage one quantizes the matrix, as it already did.
#[test]
fn a_wind_card_in_clicks_takes_the_windage_graduation_alone() {
    let wind_card = |elevation: Option<&str>, windage: Option<&str>| {
        let mut request = parity_load();
        request["adjustment_unit"] = json!("clicks");
        request["wind_speeds"] = json!([5.0, 10.0]);
        if let Some(click) = elevation {
            request["elevation_click_value"] = json!(click);
        }
        if let Some(click) = windage {
            request["windage_click_value"] = json!(click);
        }
        request
    };
    let columns = |card: &Value| -> Vec<Value> {
        card["rows"]
            .as_array()
            .expect("rows")
            .iter()
            .map(|row| row["wind_columns"].clone())
            .collect()
    };

    let windage_only = bridge("card.wind", wind_card(None, Some("0.25moa")));
    let cli_out = cli(&parity_load_args(
        "wind-card",
        &[
            "--adjustment-unit",
            "clicks",
            "--windage-click-value",
            "0.25moa",
            "--wind-speeds",
            "5,10",
        ],
    ));
    let cli_rows = cli_out["data"].as_array().expect("CLI rows");
    assert_eq!(cli_rows.len(), 5);
    let card_columns = columns(&windage_only);
    for (c, card_row) in cli_rows.iter().zip(&card_columns) {
        assert_eq!(c["wind_5"], card_row[0], "{c}");
        assert_eq!(c["wind_10"], card_row[1], "{c}");
    }
    // The CLI's 0.25 MOA clicks, read off its output, at 100 to 500 yd.
    assert_eq!(
        card_columns,
        [
            json!([-1.0, -3.0]),
            json!([-3.0, -5.0]),
            json!([-4.0, -8.0]),
            json!([-6.0, -11.0]),
            json!([-7.0, -15.0])
        ]
    );

    let elevation_only = bridge("card.wind", wind_card(Some("0.25moa"), None));
    assert_eq!(row_values(&elevation_only), row_values(&windage_only));
    let both = bridge("card.wind", wind_card(Some("0.1mil"), Some("0.25moa")));
    assert_eq!(row_values(&both), row_values(&windage_only));
    assert_eq!(both["units"], windage_only["units"]);

    // With neither graduation it is still refused, naming both fields it would take.
    let neither = bridge_envelope("card.wind", wind_card(None, None));
    assert_eq!(neither["ok"], false, "{neither}");
    let message = neither["error"]["message"].as_str().unwrap();
    assert!(
        message.contains(
            "adjustment_unit 'clicks' requires windage_click_value or elevation_click_value"
        ),
        "{message}"
    );
    // A card with an elevation axis still needs the elevation graduation for it.
    for command in ["card.come_ups", "card.range_table"] {
        let refused = bridge_envelope(command, wind_card(None, Some("0.25moa")));
        assert_eq!(refused["ok"], false, "{command}: {refused}");
        let message = refused["error"]["message"].as_str().unwrap();
        assert!(
            message.contains("adjustment_unit 'clicks' requires elevation_click_value"),
            "{command}: {message}"
        );
    }
}

/// `clicks` still quantizes: whole clicks, the nearest to the angle over the graduation.
#[test]
fn a_clicks_card_still_counts_whole_clicks() {
    let mut mil = parity_load();
    mil["adjustment_unit"] = json!("mil");
    mil["wind_speeds"] = json!([5.0, 10.0]);
    let mut clicks = mil.clone();
    clicks["adjustment_unit"] = json!("clicks");
    clicks["elevation_click_value"] = json!("0.1mil");
    for command in ["card.come_ups", "card.range_table", "card.wind"] {
        let angle = bridge(command, mil.clone());
        let counted = bridge(command, clicks.clone());
        assert_eq!(counted["units"]["elevation_adjustment"], "CLICKS");
        let rows = angle["rows"].as_array().unwrap();
        let counted_rows = counted["rows"].as_array().unwrap();
        assert_eq!(rows.len(), counted_rows.len());
        let mut nonzero = 0;
        for (a, c) in rows.iter().zip(counted_rows) {
            let mut pairs = Vec::new();
            for key in ["drop_adj", "wind_adj"] {
                if let (Some(x), Some(y)) = (a[key].as_f64(), c[key].as_f64()) {
                    pairs.push((x, y));
                }
            }
            let no_columns = Vec::new();
            let columns = |row: &Value| {
                row["wind_columns"]
                    .as_array()
                    .unwrap_or(&no_columns)
                    .clone()
            };
            for (x, y) in columns(a).iter().zip(&columns(c)) {
                pairs.push((x.as_f64().unwrap(), y.as_f64().unwrap()));
            }
            for (mil_value, click_count) in pairs {
                assert_eq!(click_count, click_count.round(), "{command}: {click_count}");
                assert_eq!(
                    click_count,
                    (mil_value / 0.1).round(),
                    "{command}: {mil_value}"
                );
                if click_count != 0.0 {
                    nonzero += 1;
                }
            }
        }
        assert!(nonzero > 0, "{command}: the fixture must count some clicks");
    }
}

/// A request that omits `sight_height` flies exactly the card contract's own 1.5 in (38 mm
/// metric, 3.8 cm): byte-identical to the same request stating it.
///
/// This must NOT move to the CLI's 2 in / 50 mm `--sight-height` default. Saved cards store
/// their request and replay it to regenerate, and requests that omitted the field exist; moving
/// the default would silently reprint every one of those cards with half an inch more sight
/// height. A caller that wants the CLI's card for a load sends `sight_height` (as the parity
/// tests above do).
#[test]
fn an_omitted_sight_height_flies_the_card_contracts_1_5_in() {
    let cases = [
        ("imperial", None, 1.5),
        ("metric", None, 38.0),
        ("metric", Some("cm"), 3.8),
        ("imperial", Some("mm"), 38.0),
    ];
    for (units, sight_unit, explicit) in cases {
        for command in ["card.come_ups", "card.range_table", "card.wind"] {
            let mut omitted = parity_load();
            omitted["units"] = json!(units);
            omitted["wind_speeds"] = json!([5.0, 10.0]);
            omitted.as_object_mut().unwrap().remove("sight_height");
            if let Some(unit) = sight_unit {
                omitted["sight_height_unit"] = json!(unit);
            }
            let mut stated = omitted.clone();
            stated["sight_height"] = json!(explicit);
            let mut cli_default = omitted.clone();
            cli_default["sight_height"] = json!(if units == "imperial" && sight_unit.is_none() {
                2.0
            } else if sight_unit == Some("cm") {
                5.0
            } else {
                50.0
            });
            let a = bridge(command, omitted);
            let b = bridge(command, stated);
            assert_eq!(a, b, "{command} {units} {sight_unit:?}");
            if command != "card.wind" {
                let c = bridge(command, cli_default);
                assert_ne!(
                    row_values(&a),
                    row_values(&c),
                    "{command} {units} {sight_unit:?}: the card default is not the CLI's"
                );
            }
        }
    }
}

/// A request that omits `drag_model` flies G7, byte-identical to the same request stating
/// `"g7"`, while the CLI's card commands default to `--drag-model g1`; the card's documentation
/// says so with these numbers. Like the sight height's, this default must NOT move to the CLI's:
/// stored requests that omitted the field replay through it.
#[test]
fn an_omitted_drag_model_flies_g7_where_the_cli_flies_g1() {
    let load = json!({
        "muzzle_velocity": 2700.0, "ballistic_coefficient": 0.475, "mass": 168.0,
        "diameter": 0.308, "sight_height": 2.0, "zero_distance": 100.0,
        "start": 600.0, "end": 600.0, "step": 100.0,
    });
    let omitted = bridge("card.come_ups", load.clone());
    let mut g7 = load.clone();
    g7["drag_model"] = json!("g7");
    assert_eq!(omitted, bridge("card.come_ups", g7));
    let row = &omitted["rows"][0];
    assert_eq!(format!("{:.3}", row["come_up"].as_f64().unwrap()), "3.490");
    assert_eq!(format!("{:.0}", row["velocity"].as_f64().unwrap()), "2151");

    let mut g1 = load;
    g1["drag_model"] = json!("g1");
    let card = bridge("card.come_ups", g1);
    let cli_card = cli(&[
        "come-ups",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "--sight-height",
        "2",
        "--zero-distance",
        "100",
        "--start",
        "600",
        "--end",
        "600",
        "--step",
        "100",
        "-o",
        "json",
    ]);
    let cli_row = &cli_card["data"][0];
    assert_close(&cli_row["come_up"], &card["rows"][0]["come_up"], "come_up");
    assert_close(
        &cli_row["velocity"],
        &card["rows"][0]["velocity"],
        "velocity",
    );
    assert_eq!(
        format!("{:.3}", cli_row["come_up"].as_f64().unwrap()),
        "4.349"
    );
    // 1678.5192241718764 fps until the omitted imperial pressure became the standard
    // 1013.25 hPa in 0.53.0 (it was the rounded 29.92 inHg, 1013.2075 hPa): 1678.4826321468518.
    assert_eq!(
        format!("{:.0}", cli_row["velocity"].as_f64().unwrap()),
        "1678"
    );
}

/// A `range_table` request that omits `wind_speed` and `wind_direction_deg` flies still air,
/// while the CLI's `range-table` defaults to a 10 mph full-value wind from 90°; stating the
/// CLI's wind gives the CLI's table. The card's documentation says so.
#[test]
fn an_omitted_range_table_wind_is_still_air_where_the_cli_flies_10_mph_from_90() {
    let load = json!({
        "muzzle_velocity": 2700.0, "ballistic_coefficient": 0.475, "mass": 168.0,
        "diameter": 0.308, "drag_model": "g1", "sight_height": 2.0, "zero_distance": 100.0,
        "start": 600.0, "end": 600.0, "step": 100.0,
    });
    let still = bridge("card.range_table", load.clone());
    assert_eq!(still["rows"][0]["wind_adj"].as_f64(), Some(0.0));
    let mut windy = load;
    windy["wind_speed"] = json!(10.0);
    windy["wind_direction_deg"] = json!(90.0);
    let card = bridge("card.range_table", windy);
    let cli_card = cli(&[
        "range-table",
        "-v",
        "2700",
        "-b",
        "0.475",
        "-m",
        "168",
        "-d",
        "0.308",
        "--sight-height",
        "2",
        "--zero-distance",
        "100",
        "--start",
        "600",
        "--end",
        "600",
        "--step",
        "100",
        "-o",
        "json",
    ]);
    assert_eq!(cli_card["wind_speed"].as_f64(), Some(10.0));
    assert_eq!(cli_card["wind_direction"].as_f64(), Some(90.0));
    assert_close(
        &cli_card["data"][0]["wind_adj"],
        &card["rows"][0]["wind_adj"],
        "wind_adj",
    );
    assert_ne!(cli_card["data"][0]["wind_adj"].as_f64(), Some(0.0));
}
