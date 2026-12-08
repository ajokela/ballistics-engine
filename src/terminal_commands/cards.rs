//! `come-ups`, `range-table` and `compare`: solve a load (or several) on the engine's own card
//! grid and print the card, for the installed CLI and the browser terminal alike.
//!
//! Moved here from the CLI binary unchanged, so the CLI prints exactly what it printed before
//! (pinned byte for byte by `tests/card_golden_cli.rs`) and the browser terminal prints the same
//! bytes. Each surface resolves the arguments its own way (the CLI may read a saved profile)
//! and hands the resolved values in.

use super::boxes::fixed;
use super::{CommandFormat, CommandOutput, FlownStation, UnitConverter};
use crate::adjustment::{
    adjustment_display, adjustment_unit_label, windage_adjustment_display, AdjustmentUnit,
    ClickValue,
};
use crate::card::CardRow;
use crate::cli_api::UnitSystem;
use crate::drag::DragTable;
use crate::hold_curve::{
    card_sample_max_range_m, range_not_sampled_message, run_sampled_flight_with_station_presence,
    sample_at_range, CardTruncation, CARD_SAMPLE_INTERVAL_M,
};
use crate::trajectory_sampling::TrajectorySample;
use crate::truing::fallback_bullet_length_m;
use crate::truing_dsf::DsfTable;
use crate::{BCSegmentData, BallisticInputs, DragModel, WindConditions};
use std::error::Error;
use std::fmt::Write as _;

/// The value at a card row's range, interpolated exactly at that range (MBA-1476).
///
/// Range cards used to read the sample *nearest* each requested range out of a trajectory
/// sampled on the card's own `--step` grid. That grid is anchored at zero, so a card starting
/// anywhere that is not a multiple of its step put every requested range strictly between two
/// samples, and the row then reported a neighbouring range's drop, drift, velocity and time
/// with nothing in the output to say so. Sampling is now on the engine's own
/// [`CARD_SAMPLE_INTERVAL_M`] grid, independent of the requested rows, and the value at a range
/// is interpolated exactly at that range — so a range's row is the same row on every card that
/// contains it, whatever `--start`, `--end` and `--step` were.
///
/// A range the solved flight does not span yields `None`: never a substitution, and never a
/// row quietly dropped. The card ends there, prints the rows it does have, and says so — see
/// [`CardTruncation`].
pub fn card_row_sample(
    samples: &[TrajectorySample],
    range_display: f64,
    units: UnitSystem,
) -> Option<TrajectorySample> {
    sample_at_range(
        samples,
        UnitConverter::distance_to_metric(range_display, units),
    )
}

/// The label a card prints its ranges in.
pub fn card_distance_unit(units: UnitSystem) -> &'static str {
    match units {
        UnitSystem::Imperial => "yd",
        UnitSystem::Metric => "m",
    }
}

/// Build the truncation record for a card whose row loop stopped early (MBA-1476 follow-up).
///
/// `reach_m` is the solved flight's own terminal distance, so the figure the shooter is told
/// is a property of the load and not of the `--end` they happened to type.
pub fn card_truncation(
    requested_end: f64,
    last_row: f64,
    reach_m: f64,
    units: UnitSystem,
) -> CardTruncation {
    CardTruncation {
        requested_end,
        last_row,
        reach: UnitConverter::distance_from_metric(reach_m, units),
    }
}

/// A card whose flight reaches NONE of its rows has nothing to print, so it stays a refusal
/// (MBA-1476 follow-up) — naming the first row it could not supply and how far the load flew.
pub fn card_no_rows_error(first_row: f64, reach_m: f64, units: UnitSystem) -> Box<dyn Error> {
    Box::<dyn Error>::from(range_not_sampled_message(
        first_row,
        UnitConverter::distance_from_metric(reach_m, units),
        card_distance_unit(units),
    ))
}

/// The machine-readable half of a truncated card's notice, for the JSON card surfaces. Emitted
/// ONLY on a truncated card, so an untruncated one is byte-identical to before.
pub fn card_truncation_json(truncation: &CardTruncation, units: UnitSystem) -> serde_json::Value {
    serde_json::json!({
        "requested_end": truncation.requested_end,
        "last_row": truncation.last_row,
        "reach": truncation.reach,
        "message": truncation.message(card_distance_unit(units)),
    })
}

/// The stderr line for a card that stopped short of what was asked for. stderr keeps
/// `-o csv`/`-o json` stdout machine-clean; those two formats also carry the same facts as
/// structured data ([`card_truncation_json`]), because a truncation a caller cannot detect is
/// its own silent failure.
fn card_truncated_warning(truncation: &CardTruncation, units: UnitSystem) -> String {
    format!("warning: {}", truncation.message(card_distance_unit(units)))
}

/// MBA-1410 fold-in of an MBA-1355 backlog minor: `--windage-click-value` dials only the
/// come-ups Wind column, so on a table without one ([`come_ups_wind_column`] false) it does
/// nothing, and gets the same MBA-1414 "inert flag" stderr treatment as the `--adjustment-unit`
/// no-op warning: a shooter who typos `--elevation-click-value` as `--windage-click-value`
/// finds out instead of silently getting no clicks output.
pub fn windage_click_value_noop_warning(
    windage_click_value: Option<&str>,
    wind_column: bool,
) -> Option<String> {
    windage_click_value.filter(|_| !wind_column).map(|_| {
        "warning: --windage-click-value has no effect on these come-ups (they print no Wind \
         column: nothing moves the bullet sideways); did you mean --elevation-click-value?"
            .to_string()
    })
}

/// Whether `come-ups` prints a Wind column: when anything moves the bullet sideways, a wind
/// (`wind_speed`), a deliberate POI offset to the side at the zero (`zero_poi_horizontal_m`),
/// a lateral sight offset (`sight_offset_lateral_m`) or a zero set's windage correction
/// (`zero_set_windage_bias_mil`). Through 0.52.0 come-ups took those flags and printed no
/// windage at all; a table with none of them prints as it always did.
pub fn come_ups_wind_column(
    wind_speed: f64,
    zero_poi_horizontal_m: f64,
    sight_offset_lateral_m: f64,
    zero_set_windage_bias_mil: f64,
) -> bool {
    [
        wind_speed,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        zero_set_windage_bias_mil,
    ]
    .iter()
    .any(|v| *v != 0.0)
}

/// `"{n} points, Mach {lo:.2}-{hi:.2}"`: a DSF table's points, for the "DSF table active"
/// notes. `points` empty reports Mach 0.00-0.00 rather than panicking.
pub fn dsf_table_summary(points: &[crate::truing_dsf::DsfPoint]) -> String {
    let lo = points.first().map(|p| p.mach).unwrap_or(0.0);
    let hi = points.last().map(|p| p.mach).unwrap_or(0.0);
    format!("{} points, Mach {:.2}-{:.2}", points.len(), lo, hi)
}

/// Everything `come-ups` solves and prints, resolved: display units of the run unless named in
/// metres.
#[derive(Debug, Clone)]
pub struct ComeUpsRequest {
    /// Muzzle velocity, fps / m/s.
    pub velocity: f64,
    /// Ballistic coefficient.
    pub bc: f64,
    /// Bullet mass, grains / grams.
    pub mass: f64,
    /// Bullet diameter, inches / mm.
    pub diameter: f64,
    /// Drag model the BC is referenced to.
    pub drag_model: DragModel,
    /// Zero distance, yards / metres.
    pub zero_distance: f64,
    /// First row, yards / metres.
    pub start: f64,
    /// Last row asked for, yards / metres.
    pub end: f64,
    /// Row spacing, yards / metres.
    pub step: f64,
    /// The Drop and Come-Up columns' unit.
    pub adjustment_unit: AdjustmentUnit,
    /// Turret elevation click graduation (MBA-1355): `Some` iff `adjustment_unit` is
    /// [`AdjustmentUnit::Clicks`].
    pub elevation_click: Option<ClickValue>,
    /// Turret windage click graduation for the Wind column: `Some` iff `adjustment_unit` is
    /// [`AdjustmentUnit::Clicks`].
    pub windage_click: Option<ClickValue>,
    /// Elevation-axis tracking correction factor (MBA-1358); the dial values are divided by it
    /// once, at the shared adjustment boundary. 1.0 = none.
    pub elevation_cf: f64,
    /// Windage-axis tracking correction factor; the Wind column's dial values are divided by
    /// it. 1.0 = none.
    pub windage_cf: f64,
    /// A selected zero set's elevation dial correction, mil (MBA-1360), added to the true
    /// angular need before the CF division. 0.0 = no set.
    pub zero_set_elevation_bias_mil: f64,
    /// A selected zero set's windage dial correction, mil (positive = dial RIGHT more), as
    /// [`windage_adjustment_display`] takes it. 0.0 = no set.
    pub zero_set_windage_bias_mil: f64,
    /// Sight height above bore, inches / mm.
    pub sight_height: f64,
    /// Deliberate POI offset at the zero range, metres (MBA-1359), vertical (positive = high).
    pub zero_poi_vertical_m: f64,
    /// Deliberate POI offset at the zero range, metres, horizontal (positive = right).
    pub zero_poi_horizontal_m: f64,
    /// Lateral sight-mount offset, metres (MBA-1396); the elevation table is unaffected, but
    /// the solve carries the true geometry.
    pub sight_offset_lateral_m: f64,
    /// Wind speed, mph / m/s.
    pub wind_speed: f64,
    /// Wind direction, degrees (wind-FROM: 0 = headwind, 90 = from the right).
    pub wind_direction: f64,
    /// A saved profile's velocity-BC segments (MBA-1323 Phase 2), already in engine shape.
    pub bc_segments_data: Option<Vec<BCSegmentData>>,
    /// A saved profile's Mach-Cd drag curve.
    pub custom_drag_table: Option<DragTable>,
    /// A saved profile's DSF table (MBA-1357), already validated.
    pub dsf_table: Option<DsfTable>,
}

/// `come-ups`: solve the zero and the flight on `station`'s air, and print the come-up table
/// (each row's dial value and its change from the row before) in `format`. When anything moves
/// the bullet sideways ([`come_ups_wind_column`]) each row also carries its windage, in the same
/// unit, from the same flight: a Wind column (table), a `wind_<unit>` column (CSV), a `wind`
/// member (JSON).
///
/// The air is refused up front, in the terminal's words, before any solve. A flight that
/// reaches none of the rows is an error; one that reaches some of them prints those and adds a
/// truncation warning (and, in JSON, a `truncated` block).
pub fn come_ups(
    request: ComeUpsRequest,
    station: &FlownStation,
    units: UnitSystem,
    format: CommandFormat,
) -> Result<CommandOutput, Box<dyn Error>> {
    let ComeUpsRequest {
        velocity,
        bc,
        mass,
        diameter,
        drag_model,
        zero_distance,
        start,
        end,
        step,
        adjustment_unit,
        elevation_click,
        windage_click,
        elevation_cf,
        windage_cf,
        zero_set_elevation_bias_mil,
        zero_set_windage_bias_mil,
        sight_height,
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        wind_speed,
        wind_direction,
        bc_segments_data,
        custom_drag_table,
        dsf_table,
    } = request;
    let wind_column = come_ups_wind_column(
        wind_speed,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        zero_set_windage_bias_mil,
    );
    let (temperature, pressure, humidity, altitude, station_presence) = (
        station.temperature,
        station.pressure,
        station.humidity,
        station.altitude,
        station.presence,
    );
    // Convert to metric
    let velocity_m = UnitConverter::velocity_to_metric(velocity, units);
    let mass_kg = UnitConverter::mass_to_metric(mass, units);
    let diameter_m = UnitConverter::diameter_to_metric(diameter, units);
    let sight_height_m = UnitConverter::sight_height_to_metric(sight_height, units);
    let zero_distance_m = UnitConverter::distance_to_metric(zero_distance, units);
    let temperature_c = UnitConverter::temperature_to_metric(temperature, units);
    let pressure_hpa = UnitConverter::pressure_to_metric(pressure, units);
    let altitude_m = UnitConverter::altitude_to_metric(altitude, units);
    let wind_speed_m = UnitConverter::wind_to_metric(wind_speed, units);
    let end_m = UnitConverter::distance_to_metric(end, units);

    // The zero-angle solve must use the SAME velocity-keyed BC / drag curve as the flight
    // below it (otherwise a segment or curve that changes early-flight drag would mis-zero
    // the shot) — same reasoning as the `trajectory` command's shared resolution.
    let zero_inputs = BallisticInputs {
        bc_value: bc,
        bc_type: drag_model,
        bullet_mass: mass_kg,
        muzzle_velocity: velocity_m,
        bullet_diameter: diameter_m,
        bullet_length: fallback_bullet_length_m(diameter_m, mass_kg),
        sight_height: sight_height_m,
        use_rk4: true,
        use_bc_segments: bc_segments_data.is_some(),
        bc_segments_data: bc_segments_data.clone(),
        custom_drag_table: custom_drag_table.clone(),
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        ..Default::default()
    };

    let atmosphere = crate::AtmosphericConditions {
        temperature: temperature_c,
        pressure: pressure_hpa,
        humidity,
        altitude: altitude_m,
    };
    // The air refused up front, in the terminal's words, before any solve.
    station.refuse(&atmosphere, units)?;

    let zero_angle = crate::calculate_zero_angle_with_station_presence(
        zero_inputs,
        zero_distance_m,
        sight_height_m,
        WindConditions::default(),
        atmosphere,
        station_presence,
    )
    .map_err(|e| station.flight_error(e, units))?;

    // Run trajectory with sampling
    let flight = run_sampled_flight_with_station_presence(
        velocity_m,
        bc,
        mass_kg,
        diameter_m,
        drag_model,
        sight_height_m,
        temperature_c,
        pressure_hpa,
        humidity,
        altitude_m,
        wind_speed_m,
        wind_direction, // degrees, converted internally
        // MBA-1476: at least one whole grid cell past the last row asked for — see
        // card_sample_max_range_m for why that headroom decides reachability.
        card_sample_max_range_m(end_m),
        // MBA-1476: the engine's own card grid, never the requested row spacing.
        CARD_SAMPLE_INTERVAL_M,
        zero_angle,
        bc_segments_data,
        custom_drag_table,
        dsf_table.as_ref(),
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        Some(zero_distance_m),
        station_presence,
    )
    .map_err(|e| station.flight_error(e, units))?;

    // Build output rows at the requested range intervals
    let adj_label = match adjustment_unit {
        AdjustmentUnit::Mil => "MIL",
        AdjustmentUnit::Moa => "MOA",
        AdjustmentUnit::Smoa => "SMOA",
        AdjustmentUnit::Iphy => "IPHY",
        AdjustmentUnit::Clicks => "CLICKS",
    };

    let (dist_unit, vel_unit, energy_unit) = match units {
        UnitSystem::Imperial => ("yd", "fps", "ft-lb"),
        UnitSystem::Metric => ("m", "m/s", "J"),
    };

    let mut rows: Vec<CardRow> = Vec::new();
    let mut truncation: Option<CardTruncation> = None;
    let mut current_range = start;
    let mut prev_drop_adj: f64 = 0.0;

    while current_range <= end + 0.1 {
        let Some(sample) = card_row_sample(&flight.samples, current_range, units) else {
            // MBA-1476 follow-up: the rows the flight DOES reach are still the shooter's
            // card. Stop here, print them, and say what was left out.
            let Some(last) = rows.last() else {
                return Err(card_no_rows_error(current_range, flight.reach_m, units));
            };
            truncation = Some(card_truncation(end, last.range, flight.reach_m, units));
            break;
        };
        let drop_yd = UnitConverter::distance_from_metric(sample.drop_m, units);
        // MBA-1476: the row's OWN range — the angular conversion divides by the distance
        // the row is labelled with, not by some nearby sample's.
        let drop_adj = adjustment_display(
            drop_yd,
            current_range,
            adjustment_unit,
            elevation_click,
            zero_set_elevation_bias_mil,
            elevation_cf,
        )
        .value;
        let come_up = drop_adj - prev_drop_adj;
        // The row's windage, from the same flight and at the row's own range, on the windage
        // axis's graduation, correction factor and zero-set correction.
        let wind_adj = wind_column.then(|| {
            windage_adjustment_display(
                UnitConverter::distance_from_metric(sample.wind_drift_m, units),
                current_range,
                adjustment_unit,
                windage_click,
                zero_set_windage_bias_mil,
                windage_cf,
            )
            .value
        });

        rows.push(CardRow {
            range: current_range,
            drop_linear: None,
            drop_adj: Some(drop_adj),
            come_up: Some(come_up),
            wind_linear: None,
            wind_adj,
            velocity: Some(UnitConverter::velocity_from_metric(
                sample.velocity_mps,
                units,
            )),
            energy: Some(UnitConverter::energy_from_metric(sample.energy_j, units)),
            time: Some(sample.time_s),
            lead_adj: None,
            wind_columns: Vec::new(),
        });

        prev_drop_adj = drop_adj;
        current_range += step;
    }

    let mut out = String::new();
    match format {
        CommandFormat::Json => {
            let json_rows: Vec<serde_json::Value> = rows
                .iter()
                .map(|r| {
                    let mut row = serde_json::json!({
                        "range": r.range,
                        "drop": r.drop_adj,
                        "come_up": r.come_up,
                        "velocity": r.velocity,
                        "energy": r.energy,
                        "time": r.time,
                    });
                    if let Some(wind) = r.wind_adj {
                        row["wind"] = serde_json::json!(wind);
                    }
                    row
                })
                .collect();
            let mut json = serde_json::json!({
                "zero_distance": zero_distance,
                "adjustment_unit": adj_label,
                "distance_unit": dist_unit,
                "velocity_unit": vel_unit,
                "energy_unit": energy_unit,
                "data": json_rows,
            });
            if let Some(truncation) = &truncation {
                json["truncated"] = card_truncation_json(truncation, units);
            }
            writeln!(out, "{}", serde_json::to_string_pretty(&json)?)?;
        }
        CommandFormat::Csv => {
            let wind_header = if wind_column {
                format!(",wind_{}", adj_label.to_lowercase())
            } else {
                String::new()
            };
            writeln!(
                out,
                "range_{},drop_{},come_up_{},velocity_{},energy_{},time_s{}",
                dist_unit,
                adj_label.to_lowercase(),
                adj_label.to_lowercase(),
                vel_unit,
                energy_unit,
                wind_header
            )?;
            // MBA-1355: clicks are whole numbers — drop the 3-decimal formatting used by
            // every angular unit so a clicks CSV doesn't print "10.000".
            let is_clicks = matches!(adjustment_unit, AdjustmentUnit::Clicks);
            for r in &rows {
                let wind_cell = match r.wind_adj {
                    Some(wind) if is_clicks => format!(",{wind:.0}"),
                    Some(wind) => format!(",{wind:.3}"),
                    None => String::new(),
                };
                if is_clicks {
                    writeln!(
                        out,
                        "{:.0},{:.0},{:.0},{:.0},{:.0},{:.3}{}",
                        r.range,
                        r.drop_adj.unwrap(),
                        r.come_up.unwrap(),
                        r.velocity.unwrap(),
                        r.energy.unwrap(),
                        r.time.unwrap(),
                        wind_cell
                    )?;
                } else {
                    writeln!(
                        out,
                        "{:.0},{:.3},{:.3},{:.0},{:.0},{:.3}{}",
                        r.range,
                        r.drop_adj.unwrap(),
                        r.come_up.unwrap(),
                        r.velocity.unwrap(),
                        r.energy.unwrap(),
                        r.time.unwrap(),
                        wind_cell
                    )?;
                }
            }
        }
        CommandFormat::Table | CommandFormat::Pdf => {
            writeln!(out)?;
            writeln!(
                out,
                "Come-Up Table (zero: {:.0} {}, {})",
                zero_distance, dist_unit, adj_label
            )?;
            // MBA-1355 Task 2 fix pass: the Drop column's border/data width grows with
            // the adjustment label so "Drop (SMOA)"/"Drop (IPHY)" (4 chars) and
            // "Drop (CLICKS)" (6 chars) no longer overflow the original 3-char-label
            // (MIL/MOA) column. MIL/MOA keep the original 10-wide column exactly —
            // `come_up_drop_label_width` floors at 3 — so `default_trajectory_header_is_stable`
            // stays byte-identical.
            let drop_label_w = come_up_drop_label_width(adj_label);
            let drop_dashes = "─".repeat(drop_label_w + 7);
            let ten = "─".repeat(10);
            // The Wind column, when there is one, is as wide as the Drop column, in the same
            // unit, after the others so every other column keeps its place.
            let (wind_top, wind_mid, wind_bottom) = if wind_column {
                (
                    format!("┬{drop_dashes}"),
                    format!("┼{drop_dashes}"),
                    format!("┴{drop_dashes}"),
                )
            } else {
                (String::new(), String::new(), String::new())
            };
            writeln!(
                out,
                "┌{ten}┬{drop_dashes}┬{ten}┬{ten}┬{ten}┬{ten}{wind_top}┐"
            )?;
            let mut header = come_up_header_line(dist_unit, adj_label, vel_unit);
            if wind_column {
                header.push_str(&format!("Wind ({adj_label:>drop_label_w$})│"));
            }
            writeln!(out, "{header}")?;
            writeln!(
                out,
                "├{ten}┼{drop_dashes}┼{ten}┼{ten}┼{ten}┼{ten}{wind_mid}┤"
            )?;
            // MBA-1355: clicks are whole numbers — the Drop/Come-Up columns drop the
            // 3-decimal formatting used by every angular unit so the table shows clean
            // integer click counts instead of e.g. "10.000".
            let is_clicks = matches!(adjustment_unit, AdjustmentUnit::Clicks);
            let drop_field_w = drop_label_w + 6;
            for (i, r) in rows.iter().enumerate() {
                let mut line = come_up_row_line(r, i, is_clicks, drop_field_w);
                if let Some(wind) = r.wind_adj {
                    let cell = fixed(wind, if is_clicks { 0 } else { 3 });
                    line.push_str(&format!("{cell:>drop_field_w$} │"));
                }
                writeln!(out, "{line}")?;
            }
            writeln!(
                out,
                "└{ten}┴{drop_dashes}┴{ten}┴{ten}┴{ten}┴{ten}{wind_bottom}┘"
            )?;
            if wind_column {
                writeln!(
                    out,
                    "Wind ({adj_label}): + = the bullet drifts RIGHT (hold or dial LEFT)."
                )?;
            }

            // MBA-1357: table-output-only note that a saved profile's DSF table was
            // applied — the Drop/Come-Up columns above already reflect it (scaled inside
            // run_sampled_trajectory, for every output format). JSON/CSV get no
            // equivalent text or top-level field (purity rule).
            if let Some(table) = dsf_table.as_ref() {
                writeln!(
                    out,
                    "DSF table active ({})",
                    dsf_table_summary(table.points())
                )?;
            }
        }
    }

    Ok(CommandOutput {
        stdout: out,
        warnings: truncation
            .iter()
            .map(|truncation| card_truncated_warning(truncation, units))
            .collect(),
    })
}

/// Width of the Drop column's `(LABEL)` slot: the original 3-char assumption (MIL/MOA)
/// floors it, so those two keep the exact pre-existing 10-wide column; SMOA/IPHY (4
/// chars) and CLICKS (6 chars) widen it so the label doesn't overflow the border
/// (MBA-1355 Task 2 fix pass).
pub fn come_up_drop_label_width(adj_label: &str) -> usize {
    adj_label.len().max(3)
}

/// Come-ups Table header line, extracted so its exact text for the default unit can be
/// pinned by a test without spinning up the whole CLI (MBA-1355 regression guard: a
/// future Clicks-formatting change must not silently reformat the existing MIL/MOA/
/// SMOA/IPHY header). Its column edges are the box character `│`, like every other line of
/// the table (the first two were an ASCII `|` until 0.51.0).
pub fn come_up_header_line(dist_unit: &str, adj_label: &str, vel_unit: &str) -> String {
    let w = come_up_drop_label_width(adj_label);
    format!(
        "│Range ({:>2})│Drop ({:>w$})│Come-Up   │ Vel ({:>3})│Energy    │ Time (s) │",
        dist_unit,
        adj_label,
        vel_unit,
        w = w
    )
}

/// Come-ups Table data row, extracted (0.33.0 decision-support Task 9) so the
/// range/drop/come-up/velocity/energy/time column wiring is unit-testable without
/// spinning up the whole CLI. `i == 0` prints the em-dash placeholder in the Come-Up
/// column (there is no prior row to compute a come-up from).
pub fn come_up_row_line(r: &CardRow, i: usize, is_clicks: bool, drop_field_w: usize) -> String {
    let drop_adj = r.drop_adj.unwrap();
    // `fixed`: the zero row reads 0.000, never -0.000.
    let drop_str = if is_clicks {
        format!("{:>drop_field_w$}", fixed(drop_adj, 0))
    } else {
        format!("{:>drop_field_w$}", fixed(drop_adj, 3))
    };
    // `come_up` is only unwrapped in the branches that actually read it: the i == 0 row has
    // no prior row to compute a come-up from and never touches the value, so a `None` there
    // (unlike every other row, which `adaptive_card`/the come-ups loop always populates) must
    // not panic on a value this branch is about to discard anyway.
    let come_up_str = if i == 0 {
        "    —     ".to_string()
    } else if is_clicks {
        format!("{:>9} ", fixed(r.come_up.unwrap(), 0))
    } else {
        format!("{:>9} ", fixed(r.come_up.unwrap(), 3))
    };
    format!(
        "│{:>9.0} │{} │{}│{:>9.0} │{:>9.0} │{:>9.3} │",
        r.range,
        drop_str,
        come_up_str,
        r.velocity.unwrap(),
        r.energy.unwrap(),
        r.time.unwrap()
    )
}

/// Everything `range-table` solves and prints, resolved: display units of the run unless
/// named in metres.
#[derive(Debug, Clone)]
pub struct RangeTableRequest {
    /// Muzzle velocity, fps / m/s.
    pub velocity: f64,
    /// Ballistic coefficient.
    pub bc: f64,
    /// Bullet mass, grains / grams.
    pub mass: f64,
    /// Bullet diameter, inches / mm.
    pub diameter: f64,
    /// Drag model the BC is referenced to.
    pub drag_model: DragModel,
    /// Zero distance, yards / metres.
    pub zero_distance: f64,
    /// First row, yards / metres.
    pub start: f64,
    /// Last row asked for, yards / metres.
    pub end: f64,
    /// Row spacing, yards / metres.
    pub step: f64,
    /// Wind speed, mph / m/s.
    pub wind_speed: f64,
    /// Wind direction, degrees (wind-FROM: 0 = headwind, 90 = from the right).
    pub wind_direction: f64,
    /// The Drop column's dial unit (the elevation axis).
    pub adjustment_unit: AdjustmentUnit,
    /// The Wind column's dial unit (MBA-1410), already resolved against `adjustment_unit`.
    pub windage_unit: AdjustmentUnit,
    /// Turret elevation click graduation: `Some` iff `adjustment_unit` is clicks.
    pub elevation_click: Option<ClickValue>,
    /// Turret windage click graduation: `Some` iff the windage axis is clicks.
    pub windage_click: Option<ClickValue>,
    /// Elevation tracking correction factor (MBA-1358); Drop dial values are divided by it.
    pub elevation_cf: f64,
    /// Windage tracking correction factor; Wind dial values are divided by it.
    pub windage_cf: f64,
    /// A selected zero set's elevation dial correction, mil (MBA-1360). 0.0 = no set.
    pub zero_set_elevation_bias_mil: f64,
    /// A selected zero set's windage dial correction, mil. 0.0 = no set.
    pub zero_set_windage_bias_mil: f64,
    /// Sight height above bore, inches / mm.
    pub sight_height: f64,
    /// Deliberate POI offset at the zero range, metres, vertical (positive = high).
    pub zero_poi_vertical_m: f64,
    /// Deliberate POI offset at the zero range, metres, horizontal (positive = right).
    pub zero_poi_horizontal_m: f64,
    /// Lateral sight-mount offset, metres (positive = sight right of bore).
    pub sight_offset_lateral_m: f64,
}

/// `range-table`: solve the zero, a flight with the wind (for drift) and one without (for
/// drop), and print each row's drop, wind, velocity, energy and time of flight in `format`.
///
/// The air is refused up front, before any solve. A flight that reaches none of the rows is an
/// error; one that reaches some of them prints those and adds a truncation warning.
pub fn range_table(
    request: RangeTableRequest,
    station: &FlownStation,
    units: UnitSystem,
    format: CommandFormat,
) -> Result<CommandOutput, Box<dyn Error>> {
    let RangeTableRequest {
        velocity,
        bc,
        mass,
        diameter,
        drag_model,
        zero_distance,
        start,
        end,
        step,
        wind_speed,
        wind_direction,
        adjustment_unit,
        windage_unit,
        elevation_click,
        windage_click,
        elevation_cf,
        windage_cf,
        zero_set_elevation_bias_mil,
        zero_set_windage_bias_mil,
        sight_height,
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
    } = request;
    let (temperature, pressure, humidity, altitude, station_presence) = (
        station.temperature,
        station.pressure,
        station.humidity,
        station.altitude,
        station.presence,
    );
    // Convert to metric
    let velocity_m = UnitConverter::velocity_to_metric(velocity, units);
    let mass_kg = UnitConverter::mass_to_metric(mass, units);
    let diameter_m = UnitConverter::diameter_to_metric(diameter, units);
    let sight_height_m = UnitConverter::sight_height_to_metric(sight_height, units);
    let zero_distance_m = UnitConverter::distance_to_metric(zero_distance, units);
    let temperature_c = UnitConverter::temperature_to_metric(temperature, units);
    let pressure_hpa = UnitConverter::pressure_to_metric(pressure, units);
    let altitude_m = UnitConverter::altitude_to_metric(altitude, units);
    let wind_speed_m = UnitConverter::wind_to_metric(wind_speed, units);
    let end_m = UnitConverter::distance_to_metric(end, units);

    // Calculate zero angle (no wind for clean zero)
    let zero_inputs = BallisticInputs {
        bc_value: bc,
        bc_type: drag_model,
        bullet_mass: mass_kg,
        muzzle_velocity: velocity_m,
        bullet_diameter: diameter_m,
        bullet_length: fallback_bullet_length_m(diameter_m, mass_kg),
        sight_height: sight_height_m,
        use_rk4: true,
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        ..Default::default()
    };

    let atmosphere = crate::AtmosphericConditions {
        temperature: temperature_c,
        pressure: pressure_hpa,
        humidity,
        altitude: altitude_m,
    };
    // The air refused up front, in the terminal's words, before any solve.
    station.refuse(&atmosphere, units)?;

    let zero_angle = crate::calculate_zero_angle_with_station_presence(
        zero_inputs,
        zero_distance_m,
        sight_height_m,
        WindConditions::default(),
        atmosphere,
        station_presence,
    )
    .map_err(|e| station.flight_error(e, units))?;

    // Run trajectory WITH wind (for wind drift values)
    // range-table does not yet consume saved-profile bc_segments/drag_curve (MBA-1323
    // Phase 2 follow-up) — see CLI_USAGE.md's a7p import section.
    let wind_flight = run_sampled_flight_with_station_presence(
        velocity_m,
        bc,
        mass_kg,
        diameter_m,
        drag_model,
        sight_height_m,
        temperature_c,
        pressure_hpa,
        humidity,
        altitude_m,
        wind_speed_m,
        wind_direction,
        // MBA-1476: at least one whole grid cell past the last row asked for — see
        // card_sample_max_range_m for why that headroom decides reachability.
        card_sample_max_range_m(end_m),
        // MBA-1476: the engine's own card grid, never the requested row spacing.
        CARD_SAMPLE_INTERVAL_M,
        zero_angle,
        None,
        None,
        None,
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        Some(zero_distance_m),
        station_presence,
    )
    .map_err(|e| station.flight_error(e, units))?;

    // Run trajectory WITHOUT wind (for pure drop)
    let no_wind_flight = run_sampled_flight_with_station_presence(
        velocity_m,
        bc,
        mass_kg,
        diameter_m,
        drag_model,
        sight_height_m,
        temperature_c,
        pressure_hpa,
        humidity,
        altitude_m,
        0.0,
        0.0,
        // MBA-1476: at least one whole grid cell past the last row asked for — see
        // card_sample_max_range_m for why that headroom decides reachability.
        card_sample_max_range_m(end_m),
        // MBA-1476: the engine's own card grid, never the requested row spacing.
        CARD_SAMPLE_INTERVAL_M,
        zero_angle,
        None,
        None,
        None,
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
        Some(zero_distance_m),
        station_presence,
    )
    .map_err(|e| station.flight_error(e, units))?;

    // Build output rows. MBA-1410: Drop is the elevation axis, Wind the (possibly
    // different) windage axis.
    let elev_label = adjustment_unit_label(adjustment_unit);
    let wind_label = adjustment_unit_label(windage_unit);

    let (dist_unit, vel_unit, energy_unit, drop_unit, wind_unit_label) = match units {
        UnitSystem::Imperial => ("yd", "fps", "ft-lb", "in", "mph"),
        UnitSystem::Metric => ("m", "m/s", "J", "mm", "m/s"),
    };

    // Both flights feed every row, so the card can only run as far as the shorter of them.
    let reach_m = wind_flight.reach_m.min(no_wind_flight.reach_m);

    let mut rows: Vec<CardRow> = Vec::new();
    let mut truncation: Option<CardTruncation> = None;
    let mut current_range = start;

    while current_range <= end + 0.1 {
        let (Some(nw), Some(w)) = (
            card_row_sample(&no_wind_flight.samples, current_range, units),
            card_row_sample(&wind_flight.samples, current_range, units),
        ) else {
            // MBA-1476 follow-up: the rows the flight DOES reach are still the shooter's
            // card. Stop here, print them, and say what was left out.
            let Some(last) = rows.last() else {
                return Err(card_no_rows_error(current_range, reach_m, units));
            };
            truncation = Some(card_truncation(end, last.range, reach_m, units));
            break;
        };
        // MBA-1476: the row's OWN range on both axes.
        let range_display = current_range;

        let drop_linear = match units {
            UnitSystem::Imperial => nw.drop_m / 0.0254,
            UnitSystem::Metric => nw.drop_m * 1000.0,
        };

        let drop_yd = UnitConverter::distance_from_metric(nw.drop_m, units);
        let drop_adj = adjustment_display(
            drop_yd,
            range_display,
            adjustment_unit,
            elevation_click,
            zero_set_elevation_bias_mil,
            elevation_cf,
        )
        .value;

        let wind_linear = match units {
            UnitSystem::Imperial => w.wind_drift_m / 0.0254,
            UnitSystem::Metric => w.wind_drift_m * 1000.0,
        };

        let drift_yd = UnitConverter::distance_from_metric(w.wind_drift_m, units);
        let wind_adj = windage_adjustment_display(
            drift_yd,
            range_display,
            windage_unit,
            windage_click,
            zero_set_windage_bias_mil,
            windage_cf,
        )
        .value;

        rows.push(CardRow {
            range: current_range,
            drop_linear: Some(drop_linear),
            drop_adj: Some(drop_adj),
            come_up: None,
            wind_linear: Some(wind_linear),
            wind_adj: Some(wind_adj),
            velocity: Some(UnitConverter::velocity_from_metric(nw.velocity_mps, units)),
            energy: Some(UnitConverter::energy_from_metric(nw.energy_j, units)),
            time: Some(nw.time_s),
            lead_adj: None,
            wind_columns: Vec::new(),
        });

        current_range += step;
    }

    let mut out = String::new();
    match format {
        CommandFormat::Json => {
            let json_rows: Vec<serde_json::Value> = rows
                .iter()
                .map(|r| {
                    serde_json::json!({
                        "range": r.range,
                        "drop": r.drop_linear,
                        "drop_adj": r.drop_adj,
                        "wind_drift": r.wind_linear,
                        "wind_adj": r.wind_adj,
                        "velocity": r.velocity,
                        "energy": r.energy,
                        "time": r.time,
                    })
                })
                .collect();
            let mut json = serde_json::json!({
                "zero_distance": zero_distance,
                "wind_speed": wind_speed,
                "wind_direction": wind_direction,
                // "adjustment_unit" kept for backward compatibility (== the elevation
                // axis, i.e. byte-identical to pre-MBA-1410 output).
                "adjustment_unit": elev_label,
                "distance_unit": dist_unit,
                "velocity_unit": vel_unit,
                "energy_unit": energy_unit,
                "drop_unit": drop_unit,
                "data": json_rows,
            });
            // Tier 2 review I2 fix: "windage_unit" is additive and must only appear when
            // --windage-unit actually diverged from the elevation axis, matching
            // MBA-1402's skip_serializing_if pattern -- otherwise every default-path
            // range-table run (no --windage-unit) would gain an unconditional new key
            // relative to the merge base.
            if windage_unit != adjustment_unit {
                json["windage_unit"] = serde_json::json!(wind_label);
            }
            if let Some(truncation) = &truncation {
                json["truncated"] = card_truncation_json(truncation, units);
            }
            writeln!(out, "{}", serde_json::to_string_pretty(&json)?)?;
        }
        CommandFormat::Csv => {
            writeln!(
                out,
                "range_{},drop_{},drop_{},wind_{},wind_{},velocity_{},energy_{},tof_s",
                dist_unit,
                drop_unit,
                elev_label.to_lowercase(),
                drop_unit,
                wind_label.to_lowercase(),
                vel_unit,
                energy_unit
            )?;
            for r in &rows {
                writeln!(
                    out,
                    "{:.0},{:.1},{:.3},{:.1},{:.2},{:.0},{:.0},{:.2}",
                    r.range,
                    r.drop_linear.unwrap(),
                    r.drop_adj.unwrap(),
                    r.wind_linear.unwrap(),
                    r.wind_adj.unwrap(),
                    r.velocity.unwrap(),
                    r.energy.unwrap(),
                    r.time.unwrap()
                )?;
            }
        }
        CommandFormat::Table | CommandFormat::Pdf => {
            writeln!(out)?;
            writeln!(
                out,
                "Range Table (zero: {:.0} {}, {:.0} {} crosswind)",
                zero_distance, dist_unit, wind_speed, wind_unit_label
            )?;
            writeln!(
                out,
                "┌───────┬─────────┬─────────┬─────────┬─────────┬─────────┬─────────┬───────┐"
            )?;
            writeln!(
                out,
                "│Range  │Drop     │Drop     │Wind     │Wind     │Vel      │Energy   │ToF    │"
            )?;
            writeln!(
                out,
                "{}",
                range_table_unit_line(
                    dist_unit,
                    drop_unit,
                    &elev_label,
                    &wind_label,
                    vel_unit,
                    energy_unit
                )
            )?;
            writeln!(
                out,
                "├───────┼─────────┼─────────┼─────────┼─────────┼─────────┼─────────┼───────┤"
            )?;
            for r in &rows {
                writeln!(out, "{}", range_table_row_line(r))?;
            }
            writeln!(
                out,
                "└───────┴─────────┴─────────┴─────────┴─────────┴─────────┴─────────┴───────┘"
            )?;
        }
    }

    Ok(CommandOutput {
        stdout: out,
        warnings: truncation
            .iter()
            .map(|truncation| card_truncated_warning(truncation, units))
            .collect(),
    })
}

/// The Range Table's column widths, inside the borders: the range and time columns 7, the six
/// between them 9. [`range_table_row_line`] fills exactly these.
const RANGE_TABLE_WIDTHS: [usize; 8] = [7, 9, 9, 9, 9, 9, 9, 7];

/// The Range Table's second header line, the units under each column title: `(yd)`, `(in)`,
/// the elevation and windage dial labels, `(fps)`, `(ft-lb)`, `(s)`. Each label is padded to its
/// column, so a longer one (`(ft-lb)`, `(SMOA)`, `(CLICKS)`) no longer pushes the line's right
/// border out of line with the rows. The adaptive card prints the same header.
pub fn range_table_unit_line(
    dist_unit: &str,
    drop_unit: &str,
    elevation_label: &str,
    windage_label: &str,
    vel_unit: &str,
    energy_unit: &str,
) -> String {
    super::boxes::grid_row(
        &[
            format!("({dist_unit:>2})"),
            format!("({drop_unit:>2})"),
            format!("({elevation_label:>3})"),
            format!("({drop_unit:>2})"),
            format!("({windage_label:>3})"),
            format!("({vel_unit:>3})"),
            format!("({energy_unit:>4})"),
            "(s)".to_string(),
        ],
        &RANGE_TABLE_WIDTHS,
    )
}

/// Range Table data row, extracted (0.33.0 decision-support Task 9) so the range/drop-
/// linear/drop-adj/wind-linear/wind-adj/velocity/energy/time column wiring is
/// unit-testable without spinning up the whole CLI (a `drop_adj`<->`wind_adj` swap here
/// must fail the CLI's `card_row_sentinel_tests`, since the two columns sit right next to
/// each other).
pub fn range_table_row_line(r: &CardRow) -> String {
    // `fixed`: a drop or wind that rounds to zero reads unsigned, never -0.0.
    format!(
        "│{:>6.0} │{:>8} │{:>8} │{:>8} │{:>8} │{:>8.0} │{:>8.0} │{:>6.2} │",
        r.range,
        fixed(r.drop_linear.unwrap(), 1),
        fixed(r.drop_adj.unwrap(), 3),
        fixed(r.wind_linear.unwrap(), 1),
        fixed(r.wind_adj.unwrap(), 2),
        r.velocity.unwrap(),
        r.energy.unwrap(),
        r.time.unwrap()
    )
}

/// One load in a `compare` run, in DISPLAY units per the run's `--units`.
/// `bc_segments_data`/`custom_drag_table` come only from saved profiles (inline `--load` specs
/// are scalar-BC by design) and are threaded into BOTH the zero solve and the sampled runs so
/// the zero uses the same drag physics (MBA-735).
#[derive(Debug, Clone)]
pub struct CompareLoad {
    /// The load's name as printed.
    pub name: String,
    /// Drag model the BC is referenced to.
    pub drag_model: DragModel,
    /// Ballistic coefficient.
    pub bc: f64,
    /// Bullet mass, grains / grams.
    pub mass: f64,
    /// Muzzle velocity, fps / m/s.
    pub velocity: f64,
    /// Bullet diameter, inches / mm.
    pub diameter: f64,
    /// A saved profile's velocity-BC segments.
    pub bc_segments_data: Option<Vec<BCSegmentData>>,
    /// A saved profile's Mach-Cd drag curve.
    pub custom_drag_table: Option<DragTable>,
    /// The air a load from a saved profile flies (its stored weather, each typed flag winning);
    /// `None` for a `--load` spec, which flies the shared typed-or-default air.
    pub air: Option<FlownStation>,
}

/// Parse a `--load` spec: `NAME:DRAG:BC:MASS:VELOCITY[:DIAMETER]` (MBA-735).
/// Follows the `--wind-segment` colon convention; all numbers are display units.
pub fn parse_compare_load_spec(
    spec: &str,
    units: UnitSystem,
) -> Result<CompareLoad, Box<dyn Error>> {
    let parts: Vec<&str> = spec.split(':').collect();
    if parts.len() != 5 && parts.len() != 6 {
        return Err(format!(
            "invalid --load '{spec}': expected NAME:DRAG:BC:MASS:VELOCITY[:DIAMETER] \
             (5 or 6 colon-separated fields; NAME must not contain ':')"
        )
        .into());
    }
    let name = parts[0].trim();
    if name.is_empty() {
        return Err(format!("invalid --load '{spec}': NAME is empty").into());
    }
    let drag_model = DragModel::from_str(parts[1].trim()).ok_or_else(|| {
        format!(
            "invalid --load '{spec}': DRAG '{}' is not a recognized drag model \
             (g1, g2, g5, g6, g7, g8, gi, gs, ra4)",
            parts[1].trim()
        )
    })?;
    let num = |i: usize, field: &str| -> Result<f64, Box<dyn Error>> {
        let v: f64 = parts[i].trim().parse().map_err(|_| {
            format!(
                "invalid --load '{spec}': {field} '{}' is not a number",
                parts[i]
            )
        })?;
        if !v.is_finite() || v <= 0.0 {
            return Err(format!("invalid --load '{spec}': {field} must be finite and > 0").into());
        }
        Ok(v)
    };
    let bc = num(2, "BC")?;
    let mass = num(3, "MASS")?;
    let velocity = num(4, "VELOCITY")?;
    let diameter = if parts.len() == 6 {
        num(5, "DIAMETER")?
    } else {
        match units {
            UnitSystem::Imperial => 0.308,
            UnitSystem::Metric => 7.82,
        }
    };
    Ok(CompareLoad {
        name: name.to_string(),
        drag_model,
        bc,
        mass,
        velocity,
        diameter,
        bc_segments_data: None,
        custom_drag_table: None,
        air: None,
    })
}

/// The shape every `compare` run must have before anything is solved: 2 to 8 loads and a
/// `--start` short of `--end`. `saved_profiles` says whether the terminal takes a load from a
/// saved profile (the CLI's `--profile`), so a refusal names only the flags it has.
pub fn check_compare_loads(
    loads: usize,
    start: f64,
    end: f64,
    saved_profiles: bool,
) -> Result<(), String> {
    if loads < 2 {
        return Err(if saved_profiles {
            "compare needs at least 2 loads (via --load and/or --profile)".into()
        } else {
            "compare needs at least 2 loads (via --load)".into()
        });
    }
    if loads > 8 {
        return Err("compare supports at most 8 loads".into());
    }
    if start >= end {
        return Err("--start must be less than --end".into());
    }
    Ok(())
}

/// Everything `compare` solves and prints besides the loads' air, resolved: display units of
/// the run unless named in metres. The conditions are shared by every load.
#[derive(Debug, Clone)]
pub struct CompareRequest {
    /// The loads, the first being the delta baseline.
    pub loads: Vec<CompareLoad>,
    /// Shared zero distance, yards / metres; every load is zeroed at it independently.
    pub zero_distance: f64,
    /// First row, yards / metres.
    pub start: f64,
    /// Last row asked for, yards / metres.
    pub end: f64,
    /// Row spacing, yards / metres.
    pub step: f64,
    /// Wind speed, mph / m/s.
    pub wind_speed: f64,
    /// Wind direction, degrees (wind-FROM).
    pub wind_direction: f64,
    /// The Drop column's dial unit (the elevation axis).
    pub adjustment_unit: AdjustmentUnit,
    /// The Drift column's dial unit (MBA-1410), already resolved.
    pub windage_unit: AdjustmentUnit,
    /// Turret elevation click graduation: `Some` iff `adjustment_unit` is clicks.
    pub elevation_click: Option<ClickValue>,
    /// Turret windage click graduation: `Some` iff the windage axis is clicks.
    pub windage_click: Option<ClickValue>,
    /// Elevation tracking correction factor, every load.
    pub elevation_cf: f64,
    /// Windage tracking correction factor, every load.
    pub windage_cf: f64,
    /// Sight height above bore, inches / mm, every load.
    pub sight_height: f64,
    /// Deliberate POI offset at the zero range, metres, vertical, every load.
    pub zero_poi_vertical_m: f64,
    /// Deliberate POI offset at the zero range, metres, horizontal, every load.
    pub zero_poi_horizontal_m: f64,
    /// Lateral sight-mount offset, metres, every load.
    pub sight_offset_lateral_m: f64,
}

/// `compare`: zero every load independently at the shared zero distance, fly each through the
/// same wind, and print them side by side, with per-row deltas against the first load in JSON.
/// Rows mirror `range-table` (pure drop from a no-wind pass, drift from the wind pass).
///
/// A `--load` spec flies `shared_air`; a load from a saved profile flies its own
/// ([`CompareLoad::air`]). Every load's air is refused up front. When the loads fly different
/// air, a note saying so is pushed onto `notes` before anything is solved (the CLI prints it to
/// stderr whether or not the run then succeeds). `-o pdf` is refused once the loads are solved.
pub fn compare(
    request: CompareRequest,
    shared_air: &FlownStation,
    units: UnitSystem,
    format: CommandFormat,
    notes: &mut Vec<String>,
) -> Result<CommandOutput, Box<dyn Error>> {
    let CompareRequest {
        loads,
        zero_distance,
        start,
        end,
        step,
        wind_speed,
        wind_direction,
        adjustment_unit,
        windage_unit,
        elevation_click,
        windage_click,
        elevation_cf,
        windage_cf,
        sight_height,
        zero_poi_vertical_m,
        zero_poi_horizontal_m,
        sight_offset_lateral_m,
    } = request;
    // Shared conditions in metric
    let sight_height_m = UnitConverter::sight_height_to_metric(sight_height, units);
    let zero_distance_m = UnitConverter::distance_to_metric(zero_distance, units);
    let wind_speed_m = UnitConverter::wind_to_metric(wind_speed, units);
    let end_m = UnitConverter::distance_to_metric(end, units);

    // The air each load flies, and the first load's (the delta baseline's), which the
    // conditions block reports. A load that flies other air reports its own.
    let air_of = |load: &CompareLoad| -> FlownStation {
        load.air.clone().unwrap_or_else(|| shared_air.clone())
    };
    let baseline_air = loads.first().map_or_else(|| shared_air.clone(), air_of);
    let (temperature, pressure, humidity, altitude) = (
        baseline_air.temperature,
        baseline_air.pressure,
        baseline_air.humidity,
        baseline_air.altitude,
    );
    // Every load's air refused up front, in the terminal's words, before any solve.
    for load in &loads {
        let air = air_of(load);
        air.refuse(&air.metric(units), units)?;
    }
    if loads
        .iter()
        .any(|load| !air_of(load).same_air(&baseline_air))
    {
        let each: Vec<String> = loads
            .iter()
            .map(|load| format!("'{}' {}", load.name, air_of(load).summary(units)))
            .collect();
        notes.push(format!(
            "note: the loads fly different air, because a saved profile flies its stored weather \
             for each of --temperature, --pressure, --humidity and --altitude not typed: {}",
            each.join("; ")
        ));
    }

    // Thin per-load result: the shared `ranges` grid below indexes both `rows` here and
    // every other load's `rows` identically, so `results[li].rows[ri]` is load `li` at
    // `ranges[ri]` (used by the delta-vs-baseline JSON and the Table/CSV writers).
    struct LoadRows {
        name: String,
        rows: Vec<CardRow>,
    }

    // The shared range grid (display units)
    let mut ranges: Vec<f64> = Vec::new();
    let mut r = start;
    while r <= end + 0.1 {
        ranges.push(r);
        r += step;
    }

    let mut results: Vec<LoadRows> = Vec::new();
    // Parallel to `results`/`loads` (one push per loop iteration below): CardRow has no
    // slot for a per-load scalar like the zero angle, so it stays out-of-band here.
    let mut zero_angles_deg: Vec<f64> = Vec::new();
    // Likewise parallel: how far each load's flight actually got (meters), so a card trimmed
    // to the shortest column can quote the reach of the load that set it.
    let mut reaches_m: Vec<f64> = Vec::new();
    for load in &loads {
        let air = air_of(load);
        let atmosphere = air.metric(units);
        let station_presence = air.presence;
        let (temperature_c, pressure_hpa, humidity, altitude_m) = (
            atmosphere.temperature,
            atmosphere.pressure,
            atmosphere.humidity,
            atmosphere.altitude,
        );
        let velocity_m = UnitConverter::velocity_to_metric(load.velocity, units);
        let mass_kg = UnitConverter::mass_to_metric(load.mass, units);
        let diameter_m = UnitConverter::diameter_to_metric(load.diameter, units);

        let zero_inputs = BallisticInputs {
            bc_value: load.bc,
            bc_type: load.drag_model,
            bullet_mass: mass_kg,
            muzzle_velocity: velocity_m,
            bullet_diameter: diameter_m,
            bullet_length: fallback_bullet_length_m(diameter_m, mass_kg),
            sight_height: sight_height_m,
            use_rk4: true,
            // The zero must use the same drag physics as the trajectory runs below.
            use_bc_segments: load.bc_segments_data.is_some(),
            bc_segments_data: load.bc_segments_data.clone(),
            custom_drag_table: load.custom_drag_table.clone(),
            zero_poi_vertical_m,
            zero_poi_horizontal_m,
            sight_offset_lateral_m,
            ..Default::default()
        };
        let zero_angle = crate::calculate_zero_angle_with_station_presence(
            zero_inputs,
            zero_distance_m,
            sight_height_m,
            WindConditions::default(),
            atmosphere.clone(),
            station_presence,
        )
        .map_err(|e| air.flight_error(e, units))
        .map_err(|e| format!("load '{}': zeroing failed: {e}", load.name))?;

        let wind_flight = run_sampled_flight_with_station_presence(
            velocity_m,
            load.bc,
            mass_kg,
            diameter_m,
            load.drag_model,
            sight_height_m,
            temperature_c,
            pressure_hpa,
            humidity,
            altitude_m,
            wind_speed_m,
            wind_direction,
            // MBA-1476: at least one whole grid cell past the last row asked for — see
            // card_sample_max_range_m for why that headroom decides reachability.
            card_sample_max_range_m(end_m),
            // MBA-1476: the engine's own card grid, never the requested row spacing.
            CARD_SAMPLE_INTERVAL_M,
            zero_angle,
            load.bc_segments_data.clone(),
            load.custom_drag_table.clone(),
            None,
            zero_poi_vertical_m,
            zero_poi_horizontal_m,
            sight_offset_lateral_m,
            Some(zero_distance_m),
            station_presence,
        )
        .map_err(|e| air.flight_error(e, units))
        .map_err(|e| format!("load '{}': {e}", load.name))?;
        let no_wind_flight = run_sampled_flight_with_station_presence(
            velocity_m,
            load.bc,
            mass_kg,
            diameter_m,
            load.drag_model,
            sight_height_m,
            temperature_c,
            pressure_hpa,
            humidity,
            altitude_m,
            0.0,
            0.0,
            // MBA-1476: at least one whole grid cell past the last row asked for — see
            // card_sample_max_range_m for why that headroom decides reachability.
            card_sample_max_range_m(end_m),
            // MBA-1476: the engine's own card grid, never the requested row spacing.
            CARD_SAMPLE_INTERVAL_M,
            zero_angle,
            load.bc_segments_data.clone(),
            load.custom_drag_table.clone(),
            None,
            zero_poi_vertical_m,
            zero_poi_horizontal_m,
            sight_offset_lateral_m,
            Some(zero_distance_m),
            station_presence,
        )
        .map_err(|e| air.flight_error(e, units))
        .map_err(|e| format!("load '{}': {e}", load.name))?;

        // Both flights feed every row, so this load can only run as far as the shorter.
        let reach_m = wind_flight.reach_m.min(no_wind_flight.reach_m);

        let mut rows: Vec<CardRow> = Vec::new();
        for &range_display in &ranges {
            // MBA-1476: interpolated exactly at the requested range, never the nearest
            // sample. A range this load's flight does not span ends ITS column here; the
            // shared range axis is trimmed to the shortest column once every load is solved.
            let (Some(nw), Some(w)) = (
                card_row_sample(&no_wind_flight.samples, range_display, units),
                card_row_sample(&wind_flight.samples, range_display, units),
            ) else {
                if rows.is_empty() {
                    return Err(format!(
                        "load '{}': {}",
                        load.name,
                        card_no_rows_error(range_display, reach_m, units)
                    )
                    .into());
                }
                break;
            };
            let drop_linear = match units {
                UnitSystem::Imperial => nw.drop_m / 0.0254,
                UnitSystem::Metric => nw.drop_m * 1000.0,
            };
            let drop_yd = UnitConverter::distance_from_metric(nw.drop_m, units);
            // MBA-1360: compare has no --zero-set (multiple loads, no single profile to
            // look a set up in — the MBA-1358 flag-only precedent), so its bias is 0.0.
            let drop_adj = adjustment_display(
                drop_yd,
                range_display,
                adjustment_unit,
                elevation_click,
                0.0,
                elevation_cf,
            )
            .value;
            let wind_linear = match units {
                UnitSystem::Imperial => w.wind_drift_m / 0.0254,
                UnitSystem::Metric => w.wind_drift_m * 1000.0,
            };
            let drift_yd = UnitConverter::distance_from_metric(w.wind_drift_m, units);
            let wind_adj = windage_adjustment_display(
                drift_yd,
                range_display,
                windage_unit,
                windage_click,
                0.0,
                windage_cf,
            )
            .value;
            rows.push(CardRow {
                range: range_display,
                drop_linear: Some(drop_linear),
                drop_adj: Some(drop_adj),
                come_up: None,
                wind_linear: Some(wind_linear),
                wind_adj: Some(wind_adj),
                velocity: Some(UnitConverter::velocity_from_metric(nw.velocity_mps, units)),
                energy: Some(UnitConverter::energy_from_metric(nw.energy_j, units)),
                time: Some(nw.time_s),
                lead_adj: None,
                wind_columns: Vec::new(),
            });
        }
        zero_angles_deg.push(zero_angle.to_degrees());
        reaches_m.push(reach_m);
        results.push(LoadRows {
            name: load.name.clone(),
            rows,
        });
    }

    // Every load shares one range axis — `results[li].rows[ri]` is load `li` at `ranges[ri]` —
    // so a load whose flight ends early ends the card for all of them. Trim to the shortest
    // column and name the load that set it (MBA-1476 follow-up).
    let shortest = results
        .iter()
        .enumerate()
        .min_by_key(|(_, res)| res.rows.len())
        .map(|(li, res)| (li, res.name.clone(), res.rows.len()));
    let truncation = match shortest {
        Some((li, name, common)) if common < ranges.len() => {
            let last_row = ranges[common - 1];
            ranges.truncate(common);
            for res in &mut results {
                res.rows.truncate(common);
            }
            Some((name, card_truncation(end, last_row, reaches_m[li], units)))
        }
        _ => None,
    };

    // MBA-1410: Drop is the elevation axis, Wind/drift the (possibly different)
    // windage axis.
    let elev_label = adjustment_unit_label(adjustment_unit);
    let wind_label = adjustment_unit_label(windage_unit);
    let (dist_unit, vel_unit, energy_unit, drop_unit, wind_unit_label) = match units {
        UnitSystem::Imperial => ("yd", "fps", "ft-lb", "in", "mph"),
        UnitSystem::Metric => ("m", "m/s", "J", "mm", "m/s"),
    };

    let mut out = String::new();
    match format {
        CommandFormat::Json => {
            let mut json = serde_json::json!({
                "compare": {
                    "loads": loads.iter().zip(zero_angles_deg.iter()).map(|(l, &zero_angle_deg)| {
                        let mut entry = serde_json::json!({
                            "name": l.name,
                            "drag_model": l.drag_model.to_string(),
                            "bc": l.bc,
                            "mass": l.mass,
                            "velocity": l.velocity,
                            "diameter": l.diameter,
                            "zero_angle_deg": zero_angle_deg,
                            "bc_segments": l.bc_segments_data.is_some(),
                            "custom_drag_curve": l.custom_drag_table.is_some(),
                        });
                        // Only a load that flies other air than `conditions` (the first
                        // load's) carries its own, so a run whose loads share one air is
                        // byte-identical to 0.49.0.
                        let air = air_of(l);
                        if !air.same_air(&baseline_air) {
                            entry["air"] = serde_json::json!({
                                "temperature": air.temperature,
                                "pressure": air.pressure,
                                "humidity": air.humidity,
                                "altitude": air.altitude,
                            });
                        }
                        entry
                    }).collect::<Vec<_>>(),
                    "conditions": {
                        "zero_distance": zero_distance,
                        "wind_speed": wind_speed,
                        "wind_direction": wind_direction,
                        "temperature": temperature,
                        "pressure": pressure,
                        "humidity": humidity,
                        "altitude": altitude,
                        "sight_height": sight_height,
                    },
                    "units": {
                        "distance": dist_unit,
                        "drop": drop_unit,
                        // "adjustment" kept for backward compatibility (== the elevation
                        // axis, byte-identical to pre-MBA-1410 output).
                        "adjustment": elev_label,
                        "velocity": vel_unit,
                        "energy": energy_unit,
                        "wind_speed": wind_unit_label,
                    },
                    "rows": ranges.iter().enumerate().map(|(ri, &range)| {
                        serde_json::json!({
                            "range": range,
                            "loads": results.iter().map(|res| {
                                let row = &res.rows[ri];
                                let baseline = &results[0].rows[ri];
                                serde_json::json!({
                                    "name": res.name,
                                    "drop": row.drop_linear,
                                    "drop_adj": row.drop_adj,
                                    "drift": row.wind_linear,
                                    "drift_adj": row.wind_adj,
                                    "velocity": row.velocity,
                                    "energy": row.energy,
                                    "time": row.time,
                                    // deltas vs load #1 (zero for the baseline itself)
                                    "delta_drop": row.drop_linear.unwrap() - baseline.drop_linear.unwrap(),
                                    "delta_drift": row.wind_linear.unwrap() - baseline.wind_linear.unwrap(),
                                    "delta_velocity": row.velocity.unwrap() - baseline.velocity.unwrap(),
                                    "delta_energy": row.energy.unwrap() - baseline.energy.unwrap(),
                                })
                            }).collect::<Vec<_>>(),
                        })
                    }).collect::<Vec<_>>(),
                }
            });
            // Tier 2 review I2 fix: same additive-only-on-divergence gate as range-table's
            // "windage_unit" -- "windage_adjustment" must not appear on the default path
            // (no --windage-unit), matching MBA-1402's skip_serializing_if pattern.
            if windage_unit != adjustment_unit {
                json["compare"]["units"]["windage_adjustment"] = serde_json::json!(wind_label);
            }
            if let Some((name, truncation)) = &truncation {
                let mut block = card_truncation_json(truncation, units);
                // Which load ran out first — the other loads' columns end here only because
                // the card has one range axis.
                block["load"] = serde_json::json!(name);
                json["compare"]["truncated"] = block;
            }
            writeln!(out, "{}", serde_json::to_string_pretty(&json)?)?;
        }
        CommandFormat::Csv => {
            // Sanitize load names for CSV headers (no commas/quotes/newlines)
            let safe: Vec<String> = loads
                .iter()
                .map(|l| {
                    l.name
                        .chars()
                        .map(|c| {
                            if c == ',' || c == '"' || c == '\n' {
                                ' '
                            } else {
                                c
                            }
                        })
                        .collect()
                })
                .collect();
            let mut header = format!("range_{dist_unit}");
            for name in &safe {
                header.push_str(&format!(
                    ",{name}_drop_{drop_unit},{name}_drop_{elev_label},{name}_drift_{drop_unit},\
                     {name}_drift_{wind_label},{name}_velocity_{vel_unit},{name}_energy_{energy_unit},\
                     {name}_tof_s"
                ));
            }
            writeln!(out, "{header}")?;
            for (ri, &range) in ranges.iter().enumerate() {
                let mut line = format!("{range:.0}");
                for res in &results {
                    let row = &res.rows[ri];
                    line.push_str(&format!(
                        ",{:.2},{:.2},{:.2},{:.2},{:.0},{:.0},{:.3}",
                        row.drop_linear.unwrap(),
                        row.drop_adj.unwrap(),
                        row.wind_linear.unwrap(),
                        row.wind_adj.unwrap(),
                        row.velocity.unwrap(),
                        row.energy.unwrap(),
                        row.time.unwrap()
                    ));
                }
                writeln!(out, "{line}")?;
            }
        }
        CommandFormat::Pdf => {
            return Err("PDF output is not supported for compare (use the card commands)".into());
        }
        CommandFormat::Table => {
            writeln!(out, "Load Comparison")?;
            writeln!(
                out,
                "Zero: {zero_distance:.0} {dist_unit} | Wind: {wind_speed:.0} {wind_unit_label} @ {wind_direction:.0}\u{b0} | Sight: {sight_height} {sh_unit} | Alt: {altitude:.0} {alt_unit}",
                sh_unit = match units { UnitSystem::Imperial => "in", UnitSystem::Metric => "mm" },
                alt_unit = match units { UnitSystem::Imperial => "ft", UnitSystem::Metric => "m" }
            )?;
            writeln!(out)?;
            for (i, l) in loads.iter().enumerate() {
                let physics_tag = match (&l.bc_segments_data, &l.custom_drag_table) {
                    (_, Some(_)) => " [custom drag curve]",
                    (Some(_), None) => " [BC segments]",
                    (None, None) => "",
                };
                writeln!(
                    out,
                    "  #{num} {name}: {dm} BC {bc}, {mass} @ {vel} {vel_unit} (dia {dia}){physics_tag}",
                    num = i + 1,
                    name = l.name,
                    dm = l.drag_model,
                    bc = l.bc,
                    mass = l.mass,
                    vel = l.velocity,
                    dia = l.diameter,
                    physics_tag = physics_tag,
                )?;
            }
            writeln!(out)?;

            // Two-line header: load names over their [Drop Drift Vel] groups
            let trunc = |s: &str| -> String {
                if s.chars().count() > 26 {
                    let t: String = s.chars().take(25).collect();
                    format!("{t}\u{2026}")
                } else {
                    s.to_string()
                }
            };
            let mut h1 = format!("{:>8} ", "Range");
            let mut h2 = format!("{:>8} ", format!("({dist_unit})"));
            for l in &loads {
                h1.push_str(&format!("| {:^26} ", trunc(&l.name)));
                h2.push_str(&format!("| {:>8} {:>8} {:>8} ", "Drop", "Drift", "Vel"));
            }
            writeln!(out, "{h1}")?;
            writeln!(out, "{h2}")?;
            let width = 9 + loads.len() * 29;
            writeln!(out, "{}", "-".repeat(width))?;
            for (ri, &range) in ranges.iter().enumerate() {
                let mut line = format!("{range:>8.0} ");
                for res in &results {
                    let row = &res.rows[ri];
                    // `fixed`: the zero range's drop reads 0.00, never -0.00.
                    line.push_str(&format!(
                        "| {:>8} {:>8} {:>8.0} ",
                        fixed(row.drop_adj.unwrap(), 2),
                        fixed(row.wind_adj.unwrap(), 2),
                        row.velocity.unwrap()
                    ));
                }
                writeln!(out, "{line}")?;
            }
            writeln!(out, "{}", "-".repeat(width))?;
            // MBA-1410: names one unit when both axes share it (the default, and every run
            // before --windage-unit existed) and both only when they genuinely differ. The
            // signs are where the bullet is, as `hold-corridor` states them: drop positive
            // below the line of sight, drift positive to the right. (Up to 0.51.0 this line
            // said "- is down/left", which was right for drift and backwards for drop.)
            let units_line = if elev_label == wind_label {
                format!("Drop/Drift in {elev_label}")
            } else {
                format!("Drop in {elev_label}, Drift in {wind_label}")
            };
            writeln!(
                out,
                "{units_line}: drop + = the bullet is BELOW the line of sight (dial UP), \
                 drift + = it drifts RIGHT (hold LEFT). Vel in {vel_unit}.\n\
                 Use -o json or -o csv for linear drop/drift ({drop_unit}), energy \
                 ({energy_unit}), time of flight, and deltas vs load #1."
            )?;
        }
    }

    Ok(CommandOutput {
        stdout: out,
        // Named, because on a multi-load card the shooter needs to know WHICH load stopped
        // the shared range axis.
        warnings: truncation
            .iter()
            .map(|(name, truncation)| {
                format!(
                    "warning: load '{name}': {}",
                    truncation.message(card_distance_unit(units))
                )
            })
            .collect(),
    })
}
