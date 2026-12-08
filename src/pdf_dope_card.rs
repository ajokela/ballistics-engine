//! PDF Dope Card Generation Module
//!
//! Generates printable dope cards in Glenn's proven field-ready format.
//! Format: Two-column layout with Range (yd or m) and Drop/Wind/Lead in MIL or MOA
//! (selected via DopeCardConfig::unit_label; values pre-converted by the caller)
//! Color coding: Black=Range, Red=Drop, Green=Wind, Blue=Lead
//! Row striping for improved readability.
//!
//! 0.33.0 decision-support Plan B Task 10: moved from a `ballistics`-binary-private module
//! (`mod pdf_dope_card;` in `main.rs`) into this library behind the `pdf` feature, and
//! rewritten to consume `&[crate::card::CardRow]` instead of this module's own
//! `DopeCardRow { range_yd: u32, .. }` -- the u32-yards field couldn't express the
//! non-integer ranges Task 11's adaptive card engine (`crate::card`) produces. The caller
//! now states the row range's unit explicitly via `RangeUnit`; see its doc comment.

use crate::card::CardRow;
use printpdf::*;

// Embed Liberation Sans fonts directly into the binary (SIL Open Font License)
static FONT_REGULAR: &[u8] = include_bytes!("../fonts/LiberationSans-Regular.ttf");
static FONT_BOLD: &[u8] = include_bytes!("../fonts/LiberationSans-Bold.ttf");

/// The `Solver:` word on a card whose rows were computed on the device that printed it,
/// which is every card this crate's own surfaces print: `trajectory -o pdf` and
/// `adaptive-card -o pdf` solve locally (an `--online` trajectory has no PDF form), and
/// `card.pdf` prints rows it solves itself or the stored rows of an earlier on-device
/// `card.range_table`. It is the same on every build: the label once named the build instead
/// (`online` whenever the `online` feature was compiled in), so the release CLI printed
/// `online` on a card it had solved itself while a build without the feature printed
/// `offline` for the same card.
pub const LOCAL_SOLVER_LABEL: &str = "offline";

/// Configuration for the dope card PDF
#[derive(Debug, Clone)]
pub struct DopeCardConfig {
    pub rifle_name: String,
    pub location: String,
    pub density_altitude_ft: f64,
    pub pressure_inhg: f64,
    pub pressure_hpa: f64,
    pub temperature_f: f64,
    pub altitude_ft: f64,
    pub wind_speed_mph: f64,
    pub target_speed_mph: f64,
    /// The `Solver:` word in header line 2: where the rows were computed.
    /// [`LOCAL_SOLVER_LABEL`] on every card this crate's own surfaces print.
    pub solver_mode: String,
    pub powder: String,
    pub bullet: String,
    pub weight_gr: f64,
    pub bc: f64,
    pub drag_model: String,
    /// Footer text after `BC:`, in place of the `bc` figure and its drag-model group
    /// (MBA-1601). EMPTY prints `{bc:.3} ({drag_model lowercased})` exactly as before.
    ///
    /// Pre-formatted, like `truncation_note`: supply [`ladder_bc_label`] when the rows flew a
    /// BC ladder. Under a ladder `bc` is at most the interior-gap fallback, so printing it
    /// alone states a BC the rows may never have flown.
    pub bc_label: String,
    pub velocity_fps: f64,
    pub font_scale: f32,
    pub bold_data: bool,
    /// Angular unit label shown in the Drop column sub-header ("MIL", "MOA", "SMOA",
    /// "IPHY", or "CLICKS"). `CardRow::drop_adj` is already expressed in this unit
    /// (MBA-1410: independent from `windage_unit_label` below).
    pub elevation_unit_label: String,
    /// Angular unit label shown in the Wind/Lead column sub-headers. `CardRow::
    /// wind_adj`/`lead_adj` are already expressed in this unit -- may differ from
    /// `elevation_unit_label` (MBA-1410 independent elevation/windage unit selection).
    pub windage_unit_label: String,
    /// Engine version that produced these rows, printed in the footer as `Engine:<v>`.
    ///
    /// A card in a shooter's pocket is otherwise impossible to reconcile with a screen: the
    /// rows are a function of the engine build and of the correction table, and both move.
    /// An EMPTY string prints nothing at all -- the same rule the apps' provenance line
    /// follows, because a placeholder ("unknown") on a printed card is worse than silence.
    pub engine_version: String,
    /// Correction-table version these rows were solved against, printed as `Table:<v>`.
    /// Empty prints nothing, which is the honest rendering of "no correction table".
    pub table_version: String,
    /// One line stating that these rows stop short of the card that was asked for, drawn in
    /// the footer under the provenance line (MBA-1477). Empty prints nothing.
    ///
    /// Supply [`crate::hold_curve::CardTruncation::printed_note`] — the paper form of the
    /// one wording every truncated card surface uses. Pre-formatted rather than structured
    /// for the same reason `engine_version` and `table_version` are: this module renders a
    /// card, it does not decide what a card has to say about itself.
    ///
    /// A truncated card is otherwise indistinguishable on paper from a complete one. The
    /// notice reaches a CLI reader on stderr and an app through a response field, and a
    /// printed card carries neither: it is the artifact most likely to be taken to a range
    /// with no screen beside it, so a card that stopped short of the range it was asked for
    /// has to say so in the shooter's hand.
    pub truncation_note: String,
}

/// The footer's `BC:` text for rows that flew a velocity-keyed BC ladder (MBA-1601), for
/// [`DopeCardConfig::bc_label`].
///
/// Under a ladder the scalar BC flies only in an interior gap between bands (and, blended,
/// within up to 25 fps either side of a gap edge), and never under a gapless ladder (every
/// ladder a correction table builds), so it is not the card's BC. This states the range of the
/// band BCs instead, widened to include `fallback_bc` when `interior_gap` says the scalar can
/// fly too, to three decimals:
/// `0.420-0.450 (g1 ladder)`, `0.400-0.450 (g1 ladder+gap)`, or `0.250 (g7 ladder)` when the
/// range prints as one figure. No bands returns an empty string, which prints the scalar
/// exactly as before.
pub fn ladder_bc_label(
    drag_model: &str,
    band_bcs: &[f64],
    fallback_bc: f64,
    interior_gap: bool,
) -> String {
    if band_bcs.is_empty() {
        return String::new();
    }
    let (lo, hi) = band_bcs
        .iter()
        .copied()
        .chain(interior_gap.then_some(fallback_bc))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), bc| {
            (lo.min(bc), hi.max(bc))
        });
    let (lo, hi) = (format!("{lo:.3}"), format!("{hi:.3}"));
    let figure = if lo == hi { lo } else { format!("{lo}-{hi}") };
    let kind = if interior_gap { "ladder+gap" } else { "ladder" };
    format!("{figure} ({} {kind})", drag_model.to_lowercase())
}

/// [`DopeCardConfig::bc_label`] for rows flown on `inputs` (0.53.0), as declared, before the
/// solver normalizes them: `drag curve` under a drag table; else [`ladder_bc_label`] over the
/// velocity-BC schedule the solver flies
/// ([`crate::BallisticInputs::velocity_bc_schedule`], the one it estimates under
/// `use_bc_segments` included), with `+gap` when the schedule leaves a speed uncovered between
/// its bands, or over a Mach-keyed BC table; else empty, which prints the scalar BC.
pub fn flown_bc_label(inputs: &crate::BallisticInputs) -> String {
    if inputs.custom_drag_table.is_some() {
        return "drag curve".to_string();
    }
    let model = inputs.bc_type.to_string();
    if let Some(schedule) = inputs.velocity_bc_schedule() {
        let bcs: Vec<f64> = schedule.iter().map(|s| s.bc_value).collect();
        let gap = crate::bc_estimation::has_interior_gap(&schedule);
        return ladder_bc_label(&model, &bcs, inputs.bc_value, gap);
    }
    match inputs.bc_segments.as_deref() {
        Some(table) if !table.is_empty() => {
            let bcs: Vec<f64> = table.iter().map(|&(_, bc)| bc).collect();
            ladder_bc_label(&model, &bcs, inputs.bc_value, false)
        }
        _ => String::new(),
    }
}

/// Preset font size profiles for dope cards
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FontSizePreset {
    Small,
    Medium,
    Large,
}

impl FontSizePreset {
    pub fn scale(&self) -> f32 {
        match self {
            Self::Small => 0.8,
            Self::Medium => 1.0,
            Self::Large => 1.4,
        }
    }

    // Promoting this module to `pub` in the library (Task 10) makes this method part of
    // the crate's exported API for the first time, which is why clippy only starts
    // flagging it here: it returns `Option<Self>`, not `Result<Self, Self::Err>`, so it
    // doesn't fit std::str::FromStr's contract, and FontSizePreset's shape is preserved
    // verbatim rather than reworked to satisfy the lint.
    #[allow(clippy::should_implement_trait)]
    pub fn from_str(s: &str) -> Option<Self> {
        match s.to_lowercase().as_str() {
            "small" | "s" => Some(Self::Small),
            "medium" | "m" => Some(Self::Medium),
            "large" | "l" => Some(Self::Large),
            _ => None,
        }
    }
}

/// Which unit `CardRow::range` is expressed in for this card. Selects only the Range
/// column's sub-header text ("Yd" / "M") -- row values are never converted here, same
/// "the caller already converted it" convention `CardRow` itself documents.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RangeUnit {
    Yards,
    Meters,
}

impl RangeUnit {
    fn label(&self) -> &'static str {
        match self {
            RangeUnit::Yards => "Yd",
            RangeUnit::Meters => "M",
        }
    }
}

/// The `font_scale` band [`generate_dope_card_pdf`] honours; anything outside it is
/// clamped into it (see [`dope_card_rows_per_page`], which clamps identically so a page
/// count and the document it describes cannot disagree).
pub const FONT_SCALE_RANGE: std::ops::RangeInclusive<f32> = 0.5..=3.0;

// Page dimensions (Letter size in mm)
const PAGE_WIDTH: f32 = 215.9;
const PAGE_HEIGHT: f32 = 279.4;
const MARGIN: f32 = 10.0;

// Font sizes
const HEADER_FONT_SIZE: f32 = 9.0;
const TABLE_FONT_SIZE: f32 = 8.0;
const FOOTER_FONT_SIZE: f32 = 8.0;
/// Baseline to baseline between the two header lines, and between the footer lines.
const LINE_PITCH: f32 = 4.0;
/// The widest a line drawn across the page may be: the page between its side margins.
const LINE_WIDTH: f32 = PAGE_WIDTH - 2.0 * MARGIN;

/// The most characters a name (rifle, location, solver, powder, bullet, engine or table
/// version) prints, whatever their width. Width alone cannot bound a name: Liberation Sans
/// draws 211 characters (combining marks) with no advance, so a name of them would fit at
/// any length and print whole on every page. No name of characters that advance comes near
/// the cap: the narrowest, a hair space, fits 739 to a line at the 9 pt header size and 831
/// at the 8 pt footer size.
const MAX_NAME_CHARS: usize = 1000;

/// The clear space kept between two stacked lines of text whose ink boxes would otherwise meet.
const TEXT_GAP: f32 = 0.3;
/// The clear space kept between a separator rule and the text under it.
const RULE_GAP: f32 = 1.0;

// Table layout
const ROW_HEIGHT: f32 = 4.5;
/// Where a row's text baseline sits, as the fraction of the row above it.
const BASELINE_IN_ROW: f32 = 2.5 / ROW_HEIGHT;
const COL_WIDTH: f32 = 24.0; // Width per column (8 columns total)
/// The widest a table cell may be: its column, less half a millimetre either side, so two
/// neighbouring cells never touch.
const CELL_WIDTH: f32 = COL_WIDTH - 1.0;
/// The table's left edge: eight columns centred on the page.
const TABLE_X: f32 = (PAGE_WIDTH - 8.0 * COL_WIDTH) / 2.0;

// Colors (RGB 0.0-1.0)
const COLOR_BLACK: (f32, f32, f32) = (0.0, 0.0, 0.0);
const COLOR_RED: (f32, f32, f32) = (0.78, 0.0, 0.0);
const COLOR_GREEN: (f32, f32, f32) = (0.0, 0.5, 0.0);
const COLOR_BLUE: (f32, f32, f32) = (0.0, 0.0, 0.78);
const COLOR_STRIPE: (f32, f32, f32) = (0.94, 0.94, 0.94); // Light gray for alternating rows
const INHG_TO_HPA: f64 = 33.863_886_666_667;

/// The sign of each angular column, printed as one line under the table on every page, each
/// statement in its column's colour.
///
/// Drop and Wind are signed by where the bullet goes, in the words `compare` and
/// `hold-corridor` use: a positive Drop is a bullet below the line of sight, dialed UP; a
/// positive Wind is a bullet drifting right, held LEFT, so a wind from the right prints
/// negative. A positive Lead is a hold ahead of the crossing target, the way it moves.
/// Without this, a Wind and a Lead column side by side, of opposite senses, left the paper to
/// be read either way.
const SIGN_LEGEND: [(&str, (f32, f32, f32)); 3] = [
    (
        "Drop + = the bullet is BELOW the line of sight (dial UP)",
        COLOR_RED,
    ),
    ("Wind + = it drifts RIGHT (hold LEFT)", COLOR_GREEN),
    ("Lead + = hold AHEAD of the target", COLOR_BLUE),
];

/// One run of the sign legend as drawn: its left edge in mm, its words and its colour.
type LegendRun = (f32, &'static str, (f32, f32, f32));

/// `c`'s advance in `font`'s design units (0 for a character it has no glyph for).
fn glyph_advance(font: &ParsedFont, c: char) -> u32 {
    font.lookup_glyph_index(c as u32)
        .and_then(|glyph| font.get_glyph_width(glyph))
        .map_or(0, u32::from)
}

/// An advance of `units` design units, in mm at `size` points.
fn advance_mm(font: &ParsedFont, size: f32, units: u32) -> f32 {
    units as f32 / f32::from(font.units_per_em.max(1)) * size * 25.4 / 72.0
}

/// `text`'s advance width in mm at `size` points, from `font`'s own glyph advances.
fn text_width_mm(font: &ParsedFont, size: f32, text: &str) -> f32 {
    let advance: u32 = text.chars().map(|c| glyph_advance(font, c)).sum();
    advance_mm(font, size, advance)
}

/// [`SIGN_LEGEND`] laid out from the table's left edge, each run three spaces after the one
/// before it, measured in the face that draws it. At 163 mm (8 pt Liberation Sans) it sits
/// inside the table's 192 mm.
fn sign_legend_layout(font: &ParsedFont, size: f32) -> Vec<LegendRun> {
    let gap = text_width_mm(font, size, "   ");
    let mut x = TABLE_X;
    SIGN_LEGEND
        .iter()
        .map(|&(text, color)| {
            let run = (x, text, color);
            x += text_width_mm(font, size, text) + gap;
            run
        })
        .collect()
}

/// A face as the page uses it: the document's handle to draw with, and the parsed font to
/// measure with.
#[derive(Clone, Copy)]
struct Face<'a> {
    id: &'a FontId,
    font: &'a ParsedFont,
}

impl Face<'_> {
    /// `text`'s advance width in mm at `size` points.
    fn width(&self, size: f32, text: &str) -> f32 {
        text_width_mm(self.font, size, text)
    }

    /// `Some(p)` when `text`'s first `p` characters fit within `max_width` at `size` and its
    /// first `p + 1` do not; `None` when none of its first [`MAX_NAME_CHARS`] + 1 characters
    /// overflow (all of it, for a shorter text). The advances are added in [`Face::width`]'s
    /// own arithmetic, and no character past the first overflow or the cap is read.
    fn fitting_prefix(&self, size: f32, max_width: f32, text: &str) -> Option<usize> {
        let mut advance: u32 = 0;
        for (count, c) in text.chars().take(MAX_NAME_CHARS + 1).enumerate() {
            advance += glyph_advance(self.font, c);
            if advance_mm(self.font, size, advance) > max_width {
                return Some(count);
            }
        }
        None
    }

    /// How far the face's ascender rises above the baseline at `size` points, in mm.
    fn ascent(&self, size: f32) -> f32 {
        let metrics = &self.font.font_metrics;
        f32::from(metrics.ascent) / f32::from(self.font.units_per_em.max(1)) * size * 25.4 / 72.0
    }

    /// How far the face's descender drops below the baseline at `size` points, in mm.
    fn descent(&self, size: f32) -> f32 {
        let metrics = &self.font.font_metrics;
        f32::from(metrics.descent).abs() / f32::from(self.font.units_per_em.max(1)) * size * 25.4
            / 72.0
    }

    /// `size`, or the smaller size at which `text` is `max_width` wide when it would be wider.
    /// A last resort that keeps every character and every figure on the page.
    fn size_to_fit(&self, size: f32, text: &str, max_width: f32) -> f32 {
        let width = self.width(size, text);
        if width > max_width {
            size * max_width / width
        } else {
            size
        }
    }

    /// The line `build` makes from `names`, with the longest of the names shortened (each to
    /// a common number of characters, ending `...`) until the line is no wider than
    /// `max_width`. The names are the caller's own words (a rifle, a powder); the rest of the
    /// line is the readings, which are never cut. If the names alone cannot make room, the
    /// line comes back with them as short as they go, for [`Face::size_to_fit`].
    ///
    /// No name prints more than [`MAX_NAME_CHARS`] characters, and a name of any length (the
    /// bridge takes up to a megabyte of request) costs no more than one of that many. A name
    /// whose first `p + 1` characters are already wider than the line rules out every budget
    /// from `p + 4` up, since the name keeps `budget - 3` of its characters, or all of them;
    /// so the line with the whole names is built only when each name fits on its own, and
    /// the budget is bisected below the least of those bounds, reading no name past it.
    fn shorten_names(
        &self,
        size: f32,
        max_width: f32,
        names: &[&str],
        build: impl Fn(&[String]) -> String,
    ) -> String {
        let line_at = |budget: usize| -> String {
            let cut: Vec<String> = names
                .iter()
                .map(|name| shorten_name(name, budget))
                .collect();
            build(&cut)
        };
        // Each name's length, counted no further than one past the cap.
        let longest = names
            .iter()
            .map(|name| name.chars().take(MAX_NAME_CHARS + 1).count())
            .max()
            .unwrap_or(0);
        let overflow_bound = names
            .iter()
            .filter_map(|name| self.fitting_prefix(size, max_width, name))
            .map(|fits| fits + 4)
            .min();
        if overflow_bound.is_none() && longest <= MAX_NAME_CHARS {
            let whole = line_at(longest);
            if self.width(size, &whole) <= max_width {
                return whole;
            }
        }
        // No budget from `high` up is taken: it does not fit, or it passes the cap.
        let high = overflow_bound
            .unwrap_or(longest)
            .min(longest)
            .min(MAX_NAME_CHARS + 1);
        // With every long name cut to `...` the line may still not fit: it goes no shorter.
        let mut best = line_at(0);
        if self.width(size, &best) > max_width {
            return best;
        }
        // Bisect: the line at budget `low` fits, and none at `high` or above is taken.
        let mut low = 0;
        let mut high = high;
        while high - low > 1 {
            let middle = low + (high - low) / 2;
            let line = line_at(middle);
            if self.width(size, &line) <= max_width {
                low = middle;
                best = line;
            } else {
                high = middle;
            }
        }
        best
    }
}

// The angular conversion (drop_yd/range_yd -> MIL or MOA) and moving-target lead now
// live in main.rs::drop_to_adjustment, so both card units share one code path; the
// caller fills CardRow's drop_adj/wind_adj/lead_adj (as Some(..)) already in the chosen
// unit. Fix-round I-1: a None on any of those three renders as an em-dash (see
// `format_adjustment_cell`), never a fake 0.0 -- Task 11's adaptive engine, the stated
// reason this module takes CardRow at all, emits `lead_adj: None` on every row it
// produces, and a plausible-looking dialed zero would be dangerously wrong there.

/// Calculate density altitude from environmental conditions
///
/// MBA-643: Fixed to interpret pressure as STATION PRESSURE (actual local pressure),
/// not altimeter setting (sea-level corrected). This matches how weather stations
/// and most ballistic tools report pressure.
///
/// Pressure altitude follows the published NWS station-pressure equation:
/// PA = 145366.45 * (1 - (P_hPa/1013.25)^0.190284)
/// <https://www.weather.gov/media/epz/wxcalc/pressureAltitude.pdf>
///
/// ```text
/// DA = PA + 66.7 * (OAT_F - ISA_temp_F)
/// ```
///
/// # `_altitude_ft` is ignored, deliberately
///
/// The first parameter is unused and has been since MBA-643 made `pressure_inhg`
/// a station pressure: station pressure already encodes the altitude, so taking one
/// again would be taking it twice. The parameter survives only because removing it
/// is source-breaking for callers. **Passing a different altitude changes nothing**,
/// which is worth knowing before spending time on a discrepancy it cannot explain.
///
/// # Humidity is not an input, for compatibility
///
/// ⚠️ NOT AN OVERSIGHT. This is the FAA-rule figure the engine has always printed, and
/// [`crate::atmosphere::resolve_atmosphere_for_density_altitude`] (MBA-1366) is its exact
/// algebraic inverse — the entry mode that lets a shooter type a single density altitude
/// instead of altitude + pressure + temperature. That entry mode takes a temperature but no
/// humidity (the run's humidity is applied separately), so a humidity term here would change
/// what every previously entered density altitude resolves to, as well as every printed card.
/// It is not a mathematical necessity: a humidity-aware forward could be inverted given the
/// run's humidity, the way temperature already is. `main.rs`'s
/// `density_altitude_round_trips_through_the_dope_card_formula*` tests are what pin the pair
/// together; a change to the maths here must keep them passing.
///
/// The TRAJECTORY is unaffected by this: every solver takes its air from
/// [`crate::atmosphere::air_at`], whose station density is CIPM-2007
/// ([`crate::atmosphere::calculate_air_density_cimp`]) and whose speed of sound is
/// [`crate::atmosphere::moist_speed_of_sound`], both at the run's humidity. This function
/// feeds a READOUT, never the integrator.
///
/// # Why it disagrees with some other tools
///
/// Tools that fold humidity into the reported figure — the National Weather Service's own
/// density-altitude calculator among them — answer a different question: "which ISA altitude
/// has the air density I actually have" rather than "what does the FAA rule say". On a humid
/// day they read HIGHER. At 15 °C and 1013.25 hPa, 50% RH makes the air about 0.32% less
/// dense than dry air, which is 33.1 m (109 ft) of ISA altitude; this function reports 0
/// there, by construction. Both quantities get called "density altitude" in the field.
/// Reported externally 2026-09.
///
/// The engine computes that second quantity too, as
/// [`crate::atmosphere::density_matched_altitude_m`], and the `atmosphere.density_altitude`
/// bridge command reports the two side by side under separate names.
pub fn calculate_density_altitude(_altitude_ft: f64, pressure_inhg: f64, temp_f: f64) -> f64 {
    // The NWS equation is defined in hPa (equivalently millibars), so convert before
    // applying its matched coefficient, reference pressure, and exponent. The formula itself
    // lives in the unconditional `atmosphere` module so a build without the `pdf` feature
    // (wasm32, or any build that leaves it out) can still report density altitude; this is
    // bit-identical to the arithmetic that used to be written out here.
    crate::atmosphere::faa_rule_density_altitude_ft(pressure_inhg * INHG_TO_HPA, temp_f)
}

/// hPa per inHg as every header call site has always converted it (`main.rs` uses 33.8639 on
/// both CLI PDF branches, and `card.pdf` copies it), NOT [`INHG_TO_HPA`], which
/// only the density-altitude formula uses. Kept so a restated header matches the shipped one.
const HEADER_HPA_PER_INHG: f64 = 33.8639;

/// The atmosphere fields of a dope card's header line, `DA:… ft Pressure:…/… Temp:…`, for the
/// station air the card's rows were solved in (MBA-1593).
///
/// A solve does not always fly the air it is handed: it swaps ICAO air at the site's altitude
/// in for an omitted pressure or temperature, and reduces a declared QNH to station pressure
/// ([`crate::atmosphere::resolve_station_conditions_with_presence`]; a typed value flies as
/// typed since 0.49.0). Before
/// 0.49.0 every card surface printed the air it was HANDED, so a card at 1500 m with no
/// pressure or temperature read `DA:0 ft Pressure:29.92/1013 Temp:59` over rows that flew
/// 846 hPa and 5.25 °C. Each surface now states its air with [`Self::new`] and restates it
/// with [`Self::as_flown`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeaderAtmosphere {
    pub density_altitude_ft: f64,
    pub pressure_inhg: f64,
    pub pressure_hpa: f64,
    pub temperature_f: f64,
}

impl HeaderAtmosphere {
    /// The header for air given in the header's own units, with that air's density altitude
    /// from [`calculate_density_altitude`]. Both pressure figures are taken as given, since
    /// the surfaces have always derived the second from the first in their own ways.
    pub fn new(temperature_f: f64, pressure_inhg: f64, pressure_hpa: f64) -> Self {
        Self {
            density_altitude_ft: calculate_density_altitude(0.0, pressure_inhg, temperature_f),
            pressure_inhg,
            pressure_hpa,
            temperature_f,
        }
    }

    /// This header, restated for the air the solve actually flew.
    ///
    /// `supplied` is the `(temperature °C, pressure hPa)` pair the solve was handed, which is
    /// the air `self` states, and `flown` is the pair it flew: what
    /// [`crate::atmosphere::resolve_station_conditions_with_presence`] made of `supplied`.
    /// A field the solve flew as supplied keeps `self`'s figure exactly, so sea-level and fully
    /// explicit station air print as they always have (an inHg reading is not round-tripped
    /// through hPa). A field the solve substituted is restated from `flown`, and the density
    /// altitude is recomputed from the result.
    pub fn as_flown(self, supplied: (f64, f64), flown: (f64, f64)) -> Self {
        let temperature_f = if flown.0 == supplied.0 {
            self.temperature_f
        } else {
            flown.0 * 9.0 / 5.0 + 32.0
        };
        let (pressure_inhg, pressure_hpa) = if flown.1 == supplied.1 {
            (self.pressure_inhg, self.pressure_hpa)
        } else {
            (flown.1 / HEADER_HPA_PER_INHG, flown.1)
        };
        Self::new(temperature_f, pressure_inhg, pressure_hpa)
    }
}

/// Find font file - tries external locations first (for user overrides),
/// then falls back to embedded fonts compiled into the binary.
fn find_font_file(font_name: &str) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let ttf = format!("{}.ttf", font_name);

    // Try exe directory
    if let Ok(exe_path) = std::env::current_exe() {
        if let Some(exe_dir) = exe_path.parent() {
            let font_path = exe_dir.join("fonts").join(&ttf);
            if font_path.exists() {
                return Ok(std::fs::read(font_path)?);
            }
        }
    }

    // Try home directory (under this package's test harness, only a private temporary one)
    if let Some(home) = crate::harness_guard::home_dir() {
        let font_path = home.join(".ballistics").join("fonts").join(&ttf);
        if font_path.exists() {
            return Ok(std::fs::read(font_path)?);
        }
    }

    // Try working directory
    for prefix in &["./fonts", "../fonts"] {
        let font_path = std::path::Path::new(prefix).join(&ttf);
        if font_path.exists() {
            return Ok(std::fs::read(font_path)?);
        }
    }

    // Try system font directories
    #[cfg(target_os = "linux")]
    {
        for dir in &["/usr/share/fonts", "/usr/local/share/fonts"] {
            if let Some(path) = find_in_directory(dir, &ttf) {
                return Ok(std::fs::read(path)?);
            }
        }
    }

    #[cfg(target_os = "macos")]
    {
        for dir in &["/Library/Fonts", "/System/Library/Fonts"] {
            let font_path = std::path::Path::new(dir).join(&ttf);
            if font_path.exists() {
                return Ok(std::fs::read(font_path)?);
            }
        }
    }

    #[cfg(target_os = "windows")]
    {
        if let Ok(windir) = std::env::var("WINDIR") {
            let font_path = std::path::Path::new(&windir).join("Fonts").join(&ttf);
            if font_path.exists() {
                return Ok(std::fs::read(font_path)?);
            }
        }
    }

    // Fall back to embedded fonts
    match font_name {
        "LiberationSans-Regular" => Ok(FONT_REGULAR.to_vec()),
        "LiberationSans-Bold" => Ok(FONT_BOLD.to_vec()),
        _ => Err(format!("Font {} not found", font_name).into()),
    }
}

/// Recursively search a directory for a font file by name
#[cfg(target_os = "linux")]
fn find_in_directory(dir: &str, filename: &str) -> Option<std::path::PathBuf> {
    let dir_path = std::path::Path::new(dir);
    if !dir_path.is_dir() {
        return None;
    }
    for entry in std::fs::read_dir(dir_path).ok()?.flatten() {
        let path = entry.path();
        if path.is_file() && path.file_name().is_some_and(|n| n == filename) {
            return Some(path);
        }
        if path.is_dir() {
            if let Some(found) = find_in_directory(path.to_str()?, filename) {
                return Some(found);
            }
        }
    }
    None
}

/// What a character the card font cannot draw is printed as.
///
/// A dropped glyph is INVISIBLE: printpdf emits nothing at all for a codepoint the embedded
/// font has no entry for. Liberation Sans covers Latin, Latin-1, Cyrillic, Greek and the
/// usual punctuation, and nothing else — so a card renamed "射撃カード 308" used to print a
/// header reading "308", and an all-Arabic or all-Thai name printed a BLANK header, with no
/// error and a normal byte length. A visible stand-in at least tells the shooter that
/// something stood there; [`unprintable_chars`] reports WHAT, so the caller can warn before
/// the paper leaves the printer.
pub const UNPRINTABLE_SUBSTITUTE: char = '?';

/// The distinct characters of `text` this card's font has no glyph for, in order of first
/// use; empty when every character prints.
///
/// Resolved against the SAME face [`generate_dope_card_pdf`] draws with (the system copy of
/// Liberation Sans when one is installed, the embedded copy otherwise), so this cannot
/// disagree with the document. A font that will not parse at all reports nothing — that
/// failure surfaces from the generator itself, as an error, rather than being recast here as
/// "every character is unprintable".
pub fn unprintable_chars(text: &str) -> String {
    let Ok(bytes) = find_font_file("LiberationSans-Regular") else {
        return String::new();
    };
    let mut warnings = Vec::new();
    let Some(font) = ParsedFont::from_bytes(&bytes, 0, &mut warnings) else {
        return String::new();
    };
    let mut out = String::new();
    for c in text.chars() {
        if font.lookup_glyph_index(c as u32).is_none() && !out.contains(c) {
            out.push(c);
        }
    }
    out
}

/// `text` with every character `font` cannot draw replaced by [`UNPRINTABLE_SUBSTITUTE`].
fn substitute_unprintable(font: &ParsedFont, text: &str) -> String {
    text.chars()
        .map(|c| {
            if font.lookup_glyph_index(c as u32).is_none() {
                UNPRINTABLE_SUBSTITUTE
            } else {
                c
            }
        })
        .collect()
}

/// Every caller-supplied string in `config`, with the characters this font cannot draw
/// substituted. Applied to ALL of them — the title is the one an app sets from the card's
/// name, but location, powder, bullet and the two provenance strings are user- or
/// peer-supplied too, and a silently blank footer is the same defect as a silently blank
/// header.
fn substituting_unprintable(config: &DopeCardConfig, font: &ParsedFont) -> DopeCardConfig {
    let sub = |text: &str| substitute_unprintable(font, text);
    DopeCardConfig {
        rifle_name: sub(&config.rifle_name),
        location: sub(&config.location),
        solver_mode: sub(&config.solver_mode),
        powder: sub(&config.powder),
        bullet: sub(&config.bullet),
        drag_model: sub(&config.drag_model),
        bc_label: sub(&config.bc_label),
        elevation_unit_label: sub(&config.elevation_unit_label),
        windage_unit_label: sub(&config.windage_unit_label),
        engine_version: sub(&config.engine_version),
        table_version: sub(&config.table_version),
        truncation_note: sub(&config.truncation_note),
        ..config.clone()
    }
}

/// `name` cut to `budget` characters, ending `...`; `...` alone when the budget leaves no room
/// for any of its own characters, so a shortened name never reads as a different, shorter one.
/// Reads no further into `name` than the budget.
fn shorten_name(name: &str, budget: usize) -> String {
    if name.char_indices().nth(budget).is_none() {
        name.to_string()
    } else if budget <= 3 {
        "...".to_string()
    } else {
        let head: String = name.chars().take(budget - 3).collect();
        format!("{head}...")
    }
}

/// Truncate a string for header display, appending "..." if too long
fn truncate_for_header(s: &str, max_chars: usize) -> String {
    // Count/truncate by CHARACTERS, not bytes. The header concatenates user-controlled
    // rifle/location names; byte-slicing a multi-byte UTF-8 string at an offset that isn't a
    // char boundary panics. Identical output for ASCII (byte len == char count).
    if s.char_indices().nth(max_chars).is_none() {
        s.to_string()
    } else if max_chars <= 3 {
        s.chars().take(max_chars).collect()
    } else {
        let head: String = s.chars().take(max_chars - 3).collect();
        format!("{head}...")
    }
}

/// Draw a light gray separator line across the page width
fn draw_separator_line(ops: &mut Vec<Op>, y: f32) {
    ops.push(Op::SetOutlineColor {
        col: Color::Rgb(Rgb::new(0.7, 0.7, 0.7, None)),
    });
    ops.push(Op::SetOutlineThickness { pt: Pt(0.3) });
    ops.push(Op::DrawLine {
        line: Line {
            points: vec![
                LinePoint {
                    p: Point::new(Mm(MARGIN), Mm(y)),
                    bezier: false,
                },
                LinePoint {
                    p: Point::new(Mm(PAGE_WIDTH - MARGIN), Mm(y)),
                    bezier: false,
                },
            ],
            is_closed: false,
        },
    });
}

/// Data rows the two-column table fits on one page at `font_scale`.
///
/// Split out of [`generate_dope_card_pdf`] (which now calls it, so there is exactly one
/// copy of this arithmetic) for callers that must report a page count without holding the
/// document: the bridge's `card.pdf` returns `page_count` in its response, and a second,
/// independent copy of the layout maths there could silently drift from the pagination the
/// generator actually performed.
///
/// `font_scale` is clamped to [`FONT_SCALE_RANGE`] exactly as the generator clamps it.
pub fn dope_card_rows_per_page(font_scale: f32) -> usize {
    let row_height =
        ROW_HEIGHT * font_scale.clamp(*FONT_SCALE_RANGE.start(), *FONT_SCALE_RANGE.end());
    // Leave space for header/footer + separators
    let usable_height = PAGE_HEIGHT - (2.0 * MARGIN) - 36.0;
    // The clamp above bounds row_height to 2.25..=13.5 mm against a ~223 mm usable
    // height, so this is 16..=52 in practice; `.max(1)` only guarantees the caller's
    // `div_ceil` below can never divide by zero if those page constants are ever edited.
    let visual_rows_per_page = ((usable_height / row_height) as usize).clamp(1, 52);
    // Each visual row shows 2 data points (left + right columns)
    visual_rows_per_page * 2
}

/// Pages [`generate_dope_card_pdf`] emits for `row_count` rows at `font_scale`.
///
/// `0` rows is `0` pages — that call errors rather than producing an empty document, so a
/// zero here is a caller's row set to reject, not a document to describe.
pub fn dope_card_page_count(row_count: usize, font_scale: f32) -> usize {
    row_count.div_ceil(dope_card_rows_per_page(font_scale))
}

/// Generate a dope card PDF matching Glenn's format with row striping.
///
/// `rows` is display-ready per `CardRow`'s convention (already converted to the card's
/// chosen angular unit, and to `range_unit`); `range_unit` only selects the Range
/// column's sub-header text ("Yd" or "M") -- it does not convert `row.range`.
pub fn generate_dope_card_pdf(
    config: &DopeCardConfig,
    rows: &[CardRow],
    range_unit: RangeUnit,
) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    if rows.is_empty() {
        return Err("generate_dope_card_pdf: rows must not be empty".into());
    }
    let mut doc = PdfDocument::new(&format!("{} Dope Card", config.rifle_name));

    // Load and register fonts
    let font_data = find_font_file("LiberationSans-Regular")?;
    let mut font_warnings = Vec::new();
    let parsed_font = ParsedFont::from_bytes(&font_data, 0, &mut font_warnings)
        .ok_or("Failed to parse LiberationSans-Regular font")?;
    let font = doc.add_font(&parsed_font);

    let font_bold_data = find_font_file("LiberationSans-Bold")?;
    let mut font_bold_warnings = Vec::new();
    let parsed_font_bold = ParsedFont::from_bytes(&font_bold_data, 0, &mut font_bold_warnings)
        .ok_or("Failed to parse LiberationSans-Bold font")?;
    let font_bold = doc.add_font(&parsed_font_bold);

    // A character this face cannot draw is dropped silently by printpdf, so substitute a
    // VISIBLE stand-in for it (see `UNPRINTABLE_SUBSTITUTE`). The regular face is the
    // authority: the bold face is the same family with the same coverage, and the header and
    // footer — where the caller's own strings go — are drawn in the regular one.
    let config = &substituting_unprintable(config, &parsed_font);

    // Only scale the data table — header/footer stay at base size
    // so they don't overflow or consume disproportionate page space
    let font_scale = config
        .font_scale
        .clamp(*FONT_SCALE_RANGE.start(), *FONT_SCALE_RANGE.end());
    let header_size = HEADER_FONT_SIZE; // UNSCALED
    let table_size = TABLE_FONT_SIZE * font_scale; // SCALED
    let footer_size = FOOTER_FONT_SIZE; // UNSCALED
    let regular = Face {
        id: &font,
        font: &parsed_font,
    };
    let bold = Face {
        id: &font_bold,
        font: &parsed_font_bold,
    };

    // Pagination lives in `dope_card_rows_per_page`/`dope_card_page_count` so a caller
    // that must report the page count (the bridge's `card.pdf`) reads the same numbers
    // this loop paginates by, instead of reimplementing them.
    let data_rows_per_page = dope_card_rows_per_page(config.font_scale);
    let total_pages = dope_card_page_count(rows.len(), config.font_scale);
    let legend = sign_legend_layout(&parsed_font, footer_size);

    let mut pages = Vec::with_capacity(total_pages);

    for page_num in 0..total_pages {
        let start_idx = page_num * data_rows_per_page;
        let end_idx = std::cmp::min(start_idx + data_rows_per_page, rows.len());
        let page_rows = &rows[start_idx..end_idx];

        let mut ops = Vec::new();

        render_page(
            &mut ops,
            regular,
            bold,
            config,
            page_rows,
            range_unit,
            page_num + 1,
            header_size,
            table_size,
            footer_size,
            font_scale,
            data_rows_per_page / 2,
            &legend,
        );

        pages.push(PdfPage::new(Mm(PAGE_WIDTH), Mm(PAGE_HEIGHT), ops));
    }

    let mut save_warnings = Vec::new();
    let bytes = doc
        .with_pages(pages)
        .save(&PdfSaveOptions::default(), &mut save_warnings);
    Ok(bytes)
}

/// Lays one page out. Every line of text sits wholly inside the margins, measured in the face
/// that draws it, and no two lines' ink boxes (ascender to descender, advance to advance) meet,
/// at every font scale in [`FONT_SCALE_RANGE`].
///
/// The pagination is [`dope_card_rows_per_page`]'s, unchanged at every scale. Where a full
/// page's rows at their nominal `ROW_HEIGHT x font_scale` pitch would push the footer into the
/// bottom margin (at some scales from 1.46 up, the most at 2.92, where the table headings have
/// also dropped to clear the rule above them), the rows close up instead, by under 5 %, and
/// never so far that one row's text meets the next.
#[allow(clippy::too_many_arguments)] // Fixed-layout renderer keeps its page metrics explicit.
fn render_page(
    ops: &mut Vec<Op>,
    regular: Face,
    bold: Face,
    config: &DopeCardConfig,
    rows: &[CardRow],
    range_unit: RangeUnit,
    page: usize,
    header_size: f32,
    table_size: f32,
    footer_size: f32,
    font_scale: f32,
    rows_per_column: usize,
    legend: &[LegendRun],
) {
    // Header line 1, its ascender on the top margin. The rifle and location are the caller's
    // words and give way first, so the readings after them always print.
    let mut y = PAGE_HEIGHT - MARGIN - regular.ascent(header_size);
    let header1 = regular.shorten_names(
        header_size,
        LINE_WIDTH,
        &[&config.rifle_name, &config.location],
        |names| {
            format!(
                "{} Loc: {} DA:{:.0} ft Pressure:{:.2}/{:.0} Temp:{:.0} Alt:{:.0} Wind:{:.0} Mph",
                names[0],
                names[1],
                config.density_altitude_ft,
                config.pressure_inhg,
                config.pressure_hpa,
                config.temperature_f,
                config.altitude_ft,
                config.wind_speed_mph
            )
        },
    );
    draw_centered_line(ops, regular, header_size, y, &header1, COLOR_BLACK);
    y -= LINE_PITCH;

    // Header line 2
    let header2 = regular.shorten_names(header_size, LINE_WIDTH, &[&config.solver_mode], |names| {
        format!(
            "TargetSpeed:{:.0} Solver: {} - Pg {}",
            config.target_speed_mph, names[0], page
        )
    });
    draw_centered_line(ops, regular, header_size, y, &header2, COLOR_BLACK);
    y -= 1.0;

    // Separator line after header
    draw_separator_line(ops, y);

    // The column headings, 5 mm under the rule, or lower when they are large enough that their
    // ascenders would cross it; the unit line under them, clear of their descenders.
    let sub_size = table_size - 1.0;
    let heading_y = y - (RULE_GAP + bold.ascent(table_size)).max(5.0);
    let sub_y = heading_y
        - (3.0 * font_scale).max(bold.descent(table_size) + bold.ascent(sub_size) + TEXT_GAP);
    draw_table_header(
        ops,
        bold,
        TABLE_X,
        heading_y,
        sub_y,
        table_size,
        sub_size,
        range_unit,
        &config.elevation_unit_label,
        &config.windage_unit_label,
    );

    // Select font for data rows (bold or regular)
    let data_face = if config.bold_data { bold } else { regular };

    // The first row's baseline: a row and a half under the headings as always, or just clear of
    // the unit line when that sits lower.
    let first_y = (heading_y - (ROW_HEIGHT + 2.5) * font_scale)
        .min(sub_y - bold.descent(sub_size) - TEXT_GAP - data_face.ascent(table_size));
    // What hangs under the table's closing rule: the sign legend, the load line, the timestamp
    // line and, on a truncated card, its note.
    let footer_lines = if config.truncation_note.is_empty() {
        2.0
    } else {
        3.0
    };
    let footer_depth = RULE_GAP
        + regular.ascent(footer_size)
        + footer_lines * LINE_PITCH
        + bold.descent(footer_size);
    let column_rows = rows_per_column.max(1) as f32;
    let pitch = (ROW_HEIGHT * font_scale)
        .min((first_y - 1.0 - footer_depth - MARGIN) / (column_rows - BASELINE_IN_ROW));

    // Split rows into left and right columns
    let mid = rows.len().div_ceil(2);
    let (left_rows, right_rows) = rows.split_at(mid);

    // Draw data rows with striping
    let mut baseline = first_y;
    for (i, left) in left_rows.iter().enumerate() {
        let right = right_rows.get(i);

        // Draw stripe background for alternating rows
        if i % 2 == 1 {
            draw_row_stripe(
                ops,
                TABLE_X,
                baseline + BASELINE_IN_ROW * pitch,
                8.0 * COL_WIDTH,
                pitch,
            );
        }

        // Draw left side data
        draw_data_row(
            ops,
            data_face,
            TABLE_X,
            baseline,
            left,
            table_size,
            &config.elevation_unit_label,
            &config.windage_unit_label,
        );

        // Draw right side data
        if let Some(r) = right {
            draw_data_row(
                ops,
                data_face,
                TABLE_X + 4.0 * COL_WIDTH,
                baseline,
                r,
                table_size,
                &config.elevation_unit_label,
                &config.windage_unit_label,
            );
        }

        baseline -= pitch;
    }

    // Separator line before footer, 1 mm under the last row
    let mut y = baseline + BASELINE_IN_ROW * pitch - 1.0;
    draw_separator_line(ops, y);
    y -= RULE_GAP + regular.ascent(footer_size);

    // The sign legend, directly under the table it explains and on every page, for the same
    // reason the provenance is: the page in a shooter's hand has to say how to read itself.
    for &(x, text, color) in legend {
        draw_text_ops(ops, regular.id, footer_size, x, y, text, color);
    }
    y -= LINE_PITCH;

    // Footer line 1: load data. A ladder card's `bc_label` replaces the scalar BC group
    // (MBA-1601); an empty one prints exactly the old text. The powder and bullet names give
    // way to the margins; the weight, BC and velocity always print.
    let bc_group = if config.bc_label.is_empty() {
        format!("{:.3} ({})", config.bc, config.drag_model.to_lowercase())
    } else {
        config.bc_label.clone()
    };
    let footer1 = regular.shorten_names(
        footer_size,
        LINE_WIDTH,
        &[&config.powder, &config.bullet],
        |names| {
            format!(
                "Powder:{} Bullet:{} Weight:{:.0}gr BC:{} Vel:{:.0}fps",
                names[0], names[1], config.weight_gr, bc_group, config.velocity_fps,
            )
        },
    );
    draw_centered_line(ops, regular, footer_size, y, &footer1, COLOR_BLACK);
    y -= LINE_PITCH;

    // Footer line 2: timestamp, plus the provenance of the numbers above it. Truncated
    // because both strings are caller-supplied and drawn on every page (the same reason the
    // header truncates), and omitted entirely when empty rather than printing a placeholder.
    let timestamp = get_timestamp();
    let engine = truncate_for_header(&config.engine_version, 24);
    let table = truncate_for_header(&config.table_version, 24);
    let footer2 = regular.shorten_names(footer_size, LINE_WIDTH, &[&engine, &table], |names| {
        let mut line = timestamp.clone();
        if !config.engine_version.is_empty() {
            line.push_str(&format!(" Engine:{}", names[0]));
        }
        if !config.table_version.is_empty() {
            line.push_str(&format!(" Table:{}", names[1]));
        }
        line
    });
    draw_centered_line(ops, regular, footer_size, y, &footer2, COLOR_BLACK);

    // Footer line 3: this card stops short of what was asked for (MBA-1477). Drawn on EVERY
    // page for the same reason the provenance is — pages get separated, and the page in a
    // shooter's hand is the one that has to be self-describing. Bold and red because it is
    // not provenance: it is the difference between "the card ends here" and "the bullet ends
    // here", and a field card is read in bad light. Omitted entirely when the card ran to its
    // requested end. Its figures are never cut: a note wider than the page prints smaller.
    if !config.truncation_note.is_empty() {
        y -= LINE_PITCH;
        draw_centered_line(
            ops,
            bold,
            footer_size,
            y,
            &config.truncation_note,
            COLOR_RED,
        );
    }
}

fn draw_row_stripe(ops: &mut Vec<Op>, x: f32, y: f32, width: f32, height: f32) {
    let points = vec![
        LinePoint {
            p: Point::new(Mm(x), Mm(y)),
            bezier: false,
        },
        LinePoint {
            p: Point::new(Mm(x + width), Mm(y)),
            bezier: false,
        },
        LinePoint {
            p: Point::new(Mm(x + width), Mm(y - height)),
            bezier: false,
        },
        LinePoint {
            p: Point::new(Mm(x), Mm(y - height)),
            bezier: false,
        },
    ];

    ops.push(Op::SetFillColor {
        col: Color::Rgb(Rgb::new(
            COLOR_STRIPE.0,
            COLOR_STRIPE.1,
            COLOR_STRIPE.2,
            None,
        )),
    });
    ops.push(Op::DrawPolygon {
        polygon: Polygon {
            rings: vec![PolygonRing { points }],
            mode: PaintMode::Fill,
            winding_order: WindingOrder::NonZero,
        },
    });
}

#[allow(clippy::too_many_arguments)] // Drawing primitive mirrors the PDF text/layout parameters.
fn draw_table_header(
    ops: &mut Vec<Op>,
    face: Face,
    x: f32,
    heading_y: f32,
    sub_y: f32,
    table_size: f32,
    sub_size: f32,
    range_unit: RangeUnit,
    elevation_unit: &str,
    windage_unit: &str,
) {
    let headers = [
        ("Range", COLOR_BLACK),
        ("Drop", COLOR_RED),
        ("Wind", COLOR_GREEN),
        ("Lead", COLOR_BLUE),
        ("Range", COLOR_BLACK),
        ("Drop", COLOR_RED),
        ("Wind", COLOR_GREEN),
        ("Lead", COLOR_BLUE),
    ];
    // Range columns use the card's range unit (Yd/M); Drop is the elevation unit,
    // Wind/Lead the (possibly different, MBA-1410) windage unit.
    let range_label = range_unit.label();
    let sub_headers = [
        range_label,
        elevation_unit,
        windage_unit,
        windage_unit,
        range_label,
        elevation_unit,
        windage_unit,
        windage_unit,
    ];

    for (i, ((header, color), sub)) in headers.iter().zip(sub_headers.iter()).enumerate() {
        let col_x = x + (i as f32 * COL_WIDTH) + (COL_WIDTH / 2.0);
        draw_centered_at(
            ops, face, table_size, col_x, heading_y, header, *color, CELL_WIDTH,
        );
        draw_centered_at(ops, face, sub_size, col_x, sub_y, sub, *color, CELL_WIDTH);
    }
}

/// Formats one Drop/Wind/Lead cell value for its column's angular unit (MBA-1410 fold-in
/// of an MBA-1355 backlog minor): whole turret clicks are integers, so `unit_label ==
/// "CLICKS"` prints with no decimal point -- every other unit (MIL/MOA/SMOA/IPHY) keeps
/// the pre-existing one-decimal-place format. Before this fix, a clicks dope card printed
/// e.g. "5.0" instead of "5" for every cell.
///
/// ONE decimal place is the contract for an angular adjustment on EVERY surface that shows
/// these rows, screen included: a turret's resolution is 0.1, and a second decimal is a
/// precision the shooter cannot dial. It is also how a printed card and a screen came to
/// disagree -- 2.4478 MIL read `2.45` on screen against `2.4` on paper, half a click apart
/// on a 0.1-mil turret. Linear columns are unaffected; they keep their own precision.
///
/// The rounding is Rust's: correct rounding of the value's exact binary expansion, with
/// ties-to-even. That differs from rounding the SHORTEST DECIMAL spelling of the same
/// double, which is what most platform number formatters do -- 7.35 is just below the tie
/// and prints `7.3` here, while a decimal half-up formatter prints `7.4`. Any client that
/// must agree with the paper has to match this, which is why
/// `format_adjustment_pins_one_decimal_place_including_the_near_ties` pins the vectors.
fn format_adjustment(value: f64, unit_label: &str) -> String {
    if unit_label.eq_ignore_ascii_case("clicks") {
        format!("{:.0}", value)
    } else {
        format!("{:.1}", value)
    }
}

/// Fix-round I-1: renders an `Option<f64>` dope-card cell honestly. `Some(v)` delegates to
/// `format_adjustment` exactly as before; `None` renders as an em-dash rather than a
/// plausible-looking (but fake) `0.0`. `DopeCardRow` made drop/wind/lead mandatory, so
/// this distinction didn't exist before Task 10 promoted the card onto `CardRow`, whose
/// equivalent fields are `Option`. It matters because Task 11's adaptive card engine --
/// the reason this module accepts `CardRow` at all -- always emits `lead_adj: None`; an
/// `unwrap_or(0.0)` would print a full Lead column of confident-looking zeroes for a card
/// that carries no lead data whatsoever.
fn format_adjustment_cell(value: Option<f64>, unit_label: &str) -> String {
    match value {
        Some(v) => format_adjustment(v, unit_label),
        None => "—".to_string(),
    }
}

/// Formats `CardRow::range` for the dope card's Range column. The pre-Task-10
/// `DopeCardRow` stored range as `u32` yards -- always a bare integer. `CardRow::range`
/// is `f64`: the `trajectory -o pdf` call site now explicitly rounds to whole yards
/// before building each row (`main.rs::dope_card_row_from_sample`, fix-round C-1 --
/// sampled ranges are exact multiples of a metre-denominated sample interval, so their
/// yard conversion is genuinely fractional and would NOT fall into the noise band below
/// on its own), so its rows always land in the integer branch here; a future caller with
/// genuinely fractional ranges (Task 11/12's adaptive cards) renders with one decimal
/// instead, e.g. `417.3` -> "417.3". The `< 0.05` band exists only to absorb ordinary
/// floating-point rounding noise around an already-whole number, not to "round" a
/// meaningfully fractional value down to the nearest integer.
fn format_range(range: f64) -> String {
    let rounded = range.round();
    if (range - rounded).abs() < 0.05 {
        format!("{:.0}", rounded)
    } else {
        format!("{:.1}", range)
    }
}

#[allow(clippy::too_many_arguments)] // Drawing primitive mirrors the PDF text/layout parameters.
fn draw_data_row(
    ops: &mut Vec<Op>,
    face: Face,
    x: f32,
    baseline: f32,
    row: &CardRow,
    table_size: f32,
    elevation_unit: &str,
    windage_unit: &str,
) {
    let values = [
        (format_range(row.range), COLOR_BLACK),
        (
            format_adjustment_cell(row.drop_adj, elevation_unit),
            COLOR_RED,
        ),
        (
            format_adjustment_cell(row.wind_adj, windage_unit),
            COLOR_GREEN,
        ),
        (
            format_adjustment_cell(row.lead_adj, windage_unit),
            COLOR_BLUE,
        ),
    ];

    for (i, (value, color)) in values.iter().enumerate() {
        let col_x = x + (i as f32 * COL_WIDTH) + (COL_WIDTH / 2.0);
        draw_centered_at(
            ops, face, table_size, col_x, baseline, value, *color, CELL_WIDTH,
        );
    }
}

/// Push the PDF ops for a run of text, wrapped in its own text section.
///
/// `x`/`y` are the baseline origin in mm (matches printpdf 0.7's `use_text` convention).
fn draw_text_ops(
    ops: &mut Vec<Op>,
    font: &FontId,
    size: f32,
    x: f32,
    y: f32,
    text: &str,
    color: (f32, f32, f32),
) {
    ops.push(Op::StartTextSection);
    ops.push(Op::SetFillColor {
        col: Color::Rgb(Rgb::new(color.0, color.1, color.2, None)),
    });
    ops.push(Op::SetFont {
        font: PdfFontHandle::External(font.clone()),
        size: Pt(size),
    });
    ops.push(Op::SetLineHeight { lh: Pt(size) });
    ops.push(Op::SetTextCursor {
        pos: Point::new(Mm(x), Mm(y)),
    });
    ops.push(Op::ShowText {
        items: vec![TextItem::Text(text.to_string())],
    });
    ops.push(Op::EndTextSection);
}

/// Draws `text` centred on `center_x`, measured in `face`, at `size` or, if it would be wider
/// than `max_width`, at the size that makes it exactly that wide.
#[allow(clippy::too_many_arguments)] // Drawing primitive mirrors the PDF text/layout parameters.
fn draw_centered_at(
    ops: &mut Vec<Op>,
    face: Face,
    size: f32,
    center_x: f32,
    y: f32,
    text: &str,
    color: (f32, f32, f32),
    max_width: f32,
) {
    let size = face.size_to_fit(size, text, max_width);
    let x = center_x - face.width(size, text) / 2.0;
    draw_text_ops(ops, face.id, size, x, y, text, color);
}

/// Draws `text` centred on the page, within its side margins.
fn draw_centered_line(
    ops: &mut Vec<Op>,
    face: Face,
    size: f32,
    y: f32,
    text: &str,
    color: (f32, f32, f32),
) {
    draw_centered_at(
        ops,
        face,
        size,
        PAGE_WIDTH / 2.0,
        y,
        text,
        color,
        LINE_WIDTH,
    );
}

fn get_timestamp() -> String {
    use std::time::{SystemTime, UNIX_EPOCH};

    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();

    let secs_per_day = 86400u64;
    let secs_per_hour = 3600u64;
    let secs_per_min = 60u64;

    let days_since_epoch = now / secs_per_day;
    let time_of_day = now % secs_per_day;

    let hours = time_of_day / secs_per_hour;
    let minutes = (time_of_day % secs_per_hour) / secs_per_min;
    let seconds = time_of_day % secs_per_min;

    let mut year = 1970;
    let mut remaining_days = days_since_epoch as i64;

    loop {
        let days_in_year = if is_leap_year(year) { 366 } else { 365 };
        if remaining_days < days_in_year {
            break;
        }
        remaining_days -= days_in_year;
        year += 1;
    }

    let days_in_months: [i64; 12] = if is_leap_year(year) {
        [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    } else {
        [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    };

    let month_names = [
        "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
    ];
    let day_names = ["Thu", "Fri", "Sat", "Sun", "Mon", "Tue", "Wed"];

    let mut month = 0;
    for (i, &days) in days_in_months.iter().enumerate() {
        if remaining_days < days {
            month = i;
            break;
        }
        remaining_days -= days;
    }

    let day = remaining_days + 1;
    // The Unix epoch (1970-01-01) was a Thursday and day_names is Thursday-first, so no offset.
    let day_of_week = (days_since_epoch % 7) as usize;

    let (hour_12, am_pm) = if hours == 0 {
        (12, "AM")
    } else if hours < 12 {
        (hours, "AM")
    } else if hours == 12 {
        (12, "PM")
    } else {
        (hours - 12, "PM")
    };

    format!(
        "{} {} {:02} {:02}:{:02}:{:02} {} UTC {}",
        day_names[day_of_week], month_names[month], day, hour_12, minutes, seconds, am_pm, year
    )
}

fn is_leap_year(year: i64) -> bool {
    (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_density_altitude() {
        // MBA-643: Test with Glenn's reference conditions
        // altitude=2500ft, pressure=27.32inHg (station), temp=55°F
        // Glenn's tool: DA ≈ 2835 ft
        let da = calculate_density_altitude(2500.0, 27.32, 55.0);
        assert!(
            da > 2500.0 && da < 3500.0,
            "DA should be ~3000 ft for near-standard conditions, got {}",
            da
        );

        // Higher temp should increase DA
        let da_hot = calculate_density_altitude(2500.0, 27.32, 95.0);
        assert!(da_hot > da, "Higher temp should increase DA");

        // Lower pressure (thinner air) should increase DA
        let da_low_press = calculate_density_altitude(2500.0, 25.0, 55.0);
        assert!(da_low_press > da, "Lower pressure should increase DA");

        // Standard conditions at sea level: DA ≈ 0
        let da_standard = calculate_density_altitude(0.0, 29.92, 59.0);
        assert!(
            da_standard.abs() < 100.0,
            "Standard conditions should give DA near 0, got {}",
            da_standard
        );
    }

    /// MBA-1410 fold-in: a clicks dope-card cell must print as a bare integer ("5"), not
    /// "5.0" -- the trailing-`.0` bug tracked as an MBA-1355 backlog minor. Every other
    /// unit keeps its pre-existing one-decimal-place format.
    #[test]
    fn format_adjustment_drops_the_decimal_for_clicks_only() {
        assert_eq!(format_adjustment(5.0, "CLICKS"), "5");
        assert_eq!(format_adjustment(-3.0, "CLICKS"), "-3");
        assert_eq!(format_adjustment(5.0, "clicks"), "5", "case-insensitive");
        assert_eq!(format_adjustment(2.34, "MIL"), "2.3");
        assert_eq!(format_adjustment(2.34, "MOA"), "2.3");
        assert_eq!(format_adjustment(2.34, "SMOA"), "2.3");
        assert_eq!(format_adjustment(2.34, "IPHY"), "2.3");
    }

    /// The one-decimal contract, pinned as vectors any other surface can be held to.
    ///
    /// Every client that renders these same rows -- the on-screen card in both mobile apps
    /// -- must produce these strings from these doubles, or a shooter's screen and his paper
    /// disagree. The last four are the cases that catch a mismatch: `6.25` is an exact binary
    /// tie (ties-to-even, so `6.2`), `7.35` and `0.15` are just BELOW their ties (`7.3`,
    /// `0.1`) while `2.35` is just above (`2.4`). A formatter that rounds the shortest
    /// decimal spelling half-up prints `6.3`, `7.4` and `0.2` for the first three.
    #[test]
    fn format_adjustment_pins_one_decimal_place_including_the_near_ties() {
        for (value, expected) in [
            (0.0_f64, "0.0"),
            (0.65, "0.7"),
            (1.4551, "1.5"),
            (2.4478, "2.4"),
            (3.575, "3.6"),
            (4.8412, "4.8"),
            (-0.105, "-0.1"),
            (-0.21, "-0.2"),
            (-0.315, "-0.3"),
            (-0.42, "-0.4"),
            (-0.55, "-0.6"),
            (-0.65, "-0.7"),
            (-0.75, "-0.8"),
            (6.25, "6.2"),
            (7.35, "7.3"),
            (0.15, "0.1"),
            (2.35, "2.4"),
        ] {
            assert_eq!(format_adjustment(value, "MIL"), expected, "{value:?}");
            assert_eq!(format_adjustment(value, "MOA"), expected, "{value:?}");
        }
    }

    /// Fix-round I-1: a missing column must render as an honest em-dash, never a
    /// plausible-looking fake `0.0` -- pinned for both a decimal unit and a clicks unit,
    /// since a naive fix might special-case `None` only inside one branch of
    /// `format_adjustment`'s clicks/non-clicks split.
    #[test]
    fn format_adjustment_cell_renders_none_as_an_em_dash_not_a_fake_zero() {
        assert_eq!(format_adjustment_cell(Some(2.34), "MIL"), "2.3");
        assert_eq!(format_adjustment_cell(Some(5.0), "CLICKS"), "5");
        assert_eq!(format_adjustment_cell(None, "MIL"), "—");
        assert_eq!(format_adjustment_cell(None, "CLICKS"), "—");
    }

    #[test]
    fn density_altitude_uses_published_nws_pressure_altitude_equation() {
        // 20.670988150011322 inHg is exactly 700 hPa under the standard conversion.
        // Keep the public-unit fixture literal independent of the production conversion constant.
        let pressure_inhg = 20.670_988_150_011_322;
        let density_altitude = calculate_density_altitude(0.0, pressure_inhg, 55.0);

        assert!((density_altitude - 11_962.774_017_764_264).abs() < 1e-6);

        let standard_pressure_inhg = 29.921_255_347_141_39;
        let standard_density_altitude =
            calculate_density_altitude(0.0, standard_pressure_inhg, 59.0);
        assert!(standard_density_altitude.abs() < 1e-9);
    }

    /// MBA-1593: a header restated for the air a solve flew. Where the solve substituted (the
    /// sea-level defaults at 1500 m), the header is the flown air's; where it flew what it was
    /// handed, every field is the caller's own figure, bit for bit, density altitude included.
    #[test]
    fn header_atmosphere_states_the_flown_air_and_keeps_what_was_flown_as_supplied() {
        use crate::atmosphere::{
            resolve_station_conditions_with_pressure_mode, PressureReferenceMode,
        };
        let flown_at = |temperature_c: f64, pressure_hpa: f64, altitude_m: f64| {
            resolve_station_conditions_with_pressure_mode(
                temperature_c,
                pressure_hpa,
                altitude_m,
                PressureReferenceMode::Absolute,
            )
        };

        let stated = HeaderAtmosphere::new(59.0, 1013.25 / 33.8639, 1013.25);
        let flown = flown_at(15.0, 1013.25, 1500.0);
        let header = stated.as_flown((15.0, 1013.25), flown);
        assert_eq!(header.temperature_f, flown.0 * 9.0 / 5.0 + 32.0);
        assert_eq!(header.pressure_hpa, flown.1);
        assert_eq!(header.pressure_inhg, flown.1 / 33.8639);
        assert_eq!(
            header.density_altitude_ft,
            calculate_density_altitude(0.0, header.pressure_inhg, header.temperature_f)
        );
        assert_eq!(
            format!(
                "{:.0} {:.2}/{:.0} {:.0}",
                header.density_altitude_ft,
                header.pressure_inhg,
                header.pressure_hpa,
                header.temperature_f
            ),
            "4919 24.97/846 41"
        );

        // Explicit pressure, default temperature: only the temperature is substituted.
        let stated = HeaderAtmosphere::new(59.0, 845.6 / 33.8639, 845.6);
        let header = stated.as_flown((15.0, 845.6), flown_at(15.0, 845.6, 1500.0));
        assert_eq!(header.pressure_inhg, stated.pressure_inhg);
        assert_eq!(header.pressure_hpa, stated.pressure_hpa);
        assert_ne!(header.temperature_f, stated.temperature_f);

        // Flown as supplied: unchanged, including a figure whose hPa round trip would not
        // reproduce it ((30.245 * 33.8639) / 33.8639 is 30.244999...).
        let supplied = ((59.5 - 32.0) * 5.0 / 9.0, 30.245 * 33.8639);
        let stated = HeaderAtmosphere::new(59.5, 30.245, 30.245 * 33.8639);
        let header = stated.as_flown(supplied, flown_at(supplied.0, supplied.1, 0.0));
        assert_eq!(header, stated);
        assert_ne!(supplied.1 / 33.8639, 30.245);
    }

    // -----------------------------------------------------------------------------------
    // Task 10 (0.33.0 decision-support Plan B): CardRow-based range formatting + PDF
    // generation smoke tests.
    // -----------------------------------------------------------------------------------

    /// Pinned brief examples: a legacy-integer range renders with no decimal point, a
    /// genuinely fractional one (as Task 11's adaptive engine can now produce) renders
    /// with exactly one.
    #[test]
    fn format_range_pinned_examples() {
        assert_eq!(format_range(400.0), "400");
        assert_eq!(format_range(417.3), "417.3");
    }

    /// The pre-Task-10 call site rounded to `u32` before storing, so its yard conversion
    /// was never exactly integral (floating-point noise). The new `f64`-range path must
    /// still collapse that noise to the same bare integer -- this is the `< 0.05`
    /// tolerance's whole reason to exist.
    #[test]
    fn format_range_absorbs_floating_point_noise_around_a_whole_number() {
        assert_eq!(format_range(400.02), "400");
        assert_eq!(format_range(399.98), "400");
        assert_eq!(format_range(100.0 + 1e-9), "100");
        // The band rule now exists in two copies (this function and
        // `format_adaptive_card_range` in `main.rs`), so these fixtures are the sync
        // mechanism between them -- more coverage right at and near the +-0.05 edge.
        assert_eq!(format_range(400.04), "400");
        assert_eq!(format_range(399.96), "400");
        assert_eq!(format_range(0.0), "0");
    }

    #[test]
    fn format_range_renders_one_decimal_outside_the_noise_band() {
        assert_eq!(format_range(417.3), "417.3");
        assert_eq!(format_range(100.5), "100.5");
        assert_eq!(format_range(400.08), "400.1");
        // 400.05 is exactly the band's edge in decimal, but not in binary: the nearest f64 to
        // 400.05 is a hair above it, so `(range - rounded).abs() < 0.05` is false and this
        // renders with one decimal rather than collapsing to "400".
        assert_eq!(format_range(400.05), "400.1");
    }

    #[test]
    fn ladder_bc_label_states_the_band_range() {
        assert_eq!(
            ladder_bc_label("G1", &[0.45, 0.42], 0.4, false),
            "0.420-0.450 (g1 ladder)"
        );
        assert_eq!(
            ladder_bc_label("G1", &[0.45, 0.42], 0.4, true),
            "0.400-0.450 (g1 ladder+gap)"
        );
        assert_eq!(
            ladder_bc_label("G7", &[0.25], 0.243, false),
            "0.250 (g7 ladder)"
        );
        // Bands that differ only past the printed precision print as one figure.
        assert_eq!(
            ladder_bc_label("G7", &[0.2504, 0.2496], 0.243, false),
            "0.250 (g7 ladder)"
        );
        assert_eq!(ladder_bc_label("G1", &[], 0.4, false), "");
    }

    fn test_config() -> DopeCardConfig {
        DopeCardConfig {
            rifle_name: "Test Rifle".to_string(),
            location: "Test Range".to_string(),
            density_altitude_ft: 1500.0,
            pressure_inhg: 29.92,
            pressure_hpa: 1013.25,
            temperature_f: 59.0,
            altitude_ft: 1000.0,
            wind_speed_mph: 5.0,
            target_speed_mph: 0.0,
            solver_mode: "offline".to_string(),
            powder: "Test Powder".to_string(),
            bullet: "Test Bullet".to_string(),
            weight_gr: 175.0,
            bc: 0.5,
            drag_model: "g7".to_string(),
            bc_label: String::new(),
            velocity_fps: 2700.0,
            font_scale: 1.0,
            bold_data: false,
            elevation_unit_label: "MIL".to_string(),
            windage_unit_label: "MIL".to_string(),
            engine_version: "0.0.0-test".to_string(),
            table_version: String::new(),
            truncation_note: String::new(),
        }
    }

    fn test_row(range: f64) -> CardRow {
        CardRow {
            range,
            drop_linear: None,
            drop_adj: Some(1.0),
            come_up: None,
            wind_linear: None,
            wind_adj: Some(0.5),
            velocity: None,
            energy: None,
            time: None,
            lead_adj: Some(0.2),
            wind_columns: Vec::new(),
        }
    }

    fn assert_valid_pdf_bytes(bytes: &[u8]) {
        assert!(!bytes.is_empty(), "PDF output must not be empty");
        assert_eq!(&bytes[..5], b"%PDF-", "output must start with a PDF header");
    }

    #[test]
    fn generate_dope_card_pdf_is_non_empty_for_a_single_row() {
        let config = test_config();
        let rows = vec![test_row(100.0)];
        let bytes = generate_dope_card_pdf(&config, &rows, RangeUnit::Yards)
            .expect("single-row dope card should generate");
        assert_valid_pdf_bytes(&bytes);
    }

    /// 120 rows forces the two-column, ~98-rows-per-page layout past a single page
    /// (`data_rows_per_page` is well under 120 at the default font scale), exercising the
    /// pagination path `generate_dope_card_pdf` walks via `total_pages`/`page_rows`.
    #[test]
    fn generate_dope_card_pdf_is_non_empty_for_120_rows_pagination() {
        let config = test_config();
        let rows: Vec<CardRow> = (0..120)
            .map(|i| test_row(100.0 + i as f64 * 25.0))
            .collect();
        let bytes = generate_dope_card_pdf(&config, &rows, RangeUnit::Meters)
            .expect("120-row dope card should generate and paginate");
        assert_valid_pdf_bytes(&bytes);
    }

    /// Fix-round I-1: Task 11's adaptive card engine -- the reason this module accepts
    /// `CardRow` at all -- always emits `lead_adj: None`. The full renderer must still
    /// produce a valid PDF for that row shape (via `format_adjustment_cell`'s em-dash,
    /// not `unwrap_or(0.0)`'s fake zero); this exercises `draw_data_row` end to end,
    /// while `format_adjustment_cell_renders_none_as_an_em_dash_not_a_fake_zero` above
    /// pins the exact string.
    #[test]
    fn generate_dope_card_pdf_succeeds_when_lead_adj_is_none() {
        let config = test_config();
        let mut row = test_row(100.0);
        row.lead_adj = None;
        let bytes = generate_dope_card_pdf(&config, &[row], RangeUnit::Yards)
            .expect("a row missing lead_adj must still render, not error");
        assert_valid_pdf_bytes(&bytes);
    }

    /// A zero-page PDF is not a useful answer from a public library API: both in-tree callers
    /// (`trajectory -o pdf`, `adaptive-card -o pdf`) already guard against empty rows
    /// themselves, but a binding calling this function directly should get a named error, not
    /// a silently-empty document.
    #[test]
    fn generate_dope_card_pdf_rejects_empty_rows() {
        let config = test_config();
        let err = generate_dope_card_pdf(&config, &[], RangeUnit::Yards)
            .expect_err("an empty row set must not silently produce a PDF");
        assert!(err.to_string().contains("rows"), "{err}");
    }

    /// The pagination `generate_dope_card_pdf` uses is now a public function (the bridge's
    /// `card.pdf` reports a page count from it), so pin its numbers: they are part of that
    /// response contract, and a silent change here would silently mislabel every PDF the
    /// bridge returns.
    #[test]
    fn dope_card_rows_per_page_pins_the_preset_scales() {
        // 279.4 - 20 - 36 = 223.4 mm usable / (4.5 * scale) mm per visual row, floored,
        // capped at 52 visual rows, doubled for the two-column layout.
        // The 52-visual-row cap bites below ~0.955 scale (223.4 / 4.5 / 52), so Small and
        // every scale under it are cap-limited rather than height-limited — which is why
        // Small and the 0.5 floor agree.
        assert_eq!(dope_card_rows_per_page(FontSizePreset::Small.scale()), 104);
        assert_eq!(dope_card_rows_per_page(FontSizePreset::Medium.scale()), 98);
        assert_eq!(dope_card_rows_per_page(FontSizePreset::Large.scale()), 70);
        assert_eq!(dope_card_rows_per_page(0.5), 104);
        // Out-of-band scales are clamped, exactly as the generator clamps them.
        assert_eq!(dope_card_rows_per_page(0.01), dope_card_rows_per_page(0.5));
        assert_eq!(dope_card_rows_per_page(99.0), dope_card_rows_per_page(3.0));
    }

    #[test]
    fn dope_card_page_count_rounds_up_and_reports_zero_for_no_rows() {
        let per_page = dope_card_rows_per_page(1.0);
        assert_eq!(dope_card_page_count(0, 1.0), 0);
        assert_eq!(dope_card_page_count(1, 1.0), 1);
        assert_eq!(dope_card_page_count(per_page, 1.0), 1);
        assert_eq!(dope_card_page_count(per_page + 1, 1.0), 2);
        assert_eq!(dope_card_page_count(per_page * 3, 1.0), 3);
    }

    /// The generator must paginate by the same function it reports: a PDF built from
    /// `per_page + 1` rows has to carry a second page's worth of ops, which shows up as a
    /// materially larger document than the single-page case.
    #[test]
    fn generated_pdf_grows_when_page_count_grows() {
        let config = test_config();
        let per_page = dope_card_rows_per_page(config.font_scale);
        let rows: Vec<CardRow> = (0..per_page).map(|i| test_row(100.0 + i as f64)).collect();
        let one_page = generate_dope_card_pdf(&config, &rows, RangeUnit::Yards).unwrap();
        assert_eq!(dope_card_page_count(rows.len(), config.font_scale), 1);

        let mut rows_plus_one = rows.clone();
        rows_plus_one.push(test_row(100.0 + per_page as f64));
        let two_pages = generate_dope_card_pdf(&config, &rows_plus_one, RangeUnit::Yards).unwrap();
        assert_eq!(
            dope_card_page_count(rows_plus_one.len(), config.font_scale),
            2
        );
        assert!(
            two_pages.len() > one_page.len(),
            "a second page must add bytes: {} vs {}",
            one_page.len(),
            two_pages.len()
        );
    }

    /// `RangeUnit::label()` untested was Task 10 review Minor #3: a swapped `Yd`/`M` would
    /// ship silently on `adaptive-card -o pdf`'s Range column sub-header.
    #[test]
    fn range_unit_label_matches_its_variant() {
        assert_eq!(RangeUnit::Yards.label(), "Yd");
        assert_eq!(RangeUnit::Meters.label(), "M");
    }

    /// The footer line as the page builds it, with `powder` for the powder name.
    fn footer_with(face: &Face, powder: &str) -> String {
        face.shorten_names(FOOTER_FONT_SIZE, LINE_WIDTH, &[powder, "SMK"], |names| {
            format!("Powder:{} Bullet:{} Vel:2700fps", names[0], names[1])
        })
    }

    /// A name of any length comes back shortened to the line, its readings whole; a name of
    /// combining marks, which have no advance and so fit at any length, stops at
    /// `MAX_NAME_CHARS`; and a short name is untouched.
    #[test]
    fn names_shorten_to_the_line_and_the_cap() {
        let bytes = find_font_file("LiberationSans-Regular").expect("font");
        let font = ParsedFont::from_bytes(&bytes, 0, &mut Vec::new()).expect("parsed font");
        let id = PdfDocument::new("test").add_font(&font);
        let face = Face {
            id: &id,
            font: &font,
        };

        assert_eq!(
            footer_with(&face, "Varget"),
            "Powder:Varget Bullet:SMK Vel:2700fps"
        );

        let wide = "W".repeat(1_000_000);
        let line = footer_with(&face, &wide);
        assert!(face.width(FOOTER_FONT_SIZE, &line) <= LINE_WIDTH, "{line}");
        assert!(line.starts_with("Powder:WWW") && line.ends_with("... Bullet:SMK Vel:2700fps"));
        // As many as fit: one more W would not.
        let kept = line.matches('W').count();
        let one_more = line.replacen("W", "WW", 1);
        assert!(
            face.width(FOOTER_FONT_SIZE, &one_more) > LINE_WIDTH,
            "{kept} W kept"
        );

        let marks = "\u{301}".repeat(1_000_000);
        let line = footer_with(&face, &marks);
        assert_eq!(line.matches('\u{301}').count(), MAX_NAME_CHARS - 3);
        assert!(line.ends_with("... Bullet:SMK Vel:2700fps"), "{line}");
    }
}
