//! Read text from generated PDFs for presentation assertions.
//!
//! Prefer poppler when installed; otherwise use printpdf's parser, which decodes
//! compressed content streams and embedded font mappings. The integration suite
//! compares both extractors on the same document when poppler is available.

#![allow(dead_code)]

/// Decode the document without requiring an external PDF utility.
pub fn native_text(pdf: &[u8], label: &str) -> String {
    let document =
        printpdf::PdfDocument::parse(pdf, &printpdf::PdfParseOptions::default(), &mut Vec::new())
            .unwrap_or_else(|error| panic!("{label}: could not parse PDF: {error}"));
    let text = document
        .extract_text()
        .into_iter()
        .flatten()
        .collect::<Vec<_>>()
        .join("\n");
    assert!(
        !text.trim().is_empty(),
        "{label}: PDF contains no readable text"
    );
    text
}

/// Real extraction via poppler, or `None` when `pdftotext` is not installed. Feeds the
/// document on stdin (`pdftotext - -`) so no temporary file is involved.
pub fn pdftotext(pdf: &[u8]) -> Option<String> {
    use std::io::Write;
    use std::process::{Command, Stdio};

    let mut child = Command::new("pdftotext")
        .args(["-layout", "-", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .ok()?;
    child.stdin.take()?.write_all(pdf).ok()?;
    let out = child.wait_with_output().ok()?;
    if !out.status.success() {
        return None;
    }
    Some(String::from_utf8_lossy(&out.stdout).into_owned())
}

/// The card's drawn text as whitespace-separated tokens. Both the two-column table's
/// visual line order (`pdftotext -layout`) and the generator's draw order (native parser)
/// emit a row as `range drop wind lead`, so a row's cells are a contiguous token run
/// under either extractor.
pub fn tokens(pdf: &[u8], label: &str) -> Vec<String> {
    let text = pdftotext(pdf).unwrap_or_else(|| native_text(pdf, label));
    text.split_whitespace().map(str::to_string).collect()
}

/// True when `phrase`'s whitespace-separated words appear consecutively in the card's text.
///
/// Asserted on TOKENS rather than the raw string because the two extractors disagree about
/// runs of spaces — `pdftotext -layout` reconstructs inter-word gaps from glyph positions,
/// while the native parser emits exactly what was drawn — and a footer line is one drawn string
/// under both.
pub fn contains_phrase(pdf: &[u8], label: &str, phrase: &str) -> bool {
    let want: Vec<String> = phrase.split_whitespace().map(str::to_string).collect();
    let have = tokens(pdf, label);
    !want.is_empty() && have.windows(want.len()).any(|w| w == want.as_slice())
}

/// The `DA:… ft Pressure:…/… Temp:…` run a dope card's header prints for STATION air
/// `(temperature °C, pressure hPa)`, written out independently of the card code (MBA-1593):
/// the header's own 33.8639 hPa/inHg factor and formats, and the engine's density-altitude
/// formula. Feed it the air the rows flew, from
/// `atmosphere::resolve_station_conditions_with_pressure_mode`, to get what the header must say.
pub fn header_air_phrase(temperature_c: f64, pressure_hpa: f64) -> String {
    let pressure_inhg = pressure_hpa / 33.8639;
    let temperature_f = temperature_c * 9.0 / 5.0 + 32.0;
    let density_altitude_ft = ballistics_engine::pdf_dope_card::calculate_density_altitude(
        0.0,
        pressure_inhg,
        temperature_f,
    );
    format!(
        "DA:{density_altitude_ft:.0} ft Pressure:{pressure_inhg:.2}/{pressure_hpa:.0} \
         Temp:{temperature_f:.0}"
    )
}

/// One run of text as the card drew it: its page (from 0), its baseline origin in mm from the
/// page's bottom-left corner, its size in points, its characters, and its advance width in mm
/// from the widths of the embedded font that draws it. A dope card draws every string in a text
/// section of its own, so a run is one cell, one heading or one header or footer line, and the
/// runs come back in the order they were drawn.
#[derive(Debug, Clone)]
pub struct TextRun {
    pub page: usize,
    pub x_mm: f32,
    pub y_mm: f32,
    pub size_pt: f32,
    pub text: String,
    pub width_mm: f32,
    /// The drawing face's ascender and descender at this size, in mm, both positive.
    pub ascent_mm: f32,
    pub descent_mm: f32,
}

/// A run's extent in mm, from its advance width and its face's ascender and descender: two
/// boxes that do not meet cannot touch on paper.
#[derive(Debug, Clone, Copy)]
pub struct RunBox {
    pub left: f32,
    pub right: f32,
    pub bottom: f32,
    pub top: f32,
}

impl TextRun {
    pub fn bbox(&self) -> RunBox {
        RunBox {
            left: self.x_mm,
            right: self.x_mm + self.width_mm,
            bottom: self.y_mm - self.descent_mm,
            top: self.y_mm + self.ascent_mm,
        }
    }
}

impl RunBox {
    pub fn overlaps(&self, other: &RunBox) -> bool {
        self.left < other.right
            && other.left < self.right
            && self.bottom < other.top
            && other.bottom < self.top
    }
}

/// Every way the runs break a page's layout: a run whose box is not wholly inside the page's
/// `margin` (mm, all four sides), and two runs on one page whose boxes overlap. Empty when the
/// layout holds. A thousandth of a millimetre is allowed for rounding at the margins.
pub fn layout_faults(pages: &[(f32, f32)], runs: &[TextRun], margin: f32) -> Vec<String> {
    const SLACK: f32 = 1e-3;
    let mut faults = Vec::new();
    for run in runs {
        let (width, height) = pages[run.page];
        let b = run.bbox();
        if b.left < margin - SLACK
            || b.right > width - margin + SLACK
            || b.bottom < margin - SLACK
            || b.top > height - margin + SLACK
        {
            faults.push(format!(
                "page {}: {:?} at {b:?} is outside the {margin} mm margins of {width} x {height}",
                run.page + 1,
                run.text
            ));
        }
    }
    for (i, run) in runs.iter().enumerate() {
        for other in &runs[i + 1..] {
            if run.page == other.page && run.bbox().overlaps(&other.bbox()) {
                faults.push(format!(
                    "page {}: {:?} at {:?} overlaps {:?} at {:?}",
                    run.page + 1,
                    run.text,
                    run.bbox(),
                    other.text,
                    other.bbox()
                ));
            }
        }
    }
    faults
}

const MM_PER_PT: f32 = 25.4 / 72.0;

/// Every page's (width, height) in mm, and every text run the document draws, in draw order.
///
/// Read with printpdf's parser, so no external tool is involved. The characters come from the
/// embedded font's ToUnicode map, which is how the card's em dash and its numbers come back
/// exactly as they were written; the widths are the embedded font's own advances, the ones a
/// viewer lays the glyphs out with.
pub fn text_runs(pdf: &[u8], label: &str) -> (Vec<(f32, f32)>, Vec<TextRun>) {
    use printpdf::{Op, PdfFontHandle, TextItem};

    let document =
        printpdf::PdfDocument::parse(pdf, &printpdf::PdfParseOptions::default(), &mut Vec::new())
            .unwrap_or_else(|error| panic!("{label}: could not parse PDF: {error}"));
    let mut pages = Vec::new();
    let mut runs = Vec::new();
    for (page, content) in document.pages.iter().enumerate() {
        pages.push((
            content.media_box.width.0 * MM_PER_PT,
            content.media_box.height.0 * MM_PER_PT,
        ));
        let (mut x_mm, mut y_mm, mut size_pt) = (0.0, 0.0, 0.0);
        let mut face = None;
        for op in &content.ops {
            match op {
                Op::SetFont { font, size } => {
                    size_pt = size.0;
                    face = match font {
                        PdfFontHandle::External(id) => {
                            document.resources.fonts.map.get(id).map(|f| &f.parsed_font)
                        }
                        PdfFontHandle::Builtin(_) => None,
                    };
                }
                Op::SetTextCursor { pos } => {
                    x_mm = pos.x.0 * MM_PER_PT;
                    y_mm = pos.y.0 * MM_PER_PT;
                }
                Op::ShowText { items } => {
                    let face: &printpdf::ParsedFont =
                        face.unwrap_or_else(|| panic!("{label}: text without an embedded font"));
                    let em_mm = size_pt * MM_PER_PT;
                    let units_per_em = f32::from(face.units_per_em);
                    let mut text = String::new();
                    let mut advance = 0.0f32;
                    for item in items {
                        match item {
                            TextItem::GlyphIds(glyphs) => {
                                for glyph in glyphs {
                                    text.push_str(glyph.cid.as_deref().unwrap_or_else(|| {
                                        panic!("{label}: glyph {} has no Unicode", glyph.gid)
                                    }));
                                    let width =
                                        face.get_glyph_width(glyph.gid).unwrap_or_else(|| {
                                            panic!("{label}: glyph {} has no width", glyph.gid)
                                        });
                                    advance +=
                                        f32::from(width) - glyph.offset / 1000.0 * units_per_em;
                                }
                            }
                            // Thousandths of an em, subtracted (positive moves left).
                            TextItem::Offset(offset) => advance -= offset / 1000.0 * units_per_em,
                            TextItem::Text(t) => {
                                panic!("{label}: {t:?} is not drawn in the embedded font")
                            }
                        }
                    }
                    runs.push(TextRun {
                        page,
                        x_mm,
                        y_mm,
                        size_pt,
                        text,
                        width_mm: advance / units_per_em * em_mm,
                        ascent_mm: f32::from(face.font_metrics.ascent) / units_per_em * em_mm,
                        descent_mm: f32::from(face.font_metrics.descent).abs() / units_per_em
                            * em_mm,
                    });
                }
                _ => {}
            }
        }
    }
    (pages, runs)
}
