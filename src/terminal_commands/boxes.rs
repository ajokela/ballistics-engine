//! Box-drawn output that lines up: every line of a box or a grid has the same display width, and
//! each column's edges fall in the same place on every line.
//!
//! The CLI's tables and summary boxes were hand-padded format strings, and a label or a value
//! one character wider than the padding allowed for pushed its line's right border out of line
//! (`Energy(ft-lb)` in a ten-wide column, `5 mph` headers wider than their drift cells, the
//! summary boxes one short of their own frame). These helpers measure instead: a box is as wide
//! as its widest line, a grid rule is built from the same widths its cells are padded to.
//!
//! Widths are counted in `char`s. Every character these tables print (ASCII, the box-drawing
//! set, `°`, `—`, `•`, `→`, `Δ`) is one column wide in a terminal.

/// The display width of `text`: one column per `char` (see the module docs).
pub fn display_width(text: &str) -> usize {
    text.chars().count()
}

/// `text` left-aligned in `width` columns: padded with spaces on the right, never truncated.
pub fn pad_right(text: &str, width: usize) -> String {
    let mut out = text.to_string();
    out.push_str(&" ".repeat(width.saturating_sub(display_width(text))));
    out
}

/// A horizontal rule of a single-ruled grid: `left`, each column's width in `─` joined by
/// `junction`, then `right`. `grid_rule('┌', '┬', '┐', &[10, 10])` is `┌──────────┬──────────┐`.
pub fn grid_rule(left: char, junction: char, right: char, widths: &[usize]) -> String {
    let mut out = String::new();
    out.push(left);
    for (i, &width) in widths.iter().enumerate() {
        if i > 0 {
            out.push(junction);
        }
        out.push_str(&"─".repeat(width));
    }
    out.push(right);
    out
}

/// One line of a single-ruled grid: each cell padded on the right to its column's width (a cell
/// already wider than its column is left as it is; size the column with [`column_width`]).
pub fn grid_row<S: AsRef<str>>(cells: &[S], widths: &[usize]) -> String {
    let mut out = String::from("│");
    for (cell, &width) in cells.iter().zip(widths) {
        out.push_str(&pad_right(cell.as_ref(), width));
        out.push('│');
    }
    out
}

/// `value` to `decimals` places, as a table cell prints it, never as a negative zero: a value
/// that rounds to zero prints unsigned (`0.00`, not `-0.00`), so the row at a zero range reads
/// the same whichever side of the line of sight the bullet crossed it on. Every other value
/// prints as `format!("{value:.decimals$}")` does.
pub fn fixed(value: f64, decimals: usize) -> String {
    let text = format!("{value:.decimals$}");
    match text.strip_prefix('-') {
        Some(magnitude) if magnitude.bytes().all(|b| b == b'0' || b == b'.') => {
            magnitude.to_string()
        }
        _ => text,
    }
}

/// `text` with every negative zero printed as an unsigned zero: a signed number whose digits are
/// all zero (`-0.00`, `-0.000`, `-0`) loses its sign, wherever a writer printed it. [`fixed`]
/// does this for the cell a writer formats itself; this is the one path every line the CLI
/// prints and every reply the browser terminal returns goes through, so a writer that formats
/// with `{:.2}` instead of [`fixed`] still reads `0.00`, never `-0.00` (0.53.0 printed it in
/// the sampled CSV, the dial-plan holds and the BDC match). A `-` that follows a letter, digit,
/// `.` or `_` is not a sign (`1-0`, `x-0.0`), and `-0.05` is a value, not a zero. A sign that
/// follows a space becomes a space, not nothing, so a padded table cell keeps its width and its
/// box keeps its edge.
pub fn unsign_zero(text: &str) -> std::borrow::Cow<'_, str> {
    if !text.contains("-0") {
        return std::borrow::Cow::Borrowed(text);
    }
    let bytes = text.as_bytes();
    let mut out = String::with_capacity(text.len());
    let mut copied = 0;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'-'
            && bytes.get(i + 1) == Some(&b'0')
            && (i == 0
                || !matches!(bytes[i - 1], b'0'..=b'9' | b'a'..=b'z' | b'A'..=b'Z' | b'.' | b'_' | b'-'))
        {
            let mut end = i + 1;
            while bytes.get(end) == Some(&b'0') {
                end += 1;
            }
            if bytes.get(end) == Some(&b'.') {
                end += 1;
                while bytes.get(end) == Some(&b'0') {
                    end += 1;
                }
            }
            if !matches!(bytes.get(end), Some(b'0'..=b'9')) {
                out.push_str(&text[copied..i]);
                if i > 0 && bytes[i - 1] == b' ' {
                    out.push(' ');
                }
                copied = i + 1;
            }
            i = end;
        } else {
            i += 1;
        }
    }
    out.push_str(&text[copied..]);
    std::borrow::Cow::Owned(out)
}

/// The line under a sampled trajectory table naming where the path crosses the line of sight,
/// from the exact distances the solver found on its dense trajectory (`crossings_m`, metres), in
/// yards (`imperial`) or metres, to a hundredth. The table's `Zero` flag marks only the row
/// nearest each crossing, and a coarse sample interval can put two crossings between the same
/// two rows, so this line is where the exact distances are. The CLI and the browser terminal
/// print this one line.
pub fn crossings_line(crossings_m: &[f64], imperial: bool) -> String {
    if crossings_m.is_empty() {
        return "Line-of-sight crossings: none".to_string();
    }
    let places: Vec<String> = crossings_m
        .iter()
        .map(|&m| {
            if imperial {
                format!("{} yd", fixed(m * crate::constants::YARDS_PER_METER, 2))
            } else {
                format!("{} m", fixed(m, 2))
            }
        })
        .collect();
    format!("Line-of-sight crossings (exact): {}", places.join(", "))
}

/// [`fixed`] for a column that always carries its sign: `value` to `decimals` places as
/// `{value:+.decimals$}` prints it, except that a value that rounds to zero prints as `+0.000`
/// (never `-0.000`), the same as a positive zero, so the column stays signed and aligned.
pub fn signed_fixed(value: f64, decimals: usize) -> String {
    let text = format!("{value:+.decimals$}");
    match text.strip_prefix('-') {
        Some(magnitude) if magnitude.bytes().all(|b| b == b'0' || b == b'.') => {
            format!("+{magnitude}")
        }
        _ => text,
    }
}

/// [`signed_fixed`] right-aligned in `width` columns, as `{value:>+width$.decimals$}` aligns.
pub fn signed_fixed_w(value: f64, width: usize, decimals: usize) -> String {
    format!("{:>width$}", signed_fixed(value, decimals))
}

/// The width a column needs: `minimum`, or its widest cell, whichever is larger.
pub fn column_width<'a>(minimum: usize, cells: impl IntoIterator<Item = &'a str>) -> usize {
    cells
        .into_iter()
        .map(display_width)
        .fold(minimum, usize::max)
}

/// A double-ruled summary box (`╔═╗`, `║ … ║`, `╠═╣`, `╚═╝`) whose right border lines up on every
/// line: each line is padded to the box's inner width, which is the `minimum` it was made with
/// or its widest line, whichever is larger.
///
/// A line's trailing spaces are padding, not content, so a line written with its old hand
/// padding renders the same as one written without it.
#[derive(Debug, Clone)]
pub struct SummaryBox {
    minimum: usize,
    items: Vec<SummaryItem>,
}

#[derive(Debug, Clone)]
enum SummaryItem {
    Text(String),
    Rule,
}

impl SummaryBox {
    /// An empty box at least `minimum` columns wide inside its borders.
    pub fn new(minimum: usize) -> Self {
        Self {
            minimum,
            items: Vec::new(),
        }
    }

    /// Add a line of text.
    pub fn line(&mut self, text: impl Into<String>) -> &mut Self {
        let text: String = text.into();
        self.items
            .push(SummaryItem::Text(text.trim_end_matches(' ').to_string()));
        self
    }

    /// Add a `╠═╣` rule between sections.
    pub fn rule(&mut self) -> &mut Self {
        self.items.push(SummaryItem::Rule);
        self
    }

    /// The inner width the box renders at.
    pub fn inner_width(&self) -> usize {
        self.items
            .iter()
            .filter_map(|item| match item {
                SummaryItem::Text(text) => Some(text.as_str()),
                SummaryItem::Rule => None,
            })
            .map(display_width)
            .fold(self.minimum, usize::max)
    }

    /// The box, one `\n`-terminated line per border, rule and line of text.
    pub fn render(&self) -> String {
        let inner = self.inner_width();
        let border = |left: char, right: char| {
            let mut line = String::new();
            line.push(left);
            line.push_str(&"═".repeat(inner));
            line.push(right);
            line.push('\n');
            line
        };
        let mut out = border('╔', '╗');
        for item in &self.items {
            match item {
                SummaryItem::Text(text) => {
                    out.push('║');
                    out.push_str(&pad_right(text, inner));
                    out.push_str("║\n");
                }
                SummaryItem::Rule => out.push_str(&border('╠', '╣')),
            }
        }
        out.push_str(&border('╚', '╝'));
        out
    }
}

/// Every box-drawn block in `text` whose lines differ in display width, or whose column edges
/// do not sit where its top border's junctions do: `(first line of the block, what is wrong)`.
/// Empty when every table in `text` lines up. Used by the tests that hold the CLI's and the
/// browser terminal's tables to this.
///
/// A rule inside a box may open columns (`╤`, `┬`) under a full-width section, as the
/// `trajectory --compare` box does above its grid: the lines after it are held to its edges,
/// and it must keep every edge the lines above it had.
pub fn misaligned_boxes(text: &str) -> Vec<(String, String)> {
    const STARTS: [char; 9] = ['┌', '│', '├', '└', '╔', '║', '╠', '╚', '╟'];
    const EDGES: [char; 22] = [
        '│', '┬', '┼', '┴', '┌', '┐', '├', '┤', '└', '┘', '|', '║', '╔', '╗', '╠', '╣', '╚', '╝',
        '╤', '╧', '╪', '╟',
    ];
    let edges = |line: &str| -> Vec<usize> {
        line.chars()
            .enumerate()
            .filter(|(_, c)| EDGES.contains(c))
            .map(|(i, _)| i)
            .collect()
    };
    let mut problems = Vec::new();
    let mut block: Vec<&str> = Vec::new();
    let mut check = |block: &[&str]| {
        let Some(top) = block.first() else { return };
        let mut want = edges(top);
        for line in block {
            if line.contains('|') {
                problems.push((top.to_string(), format!("ASCII '|' in {line:?}")));
                return;
            }
            let have = edges(line);
            let opens_columns = line.contains(['╤', '┬']);
            let lines_up = if opens_columns {
                want.iter().all(|edge| have.contains(edge))
            } else {
                have == want
            };
            if display_width(line) != display_width(top) || !lines_up {
                problems.push((
                    top.to_string(),
                    format!("{line:?} does not line up with {top:?}"),
                ));
                return;
            }
            want = have;
        }
    };
    for line in text.lines() {
        if line.starts_with(STARTS) {
            block.push(line);
        } else {
            check(&block);
            block.clear();
        }
    }
    check(&block);
    problems
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_summary_box_is_as_wide_as_its_widest_line() {
        let mut b = SummaryBox::new(10);
        b.line(" short").rule().line(" a line longer than ten   ");
        let text = b.render();
        assert!(misaligned_boxes(&text).is_empty(), "{text}");
        let widths: Vec<usize> = text.lines().map(display_width).collect();
        assert!(widths
            .iter()
            .all(|&w| w == 2 + " a line longer than ten".len()));
        assert_eq!(
            text,
            "╔═══════════════════════╗\n\
             ║ short                 ║\n\
             ╠═══════════════════════╣\n\
             ║ a line longer than ten║\n\
             ╚═══════════════════════╝\n"
        );
    }

    #[test]
    fn fixed_never_prints_a_negative_zero() {
        assert_eq!(fixed(-0.004, 2), "0.00");
        assert_eq!(fixed(-0.0, 2), "0.00");
        assert_eq!(fixed(-0.0004, 3), "0.000");
        assert_eq!(fixed(-0.04, 1), "0.0");
        assert_eq!(fixed(-0.4, 0), "0");
        // Anything that does not round to zero keeps its sign and its digits.
        assert_eq!(fixed(-0.005_001, 2), "-0.01");
        assert_eq!(fixed(-1.234, 2), "-1.23");
        assert_eq!(fixed(0.004, 2), "0.00");
        assert_eq!(fixed(12.345_6, 3), "12.346");
        assert_eq!(format!("{:>8}", fixed(-0.001, 2)), "    0.00");
    }

    #[test]
    fn a_summary_box_keeps_its_minimum_width() {
        let mut b = SummaryBox::new(12);
        b.line(" x");
        assert_eq!(
            b.render(),
            "╔════════════╗\n║ x          ║\n╚════════════╝\n"
        );
    }

    #[test]
    fn grid_rules_and_rows_share_their_widths() {
        let widths = [4, column_width(3, ["wider", "x"])];
        let text = [
            grid_rule('┌', '┬', '┐', &widths),
            grid_row(&["ab", "wider"], &widths),
            grid_rule('├', '┼', '┤', &widths),
            grid_row(&["  1", "x"], &widths),
            grid_rule('└', '┴', '┘', &widths),
        ]
        .join("\n");
        assert!(misaligned_boxes(&text).is_empty(), "{text}");
        assert_eq!(grid_rule('┌', '┬', '┐', &widths), "┌────┬─────┐");
    }

    #[test]
    fn the_checker_names_a_misaligned_line_and_an_ascii_pipe() {
        let wide = "┌──┬──┐\n│ab│cde│\n└──┴──┘";
        assert_eq!(misaligned_boxes(wide).len(), 1);
        let pipe = "┌──┬──┐\n│ab|cd│\n└──┴──┘";
        assert!(misaligned_boxes(pipe)[0].1.contains("ASCII"));
        let short = "╔════╗\n║ ab ║\n║ a ║\n╚════╝";
        assert_eq!(misaligned_boxes(short).len(), 1);
        assert!(misaligned_boxes("┌──┬──┐\n│ab│cd│\n└──┴──┘\n").is_empty());
        // A rule may open columns under a full-width section; the rows after it follow it.
        let opened = "╔═════╗\n║title║\n╠══╤══╣\n║ab│cd║\n╚══╧══╝\n";
        assert!(misaligned_boxes(opened).is_empty());
        let row_off = "╔═════╗\n║title║\n╠══╤══╣\n║a│bcd║\n╚══╧══╝\n";
        assert_eq!(misaligned_boxes(row_off).len(), 1);
        let unopened = "╔═════╗\n║title║\n╠═════╣\n║ab│cd║\n╚══╧══╝\n";
        assert_eq!(misaligned_boxes(unopened).len(), 1);
    }

    /// A signed column prints a value that rounds to zero as `+0.000`; everything else is
    /// `{:+.N}` byte for byte.
    #[test]
    fn signed_fixed_never_prints_a_negative_zero() {
        assert_eq!(signed_fixed(-0.0004, 3), "+0.000");
        assert_eq!(signed_fixed(-0.0, 2), "+0.00");
        assert_eq!(signed_fixed(0.0, 3), "+0.000");
        assert_eq!(signed_fixed_w(-0.0004, 9, 3), "   +0.000");
        for v in [
            -0.0006,
            0.0006,
            -12.345,
            7.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            assert_eq!(signed_fixed(v, 3), format!("{v:+.3}"), "{v}");
            assert_eq!(signed_fixed_w(v, 11, 3), format!("{v:>+11.3}"), "{v}");
        }
    }

    /// A negative zero loses its sign wherever a writer printed it; a value, a hyphen between
    /// words or digits, and a ranged "-0" in a name do not change.
    #[test]
    fn unsign_zero_drops_only_the_sign_of_a_zero() {
        for (text, expected) in [
            ("200.00,-0.00,0.00", "200.00,0.00,0.00"),
            ("hold -0.000 mil", "hold  0.000 mil"),
            ("-0.0", "0.0"),
            ("a -0 b", "a  0 b"),
            ("\"x\": -0.0,", "\"x\":  0.0,"),
            ("│   -0.0 │", "│    0.0 │"),
            ("(-0.00)", "(0.00)"),
            ("-0.00\n-0.000\n", "0.00\n0.000\n"),
        ] {
            assert_eq!(unsign_zero(text), expected, "{text}");
        }
        for text in [
            "-0.05",
            "-0.001",
            "-1.00",
            "-10",
            "1-0",
            "2.0-0.0",
            "x-0.0",
            "a_-0.0",
            "--0.0",
            "2026-01-05",
            "-01",
            "no sign 0.00",
            "",
        ] {
            assert_eq!(unsign_zero(text), text, "{text}");
        }
    }
}
