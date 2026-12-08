//! One grammar for every target-size input (0.52.0).
//!
//! `monte-carlo --target-size` (the WEZ sweep, native and browser) and the `--target` flag of
//! `hold-corridor`, `error-budget` and `tolerance` all describe a target the same way, through
//! [`parse_target_shape`]:
//!
//! * `WIDTHxHEIGHT` or `rect:WIDTHxHEIGHT` — a rectangle, full width by full height
//!   (`rectangle:` is accepted for `rect:`, and the `x` may be upper case);
//! * `circle:DIAMETER` — a circle, by its DIAMETER (`circ:` is accepted for `circle:`);
//! * a bare number is REFUSED. Before 0.52.0 `--target-size 12` meant a circle of RADIUS 12
//!   while `--target circle:12` meant a DIAMETER of 12, so "12" was a target twice as wide on
//!   one command as on the other. Reading it either way now would silently change someone's
//!   results, so the refusal names the conversion instead.
//!
//! Sizes stay in the caller's size unit (inches imperial / cm metric); each caller converts.
//! `mpbr --vital-zone` (a documented diameter) and `monte-carlo --target-radius` (a radius in
//! range units) are separate flags with their own names and are not parsed here.

/// A target as typed, in the command's size unit (inches imperial / cm metric).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TargetShape {
    /// A rectangle centered on the point of aim: full width (lateral) by full height.
    Rect { width: f64, height: f64 },
    /// A circle centered on the point of aim, by its DIAMETER.
    Circle { diameter: f64 },
}

/// The grammar, for help text and errors.
pub const TARGET_SHAPE_GRAMMAR: &str = "WIDTHxHEIGHT, rect:WIDTHxHEIGHT or circle:DIAMETER";

/// Parse a target size: `WIDTHxHEIGHT`, `rect:WIDTHxHEIGHT` or `circle:DIAMETER`. See the
/// module docs; a bare number is refused as ambiguous. `monte-carlo --target-size`, where a bare
/// number had a meaning before 0.52.0, adds the conversion from it
/// ([`crate::wez::parse_target_size`]); `--target` refused a bare number outright from 0.51.0,
/// so its refusal names no history (0.53.0: up to 0.52.0 it cited `--target-size`'s).
///
/// # Errors
///
/// A message naming the input when it is empty, a bare number, an unknown shape, or carries a
/// size that is not a finite number greater than zero.
pub fn parse_target_shape(spec: &str) -> Result<TargetShape, String> {
    let trimmed = spec.trim();
    if trimmed.is_empty() {
        return Err(format!("expected {TARGET_SHAPE_GRAMMAR}"));
    }
    let size = |token: &str, what: &str| -> Result<f64, String> {
        let token = token.trim();
        let value: f64 = token
            .parse()
            .map_err(|_| format!("'{trimmed}': {what} '{token}' is not a number"))?;
        if !value.is_finite() || value <= 0.0 {
            return Err(format!(
                "'{trimmed}': {what} must be finite and greater than zero"
            ));
        }
        Ok(value)
    };
    let rect = |pair: &str| -> Result<TargetShape, String> {
        let (width, height) = pair
            .split_once(['x', 'X'])
            .ok_or_else(|| format!("'{trimmed}': expected WIDTHxHEIGHT for a rectangle"))?;
        Ok(TargetShape::Rect {
            width: size(width, "width")?,
            height: size(height, "height")?,
        })
    };
    if let Some((shape, rest)) = trimmed.split_once(':') {
        return match shape.trim().to_ascii_lowercase().as_str() {
            "rect" | "rectangle" => rect(rest),
            "circle" | "circ" => Ok(TargetShape::Circle {
                diameter: size(rest, "diameter")?,
            }),
            other => Err(format!(
                "'{trimmed}': unknown shape '{other}' (expected {TARGET_SHAPE_GRAMMAR})"
            )),
        };
    }
    if trimmed.contains(['x', 'X']) {
        return rect(trimmed);
    }
    match trimmed.parse::<f64>() {
        Ok(value) if value.is_finite() && value > 0.0 => Err(format!(
            "'{trimmed}' is a single number, which is ambiguous: give circle:DIAMETER or \
             WIDTHxHEIGHT"
        )),
        Ok(_) => Err(format!(
            "'{trimmed}' is a single number, which is ambiguous, and not a size greater than \
             zero: give circle:DIAMETER or WIDTHxHEIGHT"
        )),
        Err(_) => Err(format!("'{trimmed}': expected {TARGET_SHAPE_GRAMMAR}")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_rectangle_is_wxh_with_or_without_its_prefix() {
        let want = TargetShape::Rect {
            width: 18.0,
            height: 30.0,
        };
        for spec in [
            "18x30",
            "18X30",
            " 18 x 30 ",
            "rect:18x30",
            "RECT:18x30",
            "rectangle:18x30",
        ] {
            assert_eq!(parse_target_shape(spec).unwrap(), want, "{spec}");
        }
    }

    #[test]
    fn a_circle_is_its_diameter() {
        for spec in ["circle:24", "Circle:24", "circ:24", " circle: 24 "] {
            assert_eq!(
                parse_target_shape(spec).unwrap(),
                TargetShape::Circle { diameter: 24.0 },
                "{spec}"
            );
        }
    }

    /// The shared parser names no history: `--target` never took a bare number, so its refusal
    /// must not cite `--target-size`'s (0.52.0 did). `--target-size` adds its own conversion
    /// (`crate::wez::parse_target_size`).
    #[test]
    fn a_bare_number_is_refused_as_ambiguous() {
        assert_eq!(
            parse_target_shape("12").unwrap_err(),
            "'12' is a single number, which is ambiguous: give circle:DIAMETER or WIDTHxHEIGHT"
        );
        assert!(!parse_target_shape(" 6.15 ")
            .unwrap_err()
            .contains("--target-size"));
        for spec in ["0", "-3"] {
            let message = parse_target_shape(spec).unwrap_err();
            assert!(
                message.contains("is a single number, which is ambiguous"),
                "{message}"
            );
            assert!(!message.contains("which is circle:"), "{message}");
        }
    }

    #[test]
    fn malformed_sizes_are_refused() {
        for spec in [
            "",
            "rect",
            "rect:12",
            "rect:0x5",
            "rect:5x-1",
            "circle:-1",
            "circle:0",
            "circle:abc",
            "circle:inf",
            "blob:3",
            "18x30x5",
            "abc",
            "x5",
            "nan",
        ] {
            assert!(
                parse_target_shape(spec).is_err(),
                "'{spec}' should be refused"
            );
        }
    }
}
