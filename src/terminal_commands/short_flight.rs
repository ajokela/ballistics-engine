//! A `trajectory` whose flight ended before the `--max-range` it was asked for, said the same
//! way by both terminals.
//!
//! The solver stops at the first of three things: the requested range, the ground plane
//! (`--bore-height` below the bore; gone under `--ignore-ground-impact`), or the integration
//! time cap. The table has always named the last two in its own closing line. Every other
//! form said nothing: the JSON's `max_range` and the CSV's were simply shorter than asked,
//! and `-o pdf` printed the rows the flight reached with no note, so a card ending at 514 yd
//! of a 1000 yd request read as complete. They now carry the [`ShortFlight`] built here.

use super::{card_distance_unit, UnitConverter};
use crate::cli_api::{TrajectoryResult, UnitSystem, TRAJECTORY_TIME_LIMIT_S};

/// What ended a flight short of its requested range.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShortFlightCause {
    /// The bullet reached the ground plane, the bore height below the bore.
    Ground,
    /// The integration ran out its time cap first (only possible with no ground to strike,
    /// or a bore far above it).
    TimeCap,
}

/// A flight that ended short of its requested range. Everything is metric; the methods
/// convert for display.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShortFlight {
    /// The range asked for (`--max-range`), metres.
    pub requested_m: f64,
    /// Where the flight ended, metres.
    pub reach_m: f64,
    /// The bore's height above the ground plane (`--bore-height`), metres.
    pub bore_height_m: f64,
    /// Why it ended there.
    pub cause: ShortFlightCause,
}

/// The [`ShortFlight`] for `result`, a solve asked to fly `requested_m` from a bore
/// `bore_height_m` above the ground, or `None` when it reached that range (within the 0.1 %
/// the CLI has always allowed for the last integration step).
pub fn short_flight(
    result: &TrajectoryResult,
    requested_m: f64,
    bore_height_m: f64,
) -> Option<ShortFlight> {
    let reached = result.max_range >= requested_m - (requested_m.abs() * 1e-3).max(1e-6);
    if reached {
        return None;
    }
    let timed_out = result
        .points
        .last()
        .is_some_and(|point| point.time >= TRAJECTORY_TIME_LIMIT_S - 0.05);
    Some(ShortFlight {
        requested_m,
        reach_m: result.max_range,
        bore_height_m,
        cause: if timed_out {
            ShortFlightCause::TimeCap
        } else {
            ShortFlightCause::Ground
        },
    })
}

impl ShortFlight {
    /// The bore height in `--bore-height`'s own unit (inches imperial, millimetres metric),
    /// to a tenth, with no trailing `.0`.
    fn bore_height(&self, units: UnitSystem) -> String {
        let (value, unit) = match units {
            UnitSystem::Imperial => (self.bore_height_m / 0.0254, "in"),
            UnitSystem::Metric => (self.bore_height_m * 1000.0, "mm"),
        };
        format!("{} {unit}", (value * 10.0).round() / 10.0)
    }

    /// The terminal sentence: the CLI's stderr warning (after `warning: `) and the JSON
    /// block's `message`. Ranges in `units`' distance unit.
    pub fn message(&self, units: UnitSystem) -> String {
        let unit = card_distance_unit(units);
        let requested = UnitConverter::distance_from_metric(self.requested_m, units);
        let reach = UnitConverter::distance_from_metric(self.reach_m, units);
        match self.cause {
            ShortFlightCause::Ground => format!(
                "trajectory ends at {reach:.0} {unit}: {requested:.0} {unit} was requested, but \
                 the bullet strikes the ground there, {} below the bore; raise --bore-height, or \
                 pass --ignore-ground-impact to fly on through the ground plane",
                self.bore_height(units)
            ),
            ShortFlightCause::TimeCap => format!(
                "trajectory ends at {reach:.0} {unit}: {requested:.0} {unit} was requested, but \
                 the flight ran out the {TRAJECTORY_TIME_LIMIT_S:.0} s integration time cap \
                 first; use a shorter --max-range or remove --ignore-ground-impact"
            ),
        }
    }

    /// The one line a dope card prints in its footer, in the form of
    /// [`crate::hold_curve::CardTruncation::printed_note`]: where the card stops, what was
    /// asked for, and why the flight ended. Ranges in YARDS, the CLI dope card's range unit
    /// whatever `--units` says; `last_row_yd` is the card's last printed row. The bore height
    /// is in `--bore-height`'s unit for `units`, so the flag that changes it reads the same.
    pub fn printed_note(&self, last_row_yd: f64, units: UnitSystem) -> String {
        let requested = UnitConverter::distance_from_metric(self.requested_m, UnitSystem::Imperial);
        let reach = UnitConverter::distance_from_metric(self.reach_m, UnitSystem::Imperial);
        match self.cause {
            ShortFlightCause::Ground => format!(
                "TRUNCATED at {last_row_yd:.0} yd: {requested:.0} yd requested, the bullet strikes \
                 the ground at {reach:.0} yd from a {} bore (--bore-height, --ignore-ground-impact)",
                self.bore_height(units)
            ),
            ShortFlightCause::TimeCap => format!(
                "TRUNCATED at {last_row_yd:.0} yd: {requested:.0} yd requested, the flight reaches \
                 the {TRAJECTORY_TIME_LIMIT_S:.0} s time cap at {reach:.0} yd"
            ),
        }
    }

    /// The JSON `truncated` block, beside the card commands' block of the same name:
    /// `requested_end` and `reach` in `units`' distance unit, `cause` (`"ground"` or
    /// `"time_cap"`) and the [`Self::message`] sentence.
    pub fn json(&self, units: UnitSystem) -> serde_json::Value {
        serde_json::json!({
            "requested_end": UnitConverter::distance_from_metric(self.requested_m, units),
            "reach": UnitConverter::distance_from_metric(self.reach_m, units),
            "cause": match self.cause {
                ShortFlightCause::Ground => "ground",
                ShortFlightCause::TimeCap => "time_cap",
            },
            "message": self.message(units),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flight(cause: ShortFlightCause) -> ShortFlight {
        ShortFlight {
            requested_m: 914.4,
            reach_m: 470.9,
            bore_height_m: 1.524,
            cause,
        }
    }

    #[test]
    fn the_ground_names_the_bore_height_and_the_way_out() {
        let short = flight(ShortFlightCause::Ground);
        assert_eq!(
            short.message(UnitSystem::Imperial),
            "trajectory ends at 515 yd: 1000 yd was requested, but the bullet strikes the \
             ground there, 60 in below the bore; raise --bore-height, or pass \
             --ignore-ground-impact to fly on through the ground plane"
        );
        assert_eq!(
            short.printed_note(514.0, UnitSystem::Metric),
            "TRUNCATED at 514 yd: 1000 yd requested, the bullet strikes the ground at 515 yd \
             from a 1524 mm bore (--bore-height, --ignore-ground-impact)"
        );
        let json = short.json(UnitSystem::Metric);
        assert_eq!(json["cause"], "ground");
        assert!((json["requested_end"].as_f64().unwrap() - 914.4).abs() < 1e-9);
    }

    #[test]
    fn the_time_cap_says_so() {
        let short = flight(ShortFlightCause::TimeCap);
        assert!(short
            .message(UnitSystem::Metric)
            .contains("ran out the 100 s integration time cap"));
        assert_eq!(
            short.printed_note(514.0, UnitSystem::Imperial),
            "TRUNCATED at 514 yd: 1000 yd requested, the flight reaches the 100 s time cap at \
             515 yd"
        );
        assert_eq!(short.json(UnitSystem::Imperial)["cause"], "time_cap");
    }
}
