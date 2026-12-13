// Unit tests for WASM bindings
//
// This is the terminal-parity suite: it drives `WasmBallistics::run_command` across the
// whole browser-CLI surface, so it requires the full command set (`wasm-terminal`). Run it
// with `wasm-pack test --node -- --no-default-features --features wasm-terminal`.
// Coverage for a command-gated build lives in `minimal_surface_tests` below, which compiles
// under every feature combination.
#[cfg(test)]
#[cfg(target_arch = "wasm32")]
#[cfg(feature = "wasm-terminal")]
mod tests {
    use crate::wasm::*;
    use wasm_bindgen_test::*;

    wasm_bindgen_test_configure!(run_in_browser);

    #[wasm_bindgen_test]
    fn test_wasm_ballistics_creation() {
        let wasm = WasmBallistics::new();
        assert!(wasm.run_command("help").is_ok());
    }

    #[wasm_bindgen_test]
    fn test_help_command() {
        let wasm = WasmBallistics::new();
        let result = wasm.run_command("help").unwrap();
        assert!(result.contains("Ballistics Engine"));
        assert!(result.contains("trajectory"));
        assert!(result.contains("zero"));
        assert!(result.contains("monte-carlo"));
    }

    #[wasm_bindgen_test]
    fn bc_convert_help_discloses_both_modes_and_phase_one_models() {
        let wasm = WasmBallistics::new();
        let help = wasm.run_command("help").unwrap();
        let index = help
            .split("Global Options:")
            .next()
            .expect("help has a command index");
        assert!(
            index.contains("\n  bc-convert "),
            "bc-convert is missing from the command index: {index}"
        );
        for expected in [
            "BC Convert Command:",
            "--source-model <MODEL>",
            "--target-model <MODEL>",
            "--bc <BC>",
            "--mach <MACH>",
            "--velocity <VEL>",
            "--bc-segment <VMIN:VMAX:BC>",
            "--speed-of-sound <VEL>",
            "g1|g7",
            "table/json/csv",
        ] {
            assert!(help.contains(expected), "help missing {expected:?}: {help}");
        }
        let command_help = wasm.run_command("bc-convert --help").unwrap();
        assert!(command_help.contains("BC Convert Command:"));
        assert!(command_help.contains("--source-model <MODEL>"));
    }

    #[wasm_bindgen_test]
    fn bc_convert_scalar_json_is_the_shared_formatter_verbatim() {
        let actual = WasmBallistics::new()
            .run_command(
                "bc-convert --source-model g1 --target-model g7 --bc 0.475 \
                 --velocity 2700 -o JSON",
            )
            .unwrap();
        let result = crate::bc_conversion::convert_bc_at_velocity(
            0.475,
            crate::DragModel::G1,
            crate::DragModel::G7,
            2700.0,
            crate::constants::SPEED_OF_SOUND_MPS / crate::constants::FPS_TO_MPS,
        )
        .unwrap();
        let expected = crate::bc_conversion::format_bc_conversion_report(
            &crate::bc_conversion::BcConversionReportV1::Scalar { result },
            crate::bc_conversion::BcConversionFormat::Json,
        )
        .unwrap();
        assert_eq!(actual, expected);
        let _: serde_json::Value =
            serde_json::from_str(&actual).expect("bc-convert JSON must be a pure document");
    }

    #[wasm_bindgen_test]
    fn bc_convert_metric_velocity_and_speed_of_sound_reach_the_canonical_fps_core() {
        let actual = WasmBallistics::new()
            .run_command(
                "--units metric bc-convert --source-model g7 --target-model g1 --bc 0.260 \
                 --velocity 800 --speed-of-sound 343 -o json",
            )
            .unwrap();
        let result = crate::bc_conversion::convert_bc_at_velocity(
            0.260,
            crate::DragModel::G7,
            crate::DragModel::G1,
            800.0 * crate::constants::MPS_TO_FPS,
            343.0 * crate::constants::MPS_TO_FPS,
        )
        .unwrap();
        let expected = crate::bc_conversion::format_bc_conversion_report(
            &crate::bc_conversion::BcConversionReportV1::Scalar { result },
            crate::bc_conversion::BcConversionFormat::Json,
        )
        .unwrap();
        assert_eq!(actual, expected);
    }

    #[wasm_bindgen_test]
    fn bc_convert_banded_json_includes_the_shared_g1_g7_recommendation() {
        let actual = WasmBallistics::new()
            .run_command(
                "bc-convert --source-model g1 --target-model g7 \
                 --bc-segment 2400:3200:0.505 --bc-segment 1800:2400:0.480 \
                 --bc-segment 1200:1800:0.430 -o json",
            )
            .unwrap();
        let segments = vec![
            crate::BCSegmentData {
                velocity_min: 2400.0,
                velocity_max: 3200.0,
                bc_value: 0.505,
            },
            crate::BCSegmentData {
                velocity_min: 1800.0,
                velocity_max: 2400.0,
                bc_value: 0.480,
            },
            crate::BCSegmentData {
                velocity_min: 1200.0,
                velocity_max: 1800.0,
                bc_value: 0.430,
            },
        ];
        let result = crate::bc_conversion::analyze_bc_segments(
            &segments,
            crate::DragModel::G1,
            crate::DragModel::G7,
            &[crate::DragModel::G1, crate::DragModel::G7],
            crate::constants::SPEED_OF_SOUND_MPS / crate::constants::FPS_TO_MPS,
        )
        .unwrap();
        let expected = crate::bc_conversion::format_bc_conversion_report(
            &crate::bc_conversion::BcConversionReportV1::Banded { result },
            crate::bc_conversion::BcConversionFormat::Json,
        )
        .unwrap();
        assert_eq!(actual, expected);
        assert!(
            actual.contains("\"recommendation\""),
            "banded JSON omitted the family recommendation: {actual}"
        );
        let _: serde_json::Value =
            serde_json::from_str(&actual).expect("banded bc-convert JSON must be pure JSON");
    }

    #[wasm_bindgen_test]
    fn bc_convert_rejects_invalid_modes_models_and_values() {
        let wasm = WasmBallistics::new();
        for (command, expected) in [
            (
                "bc-convert --source-model g2 --target-model g7 --bc 0.5 --mach 2",
                "expected g1 or g7",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 --bc 0.5",
                "exactly one of --mach or --velocity",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 --bc 0.5 --mach 2 \
                 --velocity 2200",
                "exactly one of --mach or --velocity",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 --bc 0.5 --mach 2 \
                 --bc-segment 1800:2600:0.5",
                "--bc cannot be used with --bc-segment",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 \
                 --bc-segment 1800:2600:0.5 --velocity 2200",
                "--bc-segment cannot be used with --mach or --velocity",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 --bc 0.5 --mach 2 \
                 --speed-of-sound 1116.437",
                "--speed-of-sound cannot be used with --mach",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 --bc 0.4 --bc 0.5 --mach 2",
                "the argument '--bc <BC>' cannot be used multiple times",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 \
                 --bc-segment 2600:1800:0.5",
                "VMIN must be finite and less than VMAX",
            ),
            (
                "bc-convert --source-model g1 --target-model g7 --bc 0.5 --mach 2 -o pdf",
                "has no PDF form",
            ),
        ] {
            let error = wasm.run_command(command).unwrap_err();
            let message = error.as_string().unwrap_or_default();
            assert!(
                message.contains(expected),
                "`{command}`: expected {expected:?}, got {message:?}"
            );
        }
    }

    #[wasm_bindgen_test]
    fn test_basic_trajectory_command() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308")
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
        assert!(result.contains("Range"));
        assert!(result.contains("Drop"));
        assert!(result.contains("Velocity"));
    }

    #[wasm_bindgen_test]
    fn test_trajectory_with_auto_zero() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 200")
            .unwrap();
        assert!(result.contains("Rifle zeroed at 200 yards"));
        assert!(result.contains("MOA"));
        assert!(result.contains("mrad"));
    }

    #[wasm_bindgen_test]
    fn test_metric_units() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("--units metric trajectory -v 823 -b 0.475 -m 10.9 -d 7.82")
            .unwrap();
        assert!(result.contains("m/s"));
        assert!(result.contains("meters"));
        assert!(!result.contains("yards"));
        assert!(!result.contains("fps"));
    }

    #[wasm_bindgen_test]
    fn test_json_output_format() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o json")
            .unwrap();
        assert!(result.contains("\"trajectory\""));
        assert!(result.contains("\"summary\""));
        assert!(result.contains("range_yards"));
        assert!(result.contains("drop_inches"));
        // MBA-1315: self-describing units/axes metadata, additive third top-level key
        // alongside the pre-existing "trajectory"/"summary" keys.
        assert!(result.contains("\"legend\""));
        assert!(result.contains("\"axes\""));
        assert!(result.contains("\"drift\""));
    }

    /// MBA-1315 axis-doc-vs-behavior (WASM parity with the native CLI legacy JSON test of the
    /// same name): `legend.axes.drift` must describe the SAME sign convention the formatter
    /// actually produces, not an assumed one. Wind FROM the left (`--wind-direction 270`)
    /// must drift `drift_inches` positive, and FROM the right (`90`) must drift it negative,
    /// exactly as the legend states -- identical in sign and source (`position.z`) to the
    /// native CLI legacy JSON's `x`.
    #[wasm_bindgen_test]
    fn json_legend_drift_axis_matches_observed_crosswind_sign() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o json")
            .unwrap();
        let doc: serde_json::Value = serde_json::from_str(&out).unwrap();
        let drift_text = doc["legend"]["axes"]["drift"]
            .as_str()
            .expect("legend.axes.drift string");
        assert!(
            drift_text.contains("shooter's") && drift_text.contains("right"),
            "legend.axes.drift wording changed; update this test's sign assumptions: {drift_text}"
        );
        assert!(drift_text.contains("positive"));

        fn last_drift_inches(json: &str) -> f64 {
            let doc: serde_json::Value = serde_json::from_str(json).unwrap();
            doc["trajectory"]
                .as_array()
                .expect("trajectory array")
                .last()
                .expect("at least one trajectory point")["drift_inches"]
                .as_f64()
                .expect("drift_inches is a number")
        }

        let baseline = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --full -o json")
            .unwrap();
        let from_left = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --wind-speed 10 \
                 --wind-direction 270 --full -o json",
            )
            .unwrap();
        let from_right = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --wind-speed 10 \
                 --wind-direction 90 --full -o json",
            )
            .unwrap();

        assert_eq!(
            last_drift_inches(&baseline),
            0.0,
            "a no-wind run must have zero lateral drift"
        );
        assert!(
            last_drift_inches(&from_left) > 0.0,
            "wind FROM the left (--wind-direction 270) must drift right (positive) per legend.axes.drift"
        );
        assert!(
            last_drift_inches(&from_right) < 0.0,
            "wind FROM the right (--wind-direction 90) must drift left (negative) per legend.axes.drift"
        );
    }

    #[wasm_bindgen_test]
    fn test_csv_output_format() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o csv")
            .unwrap();
        assert!(result.contains("Range(yards),Drop(inches)"));
        assert!(result.contains(","));
        assert!(!result.contains("Trajectory Calculation Results")); // CSV shouldn't have the header
    }

    #[wasm_bindgen_test]
    fn test_zero_command() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300")
            .unwrap();
        assert!(result.contains("Zero Calculation Results"));
        assert!(result.contains("Target Distance"));
        assert!(result.contains("MOA Adjustment"));
        assert!(result.contains("Mrad Adjustment"));
    }

    /// MBA-1427: the per-point effective drag coefficient, in the build its requester actually
    /// runs. MBA-1423 shipped it native-only; `with_drag_coefficient` had 6 references in
    /// main.rs and 0 in wasm.rs.
    #[wasm_bindgen_test]
    fn test_with_drag_coefficient_adds_the_key_to_json_points() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.243 -m 175 -d 0.308 --drag-model g7 --max-range 300 \
                 -o json --with-drag-coefficient",
            )
            .unwrap();
        assert!(
            result.contains("\"drag_coefficient\""),
            "the flag parsed but the key never reached the JSON: {result}"
        );
    }

    /// Off by default: without the flag the JSON must not gain the key, so an existing consumer
    /// sees an unchanged document.
    #[wasm_bindgen_test]
    fn test_drag_coefficient_is_absent_without_the_flag() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.243 -m 175 -d 0.308 --drag-model g7 --max-range 300 \
                 -o json",
            )
            .unwrap();
        assert!(
            !result.contains("drag_coefficient"),
            "drag_coefficient leaked into unflagged JSON: {result}"
        );
    }

    /// MBA-1426 item 2: the reference drag curves, from the terminal. The output IS the shared
    /// formatter's string — asserted by equality, not by spot-checking fragments, so this
    /// surface cannot drift from native the way the recoil CSV header did.
    #[wasm_bindgen_test]
    fn test_drag_curve_output_is_the_shared_formatter_verbatim() {
        let wasm = WasmBallistics::new();
        for (args, format) in [
            ("drag-curve", crate::drag::ReferenceDragCurveFormat::Table),
            (
                "drag-curve -o csv",
                crate::drag::ReferenceDragCurveFormat::Csv,
            ),
            (
                "drag-curve -o json",
                crate::drag::ReferenceDragCurveFormat::Json,
            ),
            (
                "drag-curve --drag-model gs -o csv",
                crate::drag::ReferenceDragCurveFormat::Csv,
            ),
        ] {
            let model = if args.contains("gs") {
                crate::DragModel::GS
            } else {
                crate::DragModel::G7
            };
            assert_eq!(
                wasm.run_command(args).unwrap(),
                crate::drag::format_reference_drag_curve(&model, format),
                "`{args}` diverged from the shared formatter"
            );
        }
    }

    /// A typo'd model must be a hard error, not a silent fall-through to the default — the
    /// silently-ignored-argument class the last two releases spent effort closing.
    #[wasm_bindgen_test]
    fn test_drag_curve_rejects_an_unknown_model_and_argument() {
        let wasm = WasmBallistics::new();
        assert!(wasm.run_command("drag-curve --drag-model g9").is_err());
        assert!(wasm.run_command("drag-curve --bogus-flag").is_err());
        // A junk format must get the invalid-format message, not be told PDF has no form —
        // blaming a format the user never mentioned (review finding).
        assert!(wasm.run_command("drag-curve -o yaml").is_err());
        assert!(wasm.run_command("drag-curve -o pdf").is_err());
    }

    /// Both additions must be discoverable, or they repeat --from-angle's fate (MBA-1418).
    ///
    /// The drag-curve assertion is anchored to the Commands INDEX row, not a bare substring:
    /// the review found the first draft's `contains("drag-curve")` was vacuous, satisfied by a
    /// pre-existing ".drg vendor drag-curve text" phrase in the loadDragTable Host API prose —
    /// it passed on a build with no drag-curve help at all, and the index row was in fact
    /// missing.
    #[wasm_bindgen_test]
    fn test_help_lists_the_new_surfaces() {
        let wasm = WasmBallistics::new();
        let help = wasm.run_command("help").unwrap();
        assert!(help.contains("--with-drag-coefficient"));
        let index = help
            .split("Global Options:")
            .next()
            .expect("help has a Commands index before Global Options");
        assert!(
            index.contains("\n  drag-curve "),
            "drag-curve is missing from the Commands index a user actually scans: {index}"
        );
        assert!(help.contains("Drag Curve Command:"));
    }

    /// MBA-1402 parity, reported by an external consumer against the 0.29.0 WASM build: native
    /// emits the solved zero angle on its JSON surface, the browser build emitted it only in the
    /// text banner. Someone parsing the WASM JSON therefore could not read back the angle the
    /// same run had just printed.
    #[wasm_bindgen_test]
    fn test_auto_zero_angle_is_present_in_json() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2650 -b 0.19 -m 77 -d 0.224 --drag-model g7 --sight-height 2.48 \
                 --auto-zero 100 --max-range 300 --ignore-ground-impact -o json",
            )
            .unwrap();
        assert!(
            result.contains("zero_angle_degrees"),
            "auto-zero JSON is missing zero_angle_degrees: {result}"
        );
    }

    /// And absent — not null — when auto-zero did not run, so a consumer that never uses it sees
    /// an unchanged document.
    #[wasm_bindgen_test]
    fn test_zero_angle_is_absent_without_auto_zero() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2650 -b 0.19 -m 77 -d 0.224 --drag-model g7 --max-range 300 -o json",
            )
            .unwrap();
        assert!(
            !result.contains("zero_angle_degrees"),
            "zero_angle_degrees must be absent on a run with no auto-zero: {result}"
        );
    }

    /// MBA-1426 items 3+4: the terminal's zero previously REJECTED every atmosphere flag
    /// (both its solve branches ran against AtmosphericConditions::default()), while native
    /// zero has carried them since MBA-1397/MBA-1422. These pin that the flags are accepted
    /// AND reach the physics.
    #[wasm_bindgen_test]
    fn test_zero_atmosphere_flags_reach_the_solve() {
        let wasm = WasmBallistics::new();
        let base = "zero -v 2700 -b 0.243 -m 175 -d 0.308 --target-distance 300";
        let sea = wasm.run_command(base).unwrap();
        let high = wasm
            .run_command(&format!("{base} --altitude 5000"))
            .unwrap();
        assert_ne!(
            sea, high,
            "--altitude parsed but never reached the zero solve"
        );

        let qnh = wasm
            .run_command(&format!(
                "{base} --pressure 24.90 --altitude 5000 --pressure-type qnh"
            ))
            .unwrap();
        let abs = wasm
            .run_command(&format!(
                "{base} --pressure 24.90 --altitude 5000 --pressure-type absolute"
            ))
            .unwrap();
        assert_ne!(qnh, abs, "--pressure-type parsed but inert on zero");
    }

    /// Density altitude supersedes pressure on the terminal's zero, with the notice spliced
    /// into the output text (this surface has no stderr).
    #[wasm_bindgen_test]
    fn test_zero_density_altitude_supersedes_and_says_so() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command(
                "zero -v 2700 -b 0.243 -m 175 -d 0.308 --target-distance 300 \
                 --density-altitude 5000 --pressure 29.92",
            )
            .unwrap();
        assert!(
            out.contains("--density-altitude supersedes"),
            "supersede notice missing: {out}"
        );
    }

    /// MBA-1426 item 5: the from-angle output names which root the single zero-range value
    /// refers to, matching native's primary_crossing disclosure.
    #[wasm_bindgen_test]
    fn test_from_angle_names_the_primary_crossing() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command("zero -v 2700 -b 0.243 -m 175 -d 0.308 --from-angle 0.14")
            .unwrap();
        assert!(
            out.contains("Primary Crossing:"),
            "primary crossing line missing: {out}"
        );
    }

    /// MBA-1426 item 4: the zero-day density altitude on trajectory --auto-zero.
    #[wasm_bindgen_test]
    fn test_trajectory_zero_day_density_altitude_changes_the_zero() {
        let wasm = WasmBallistics::new();
        let base = "trajectory -v 2700 -b 0.243 -m 175 -d 0.308 --drag-model g7 \
                    --max-range 500 --auto-zero 300";
        let plain = wasm.run_command(base).unwrap();
        let zday = wasm
            .run_command(&format!("{base} --zero-density-altitude 5000"))
            .unwrap();
        assert_ne!(plain, zday, "--zero-density-altitude parsed but inert");
    }

    /// MBA-1426 item 3: --pressure-type on the calculators that take --pressure.
    /// 0.53.0: an omitted imperial pressure flies the standard 1013.25 hPa, as the native CLI's
    /// does (29.921 255 579 748 475 inHg, which converts back to it exactly), not the rounded
    /// 29.92 inHg (1013.2079 hPa) it flew before. At sea level an omitted reading flies as its
    /// own value, so it is the typed standard value there, and not a typed 29.92.
    #[wasm_bindgen_test]
    fn an_omitted_imperial_pressure_flies_the_standard_1013_25_hpa() {
        let wasm = WasmBallistics::new();
        let shot = "trajectory -v 2650 -b 0.262 --drag-model g7 -m 175 -d 0.308 \
                    --max-range 1000 -o json";
        let run = |extra: &str| wasm.run_command(&format!("{shot}{extra}")).unwrap();
        let omitted = run("");
        assert_eq!(omitted, run(" --pressure 29.921255579748475"));
        assert_ne!(omitted, run(" --pressure 29.92"));
    }

    #[wasm_bindgen_test]
    fn test_calculators_honor_pressure_type() {
        let wasm = WasmBallistics::new();
        for (qnh, abs) in [
            (
                "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 \
                 --pressure 24.90 --altitude 5000 --pressure-type qnh --offline",
                "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 \
                 --pressure 24.90 --altitude 5000 --pressure-type absolute --offline",
            ),
            (
                "lead --target-speed 10 -v 2700 -b 0.243 -m 175 -d 0.308 \
                 --pressure 24.90 --altitude 5000 --pressure-type qnh",
                "lead --target-speed 10 -v 2700 -b 0.243 -m 175 -d 0.308 \
                 --pressure 24.90 --altitude 5000 --pressure-type absolute",
            ),
        ] {
            let a = wasm.run_command(qnh);
            let b = wasm.run_command(abs);
            match (a, b) {
                (Ok(x), Ok(y)) => assert_ne!(x, y, "pressure-type inert on: {qnh}"),
                (a, b) => panic!("calculator run failed: {a:?} / {b:?}"),
            }
        }
    }

    /// MBA-1605: `true-velocity` and `true-wind` must fly exactly the station pressure the
    /// library reduction gives, not merely a different one. Since the reduction stopped being a
    /// plain ratio, a 24.90 inHg reading fed to it as if it were hPa flies 17.05 inHg instead of
    /// 20.58; `test_calculators_honor_pressure_type` above only checks that the output moved, so
    /// it cannot see that. The station pressure is built with native `apply_pressure_mode`'s
    /// factors and arithmetic (`HPA_PER_INHG`, 0.3048 m/ft, the reading scaled by the
    /// station/QNH ratio), so at sea level the reading comes back bit-exact. Mirrors native
    /// `qnh_matches_absolute_at_the_reduced_station_pressure_on_every_subcommand`.
    #[wasm_bindgen_test]
    fn test_true_velocity_and_true_wind_qnh_fly_the_reduced_station_pressure() {
        let wasm = WasmBallistics::new();
        let commands = [
            "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 --offline \
             -o json",
            "true-wind --miss 600:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 \
             -d 0.308 -o json",
        ];
        for (reading, altitude_ft) in [(24.90_f64, 5000.0_f64), (30.31, 0.0)] {
            let qnh_hpa = reading * crate::constants::HPA_PER_INHG;
            let station_hpa =
                crate::atmosphere::reduce_qnh_to_station_pressure(qnh_hpa, altitude_ft * 0.3048);
            let station_inhg = reading * (station_hpa / qnh_hpa);
            for command in commands {
                let qnh = wasm
                    .run_command(&format!(
                        "{command} --pressure {reading} --altitude {altitude_ft} \
                         --pressure-type qnh"
                    ))
                    .unwrap_or_else(|e| panic!("{command}: {e:?}"));
                let absolute = wasm
                    .run_command(&format!(
                        "{command} --pressure {station_inhg} --altitude {altitude_ft} \
                         --pressure-type absolute"
                    ))
                    .unwrap_or_else(|e| panic!("{command}: {e:?}"));
                assert_eq!(
                    qnh, absolute,
                    "`{command} --pressure {reading} --pressure-type qnh` at {altitude_ft} ft \
                     differs from `--pressure {station_inhg}` absolute"
                );
            }
        }
    }

    /// MBA-1418: `zero --from-angle` works in the browser terminal but had no tests here and
    /// was absent from the help text, so it was effectively undiscoverable. The inverse reports
    /// BOTH line-of-sight crossings a bore angle produces, and names which one `zero_range` is.
    #[wasm_bindgen_test]
    fn test_zero_from_angle_reports_both_crossings() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("zero -v 2700 -b 0.243 -m 175 -d 0.308 --from-angle 0.14")
            .unwrap();
        assert!(result.contains("Zero"), "unexpected output: {result}");
        // A bore angle generally crosses the line of sight twice; both must be reported rather
        // than the tool silently picking one.
        assert!(
            result.contains("Near Zero") || result.contains("near"),
            "the near crossing is missing: {result}"
        );
        assert!(
            result.contains("Far Zero") || result.contains("far"),
            "the far crossing is missing: {result}"
        );
    }

    /// The two modes are mutually exclusive on native, and the terminal must agree rather than
    /// silently honouring one of them.
    #[wasm_bindgen_test]
    fn test_zero_from_angle_conflicts_with_target_distance() {
        let wasm = WasmBallistics::new();
        let result = wasm.run_command(
            "zero -v 2700 -b 0.243 -m 175 -d 0.308 --from-angle 0.14 --target-distance 300",
        );
        assert!(
            result.is_err(),
            "--from-angle with --target-distance must be refused, got: {result:?}"
        );
    }

    /// `--from-angle` must appear in the terminal help, or a browser user has no way to find it.
    #[wasm_bindgen_test]
    fn test_help_lists_from_angle() {
        let wasm = WasmBallistics::new();
        let help = wasm.run_command("help").unwrap();
        assert!(
            help.contains("--from-angle"),
            "the zero command's --from-angle is missing from the terminal help"
        );
    }

    /// The trajectory help gives the zero day's air and the pressure mode an
    /// entry each; they used to appear only inside `--zero-density-altitude`'s description, or
    /// not at all. `tests/wasm_help_drift.rs` checks every command's flags against its help.
    #[wasm_bindgen_test]
    fn trajectory_help_lists_the_zero_day_air_and_the_pressure_mode() {
        let help = WasmBallistics::new().run_command("help").unwrap();
        let section = help
            .split("Trajectory Command:")
            .nth(1)
            .and_then(|rest| rest.split("Zero Command:").next())
            .expect("a trajectory help section");
        for entry in [
            "    --zero-temperature <",
            "    --zero-pressure <",
            "    --zero-pressure-type <",
            "    --zero-humidity <",
            "    --zero-altitude <",
            "    --pressure-type <",
            "    --density-altitude <",
        ] {
            assert!(section.contains(entry), "no {entry:?} entry: {section}");
        }
    }

    /// `monte-carlo` prints the CLI's summary box, and a `--seed` draws the same shots every
    /// time (the CLI's bytes are pinned in tests/golden/browser_parity).
    #[wasm_bindgen_test]
    fn test_monte_carlo_command() {
        let wasm = WasmBallistics::new();
        let line = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 100 --seed 42";
        let result = wasm.run_command(line).unwrap();
        assert!(result.contains("MONTE CARLO RESULTS"), "{result}");
        assert!(result.contains("100 simulations"), "{result}");
        assert!(result.contains("Mean Range:"), "{result}");
        assert!(result.contains("Mean Impact Vel:"), "{result}");
        assert_eq!(result, wasm.run_command(line).unwrap());
    }

    /// The browser's monte-carlo summary carries the CLI summary box's miss-radius rows and
    /// footnote, in either unit system: 12 of 30 shots reach the target plane (the unperturbed
    /// shot's ground impact) here, too few to support any measured radius but the mean.
    #[wasm_bindgen_test]
    fn monte_carlo_summary_ends_with_the_clis_dispersion_rows() {
        let wasm = WasmBallistics::new();
        for (line, unit) in [
            (
                "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 30 --seed 7",
                "yd",
            ),
            (
                "--units metric monte-carlo -v 823 -b 0.475 -m 10.9 -d 7.82 -n 30 --seed 7",
                "m",
            ),
        ] {
            let result = wasm.run_command(line).unwrap();
            let rows: Vec<&str> = result
                .lines()
                .map(|row| row.trim_matches('║').trim_end())
                .collect();
            let heading = rows
                .iter()
                .position(|row| *row == format!(" Radii about mean point of impact ({unit})"))
                .unwrap_or_else(|| panic!("no dispersion block: {result}"));
            let labels: Vec<&str> = rows[heading + 2..heading + 8]
                .iter()
                .map(|row| row.split(':').next().unwrap().trim())
                .collect();
            assert_eq!(
                labels,
                ["R50", "Mean Radius", "R90", "R95", "R99", "Sigma"],
                "{result}"
            );
            assert!(
                !rows[heading + 3].contains('*'),
                "mean radius is never marked"
            );
            assert!(
                result.ends_with(
                    "\n* Rests on fewer than 10 shots beyond it: the Rayleigh figure is the \
                     better estimate.\n"
                ),
                "{result}"
            );
        }
    }

    #[wasm_bindgen_test]
    fn test_estimate_bc_command() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("estimate-bc -v 2700 -m 168 -d 0.308 --data \"100,2.5;200,10.2;300,23.5\"")
            .unwrap();
        assert!(result.contains("BC Estimation Results"));
        assert!(result.contains("Estimated BC"));
        // Default --drag-model is "both", so a G1 and a G7 row are printed, each fit to the
        // 3-point drop series.
        assert!(result.contains("G1"));
        assert!(result.contains("G7"));
        assert!(result.contains("drop (3 pts)"));
    }

    /// Without `--sight-height`, `estimate-bc` fits a zeroed card with the 2 in / 50 mm every
    /// command uses, as native does. Imperial used to fit 0.05 m (1.9685 in): the CLI's own 2 in
    /// card for a G1 0.475 load fitted G1 0.480 instead of 0.475.
    #[wasm_bindgen_test]
    fn estimate_bc_defaults_to_the_2_in_sight_height() {
        let wasm = WasmBallistics::new();
        let imperial = "estimate-bc -v 2700 -m 168 -d 0.308 --zero-range 100 \
                        --data \"200,3.527;300,13.476;400,30.937\"";
        let omitted = wasm.run_command(imperial).unwrap();
        assert_eq!(
            omitted,
            wasm.run_command(&format!("{imperial} --sight-height 2"))
                .unwrap()
        );
        assert_ne!(
            omitted,
            wasm.run_command(&format!("{imperial} --sight-height 1.9685"))
                .unwrap()
        );
        let metric = "--units metric estimate-bc -v 823 -m 10.9 -d 7.82 --zero-range 100 \
                      --data \"200,0.12012;300,0.44123;400,1.00113\"";
        assert_eq!(
            wasm.run_command(metric).unwrap(),
            wasm.run_command(&format!("{metric} --sight-height 50"))
                .unwrap()
        );
    }

    #[wasm_bindgen_test]
    fn test_estimate_bc_velocity_and_drag_model() {
        let wasm = WasmBallistics::new();
        // G7-only, fit against a velocity-retention series.
        let result = wasm
            .run_command(
                "estimate-bc -v 2650 -m 77 -d 0.224 \
                 --velocity-data \"200,2270;400,1930;600,1610\" --drag-model g7",
            )
            .unwrap();
        assert!(result.contains("BC Estimation Results"));
        assert!(result.contains("G7"));
        assert!(result.contains("velocity (3 pts)"));
        // g7-only must NOT print a G1 row.
        assert!(!result.contains("G1"));
    }

    #[wasm_bindgen_test]
    fn test_advanced_physics_flags() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
             --enable-magnus --enable-coriolis --enable-spin-drift \
             --twist-rate 10 --latitude 45",
            )
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
        // The trajectory should complete without errors when physics flags are enabled
    }

    #[wasm_bindgen_test]
    fn omitted_twist_matches_miller_default_and_explicit_override_wins() {
        let wasm = WasmBallistics::new();
        let final_drift = |output: &str, key: &str| {
            let json: serde_json::Value = serde_json::from_str(output).unwrap();
            json["trajectory"].as_array().unwrap().last().unwrap()[key]
                .as_f64()
                .unwrap()
        };
        let command = "trajectory -v 2750 -b 0.219 -m 77 -d 0.224 --drag-model G7 \
                       --enable-spin-drift --max-range 500 -o json";
        let default_twist = crate::stability::default_twist_inches(
            0.224 * 0.0254,
            77.0 * crate::constants::GRAINS_TO_KG,
            2750.0 * 0.3048,
        );

        let omitted = wasm.run_command(command).unwrap();
        let explicit_default = wasm
            .run_command(&format!("{command} --twist-rate {default_twist:.17}"))
            .unwrap();
        let explicit_twelve = wasm
            .run_command(&format!("{command} --twist-rate 12"))
            .unwrap();

        let omitted_drift = final_drift(&omitted, "drift_inches");
        let default_drift = final_drift(&explicit_default, "drift_inches");
        let twelve_drift = final_drift(&explicit_twelve, "drift_inches");
        assert!((omitted_drift - default_drift).abs() < 1e-9);
        assert!((omitted_drift - twelve_drift).abs() > 0.1);

        let metric_command = "trajectory --units metric -v 838.2 -b 0.219 -m 4.98951607 \
                              -d 5.6896 --drag-model G7 --enable-spin-drift \
                              --max-range 457.2 -o json";
        let metric_default_twist =
            crate::stability::default_twist_inches(5.6896 * 0.001, 4.98951607 * 0.001, 838.2);
        let omitted_metric = wasm.run_command(metric_command).unwrap();
        let explicit_default_metric = wasm
            .run_command(&format!(
                "{metric_command} --twist-rate {:.17}",
                metric_default_twist * 25.4
            ))
            .unwrap();
        assert!(
            (final_drift(&omitted_metric, "drift_cm")
                - final_drift(&explicit_default_metric, "drift_cm"))
            .abs()
                < 1e-9
        );
    }

    #[wasm_bindgen_test]
    fn test_environmental_conditions() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
             --temperature 32 --pressure 25.0 --humidity 80 --altitude 5000 \
             --wind-speed 10 --wind-direction 90",
            )
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
    }

    #[wasm_bindgen_test]
    fn test_full_trajectory_output() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --full --max-range 500")
            .unwrap();
        // With --full flag, we should see more data points
        let lines: Vec<&str> = result.lines().collect();
        let data_lines = lines.iter().filter(|l| l.contains("yd")).count();
        assert!(data_lines > 5); // Should have many data points with --full
    }

    #[wasm_bindgen_test]
    fn test_powder_temperature_sensitivity() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
             --use-powder-sensitivity --powder-temp 90 --powder-temp-sensitivity 1.5",
            )
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
    }

    #[wasm_bindgen_test]
    fn explicit_zero_velocity_ignores_linear_powder_adjustment() {
        let wasm = WasmBallistics::new();
        // Table format: the "Rifle zeroed at ..." banner is a table-only human header
        // (MBA-1294(a) keeps JSON/CSV pure), and this test reads the banner's adjustment line.
        let command = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
                       --auto-zero 300 --zero-velocity 2400 --zero-temperature 20 \
                       --max-range 100";
        let zero_line = |output: &str| output.lines().next().unwrap().to_string();

        let without_linear = zero_line(&wasm.run_command(command).unwrap());
        let with_linear = zero_line(
            &wasm
                .run_command(&format!(
                    "{command} --use-powder-sensitivity --powder-temp-sensitivity 5"
                ))
                .unwrap(),
        );

        assert!(without_linear.starts_with("Rifle zeroed at 300 yards"));
        assert_eq!(with_linear, without_linear);
    }

    #[wasm_bindgen_test]
    fn auto_zero_inherits_explicit_shot_day_powder_temperature() {
        let wasm = WasmBallistics::new();
        // Table format: reads the auto-zero banner's adjustment (banner is table-only
        // since MBA-1294(a); JSON/CSV stay pure machine output).
        let command = "trajectory -v 2650 -b 0.19 -m 77 -d 0.224 --drag-model g7 \
                       --temperature 32 --powder-temp 68 \
                       --powder-temp-curve 32:2650,77:2720 \
                       --auto-zero 100 --max-range 100";
        let adjustment = |output: &str| {
            output
                .lines()
                .next()
                .and_then(|line| line.split_once("(Adjustment: "))
                .map(|(_, value)| value.to_string())
                .expect("successful auto-zero adjustment")
        };

        let inherited = adjustment(&wasm.run_command(command).unwrap());
        let explicit = adjustment(
            &wasm
                .run_command(&format!("{command} --zero-powder-temp 68"))
                .unwrap(),
        );

        assert_eq!(inherited, explicit);

        let zero_air = adjustment(
            &wasm
                .run_command(&format!("{command} --zero-temperature 77"))
                .unwrap(),
        );
        let explicit_zero_air = adjustment(
            &wasm
                .run_command(&format!(
                    "{command} --zero-temperature 77 --zero-powder-temp 77"
                ))
                .unwrap(),
        );

        assert_eq!(zero_air, explicit_zero_air);
    }

    #[wasm_bindgen_test]
    fn metric_default_powder_temperature_represents_70_fahrenheit() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory --units metric -v 800 -b 0.3 -m 10 -d 7.62 \
                 --temperature 30 --use-powder-sensitivity \
                 --powder-temp-sensitivity 1 --max-range 1 -o json",
            )
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&result).unwrap();
        let actual_velocity = json["trajectory"][0]["velocity_mps"].as_f64().unwrap();
        let reference_temp_c = (70.0 - 32.0) * 5.0 / 9.0;
        let expected_velocity = 800.0 + (30.0 - reference_temp_c);

        assert!((actual_velocity - expected_velocity).abs() < 1e-9);
    }

    #[wasm_bindgen_test]
    fn test_shooting_angle() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --shooting-angle 15")
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
    }

    #[wasm_bindgen_test]
    fn test_drag_models() {
        let wasm = WasmBallistics::new();

        // Test G1 model
        let g1_result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model G1")
            .unwrap();
        assert!(g1_result.contains("Trajectory Calculation Results"));

        // Test G7 model
        let g7_result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model G7")
            .unwrap();
        assert!(g7_result.contains("Trajectory Calculation Results"));
    }

    /// A word neither terminal knows is refused, thrown in the CLI's words with no prefix of its
    /// own (it was returned as "Error: Unknown command ..." text, which read as a success).
    #[wasm_bindgen_test]
    fn test_invalid_command() {
        let wasm = WasmBallistics::new();
        let thrown = wasm.run_command("invalid-command").unwrap_err();
        assert_eq!(
            thrown.as_string().unwrap(),
            "unrecognized subcommand 'invalid-command'"
        );
    }

    #[wasm_bindgen_test]
    fn test_invalid_parameters() {
        let wasm = WasmBallistics::new();
        let result = wasm.run_command("trajectory -v not-a-number -b 0.475 -m 168 -d 0.308");
        assert!(result.is_err());
    }

    #[wasm_bindgen_test]
    fn test_metric_monte_carlo() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("--units metric monte-carlo -v 823 -b 0.475 -m 10.9 -d 7.82 -n 50")
            .unwrap();
        assert!(result.contains(" m/s "), "{result}");
        assert!(result.contains(" m "), "{result}");
        assert!(!result.contains(" yd "), "{result}");
        assert!(!result.contains(" fps "), "{result}");
    }

    #[wasm_bindgen_test]
    fn test_metric_zero_calculation() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "--units metric zero -v 823 -b 0.475 -m 10.9 -d 7.82 --target-distance 200",
            )
            .unwrap();
        assert!(result.contains("200 meters"));
        assert!(!result.contains("yards"));
    }

    #[wasm_bindgen_test]
    fn test_bc_segments() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --use-bc-segments")
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
    }

    #[wasm_bindgen_test]
    fn test_trajectory_sampling() {
        let wasm = WasmBallistics::new();
        let result = wasm.run_command(
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --sample-trajectory --sample-interval 25"
        ).unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
    }

    /// A sampled table flags the sample nearest each line-of-sight crossing found on the dense
    /// trajectory and prints the exact crossings under it, as the CLI does; the CSV carries
    /// the flags and no negative zero.
    #[wasm_bindgen_test]
    fn sampled_table_prints_the_exact_crossings_and_flags_the_zero_row() {
        let wasm = WasmBallistics::new();
        let command = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100 \
                       --max-range 300 --sample-trajectory --sample-interval 91.44";
        let table = wasm.run_command(command).unwrap();
        let row = table
            .lines()
            .find(|line| line.starts_with("100 yd"))
            .expect("the 100 yd row");
        assert!(row.ends_with("Zero,Apex"), "{table}");
        assert!(
            table.contains("\nLine-of-sight crossings (exact): 77."),
            "{table}"
        );
        let csv = wasm.run_command(&format!("{command} -o csv")).unwrap();
        assert!(!csv.contains("-0.00"), "{csv}");
    }

    #[wasm_bindgen_test]
    fn test_integration_methods() {
        let wasm = WasmBallistics::new();

        // Test RK4 (default)
        let rk4_result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308")
            .unwrap();
        assert!(rk4_result.contains("Trajectory Calculation Results"));

        // Test Euler
        let euler_result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --use-euler")
            .unwrap();
        assert!(euler_result.contains("Trajectory Calculation Results"));
    }

    /// No data is refused, as the CLI refuses it, and thrown without a prefix (it was returned
    /// as "Error: No data provided ..." text).
    #[wasm_bindgen_test]
    fn test_estimate_bc_no_data() {
        let wasm = WasmBallistics::new();
        let thrown = wasm
            .run_command("estimate-bc -v 2700 -m 168 -d 0.308")
            .unwrap_err()
            .as_string()
            .unwrap();
        assert_eq!(
            thrown,
            crate::terminal_commands::ESTIMATE_BC_NO_DATA_REFUSAL
        );
    }

    #[wasm_bindgen_test]
    fn test_zero_with_sight_height() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 200 --sight-height 2.5",
            )
            .unwrap();
        assert!(result.contains("Sight Height: 2.5 inches"));
    }

    #[wasm_bindgen_test]
    fn test_monte_carlo_with_variations() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50 \
             --velocity-std 15 --angle-std 0.2 --bc-std 0.02 \
             --wind-std 3 --wind-dir-std 10",
            )
            .unwrap();
        assert!(result.contains("MONTE CARLO RESULTS"), "{result}");
        assert!(result.contains("Std Dev"), "{result}");
    }

    #[wasm_bindgen_test]
    fn test_command_parsing() {
        let wasm = WasmBallistics::new();

        // Test that ballistics prefix is handled
        let result1 = wasm
            .run_command("ballistics trajectory -v 2700 -b 0.475 -m 168 -d 0.308")
            .unwrap();
        assert!(result1.contains("Trajectory Calculation Results"));

        // Test without prefix
        let result2 = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308")
            .unwrap();
        assert!(result2.contains("Trajectory Calculation Results"));

        // Test with ./ prefix
        let result3 = wasm
            .run_command("./ballistics trajectory -v 2700 -b 0.475 -m 168 -d 0.308")
            .unwrap();
        assert!(result3.contains("Trajectory Calculation Results"));
    }

    #[wasm_bindgen_test]
    fn test_empty_command() {
        let wasm = WasmBallistics::new();
        let result = wasm.run_command("").unwrap();
        assert!(result.contains("Ballistics Engine"));
    }

    #[wasm_bindgen_test]
    fn test_help_variants() {
        let wasm = WasmBallistics::new();

        let help1 = wasm.run_command("help").unwrap();
        let help2 = wasm.run_command("--help").unwrap();
        let help3 = wasm.run_command("-h").unwrap();

        assert!(help1.contains("Ballistics Engine"));
        assert!(help2.contains("Ballistics Engine"));
        assert!(help3.contains("Ballistics Engine"));
    }

    #[wasm_bindgen_test]
    fn ignore_ground_impact_reaches_full_range_where_default_truncates() {
        // Reads the number out of the table's trailing "Max Range: <N> yards" line. The
        // table's "Bullet struck ground" line, and the JSON's `truncated` block, are pinned
        // by `a_short_flight_says_why_in_the_table_and_the_json` below.
        fn parse_max_range_yards(output: &str) -> f64 {
            output
                .lines()
                .find_map(|l| l.strip_prefix("Max Range: "))
                .and_then(|rest| rest.split_whitespace().next())
                .and_then(|n| n.parse::<f64>().ok())
                .expect("Max Range line present in trajectory output")
        }

        let wasm = WasmBallistics::new();
        // Flat-fire (no auto-zero) drop at 1000 yd far exceeds the default 60in bore
        // height, so the default run truncates at ground impact well short of --max-range.
        let default_result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1000")
            .unwrap();
        let default_max_range = parse_max_range_yards(&default_result);
        assert!(
            default_max_range < 900.0,
            "expected the default run to truncate well short of 1000 yd, got {default_max_range}"
        );

        // --ignore-ground-impact (bero-feedback 0.23.0) disables that early termination,
        // so the same run reaches the full requested range instead.
        let ignore_result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1000 \
                 --ignore-ground-impact",
            )
            .unwrap();
        let ignore_max_range = parse_max_range_yards(&ignore_result);
        assert!(
            ignore_max_range >= 999.0,
            "expected --ignore-ground-impact to reach ~1000 yd, got {ignore_max_range}"
        );
    }

    /// A flight that ends short of --max-range says why, by the CLI's rule: the table's
    /// closing line and the JSON's `truncated` block (the same block, from the same shared
    /// function, as native's). A flight that reaches its range says neither, even one that
    /// ends below the ground plane under --ignore-ground-impact.
    #[wasm_bindgen_test]
    fn a_short_flight_says_why_in_the_table_and_the_json() {
        let wasm = WasmBallistics::new();
        let flat = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1000";
        let table = wasm.run_command(flat).unwrap();
        assert!(
            table.contains("Bullet struck ground at 446 yards\n"),
            "{table}"
        );
        let json: serde_json::Value =
            serde_json::from_str(&wasm.run_command(&format!("{flat} -o json")).unwrap()).unwrap();
        let block = &json["truncated"];
        assert_eq!(block["cause"], "ground", "{block}");
        assert_eq!(block["requested_end"], 1000.0, "{block}");
        assert_eq!(
            block["message"],
            "trajectory ends at 446 yd: 1000 yd was requested, but the bullet strikes the \
             ground there, 60 in below the bore; raise --bore-height, or pass \
             --ignore-ground-impact to fly on through the ground plane",
            "{block}"
        );
        let csv = wasm.run_command(&format!("{flat} -o csv")).unwrap();
        assert!(
            !csv.contains("trajectory ends"),
            "the CSV stays pure: {csv}"
        );

        let reached = format!("{flat} --ignore-ground-impact");
        let table = wasm.run_command(&reached).unwrap();
        assert!(!table.contains("struck ground"), "{table}");
        let json: serde_json::Value =
            serde_json::from_str(&wasm.run_command(&format!("{reached} -o json")).unwrap())
                .unwrap();
        assert!(json.get("truncated").is_none(), "{json}");
    }

    #[wasm_bindgen_test]
    fn muzzle_height_warning_appears_only_above_the_1000m_threshold() {
        let wasm = WasmBallistics::new();
        // ~25 km "muzzle height" (defeating ground truncation the wrong way) must warn.
        let warned = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --muzzle-height 1000000")
            .unwrap();
        assert!(warned.starts_with("WARNING"));
        assert!(warned.contains("--altitude"));
        assert!(warned.contains("--ignore-ground-impact"));

        // An ordinary elevated stand (2400 in ~= 61 m) must not trigger the warning.
        let unwarned = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --muzzle-height 2400")
            .unwrap();
        assert!(!unwarned.contains("WARNING"));
    }

    /// Parity with the native CLI's --bore-height check: a muzzle on or below the ground
    /// plane is rejected with an actionable error (it used to surface only as "No trajectory
    /// points", or a zero failure suggesting a shorter distance) unless
    /// --ignore-ground-impact removes the ground, and then the auto-zero solves.
    #[wasm_bindgen_test]
    fn muzzle_height_on_or_below_ground_needs_ignore_ground_impact() {
        let wasm = WasmBallistics::new();
        for cmd in [
            "trajectory -v 2600 -b 0.505 -m 175 -d 0.308 --muzzle-height 0",
            "trajectory -v 2600 -b 0.505 -m 175 -d 0.308 --muzzle-height -1 --use-euler",
            "trajectory -v 2600 -b 0.505 -m 175 -d 0.308 --bore-height 0 --auto-zero 1500",
        ] {
            let err = wasm.run_command(cmd).expect_err(cmd);
            let msg = format!("{err:?}");
            assert!(
                msg.contains("--bore-height/--muzzle-height must be above 0")
                    && msg.contains("--ignore-ground-impact"),
                "{cmd}: unexpected error {msg}"
            );
        }
        let output = wasm
            .run_command(
                "trajectory -v 2600 -b 0.505 -m 175 -d 0.308 --muzzle-height 0 \
                 --auto-zero 1500 --ignore-ground-impact --max-range 1500 -o json",
            )
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&output).unwrap();
        assert!(json["zero_angle_degrees"].as_f64().unwrap().is_finite());
    }

    #[wasm_bindgen_test]
    fn lead_output_json_parses_with_sane_intercept_range() {
        let wasm = WasmBallistics::new();
        let output = wasm
            .run_command("lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --target-angle 0 --range 500 -o json")
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&output).unwrap();
        let range = json["range"].as_f64().unwrap();
        let intercept_range = json["intercept_range"].as_f64().unwrap();
        // angle 0 = directly away (outbound): the target recedes during the time of
        // flight, so the corrected intercept range must be at or beyond the initial range.
        assert!(intercept_range >= range);
        assert_eq!(json["distance_unit"], "yd");
        assert_eq!(json["adjustment_unit"], "mil");
    }

    #[wasm_bindgen_test]
    fn test_all_physics_flags_combined() {
        let wasm = WasmBallistics::new();

        // Test all physics flags together
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
             --enable-magnus --enable-coriolis --enable-spin-drift \
             --enable-wind-shear --enable-pitch-damping --enable-precession \
             --sample-trajectory --use-bc-segments --use-powder-sensitivity \
             --twist-rate 10 --latitude 45",
            )
            .unwrap();
        assert!(result.contains("Trajectory Calculation Results"));
    }

    /// MBA-1297 (field report, Bero): at 90 degrees of cant the vertical and
    /// lateral misses at the zero distance MUST be equal — the same rotation
    /// moves both the bore offset and the zero tilt. The WASM formatters used
    /// points[0].y + sight_height as the LOS, double-counting the canted
    /// bore's vertical rise (reported drop = true miss + one sight height).
    #[wasm_bindgen_test]
    fn canted_90_vertical_and_lateral_misses_are_symmetric() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command(
                "trajectory -b 0.19 -m 77 -d 0.224 --drag-model g7 --max-range 200 \
                 --sight-height 2.48 --ignore-ground-impact -v 2650 --auto-zero 100 \
                 --cant 90 --full -o csv",
            )
            .unwrap();
        // CSV rows: distance,drop_in,drift_in,... — find the row nearest 100 yd
        // and the first (muzzle) row.
        let mut muzzle_drop: Option<f64> = None;
        let mut drop100: Option<f64> = None;
        let mut drift100: Option<f64> = None;
        for line in out.lines() {
            let cols: Vec<&str> = line.split(',').collect();
            if cols.len() < 3 {
                continue;
            }
            if let (Ok(dist), Ok(drop), Ok(drift)) = (
                cols[0].trim().parse::<f64>(),
                cols[1].trim().parse::<f64>(),
                cols[2].trim().parse::<f64>(),
            ) {
                if dist.abs() < 1.0 && muzzle_drop.is_none() {
                    muzzle_drop = Some(drop);
                }
                if (dist - 100.0).abs() < 6.0 && drop100.is_none() {
                    drop100 = Some(drop);
                    drift100 = Some(drift);
                }
            }
        }
        let muzzle_drop = muzzle_drop.expect("muzzle row");
        let (d, w) = (drop100.expect("100yd drop"), drift100.expect("100yd drift"));
        // At 90 degrees the bore is BESIDE the scope: t=0 vertical offset from the
        // LOS is sh*cos(90) = 0, not the full sight height.
        assert!(
            muzzle_drop.abs() < 0.3,
            "muzzle drop must be ~0 at 90 deg cant (bore beside scope), got {muzzle_drop}"
        );
        // Symmetry: |vertical miss| == |lateral miss| within 5%.
        let ratio = d.abs() / w.abs();
        assert!(
            (0.95..=1.05).contains(&ratio),
            "90-deg cant symmetry broken: drop {d} vs drift {w} (ratio {ratio})"
        );
    }

    // -----------------------------------------------------------------------------
    // MBA-1325: mover ring (`trajectory --target-speed`) WASM parity.
    // -----------------------------------------------------------------------------

    #[wasm_bindgen_test]
    fn target_speed_adds_ring_column_to_trajectory_table() {
        let wasm = WasmBallistics::new();
        let without = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --full --max-range 500")
            .unwrap();
        assert!(
            !without.contains("Ring"),
            "Ring column must not appear without --target-speed"
        );

        let with_ring = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --full --max-range 500 \
                 --target-speed 5",
            )
            .unwrap();
        assert!(
            with_ring.contains("Ring"),
            "table should carry a Ring column:\n{with_ring}"
        );
        assert!(
            with_ring.contains("mil"),
            "ring values should be labeled mil"
        );
    }

    #[wasm_bindgen_test]
    fn target_speed_adds_mover_ring_m_to_trajectory_json() {
        let wasm = WasmBallistics::new();
        let without = wasm
            .run_command(
                "trajectory --units metric -v 823 -b 0.475 -m 10.9 -d 7.82 --full \
                 --max-range 400 -o json",
            )
            .unwrap();
        assert!(
            !without.contains("mover_ring"),
            "mover_ring fields must not appear without --target-speed"
        );

        let result = wasm
            .run_command(
                "trajectory --units metric -v 823 -b 0.475 -m 10.9 -d 7.82 --full \
                 --max-range 400 --target-speed 3 -o json",
            )
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&result).unwrap();
        let points = json["trajectory"].as_array().expect("trajectory array");
        assert!(points.len() > 5);

        // mover_ring_m is EXACTLY target_speed_mps * time at every point (metric run,
        // so --target-speed 3 is already 3 m/s, matching the native CLI convention).
        let mut checked = 0;
        for p in points {
            let time = p["time_seconds"].as_f64().expect("time_seconds");
            let ring_m = p["mover_ring_m"].as_f64().expect("mover_ring_m present");
            let expected = 3.0 * time;
            assert!(
                (ring_m - expected).abs() < 1e-9,
                "ring_m {ring_m} != target_speed_mps*time {expected} at t={time}"
            );
            checked += 1;
        }
        assert!(checked > 5);

        // Muzzle point: mover_ring_m is 0 (present), mover_ring_mil is omitted (0/0
        // is degenerate) — matches the native CLI contract exactly.
        let muzzle = &points[0];
        assert_eq!(muzzle["range_meters"].as_f64().unwrap(), 0.0);
        assert_eq!(muzzle["mover_ring_m"].as_f64().unwrap(), 0.0);
        assert!(muzzle.get("mover_ring_mil").is_none());
    }

    // -----------------------------------------------------------------------------
    // MBA-1325: `lead` powder-temperature parity with `trajectory`.
    // -----------------------------------------------------------------------------

    #[wasm_bindgen_test]
    fn lead_powder_curve_matches_manually_resolved_velocity() {
        let wasm = WasmBallistics::new();
        // WASM's `lead` has no --temperature flag (it always solves at the default
        // atmosphere — a pre-existing gap unrelated to MBA-1325, which only adds the
        // POWDER flags), so drive the curve lookup directly via --powder-temp rather
        // than the ambient air temperature. 55F is the midpoint of the 40/70 curve
        // points, so this is a genuine correction, not a no-op.
        let resolved_json = wasm
            .run_command(
                "trajectory -v 2700 -b 0.19 -m 77 -d 0.224 --drag-model g7 --max-range 5 \
                 --sight-height 2.48 --powder-temp-curve 40:2620,70:2700,100:2760 \
                 --powder-temp 55 --full -o json",
            )
            .unwrap();
        let resolved_json: serde_json::Value = serde_json::from_str(&resolved_json).unwrap();
        let resolved_velocity = resolved_json["trajectory"][0]["velocity_fps"]
            .as_f64()
            .unwrap();
        assert!(
            (resolved_velocity - 2660.0).abs() < 0.5,
            "sanity: 55F should interpolate to ~2660 fps, got {resolved_velocity}"
        );

        let with_curve = wasm
            .run_command(
                "lead -v 2700 -b 0.19 -m 77 -d 0.224 --drag-model g7 \
                 --powder-temp-curve 40:2620,70:2700,100:2760 --powder-temp 55 \
                 --target-speed 5 --range 300 -o json",
            )
            .unwrap();
        let manual = wasm
            .run_command(&format!(
                "lead -v {resolved_velocity} -b 0.19 -m 77 -d 0.224 --drag-model g7 \
                 --target-speed 5 --range 300 -o json"
            ))
            .unwrap();

        let with_curve: serde_json::Value = serde_json::from_str(&with_curve).unwrap();
        let manual: serde_json::Value = serde_json::from_str(&manual).unwrap();
        // `resolved_velocity` was already round-tripped once through fps<->m/s
        // (m/s -> fps via *MPS_TO_FPS, the rounded reciprocal of the *0.3048 used on the
        // way in — see lead_without_powder_flags_uses_velocity_verbatim above); feeding
        // it back in via `-v` round-trips it AGAIN, so the two lead solutions agree to
        // within float noise, not bit-for-bit. Compare numerically with a tolerance instead of assert_eq! on the raw
        // JSON values (iterations is an integer count, compared exactly).
        for field in ["lead_mil", "lead_moa", "lead", "tof_s", "intercept_range"] {
            let a = with_curve[field]
                .as_f64()
                .unwrap_or_else(|| panic!("{field} missing"));
            let b = manual[field]
                .as_f64()
                .unwrap_or_else(|| panic!("{field} missing"));
            assert!(
                (a - b).abs() < 1e-5,
                "field '{field}' differs between curve-corrected and manually-resolved lead runs: {a} vs {b}"
            );
        }
        assert_eq!(
            with_curve["iterations"], manual["iterations"],
            "iterations should match exactly (integer count)"
        );
    }

    // -----------------------------------------------------------------------------
    // MBA-1325 env-flags addendum: `lead` gains --temperature/--pressure/--humidity/
    // --altitude/--wind-speed/--wind-direction (native parity).
    // -----------------------------------------------------------------------------

    /// With NO environmental flags, `lead` output must be byte-identical to its goldens: the
    /// flags are inert when absent. The literals were captured VERBATIM from the pre-env-flags
    /// build (commit c805229) via a temporary probe test run under
    /// `wasm-pack test --safari --headless` — a true golden-compare, not a
    /// same-code-both-sides tautology. JSON strings have no trailing newline
    /// (serde_json::to_string_pretty); the table format string ends with exactly one.
    ///
    /// The two JSON goldens were re-captured once, in 0.50.0, from a
    /// `wasm-pack test --headless --chrome` run of the unified aloft vapour model: `lead` flies the
    /// default 50 %, and the air off the station's height now holds the station's water-vapour mole
    /// fraction with a virtual-temperature lapse. Every changed field moved by the same relative
    /// step, -1.8e-8 imperial and -1.5e-8 metric. Old -> new, imperial: `lead` 1.267051911310233 ->
    /// 1.2670518888402127, `lead_mil` 3.1676393318758076 -> 3.167639275700587, `lead_moa`
    /// 10.890344022989026 -> 10.890343829858619, `lead_smoa` 11.403501594752907 ->
    /// 11.403501392522115, `tof_s` 0.5183409815796777 -> 0.5183409723873689. Metric: `lead`
    /// 1.4774105669002737 -> 1.4774105441766052, `lead_mil` 4.221173048286496 -> 4.221172983361729,
    /// `lead_moa` 14.512392940008974 -> 14.512392716797626, `lead_smoa` 15.196222973831386 ->
    /// 15.196222740102225, `tof_s` 0.49247018896675787 -> 0.4924701813922017. Nothing else moved,
    /// and the table is still the c805229 literal: it rounds the change away. The native CLI (`lead
    /// ... --start 350 --end 350 -o json`) prints the same metric values bit for bit, before and
    /// after; its imperial run differs from this surface's by about 4e-6, on 0.49.0 as on 0.50.0.
    ///
    /// Re-captured again in 0.53.0, for its exact unit constants (m/s to fps is 1 / 0.3048, a
    /// yard 0.9144 m exactly) and the standard 1013.25 hPa an omitted imperial pressure now flies
    /// in place of the rounded 29.92 inHg (1013.2075 hPa); with both put back the old goldens
    /// held. Old -> new, imperial: `intercept_range` 399.9987936 -> 400.0 (the yard was rounded),
    /// `lead` 1.2670518888402127 -> 1.2670556968965159 (+3.0e-6), `tof_s` 0.5183409723873689 ->
    /// 0.518340966912211 (-1.1e-8); metric: `lead` 1.4774105441766052 -> 1.4774105292918769
    /// (-1.0e-8), `tof_s` 0.4924701813922017 -> 0.49247017643062563 (-1.0e-8). Both now equal the
    /// native CLI's bit for bit, the imperial run included.
    #[wasm_bindgen_test]
    fn lead_no_env_flags_output_is_byte_identical_to_its_goldens() {
        const GOLDEN_IMPERIAL_JSON: &str = r#"{
  "adjustment_unit": "mil",
  "distance_unit": "yd",
  "intercept_range": 400.0,
  "iterations": 0,
  "lead": 1.2670556968965159,
  "lead_mil": 3.1676392422412896,
  "lead_moa": 10.890343714825553,
  "lead_smoa": 11.403501272068644,
  "range": 400.0,
  "target_angle_deg": 90.0,
  "target_speed": 5.0,
  "target_speed_unit": "mph",
  "tof_s": 0.518340966912211
}"#;
        const GOLDEN_METRIC_JSON: &str = r#"{
  "adjustment_unit": "mil",
  "distance_unit": "m",
  "intercept_range": 350.0,
  "iterations": 0,
  "lead": 1.4774105292918769,
  "lead_mil": 4.221172940833934,
  "lead_moa": 14.512392570587064,
  "lead_smoa": 15.196222587002161,
  "range": 350.0,
  "target_angle_deg": 90.0,
  "target_speed": 3.0,
  "target_speed_unit": "m/s",
  "tof_s": 0.49247017643062563
}"#;
        const GOLDEN_IMPERIAL_TABLE: &str = "Moving-Target Lead\n\
===================\n\
Target: 5.0 mph at 90\u{b0} (0=away, 90=left-to-right, 180=toward, 270=right-to-left;\n\
positive lead = hold in direction of travel)\n\
\n\
Range: 400 yd\n\
Time of Flight: 0.518 s\n\
Lead: 1.27 yd (3.17 MIL / 10.89 MOA)\n\
Intercept Range: 400.0 yd\n\
Iterations: 0\n";

        let wasm = WasmBallistics::new();
        let g1 = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400 -o json",
            )
            .unwrap();
        assert_eq!(
            g1, GOLDEN_IMPERIAL_JSON,
            "imperial JSON drifted from its golden"
        );
        let g2 = wasm
            .run_command(
                "--units metric lead -v 823 -b 0.475 -m 10.9 -d 7.82 --target-speed 3 \
                 --range 350 -o json",
            )
            .unwrap();
        assert_eq!(
            g2, GOLDEN_METRIC_JSON,
            "metric JSON drifted from its golden"
        );
        let g3 = wasm
            .run_command("lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400")
            .unwrap();
        assert_eq!(
            g3, GOLDEN_IMPERIAL_TABLE,
            "imperial table drifted from its golden"
        );
    }

    /// Hot air (100F) vs the standard default (59F) must change the lead solution —
    /// lower density, less drag, shorter TOF, smaller hold — proving --temperature is
    /// actually plumbed into the solve, not just parsed. (Fails on the pre-addendum
    /// build with "Unknown flag: --temperature".)
    #[wasm_bindgen_test]
    fn lead_temperature_is_live_hot_air_shortens_lead() {
        let wasm = WasmBallistics::new();
        let base = "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400 -o json";
        let std_out = wasm.run_command(base).unwrap();
        let hot_out = wasm
            .run_command(&format!("{base} --temperature 100"))
            .unwrap();
        let std_json: serde_json::Value = serde_json::from_str(&std_out).unwrap();
        let hot_json: serde_json::Value = serde_json::from_str(&hot_out).unwrap();
        let std_tof = std_json["tof_s"].as_f64().unwrap();
        let hot_tof = hot_json["tof_s"].as_f64().unwrap();
        let std_mil = std_json["lead_mil"].as_f64().unwrap();
        let hot_mil = hot_json["lead_mil"].as_f64().unwrap();
        assert!(
            hot_tof < std_tof,
            "hot air must shorten TOF: hot {hot_tof} vs standard {std_tof}"
        );
        assert!(
            hot_mil < std_mil && (std_mil - hot_mil) / std_mil > 1e-4,
            "hot air must shrink the hold by more than float noise: hot {hot_mil} vs standard {std_mil}"
        );
    }

    /// A 20 mph headwind (--wind-direction 0 = wind-FROM dead ahead) adds drag along
    /// the flight path, lengthening TOF and growing the hold vs calm air — proving the
    /// wind flags reach the WindConditions the solve actually uses.
    #[wasm_bindgen_test]
    fn lead_headwind_is_live_and_lengthens_tof() {
        let wasm = WasmBallistics::new();
        let base = "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400 -o json";
        let calm_out = wasm.run_command(base).unwrap();
        let wind_out = wasm
            .run_command(&format!("{base} --wind-speed 20 --wind-direction 0"))
            .unwrap();
        let calm_json: serde_json::Value = serde_json::from_str(&calm_out).unwrap();
        let wind_json: serde_json::Value = serde_json::from_str(&wind_out).unwrap();
        let calm_tof = calm_json["tof_s"].as_f64().unwrap();
        let wind_tof = wind_json["tof_s"].as_f64().unwrap();
        assert!(
            wind_tof > calm_tof && (wind_tof - calm_tof) / calm_tof > 1e-4,
            "a 20 mph headwind must lengthen TOF beyond float noise: wind {wind_tof} vs calm {calm_tof}"
        );
    }

    #[wasm_bindgen_test]
    fn lead_without_powder_flags_uses_velocity_verbatim() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command(
                "trajectory -v 2700 -b 0.19 -m 77 -d 0.224 --drag-model g7 --max-range 5 \
                 --sight-height 2.48 --temperature 100 --full -o json",
            )
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&result).unwrap();
        let velocity = json["trajectory"][0]["velocity_fps"].as_f64().unwrap();
        // Tolerance, not exact equality: the WASM imperial round-trip (m/s -> fps via
        // *MPS_TO_FPS, the f64 reciprocal of the fps -> m/s *0.3048 used on the way in)
        // can be off in the last bits. 1e-3 is far looser than that while still being
        // >1000x tighter than any real powder correction (which is many fps), so this
        // still catches a genuine verbatim-velocity regression.
        assert!(
            (velocity - 2700.0).abs() < 1e-3,
            "no powder flags should keep -v 2700 verbatim regardless of --temperature, got {velocity}"
        );
    }

    // -----------------------------------------------------------------------------
    // MBA-1325 review fix pass: M1 (target-speed bound), M2 (curve parser parity),
    // M3 (ring table --adjustment-unit).
    // -----------------------------------------------------------------------------

    /// M1: --target-speed enforces the same [0, 300] bound the native flags carry via
    /// f64_range(0.0, 300.0), on BOTH WASM commands — rejected with a clear error, not
    /// silently clamped or let through.
    #[wasm_bindgen_test]
    fn target_speed_out_of_range_is_rejected_on_both_commands() {
        let wasm = WasmBallistics::new();
        let err = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 301")
            .unwrap_err();
        assert!(
            err.as_string()
                .unwrap_or_default()
                .contains("--target-speed must be between 0 and 300"),
            "trajectory should reject 301: {err:?}"
        );
        let err = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 1000000000 --range 400",
            )
            .unwrap_err();
        assert!(
            err.as_string()
                .unwrap_or_default()
                .contains("--target-speed must be between 0 and 300"),
            "lead should reject 1e9 mph: {err:?}"
        );
        // Boundary values stay legal (300 is lead's documented cap).
        assert!(wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 300 --max-range 200"
            )
            .is_ok());
    }

    /// M2: duplicate temperatures in --powder-temp-curve are rejected on both WASM
    /// commands with the native parser's message (they now share one parser, so this
    /// also guards against the two copies drifting again).
    #[wasm_bindgen_test]
    fn powder_temp_curve_duplicate_temperatures_rejected() {
        let wasm = WasmBallistics::new();
        for cmd in [
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 5 \
             --powder-temp-curve 40:2620,40:2700,100:2760",
            "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
             --powder-temp-curve 40:2620,40:2700,100:2760",
        ] {
            let err = wasm.run_command(cmd).unwrap_err();
            assert!(
                err.as_string()
                    .unwrap_or_default()
                    .contains("--powder-temp-curve has duplicate temperatures"),
                "duplicate curve temps must be rejected for `{cmd}`: {err:?}"
            );
        }
    }

    /// M3: the trajectory table's Ring cell honors --adjustment-unit, and the MOA
    /// figure is exactly mil x 3.438 (the crate's MBA-724 printed-table dial constant,
    /// shared with the native table). --target-speed 300 makes ring_mil large enough
    /// (~190) that a wrong constant (exact-angle 3437.7467/1000) would shift the value
    /// by > 0.012 — past the 0.01 print quantum, so the 2dp string match below pins
    /// the constant, not just the ballpark.
    #[wasm_bindgen_test]
    fn ring_table_honors_moa_adjustment_unit() {
        let wasm = WasmBallistics::new();
        let base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 400 \
                    --target-speed 300 --full";

        // Full-precision mil from JSON (adjustment-unit-invariant by contract).
        let json_out = wasm.run_command(&format!("{base} -o json")).unwrap();
        let json: serde_json::Value = serde_json::from_str(&json_out).unwrap();
        let mil = json["trajectory"]
            .as_array()
            .expect("points")
            .last()
            .expect("last point")["mover_ring_mil"]
            .as_f64()
            .expect("mover_ring_mil");
        assert!(
            mil > 160.0,
            "sensitivity precondition: ring_mil > 160, got {mil}"
        );

        // Last ring cell of a table, as the printed numeric string before " <unit>".
        let last_ring_cell = |table: &str, unit: &str| -> String {
            let suffix = format!(" {unit}");
            table
                .lines()
                .filter_map(|line| {
                    let cell = line.rsplit('|').next()?.trim();
                    cell.strip_suffix(suffix.as_str()).map(str::to_string)
                })
                .last()
                .unwrap_or_else(|| panic!("no ring cell ending in '{suffix}' found:\n{table}"))
        };

        let moa_table = wasm
            .run_command(&format!("{base} --adjustment-unit moa"))
            .unwrap();
        assert!(
            moa_table.contains(" moa"),
            "moa run must label ring cells moa"
        );
        assert!(
            !moa_table.contains(" mil"),
            "moa run must not label ring cells mil"
        );
        assert_eq!(
            last_ring_cell(&moa_table, "moa"),
            format!("{:.2}", mil * 3.438),
            "Ring moa cell must be exactly mil x 3.438, 2dp-rounded"
        );

        let mil_table = wasm.run_command(base).unwrap();
        assert_eq!(
            last_ring_cell(&mil_table, "mil"),
            format!("{:.2}", mil),
            "default (mil) Ring cell must match JSON mover_ring_mil, 2dp-rounded"
        );
    }

    // -----------------------------------------------------------------------------
    // MBA-1355: WASM terminal parity for smoa/iphy/clicks turret adjustment units
    // (native CLI got these in main.rs; this brings `trajectory`'s Ring column and
    // `lead`'s adjustment display up to the same surface). The real flag is
    // `--adjustment-unit` (NOT `--units`, which selects imperial/metric).
    // -----------------------------------------------------------------------------

    /// Ring column accepts smoa/iphy (real constant-factor conversion, same
    /// smoa_per_mil() ratio as moa/mil) and clicks (whole-integer rounding via a
    /// resolved elevation click graduation) — mirroring native's Ring(smoa)/Ring(iphy)/
    /// Ring(clicks) headers exactly (CLI_USAGE.md's documented "(mil)/(moa) convention
    /// ... e.g. the mover Ring column reads Ring(clicks)"). A bare --adjustment-unit
    /// clicks (no graduation from any source — WASM has no --profile) must fail fast,
    /// naming --elevation-click-value.
    #[wasm_bindgen_test]
    fn test_units_smoa_and_clicks_accepted() {
        let base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --target-speed 3";

        let smoa = WasmBallistics::new()
            .run_command(&format!("{base} --adjustment-unit smoa"))
            .unwrap();
        assert!(smoa.contains("Ring(smoa)"), "{smoa}");

        let iphy = WasmBallistics::new()
            .run_command(&format!("{base} --adjustment-unit iphy"))
            .unwrap();
        assert!(iphy.contains("Ring(iphy)"), "{iphy}");
        // smoa and iphy are numerically identical (both 3600 factor) — only the label differs.
        let smoa_json = WasmBallistics::new()
            .run_command(&format!("{base} --adjustment-unit smoa -o json"))
            .unwrap();
        let iphy_json = WasmBallistics::new()
            .run_command(&format!("{base} --adjustment-unit iphy -o json"))
            .unwrap();
        assert_eq!(
            smoa_json, iphy_json,
            "smoa/iphy JSON is unit-in-name-only (mil-based fields)"
        );

        let clicks = WasmBallistics::new()
            .run_command(&format!(
                "{base} --adjustment-unit clicks --elevation-click-value 0.25moa"
            ))
            .unwrap();
        assert!(clicks.contains("Ring(clicks)"), "{clicks}");
        // Clicks cells are whole integers with no per-cell unit suffix (native's
        // RingUnit::Clicks arm: `format!("{:>8}", clicks_for(...))`, no trailing label) —
        // unlike the Factor arms, which append " mil"/" moa"/" smoa"/" iphy" per cell.
        let last_ring_cell = clicks
            .lines()
            .filter(|l| l.contains('|') && !l.starts_with("Range") && !l.starts_with("---"))
            .last()
            .map(|l| l.rsplit('|').next().unwrap().trim().to_string())
            .unwrap_or_default();
        assert!(
            last_ring_cell.parse::<i64>().is_ok(),
            "clicks Ring cell must be a bare whole integer, got {last_ring_cell:?} in:\n{clicks}"
        );

        let missing = WasmBallistics::new()
            .run_command(&format!("{base} --adjustment-unit clicks"))
            .unwrap_err();
        let msg = missing.as_string().unwrap_or_default();
        assert!(
            msg.contains("--adjustment-unit clicks requires a turret elevation graduation"),
            "{msg}"
        );
        assert!(msg.contains("--elevation-click-value"), "{msg}");
    }

    /// A malformed --elevation-click-value (missing unit suffix, non-positive
    /// magnitude, etc.) surfaces parse_click_value's own error message, same parser
    /// the native CLI uses (src/adjustment.rs, shared by both binaries).
    #[wasm_bindgen_test]
    fn clicks_rejects_malformed_elevation_click_value() {
        let err = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --target-speed 3 \
                 --adjustment-unit clicks --elevation-click-value notaclick",
            )
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(msg.contains("needs a unit suffix"), "{msg}");
    }

    /// --windage-click-value is validated even though the Ring column never displays
    /// it (it always reuses the elevation graduation, same "accepted but inert"
    /// contract native's come-ups documents for its own windage flag) — a typo'd
    /// windage value must still error, not be silently ignored.
    #[wasm_bindgen_test]
    fn clicks_validates_windage_click_value_even_though_unused_by_ring() {
        let err = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --target-speed 3 \
                 --adjustment-unit clicks --elevation-click-value 0.25moa \
                 --windage-click-value bogus",
            )
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(msg.contains("needs a unit suffix"), "{msg}");

        // A well-formed windage value alongside elevation still resolves normally.
        let ok = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --target-speed 3 \
                 --adjustment-unit clicks --elevation-click-value 0.25moa \
                 --windage-click-value 0.1mil",
            )
            .unwrap();
        assert!(ok.contains("Ring(clicks)"), "{ok}");
    }

    /// An unrecognized --adjustment-unit value lists all five accepted choices, not
    /// just the pre-MBA-1355 mil/moa pair.
    #[wasm_bindgen_test]
    fn invalid_adjustment_unit_lists_all_five_choices() {
        let err = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --target-speed 3 \
                 --adjustment-unit bogus",
            )
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(msg.contains("mil, moa, smoa, iphy, or clicks"), "{msg}");
    }

    /// CSV/JSON ring fields stay mil-only regardless of --adjustment-unit (pre-existing
    /// contract, unaffected by MBA-1355): ring_mil (csv) / mover_ring_mil (json) are
    /// always in mil even when the table's Ring column is requesting clicks.
    #[wasm_bindgen_test]
    fn ring_csv_and_json_fields_stay_mil_only_under_clicks() {
        let base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --target-speed 3 \
                    --adjustment-unit clicks --elevation-click-value 0.25moa";

        let csv = WasmBallistics::new()
            .run_command(&format!("{base} -o csv"))
            .unwrap();
        assert!(csv.contains("Ring(mil)"), "{csv}");

        let json = WasmBallistics::new()
            .run_command(&format!("{base} -o json"))
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&json).unwrap();
        let points = json["trajectory"].as_array().expect("trajectory array");
        assert!(points.iter().any(|p| p.get("mover_ring_mil").is_some()));
    }

    /// `lead` gains real smoa/iphy display (mirrors native handle_lead's
    /// Smoa|Iphy => sol.lead_mil * smoa_per_mil() arm). MBA-1410: clicks now resolves too,
    /// via --windage-click-value (lead's single column is windage-like) -- see
    /// `lead_accepts_clicks_with_windage_click_value` below.
    #[wasm_bindgen_test]
    fn lead_accepts_smoa_and_iphy_with_real_values() {
        let smoa_json = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
                 --adjustment-unit smoa -o json",
            )
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&smoa_json).unwrap();
        let lead_mil = json["lead_mil"].as_f64().unwrap();
        let lead_smoa = json["lead_smoa"].as_f64().unwrap();
        assert!(
            (lead_smoa - lead_mil * 3.6).abs() < 1e-6,
            "lead_smoa must be lead_mil * 3.6 exactly: {lead_smoa} vs {}",
            lead_mil * 3.6
        );
        assert_eq!(json["adjustment_unit"], "smoa");

        let smoa_table = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
                 --adjustment-unit smoa",
            )
            .unwrap();
        assert!(smoa_table.contains("SMOA"), "{smoa_table}");

        let iphy_table = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
                 --adjustment-unit iphy",
            )
            .unwrap();
        assert!(iphy_table.contains("IPHY"), "{iphy_table}");
    }

    /// MBA-1410: `lead --adjustment-unit clicks` now resolves for real via
    /// --windage-click-value (mirrors native handle_lead's Clicks arm, which resolves
    /// through the WINDAGE graduation since lead's single column is windage-like). A bare
    /// `--adjustment-unit clicks` with no graduation (WASM has no --profile, so there is
    /// no fallback source) still fails fast, naming --windage-click-value.
    #[wasm_bindgen_test]
    fn lead_accepts_clicks_with_windage_click_value() {
        let json = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
                 --adjustment-unit clicks --windage-click-value 0.25moa -o json",
            )
            .unwrap();
        let v: serde_json::Value = serde_json::from_str(&json).unwrap();
        assert_eq!(v["adjustment_unit"], "clicks");
        assert!(v["lead_clicks"].as_i64().is_some(), "{json}");

        let table = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
                 --adjustment-unit clicks --windage-click-value 0.25moa",
            )
            .unwrap();
        assert!(table.contains("clicks"), "{table}");

        let missing = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 \
                 --adjustment-unit clicks",
            )
            .unwrap_err();
        let msg = missing.as_string().unwrap_or_default();
        assert!(msg.contains("--windage-click-value"), "{msg}");
    }

    // -----------------------------------------------------------------------------
    // MBA-1328: custom Mach:Cd drag table, mirroring the BC5D bytes-loader pattern
    // (load_bc5d_table / has_bc5d_table above). loadDragTable(bytes) parses the SAME
    // CSV format native --drag-table accepts (DragTable::from_csv_str) and, once
    // loaded, is applied automatically to every trajectory/zero/lead/monte-carlo run
    // — no --use-* gate flag needed (unlike BC5D, which needs --use-bc-segments).
    // -----------------------------------------------------------------------------

    /// A deliberately non-G1/non-G7 curve: flat Cd 0.5 across the whole Mach range.
    /// 6 points, comfortably above try_new's 2-point minimum, spanning Mach 0-3.
    const FLAT_CD_CSV: &str = "mach,cd\n0.0,0.5\n0.5,0.5\n1.0,0.5\n1.5,0.5\n2.0,0.5\n3.0,0.5\n";

    #[wasm_bindgen_test]
    fn drag_table_not_loaded_by_default() {
        let wasm = WasmBallistics::new();
        assert!(!wasm.has_drag_table());
    }

    #[wasm_bindgen_test]
    fn load_drag_table_reports_point_count_and_mach_range() {
        let wasm = WasmBallistics::new();
        let summary = wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        assert!(wasm.has_drag_table());
        assert!(summary.contains("6 points"), "got: {summary}");
        assert!(summary.contains("0.000-3.000"), "got: {summary}");
    }

    #[wasm_bindgen_test]
    fn load_drag_table_replaces_previous_table() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        assert!(wasm.has_drag_table());
        // A second, different (2-point) table must fully replace the first, not merge
        // with or append to it.
        let summary = wasm
            .load_drag_table(b"mach,cd\n0.5,0.30\n2.5,0.25\n")
            .unwrap();
        assert!(wasm.has_drag_table());
        assert!(summary.contains("2 points"), "got: {summary}");
    }

    /// Live-change: a table loaded via loadDragTable() must actually change the
    /// physics of a trajectory run, not just be stored inertly. Compares the flat,
    /// deliberately non-G7-shaped Cd curve above against the unloaded (G1-model) run
    /// of otherwise-identical args.
    #[wasm_bindgen_test]
    fn drag_table_live_change_alters_trajectory_output() {
        let command = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 -o json";

        let unloaded = WasmBallistics::new();
        let baseline = unloaded.run_command(command).unwrap();

        let loaded = WasmBallistics::new();
        loaded.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        let with_table = loaded.run_command(command).unwrap();

        assert_ne!(
            baseline, with_table,
            "loading a drag table must change trajectory output for identical args"
        );
    }

    /// Live-change also applies to `zero`, `lead`, and `monte-carlo` (deliberately
    /// broader than the BC5D auto-apply, which only wires into `trajectory` — see
    /// handle_trajectory_command's BC5D block vs the unconditional drag_table checks
    /// added to all four handlers).
    #[wasm_bindgen_test]
    fn drag_table_live_change_alters_zero_lead_and_monte_carlo() {
        let zero_cmd = "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300";
        let lead_cmd =
            "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 -o json";
        let mc_cmd = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50";

        for command in [zero_cmd, lead_cmd, mc_cmd] {
            let unloaded = WasmBallistics::new();
            let baseline = unloaded.run_command(command).unwrap();

            let loaded = WasmBallistics::new();
            loaded.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
            let with_table = loaded.run_command(command).unwrap();

            assert_ne!(
                baseline, with_table,
                "loading a drag table must change `{command}` output"
            );
        }
    }

    /// Clearing reverts the physics: after load → clear, a run must be byte-identical to a
    /// never-loaded instance's run of the same args — not merely "different from the CDM
    /// run". This is exactly the property Bero needs for a G7-vs-CDM comparison on ONE
    /// instance (load → solve CDM → clear → solve G7), the inverse of the live-change test
    /// above.
    #[wasm_bindgen_test]
    fn clear_drag_table_reverts_trajectory_output_to_g7_baseline() {
        let command = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 -o json";

        let baseline = WasmBallistics::new().run_command(command).unwrap();

        let engine = WasmBallistics::new();
        engine.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        let with_table = engine.run_command(command).unwrap();
        assert_ne!(
            baseline, with_table,
            "sanity: the loaded CDM run must differ from the G7 baseline"
        );

        assert!(
            engine.clear_drag_table(),
            "clear must report it unloaded a table"
        );
        assert!(!engine.has_drag_table());
        let after_clear = engine.run_command(command).unwrap();
        assert_eq!(
            baseline, after_clear,
            "after clearDragTable the solve must revert byte-for-byte to the G7-BC baseline"
        );
    }

    /// Return value + idempotence: clear reports whether it actually unloaded a table, and
    /// a second clear (or a clear on a fresh instance) is a harmless `false` no-op.
    #[wasm_bindgen_test]
    fn clear_drag_table_reports_prior_state_and_is_idempotent() {
        let engine = WasmBallistics::new();
        assert!(
            !engine.clear_drag_table(),
            "no table loaded → clear returns false"
        );

        engine.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        assert!(engine.has_drag_table());
        assert!(
            engine.clear_drag_table(),
            "a loaded table → clear returns true"
        );
        assert!(
            !engine.has_drag_table(),
            "after clear, no table remains loaded"
        );
        assert!(
            !engine.clear_drag_table(),
            "a second clear is an idempotent false no-op"
        );
    }

    /// Golden-unloaded: with NO table loaded, trajectory output for a fixed command
    /// must remain byte-identical to a literal captured from the pre-MBA-1328 build
    /// (harvested via a temporary probe test run under `wasm-pack test --node`,
    /// following the MBA-1325 golden-compare methodology — see
    /// `lead_no_env_flags_output_is_byte_identical_to_its_goldens` above). Guards
    /// against the new drag_table plumbing silently perturbing the no-table path.
    #[wasm_bindgen_test]
    fn drag_table_unloaded_output_is_byte_identical_to_pre_change_build() {
        const GOLDEN: &str = "Trajectory Calculation Results\n\
==============================\n\
\n\
Range | Drop | Drift | Velocity | Energy | Time\n\
------|------|-------|----------|--------|------\n\
0 yd   | 2.0 in | 0.0 in  | 2700 fps   | 2719 ft-lb | 0.000 s\n\
55 yd  | 2.7 in | 0.0 in  | 2595 fps   | 2512 ft-lb | 0.062 s\n\
100 yd | 4.5 in | 0.0 in  | 2510 fps   | 2350 ft-lb | 0.115 s\n\
\n\
Max Range: 100 yards\n\
Max Height: 60.0 inches\n\
Time of Flight: 0.12 seconds\n\
Impact Velocity: 2510 fps\n";

        let wasm = WasmBallistics::new();
        assert!(!wasm.has_drag_table());
        let out = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100")
            .unwrap();
        assert_eq!(
            out, GOLDEN,
            "unloaded trajectory output drifted from the pre-MBA-1328 build"
        );
    }

    #[wasm_bindgen_test]
    fn load_drag_table_rejects_malformed_csv_with_parser_message() {
        let wasm = WasmBallistics::new();
        let err = wasm
            .load_drag_table(b"0.5,0.23\n1.0,notanumber\n")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("line 2"),
            "expected the DragTable::from_csv_str parser's line-numbered message, got: {msg}"
        );
        assert!(
            !wasm.has_drag_table(),
            "a failed load must not leave a table installed"
        );
    }

    #[wasm_bindgen_test]
    fn load_drag_table_rejects_invalid_utf8_cleanly() {
        let wasm = WasmBallistics::new();
        // 0xFF is never a valid UTF-8 lead byte.
        let err = wasm.load_drag_table(&[0xFF, 0xFE, 0x00, 0x00]).unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("UTF-8"),
            "expected a clean UTF-8 decode error, got: {msg}"
        );
        assert!(!wasm.has_drag_table());
    }

    /// `zero` and `estimate-bc` take the CLI's `-o` values. The browser prints its own table for
    /// them, so `-o table` (any case) is that table, byte for byte; `json` and `csv` are refused
    /// as the installed CLI's, and `pdf` in the CLI's words, since neither surface prints one.
    /// A value outside the set is a usage case, refused on both in the CLI's words.
    #[wasm_bindgen_test]
    fn zero_and_estimate_bc_take_the_clis_output_values() {
        let wasm = WasmBallistics::new();
        for (command, line, report) in [
            (
                "zero",
                "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100",
                "zero calculation",
            ),
            (
                "estimate-bc",
                "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8",
                "BC estimation",
            ),
        ] {
            let table = wasm.run_command(line).unwrap();
            for value in ["table", "TABLE"] {
                assert_eq!(
                    wasm.run_command(&format!("{line} -o {value}")).unwrap(),
                    table,
                    "{command} -o {value}"
                );
            }
            assert_eq!(
                wasm.run_command(&format!("{line} --output=table")).unwrap(),
                table
            );
            for format in ["json", "csv"] {
                let refusal = wasm
                    .run_command(&format!("{line} -o {format}"))
                    .unwrap_err()
                    .as_string()
                    .unwrap_or_default();
                assert_eq!(
                    refusal,
                    format!(
                        "the browser terminal does not offer -o {format} for {command} (the \
                         installed CLI does)"
                    )
                );
            }
            let pdf = wasm
                .run_command(&format!("{line} -o pdf"))
                .unwrap_err()
                .as_string()
                .unwrap_or_default();
            assert_eq!(pdf, format!("PDF output is not supported for {report}."));
        }
    }

    /// Deliverable #4, as the CLI has it: with a loaded table, `trajectory` runs without
    /// `-b`/`--bc` (the CLI's is optional), while `zero`, `lead` and `monte-carlo` require it,
    /// as the CLI's do, though the table replaces the BC for drag (CLI_USAGE.md). The browser
    /// used to fly 0.475 for a missing `-b` on every command; it refuses now, in the CLI's
    /// words, and the same lines with `-b` solve end-to-end against the table.
    #[wasm_bindgen_test]
    fn drag_table_solve_requires_bc_where_the_cli_does() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();

        let trajectory = wasm
            .run_command("trajectory -v 2700 -m 168 -d 0.308 --max-range 100")
            .unwrap();
        assert!(trajectory.contains("Trajectory Calculation Results"));

        let refusal = |line: &str| {
            wasm.run_command(line)
                .unwrap_err()
                .as_string()
                .unwrap_or_default()
        };
        assert_eq!(
            refusal("zero -v 2700 -m 168 -d 0.308 --target-distance 300"),
            "the following required arguments were not provided:\n  --bc <BC>"
        );
        assert_eq!(
            refusal("lead -v 2700 -m 168 -d 0.308 --target-speed 10 --range 300"),
            "--bc is required"
        );
        assert_eq!(
            refusal("monte-carlo -v 2700 -m 168 -d 0.308 -n 50"),
            "the following required arguments were not provided:\n  --bc <BC>"
        );

        let zero = wasm
            .run_command("zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300")
            .unwrap();
        assert!(zero.contains("Zero Calculation Results"));

        let lead = wasm
            .run_command("lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300")
            .unwrap();
        assert!(lead.contains("Moving-Target Lead"));

        let monte_carlo = wasm
            .run_command("monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50")
            .unwrap();
        assert!(monte_carlo.contains("MONTE CARLO RESULTS"));
    }

    // -----------------------------------------------------------------------------
    // MBA-1356: `--cd-scale <FACTOR>` — whole-curve drag scale for a loaded custom drag table.
    // WASM parity with the native CLI's `--cd-scale` on trajectory/zero/monte-carlo: same
    // pairing requirement with a loaded table (Err(JsValue) here instead of exit(1)), same
    // out-of-range nudge text, prepended table-only. 0.28.1 sweep: unlike native (whose
    // `trajectory` has a `--bc-adjustment` flag to suggest), the WASM terminal has no
    // `--bc-adjustment` flag on ANY surface, so its pairing text never suggests one.
    // -----------------------------------------------------------------------------

    /// Without a loaded drag table, `--cd-scale` must be rejected before any solve. Unlike
    /// native's `trajectory` pairing error, this never suggests `--bc-adjustment` -- the
    /// WASM terminal has no such flag on any surface (0.28.1 sweep).
    #[wasm_bindgen_test]
    fn cd_scale_without_a_loaded_drag_table_errors_on_every_command() {
        for command in [
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 --cd-scale 1.1",
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300 --cd-scale 1.1",
            "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50 --cd-scale 1.1",
        ] {
            let err = WasmBallistics::new().run_command(command).unwrap_err();
            let msg = err.as_string().unwrap_or_default();
            assert_eq!(
                msg, "--cd-scale requires --drag-table",
                "command: {command}"
            );
        }
    }

    /// The same pairing requirement applies to the `--wez` sweep path (a separate compute
    /// core, `crate::wez::compute_wez_with_sight_height`, from the base monte-carlo path above).
    #[wasm_bindgen_test]
    fn cd_scale_without_a_loaded_drag_table_errors_on_wez() {
        let err = WasmBallistics::new()
            .run_command(
                "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --target-size 18x30 \
                 -n 20 --wez-start 200 --wez-end 300 --wez-step 100 --cd-scale 1.1",
            )
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert_eq!(msg, "--cd-scale requires --drag-table");
    }

    /// With a table loaded, `--cd-scale` is accepted and actually shifts trajectory output
    /// (the plumb-through smoke): a higher scale means more drag, so a `--cd-scale 1.1` run
    /// must differ from the neutral `1.0` run of otherwise-identical args.
    #[wasm_bindgen_test]
    fn cd_scale_accepted_with_a_loaded_table_and_shifts_trajectory_output() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();

        let neutral = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 --cd-scale 1.0 -o json",
            )
            .unwrap();
        let scaled = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 --cd-scale 1.1 -o json",
            )
            .unwrap();

        assert_ne!(
            neutral, scaled,
            "--cd-scale 1.1 must change trajectory output relative to the neutral 1.0"
        );

        // Omitting --cd-scale entirely must be byte-identical to the explicit neutral 1.0 (the
        // engine default), on the SAME loaded table.
        let omitted = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 -o json")
            .unwrap();
        assert_eq!(
            omitted, neutral,
            "omitting --cd-scale must be byte-identical to an explicit --cd-scale 1.0"
        );
    }

    /// Same shift, on `zero` and `monte-carlo` (the other two commands `--cd-scale` is wired
    /// into), and on the WEZ sweep path — a separate compute core from the other three.
    #[wasm_bindgen_test]
    fn cd_scale_shifts_zero_and_monte_carlo_and_wez_output() {
        let zero_cmd_neutral =
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300 --cd-scale 1.0";
        let zero_cmd_scaled =
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300 --cd-scale 1.1";
        let mc_cmd_neutral = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50 --cd-scale 1.0";
        let mc_cmd_scaled = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 50 --cd-scale 1.1";
        // ⚠️ THE WEZ CASE NEEDS ENOUGH RESOLUTION TO SEE WHAT IT ASSERTS. At `-n 20` the
        // P(hit) column can only take multiples of 5%, and a 1.1x Cd at 200-300 yd does
        // not move a .308 far enough to cross one -- so this pair printed identical
        // tables while `--cd-scale` was working perfectly, and the assertion failed on
        // the test's own choice of numbers rather than on the engine. Measured during
        // MBA-1535: at 1.0 vs 3.0 over 600-800 yd with -n 200 the tables differ, which
        // is what proves the flag reaches the WEZ path.
        //
        // Scaled up rather than deleted: the property is worth holding, and a case that
        // cannot fail when the feature breaks is not holding it.
        let wez_cmd_neutral = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez \
             --target-size 18x30 -n 200 --wez-start 600 --wez-end 800 --wez-step 200 \
             --cd-scale 1.0";
        let wez_cmd_scaled = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez \
             --target-size 18x30 -n 200 --wez-start 600 --wez-end 800 --wez-step 200 \
             --cd-scale 3.0";

        for (neutral_cmd, scaled_cmd) in [
            (zero_cmd_neutral, zero_cmd_scaled),
            (mc_cmd_neutral, mc_cmd_scaled),
            (wez_cmd_neutral, wez_cmd_scaled),
        ] {
            let wasm = WasmBallistics::new();
            wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
            let neutral = wasm.run_command(neutral_cmd).unwrap();
            let scaled = wasm.run_command(scaled_cmd).unwrap();
            assert_ne!(
                neutral, scaled,
                "`{scaled_cmd}` must differ from `{neutral_cmd}`"
            );
        }
    }

    /// A `--cd-scale` far outside the typical truing range (outside `[0.5, 2.0]`) must still
    /// solve successfully (the engine's own gate is only finite && > 0) but warn once, table-only
    /// — the warning text must not appear in JSON output.
    #[wasm_bindgen_test]
    fn cd_scale_out_of_range_warns_table_only() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();

        let table_output = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 --cd-scale 3.0",
            )
            .unwrap();
        assert!(
            table_output
                .contains("--cd-scale 3 is far outside the typical truing range (0.90-1.10)"),
            "got: {table_output}"
        );

        let json_output = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 --cd-scale 3.0 -o json",
            )
            .unwrap();
        assert!(
            !json_output.contains("far outside the typical truing range"),
            "the range warning must never contaminate JSON output, got: {json_output}"
        );
    }

    /// MBA-1366 review, Important #1: `--density-altitude` derives an ABSOLUTE station
    /// pressure, so the declared `--pressure-type` no longer describes it. The shot-day
    /// atmosphere was reset correctly but the mode was not, leaving the zero-day solve to
    /// inherit a stale `Qnh` and reduce an already-absolute pressure a second time (~7%
    /// pressure error at 2000 ft DA — shot day right, zero day silently wrong). Native
    /// always reset the mode; the browser terminal did not mirror it.
    #[wasm_bindgen_test]
    fn density_altitude_supersedes_the_pressure_mode_on_the_zero_day_too() {
        let wasm = WasmBallistics::new();
        const BASE: &str = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 500 \
                            --density-altitude 2000 --auto-zero 100 -o json";

        // Declaring a QNH pressure alongside --density-altitude must change nothing at all:
        // density altitude supersedes both the value and the mode, on both solves.
        let with_qnh = wasm
            .run_command(&format!("{BASE} --pressure 1030 --pressure-type qnh"))
            .unwrap();
        let da_only = wasm.run_command(BASE).unwrap();
        assert_eq!(
            with_qnh, da_only,
            "--density-altitude must fully supersede --pressure/--pressure-type; a residual \
             mode would re-reduce the derived absolute pressure on the zero-day solve"
        );
    }

    /// MBA-1414: on the browser terminal `--adjustment-unit` reaches only the mover Ring
    /// column, which exists only for a nonzero `--target-speed`. A tester set it, got a
    /// byte-identical table and no signal at all — so the inert case now says so, table-only.
    #[wasm_bindgen_test]
    fn inert_adjustment_unit_warns_table_only() {
        let wasm = WasmBallistics::new();
        const BASE: &str = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300";

        // Supplied with no mover ring: warn, and leave the table below it unchanged.
        let inert = wasm
            .run_command(&format!("{BASE} --adjustment-unit moa"))
            .unwrap();
        assert!(
            inert.contains("--adjustment-unit only affects the mover Ring column"),
            "got: {inert}"
        );

        // A mover ring consumes the unit: no warning, and the column carries it.
        let with_ring = wasm
            .run_command(&format!("{BASE} --adjustment-unit moa --target-speed 10"))
            .unwrap();
        assert!(
            !with_ring.contains("--adjustment-unit only affects"),
            "a rendered Ring column means the flag did something: {with_ring}"
        );
        assert!(with_ring.contains("Ring(moa)"), "got: {with_ring}");

        // Never supplied: silence (the default unit is not a user choice we can detect).
        let untouched = wasm.run_command(BASE).unwrap();
        assert!(
            !untouched.contains("--adjustment-unit only affects"),
            "an unsupplied flag must not warn: {untouched}"
        );

        // Machine formats stay pure.
        for fmt in ["json", "csv"] {
            let machine = wasm
                .run_command(&format!("{BASE} --adjustment-unit moa -o {fmt}"))
                .unwrap();
            assert!(
                !machine.contains("--adjustment-unit only affects"),
                "the warning must never contaminate {fmt} output, got: {machine}"
            );
        }
    }

    // -----------------------------------------------------------------------------
    // MBA-1409: `loadDragTable` accepts `.drg` vendor drag-curve text as a fallback when the
    // bytes don't parse as CSV. WASM has no filesystem and thus no file extension to key off
    // (unlike native `--drag-table`, which dispatches on the `.drg`/other-extension split), so
    // the fallback signal is `looks_like_drg(text)` on the CSV-parse-failure text itself.
    // -----------------------------------------------------------------------------

    /// A synthetic .drg deck (invented values; no vendor data) with a leading name/header line
    /// and tab-separated (mach, cd) rows -- structurally like the real vendor format. Its points
    /// are deliberately identical to `FLAT_CD_CSV` above so a solve can be compared byte-for-byte
    /// against the plain-CSV path.
    const DRG_TEXT_SAME_POINTS_AS_FLAT_CD_CSV: &str =
        "SYNTH TEST DECK, invented values (MBA-1409 WASM test)\n\
         0.00\t0.5\n\
         0.50\t0.5\n\
         1.00\t0.5\n\
         1.50\t0.5\n\
         2.00\t0.5\n\
         3.00\t0.5\n";

    #[wasm_bindgen_test]
    fn test_load_drag_table_accepts_drg_text() {
        let wasm = WasmBallistics::new();
        let summary = wasm
            .load_drag_table(DRG_TEXT_SAME_POINTS_AS_FLAT_CD_CSV.as_bytes())
            .expect(".drg-shaped text should be accepted as a fallback");
        assert!(wasm.has_drag_table());
        assert!(summary.contains("6 points"), "got: {summary}");
        assert!(summary.contains("0.000-3.000"), "got: {summary}");

        // The .drg fallback must drive a trajectory run exactly as the CSV path does for the
        // same underlying (mach, cd) points -- not merely "be accepted".
        let command = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 100 -o json";
        let via_drg = wasm.run_command(command).unwrap();

        let via_csv = WasmBallistics::new();
        via_csv.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        let via_csv_out = via_csv.run_command(command).unwrap();

        assert_eq!(
            via_drg, via_csv_out,
            ".drg-loaded and CSV-loaded identical-point tables must solve identically"
        );
    }

    #[wasm_bindgen_test]
    fn test_load_drag_table_junk_error_names_both_formats() {
        let wasm = WasmBallistics::new();
        let err = wasm
            .load_drag_table(b"this is not a drag table at all\nit is just some prose\n")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.to_lowercase().contains("csv"),
            "combined error should name the csv format, got: {msg}"
        );
        assert!(
            msg.to_lowercase().contains("drg"),
            "combined error should name the .drg format, got: {msg}"
        );
        assert!(!wasm.has_drag_table());
    }

    /// MBA-1294(a): the auto-zero "Rifle zeroed at ..." banner is a table-only human header;
    /// JSON output must stay pure machine output (a text prefix makes it unparseable).
    #[wasm_bindgen_test]
    fn test_json_output_pure_with_auto_zero() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 200 -o json")
            .unwrap();
        assert!(
            !result.contains("Rifle zeroed at"),
            "auto-zero banner leaked into JSON output: {result}"
        );
        // The prefix, if present, would break this parse.
        let _: serde_json::Value =
            serde_json::from_str(&result).expect("auto-zero JSON output must be pure JSON");
    }

    /// MBA-1294(a): same purity guarantee for CSV output.
    #[wasm_bindgen_test]
    fn test_csv_output_pure_with_auto_zero() {
        let wasm = WasmBallistics::new();
        let result = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 200 -o csv")
            .unwrap();
        assert!(
            !result.contains("Rifle zeroed at"),
            "auto-zero banner leaked into CSV output: {result}"
        );
    }

    /// MBA-1433: `--csv-summary` selects the `metric,value,unit` document — the shape that
    /// carries every summary field, and that this surface previously had no spelling for.
    #[wasm_bindgen_test]
    fn csv_summary_emits_the_metric_value_unit_document() {
        let wasm = WasmBallistics::new();
        let csv = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o csv --csv-summary")
            .unwrap();
        let mut lines = csv.lines();
        assert_eq!(
            lines.next(),
            Some("metric,value,unit"),
            "summary document must open with native's header: {csv}"
        );
        // Native's row names, in native's order. Every row is `name,value,unit`.
        let names: Vec<&str> = lines
            .filter(|l| !l.is_empty())
            .map(|l| l.split(',').next().unwrap())
            .collect();
        assert_eq!(
            names,
            vec![
                "max_range",
                "max_height",
                "time_of_flight",
                "impact_velocity",
                "impact_energy",
            ],
            "summary rows diverged from native's set/order: {csv}"
        );
        for line in csv.lines().skip(1).filter(|l| !l.is_empty()) {
            assert_eq!(
                line.split(',').count(),
                3,
                "every summary row is metric,value,unit: {line}"
            );
        }
        // The point-table header must not appear: these are two documents, not one.
        assert!(
            !csv.contains("Range(yards)") && !csv.contains("Range(meters)"),
            "summary document must not carry the point table's header: {csv}"
        );
    }

    /// MBA-1433: the field whose absence started the ticket. `zero_angle_degrees` lives only
    /// in the summary document, and appears there only when --auto-zero actually solved one.
    #[wasm_bindgen_test]
    fn csv_summary_carries_zero_angle_only_when_auto_zero_ran() {
        let wasm = WasmBallistics::new();
        let zeroed = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 200 -o csv --csv-summary",
            )
            .unwrap();
        assert!(
            zeroed
                .lines()
                .any(|l| l.starts_with("zero_angle_degrees,") && l.ends_with(",degrees")),
            "auto-zero run must report its solved angle: {zeroed}"
        );
        let bare = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o csv --csv-summary")
            .unwrap();
        assert!(
            !bare.contains("zero_angle_degrees"),
            "a run that never solved a zero must omit the row, not report a placeholder: {bare}"
        );
    }

    /// MBA-1433: both unit systems, spelled out — the recoil-header lesson (MBA-1418) was
    /// that a CSV header can be right in one system and wrong in the other.
    #[wasm_bindgen_test]
    fn csv_summary_units_column_follows_the_unit_system() {
        let imperial = WasmBallistics::new()
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o csv --csv-summary")
            .unwrap();
        for expected in ["max_range,", "max_height,"] {
            let row = imperial
                .lines()
                .find(|l| l.starts_with(expected))
                .unwrap_or_else(|| panic!("missing {expected} row: {imperial}"));
            assert!(row.ends_with(",yd"), "imperial distance unit is yd: {row}");
        }
        assert!(
            imperial
                .lines()
                .any(|l| l.starts_with("impact_velocity,") && l.ends_with(",fps")),
            "imperial velocity unit is fps: {imperial}"
        );
        assert!(
            imperial
                .lines()
                .any(|l| l.starts_with("impact_energy,") && l.ends_with(",ft-lb")),
            "imperial energy unit is ft-lb: {imperial}"
        );

        let metric = WasmBallistics::new()
            .run_command("trajectory -u metric -v 800 -b 0.475 -m 11 -d 7.82 -o csv --csv-summary")
            .unwrap();
        for expected in ["max_range,", "max_height,"] {
            let row = metric
                .lines()
                .find(|l| l.starts_with(expected))
                .unwrap_or_else(|| panic!("missing {expected} row: {metric}"));
            assert!(row.ends_with(",m"), "metric distance unit is m: {row}");
        }
        assert!(
            metric
                .lines()
                .any(|l| l.starts_with("impact_velocity,") && l.ends_with(",m/s")),
            "metric velocity unit is m/s: {metric}"
        );
        assert!(
            metric
                .lines()
                .any(|l| l.starts_with("impact_energy,") && l.ends_with(",J")),
            "metric energy unit is J: {metric}"
        );
    }

    /// MBA-1433: the default CSV is untouched — the new flag adds a document, it does not
    /// re-shape the existing one. This is the contract every current terminal-CSV parser
    /// depends on.
    #[wasm_bindgen_test]
    fn csv_without_the_flag_is_still_the_point_table() {
        let wasm = WasmBallistics::new();
        let csv = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o csv")
            .unwrap();
        assert!(
            csv.starts_with("Range(yards),Drop(inches),"),
            "default CSV must still open with the point-table header: {csv}"
        );
        assert!(
            !csv.contains("metric,value,unit"),
            "the summary document must not leak into the default CSV: {csv}"
        );
    }

    /// MBA-1433: `--csv-summary` is refused on the formats it cannot shape, rather than
    /// accepted and ignored — silent acceptance is how the reporter concluded the summary
    /// fields were missing from the build.
    #[wasm_bindgen_test]
    fn csv_summary_is_rejected_on_table_and_json() {
        let wasm = WasmBallistics::new();
        for format in ["table", "json"] {
            let err = wasm
                .run_command(&format!(
                    "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o {format} --csv-summary"
                ))
                .expect_err("--csv-summary must be refused outside -o csv");
            let message = format!("{err:?}");
            // Assert the GUARD's own wording, not merely that the flag is named. The generic
            // "Unknown flag: --csv-summary" arm also names it, so a test that looked only for
            // the flag would still pass with the whole feature ripped out — it could not fail
            // on the regression it exists to catch.
            assert!(
                message.contains("applies only to -o csv"),
                "the rejection must be the --csv-summary guard, not the unknown-flag arm: \
                 {message}"
            );
            assert!(
                !message.contains("Unknown flag"),
                "--csv-summary must be a recognized flag that is refused here, not an \
                 unparsed one: {message}"
            );
        }
    }

    /// MBA-1294(c): --print-bc-segments appends the BC ladder in TABLE view only; it must
    /// never contaminate a JSON payload.
    #[wasm_bindgen_test]
    fn test_print_bc_segments_table_only() {
        let wasm = WasmBallistics::new();
        let table = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --print-bc-segments")
            .unwrap();
        // A plain scalar BC yields the "none active" note; either way the report block is present.
        assert!(
            table.contains("BC segments") || table.contains("BC Segments"),
            "bc-segments report missing from table view: {table}"
        );
        let json = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --print-bc-segments -o json")
            .unwrap();
        assert!(
            !json.contains("BC Segments (active)") && !json.contains("No BC segments active"),
            "bc-segments report leaked into JSON output: {json}"
        );
        let _: serde_json::Value =
            serde_json::from_str(&json).expect("--print-bc-segments must not break JSON");
    }

    /// MBA-1294(c): the `lead` command rejects an unknown -o value instead of silently
    /// defaulting to a format; a valid value is accepted.
    #[wasm_bindgen_test]
    fn test_lead_invalid_output_rejected() {
        let wasm = WasmBallistics::new();
        assert!(
            wasm.run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 -o json"
            )
            .is_ok(),
            "lead -o json should be accepted"
        );
        let err = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 -o bogus",
            )
            .expect_err("lead must reject an invalid -o value");
        assert!(
            format!("{err:?}").contains("Invalid --output"),
            "unexpected lead -o error: {err:?}"
        );
    }

    /// MBA-1339: the WASM CLI accepts --bore-height as an alias for --muzzle-height on the
    /// same inches/mm units (unifying with the native CLI), so the two must produce identical
    /// trajectories.
    #[wasm_bindgen_test]
    fn test_bore_height_aliases_muzzle_height() {
        let wasm = WasmBallistics::new();
        let via_muzzle = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --muzzle-height 40 --max-range 300",
            )
            .unwrap();
        let via_bore = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --bore-height 40 --max-range 300",
            )
            .unwrap();
        assert_eq!(
            via_muzzle, via_bore,
            "--bore-height must alias --muzzle-height in the WASM CLI"
        );
    }

    // --- MBA-737: `powder` command (parity with the native CLI handler) ---

    #[wasm_bindgen_test]
    fn test_auto_zero_converges_on_inclined_shot() {
        // Field report (PRS use): --auto-zero with a nonzero --shooting-angle failed
        // ("not bracketed") because the zero solve inherited the shot-day incline.
        // The zero is torn on a level range: same adjustment at any shooting angle.
        let cmd = |ang: u32| {
            WasmBallistics::new()
                .run_command(&format!(
                    "trajectory -v 2650 -b 0.19 -m 77 -d 0.224 --drag-model g7 \
                     --sight-height 2.48 --auto-zero 100 --shooting-angle {ang} --max-range 300"
                ))
                .unwrap()
        };
        let flat = cmd(0);
        let incline = cmd(5);
        assert!(!incline.contains("Error calculating zero"), "{}", incline);
        let zero_line = |s: &str| {
            s.lines()
                .find(|l| l.contains("Rifle zeroed"))
                .map(str::to_string)
        };
        assert_eq!(
            zero_line(&flat),
            zero_line(&incline),
            "same rifle zero regardless of shot incline"
        );
    }

    /// `--enable-wind-shear` applies the CLI's default model, power_law, as the CLI does: the
    /// browser used to leave the model at none, so the flag changed nothing here. Lateral at
    /// 1200 yd for a .308 168 gr G1 0.475 at 2700 ft/s launched at 2 degrees in a 10 mph
    /// full-value crosswind, as the CLI's `--full -o json` reports it: none -4.4080 yd,
    /// power_law -4.6465, logarithmic -4.6827. The CLI's values were re-captured in 0.53.0 (they
    /// were -4.4077, -4.6462 and -4.6824 yd): its exact unit constants moved them by 6e-7
    /// relative, and the omitted imperial pressure these shots fly, now the standard 1013.25 hPa
    /// in place of the rounded 29.92 inHg (1013.2075 hPa), by -5.5e-5. The browser read 1.2e-7 to
    /// 1.5e-7 yd wider than the CLI through 0.52.0, through its own rounded factors; since 0.53.0
    /// it reads the CLI's value to within 2e-15 yd in every case here and in the test below.
    #[wasm_bindgen_test]
    fn wind_shear_applies_the_clis_models() {
        let wasm = WasmBallistics::new();
        let lateral_in = |extra: &str| {
            let out = wasm
                .run_command(&format!(
                    "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g1 --angle 2 \
                     --wind-speed 10 --wind-direction 90 --max-range 1200 \
                     --ignore-ground-impact -o json {extra}"
                ))
                .unwrap_or_else(|e| panic!("{extra}: {:?}", e.as_string()));
            let json: serde_json::Value = serde_json::from_str(&out).unwrap();
            json["trajectory"].as_array().unwrap().last().unwrap()["drift_inches"]
                .as_f64()
                .unwrap()
        };
        let unsheared = lateral_in("");
        assert_eq!(
            lateral_in("--enable-wind-shear --wind-shear-model none"),
            unsheared
        );
        for (extra, cli_yd) in [
            ("", -4.407950153756694),
            ("--enable-wind-shear", -4.646484214906973),
            (
                "--enable-wind-shear --wind-shear-model power_law",
                -4.646484214906973,
            ),
            (
                "--enable-wind-shear --wind-shear-model logarithmic",
                -4.682666120358051,
            ),
        ] {
            let lateral_yd = lateral_in(extra) / 36.0;
            assert!(
                (lateral_yd - cli_yd).abs() < 1e-6,
                "{extra}: {lateral_yd} yd, the CLI's {cli_yd}"
            );
        }
        // Without --enable-wind-shear no model is applied, as on the CLI.
        assert_eq!(lateral_in("--wind-shear-model logarithmic"), unsheared);
    }

    /// The Ekman spiral and custom layers fly as on the CLI. Lateral, as the CLI's `--full -o
    /// json` reports it: the 2-degree 1200 yd crosswind shot stays inside the surface layer, so
    /// `ekman_spiral` is `logarithmic` there (-4.6827 yd); a 10-degree 2500 yd shot into a
    /// 10 mph headwind climbs through it, and the wind veering with height north of the equator
    /// pushes it 1.2951 yd left, backing south of it 1.2951 yd right; two layers, 10 mph at the
    /// ground and 20 mph at 100 ft, push the 1200 yd shot -6.4041 yd. The CLI's values were
    /// re-captured in 0.53.0, for its exact unit constants and the standard 1013.25 hPa an
    /// omitted imperial pressure now flies (the rounded 29.92 inHg before): -4.6824 -> -4.6827,
    /// 1.2951 -> 1.2951 (-2.5e-6 relative), -6.4038 -> -6.4041, and after the 100 yd zero
    /// -2.8791 -> -2.8793 and -2.9541 -> -2.9542 yd.
    #[wasm_bindgen_test]
    fn wind_shear_flies_ekman_and_custom_layers() {
        let wasm = WasmBallistics::new();
        let lateral_yd = |shot: &str, extra: &str| {
            let out = wasm
                .run_command(&format!(
                    "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g1 {shot} \
                     --ignore-ground-impact -o json {extra}"
                ))
                .unwrap_or_else(|e| panic!("{extra}: {:?}", e.as_string()));
            let json: serde_json::Value = serde_json::from_str(&out).unwrap();
            json["trajectory"].as_array().unwrap().last().unwrap()["drift_inches"]
                .as_f64()
                .unwrap()
                / 36.0
        };
        let crosswind = "--angle 2 --max-range 1200 --wind-speed 10 --wind-direction 90";
        let lofted = "--angle 10 --max-range 2500 --wind-speed 10 --wind-direction 0";
        let layered = "--angle 2 --max-range 1200";
        for (shot, extra, cli_yd) in [
            (
                crosswind,
                "--enable-wind-shear --wind-shear-model ekman_spiral --latitude 45",
                -4.682666120358051,
            ),
            (
                lofted,
                "--enable-wind-shear --wind-shear-model ekman_spiral --latitude 45",
                -1.2950937904702946,
            ),
            (
                lofted,
                "--enable-wind-shear --wind-shear-model ekman --latitude -45",
                1.2950937904702946,
            ),
            (lofted, "", 0.0),
            (
                layered,
                "--enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:0 \
                 --wind-layer 20:90:100",
                -6.404094002128892,
            ),
            (
                layered,
                "--enable-wind-shear --wind-shear-model custom --wind-layer 10:3oc:33",
                -4.407950153756694,
            ),
        ] {
            let lateral = lateral_yd(shot, extra);
            assert!(
                (lateral - cli_yd).abs() < 1e-6,
                "{shot} {extra}: {lateral} yd, the CLI's {cli_yd}"
            );
        }
        // An auto zero flies with them, as on the CLI: 1000 yd after a 100 yd zero.
        let zeroed = "--auto-zero 100 --max-range 1000";
        for (extra, cli_yd) in [
            (
                "--wind-speed 10 --wind-direction 90 --enable-wind-shear --wind-shear-model \
                 ekman_spiral --latitude 45",
                -2.8792556978193056,
            ),
            (
                "--enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:0 \
                 --wind-layer 20:90:100",
                -2.954226460571173,
            ),
        ] {
            let lateral = lateral_yd(zeroed, extra);
            assert!(
                (lateral - cli_yd).abs() < 1e-6,
                "{extra}: {lateral} yd, the CLI's {cli_yd}"
            );
        }
        // Inside the surface layer the Ekman spiral is logarithmic exactly, and one layer is
        // the same constant wind entered as a speed and a direction.
        assert_eq!(
            lateral_yd(
                crosswind,
                "--enable-wind-shear --wind-shear-model ekman_spiral --latitude -30"
            ),
            lateral_yd(
                crosswind,
                "--enable-wind-shear --wind-shear-model logarithmic"
            )
        );
        assert_eq!(
            lateral_yd(
                layered,
                "--enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:50"
            ),
            lateral_yd(crosswind, "")
        );
    }

    /// What the Ekman spiral and custom layers need is refused in the CLI's words.
    #[wasm_bindgen_test]
    fn wind_shear_refuses_what_the_models_cannot_fly() {
        let wasm = WasmBallistics::new();
        for (extra, message) in [
            (
                "--enable-wind-shear --wind-shear-model ekman_spiral",
                "--wind-shear-model ekman_spiral needs --latitude: the Ekman layer's depth, its \
                 geostrophic wind and which way it turns all follow from the Coriolis parameter \
                 f = 2 Omega sin(latitude)",
            ),
            (
                "--enable-wind-shear --wind-shear-model ekman --latitude 3",
                "--latitude: wind shear model ekman_spiral needs a latitude at least 5 degrees \
                 from the equator, not 3 degrees: near the equator the Coriolis force vanishes \
                 and the geostrophic balance the Ekman layer rests on does not hold",
            ),
            (
                "--enable-wind-shear --wind-shear-model custom_layers",
                "--wind-shear-model custom_layers needs at least one --wind-layer \
                 SPEED:ANGLE:HEIGHT: the layers are the wind",
            ),
            (
                "--wind-layer 10:90:0",
                "--wind-layer is flown only by --enable-wind-shear --wind-shear-model \
                 custom_layers; add them, or leave the layers out",
            ),
            (
                "--enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:0 \
                 --wind-speed 5",
                "--wind-layer is the wind: give the layers, or --wind-speed, --wind-direction, \
                 --wind-vertical and --wind-segment, not both",
            ),
            (
                "--enable-wind-shear --wind-shear-model custom_layers --wind-layer 10:90:0 \
                 --wind-layer 5:90:0",
                "--wind-layer 10:90:0 and --wind-layer 5:90:0 are at one height: each height \
                 can carry one layer",
            ),
        ] {
            let refused = wasm
                .run_command(&format!(
                    "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1200 {extra}"
                ))
                .expect_err(extra)
                .as_string()
                .unwrap();
            assert_eq!(refused, message, "{extra}");
        }
    }

    /// `--enable-coriolis` without `--latitude` flew no Coriolis and said nothing; it is
    /// refused in the CLI's words, and a latitude still flies.
    #[wasm_bindgen_test]
    fn enable_coriolis_needs_a_latitude() {
        let wasm = WasmBallistics::new();
        let shot = "trajectory -v 2700 -b 0.462 -m 168 -d 0.308 --auto-zero 100 \
                    --max-range 1000 --ignore-ground-impact";
        for extra in ["--enable-coriolis", "--enable-coriolis --shot-direction 90"] {
            let refused = wasm
                .run_command(&format!("{shot} {extra}"))
                .expect_err(extra)
                .as_string()
                .unwrap();
            assert_eq!(
                refused,
                crate::terminal_commands::CORIOLIS_NEEDS_LATITUDE,
                "{extra}"
            );
        }
        assert!(wasm
            .run_command(&format!("{shot} --enable-coriolis --latitude 40"))
            .is_ok());
    }

    /// A malformed click graduation is refused whatever the adjustment unit, in the CLI's
    /// words: 0.52.0 ignored one beside another unit.
    #[wasm_bindgen_test]
    fn a_malformed_click_value_is_refused_beside_any_unit() {
        let wasm = WasmBallistics::new();
        let load = "-v 2700 -b 0.462 -m 168 -d 0.308";
        let refusal = "click value 'bogus' needs a unit suffix: mil, moa, smoa, or iphy \
                       (e.g. 0.1mil, 0.25moa)";
        for command in [
            format!("trajectory {load} --max-range 300"),
            format!("come-ups {load} --zero-distance 100 --end 300"),
            format!("range-table {load} --zero-distance 100 --end 300 --step 100"),
            "compare --load A:g1:0.462:168:2700:0.308 --load B:g1:0.5:175:2650:0.308 \
             --zero-distance 100 --end 300"
                .to_string(),
        ] {
            for flag in ["--elevation-click-value", "--windage-click-value"] {
                let line = format!("{command} --adjustment-unit mil {flag} bogus");
                let refused = wasm.run_command(&line).expect_err(&line);
                assert_eq!(refused.as_string().unwrap(), refusal, "{line}");
            }
        }
        let lead = format!(
            "lead {load} --target-speed 5 --range 300 --adjustment-unit moa \
             --windage-click-value bogus"
        );
        let refused = wasm.run_command(&lead).expect_err(&lead);
        assert_eq!(refused.as_string().unwrap(), refusal);
        // A well-formed one beside another unit changes nothing.
        let table = format!("range-table {load} --zero-distance 100 --end 300 --step 100");
        assert_eq!(
            wasm.run_command(&table).unwrap(),
            wasm.run_command(&format!("{table} --elevation-click-value 0.1mil"))
                .unwrap()
        );
    }

    /// `monte-carlo --auto-zero` zeroes the rifle before the shots fly, as the CLI does: a WEZ
    /// sweep at 600 yd from the level bore and from a 600 yd zero are different answers, the
    /// zeroed one byte for byte the native one, and a range that is no range is refused in the
    /// CLI parser's words.
    #[wasm_bindgen_test]
    fn monte_carlo_auto_zero_zeroes_the_rifle() {
        let wasm = WasmBallistics::new();
        let sweep = "monte-carlo -v 2700 -b 0.462 -m 168 -d 0.308 --wez --target-size 18x30 \
                     -n 100 --wez-start 600 --wez-end 600 -o statistics";
        let level = wasm.run_command(sweep).unwrap();
        let zeroed = wasm
            .run_command(&format!("{sweep} --auto-zero 600"))
            .unwrap();
        assert_ne!(level, zeroed);
        // --auto-zero overrides --angle.
        assert_eq!(
            zeroed,
            wasm.run_command(&format!("{sweep} --auto-zero 600 --angle 3"))
                .unwrap()
        );
        for bad in ["0", "-100", "inf"] {
            let line = format!("{sweep} --auto-zero {bad}");
            assert_eq!(
                wasm.run_command(&line)
                    .expect_err(&line)
                    .as_string()
                    .unwrap(),
                format!(
                    "invalid value '{bad} is not in range 0.001000..=100000.000000' for \
                     'auto_zero'"
                ),
                "{line}"
            );
        }
    }

    #[wasm_bindgen_test]
    fn test_auto_zero_ignores_shot_coriolis() {
        // Fix-half of MBA-1384: the zero is torn on a known range without Coriolis
        // (native CLI behavior — its zero literal defaults enable_coriolis=false).
        // Before the fix, auto-zero inherited the shot's Coriolis conditions and the
        // browser terminal disagreed with the CLI on the rifle zero.
        let cmd = |coriolis: &str| {
            WasmBallistics::new()
                .run_command(&format!(
                    "trajectory -v 2650 -b 0.19 -m 77 -d 0.224 --drag-model g7 \
                     --sight-height 2.48 --auto-zero 100 --max-range 1000 {coriolis}"
                ))
                .unwrap()
        };
        let plain = cmd("");
        let coriolis = cmd("--enable-coriolis --latitude 45 --shot-direction 90");
        let zero_line = |s: &str| {
            s.lines()
                .find(|l| l.contains("Rifle zeroed"))
                .map(str::to_string)
        };
        assert_eq!(
            zero_line(&plain),
            zero_line(&coriolis),
            "rifle zero must not change with shot-day Coriolis conditions"
        );
    }

    #[wasm_bindgen_test]
    fn test_trajectory_plot_appends_charts() {
        // MBA-1337 p3: --plot appends both charts after the table (table-only).
        // MBA-1394 adds two more panels (velocity, energy) after drop/drift, mirroring
        // the native CLI's four-panel --plot output.
        let out = WasmBallistics::new()
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --plot")
            .unwrap();
        assert!(out.contains("Drop vs Range:"), "{}", out);
        assert!(out.contains("Lateral Drift vs Range:"), "{}", out);
        assert!(out.contains("Velocity vs Range:"), "{}", out);
        assert!(out.contains("Energy vs Range:"), "{}", out);
        assert!(out.contains("velocity (fps)"), "{}", out);
        assert!(out.contains("energy (ft-lb)"), "{}", out);
        let ascii = WasmBallistics::new()
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --plot ascii")
            .unwrap();
        assert!(ascii.contains("Drop vs Range:"), "{}", ascii);
        assert!(ascii.contains("Velocity vs Range:"), "{}", ascii);
        assert!(ascii.contains("Energy vs Range:"), "{}", ascii);
        // JSON stays pure machine output even with --plot.
        let json = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --plot -o json",
            )
            .unwrap();
        assert!(!json.contains("Drop vs Range:"), "{}", json);
        assert!(!json.contains("Velocity vs Range:"), "{}", json);
        assert!(!json.contains("Energy vs Range:"), "{}", json);
    }

    #[wasm_bindgen_test]
    fn test_trajectory_plot_velocity_energy_labels_follow_units_metric() {
        // MBA-1394: under --units metric, the new panels must switch labels to m/s
        // and J, matching the metric labels the rest of this command uses.
        let out = WasmBallistics::new()
            .run_command(
                "trajectory --units metric -v 823 -b 0.475 -m 168 -d 0.308 --max-range 300 --plot",
            )
            .unwrap();
        assert!(out.contains("Velocity vs Range:"), "{}", out);
        assert!(out.contains("Energy vs Range:"), "{}", out);
        assert!(out.contains("velocity (m/s)"), "{}", out);
        assert!(out.contains("energy (J)"), "{}", out);
        assert!(!out.contains("velocity (fps)"), "{}", out);
        assert!(!out.contains("energy (ft-lb)"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_powder_linear_model_mba1296_pin() {
        // The MBA-1296 repro: 1.0 fps/degF, 40F day, 70F reference -> 2770, never 8400.
        let out = WasmBallistics::new()
            .run_command("powder -v 2800 --temperature 40")
            .unwrap();
        assert!(out.contains("2770.0 fps"), "{}", out);
        assert!(out.contains("(-30.0)"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_powder_curve_interpolates_at_powder_temp() {
        let out = WasmBallistics::new()
            .run_command("powder --powder-temp-curve 40:2620,70:2700,100:2760 --powder-temp 55")
            .unwrap();
        assert!(out.contains("2660.0 fps"), "{}", out);
        assert!(out.contains("measured curve, 3 points"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_powder_sweep_csv_includes_end_row() {
        let out = WasmBallistics::new()
            .run_command("powder -v 2700 --sweep 20:110:30 -o csv")
            .unwrap();
        assert!(out.contains("2650.0,-50.0"), "{}", out);
        // The END row must not be dropped to float drift in the sweep expansion.
        assert!(out.contains("2740.0,40.0"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_powder_json_resolved_object() {
        let out = WasmBallistics::new()
            .run_command("powder -v 2800 --temperature 40 -o json")
            .unwrap();
        assert!(out.contains("\"velocity\": 2770.0"), "{}", out);
        assert!(out.contains("\"shift\": -30.0"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_powder_metric_resolves_in_celsius() {
        // 0.54864 m/s/degC x (5 - 21) degC = -8.778 m/s -> 814.2
        let out = WasmBallistics::new()
            .run_command("--units metric powder -v 823 --temperature 5 --powder-temp 21")
            .unwrap();
        assert!(out.contains("814.2 m/s"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_powder_missing_inputs_error() {
        assert!(WasmBallistics::new()
            .run_command("powder --temperature 40")
            .is_err());
        assert!(WasmBallistics::new().run_command("powder -v 2800").is_err());
    }

    #[wasm_bindgen_test]
    fn test_powder_energy_with_mass() {
        // 168 gr at 2700 fps -> ~2719 ft-lb
        let out = WasmBallistics::new()
            .run_command("powder -v 2700 --temperature 70 -m 168")
            .unwrap();
        assert!(out.contains("2719 ft\u{b7}lb"), "{}", out);
    }

    // -----------------------------------------------------------------------------
    // MBA-1372: `recoil` (SAAMI free-recoil momentum balance) and `power-factor`
    // (USPSA/IDPA/SASS rulebook pass/fail). Numeric expectations here are the SAME
    // numbers asserted for the native CLI (see the doctests/tests in main.rs's
    // handle_recoil/handle_power_factor coverage and CLI_USAGE.md's worked examples) --
    // this is the WASM-parity cross-check: both front ends call into the identical
    // `ballistics_engine::recoil`/`ballistics_engine::power_factor` core.
    // -----------------------------------------------------------------------------

    #[wasm_bindgen_test]
    fn test_recoil_saami_rifle_default_matches_native_worked_example() {
        // .308 Win: 168 gr bullet, 43 gr charge, 2700 fps, 8.5 lb rifle, default
        // --firearm-type rifle (SAAMI f=1.75). Same numbers as the native CLI's
        // `recoil -b 168 -c 43 -v 2700 -f 8.5` smoke test.
        let out = WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -v 2700 -f 8.5")
            .unwrap();
        assert!(out.contains("saami-rifle"), "{}", out);
        assert!(out.contains("4725.0 fps"), "{}", out); // gas velocity = 1.75 * 2700
        assert!(out.contains("11.04 fps"), "{}", out); // recoil velocity
        assert!(out.contains("16.09 ft-lb"), "{}", out); // recoil energy
        assert!(out.contains("2.916 lb-s"), "{}", out); // recoil impulse
    }

    #[wasm_bindgen_test]
    fn test_recoil_metric_round_trip_matches_native() {
        // Same load as above, expressed in metric display units.
        let out = WasmBallistics::new()
            .run_command("--units metric recoil -b 10.89 -c 2.79 -v 823.0 -f 3.86")
            .unwrap();
        assert!(
            out.contains("1440.2 m/s") || out.contains("1440.3 m/s"),
            "{}",
            out
        );
        assert!(out.contains("3.36 m/s"), "{}", out);
        assert!(out.contains("21.8"), "{}", out); // ~21.82-21.83 J
        assert!(out.contains("12.98"), "{}", out); // ~12.97-12.98 N-s
    }

    #[wasm_bindgen_test]
    fn test_recoil_firearm_type_selects_saami_factor() {
        let pistol = WasmBallistics::new()
            .run_command("recoil -b 230 -c 6 -v 830 -f 2.5 --firearm-type pistol")
            .unwrap();
        assert!(pistol.contains("saami-pistol"), "{}", pistol);
        assert!(pistol.contains("1245.0 fps"), "{}", pistol); // 1.50 * 830

        let shotgun_long = WasmBallistics::new()
            .run_command("recoil -b 490 -c 30 -v 1300 -f 7.5 --firearm-type shotgun-long")
            .unwrap();
        assert!(
            shotgun_long.contains("saami-shotgun-long"),
            "{}",
            shotgun_long
        );
        assert!(shotgun_long.contains("1625.0 fps"), "{}", shotgun_long); // 1.25 * 1300
    }

    #[wasm_bindgen_test]
    fn test_recoil_gas_velocity_overrides_take_precedence() {
        // --gas-velocity-factor overrides --firearm-type.
        let factor = WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -v 2700 -f 8.5 --gas-velocity-factor 2.0")
            .unwrap();
        assert!(factor.contains("factor(2.000)"), "{}", factor);
        assert!(factor.contains("5400.0 fps"), "{}", factor); // 2.0 * 2700

        // --gas-velocity overrides both --gas-velocity-factor and --firearm-type, and
        // is independent of muzzle velocity.
        let fixed = WasmBallistics::new()
            .run_command(
                "recoil -b 168 -c 43 -v 2700 -f 8.5 --gas-velocity-factor 2.0 --gas-velocity 4700",
            )
            .unwrap();
        assert!(fixed.contains("fixed"), "{}", fixed);
        assert!(fixed.contains("4700.0 fps"), "{}", fixed);
    }

    #[wasm_bindgen_test]
    fn test_recoil_zero_charge_weight_is_bullet_only() {
        let out = WasmBallistics::new()
            .run_command("recoil -b 168 -c 0 -v 2700 -f 8.5")
            .unwrap();
        assert!(out.contains("Charge weight:       0.0 gr"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_recoil_json_fields() {
        let out = WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -v 2700 -f 8.5 -o json")
            .unwrap();
        assert!(out.contains("\"command\": \"recoil\""), "{}", out);
        assert!(
            out.contains("\"gas_velocity_model\": \"saami-rifle\""),
            "{}",
            out
        );
    }

    #[wasm_bindgen_test]
    fn test_recoil_missing_required_flags_error() {
        assert!(WasmBallistics::new()
            .run_command("recoil -c 43 -v 2700 -f 8.5")
            .is_err());
        assert!(WasmBallistics::new()
            .run_command("recoil -b 168 -v 2700 -f 8.5")
            .is_err());
        assert!(WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -f 8.5")
            .is_err());
        assert!(WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -v 2700")
            .is_err());
    }

    #[wasm_bindgen_test]
    fn test_recoil_invalid_firearm_type_rejected() {
        assert!(WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -v 2700 -f 8.5 --firearm-type revolver")
            .is_err());
    }

    #[wasm_bindgen_test]
    fn test_recoil_nonpositive_firearm_weight_rejected() {
        // f64_range enforces > 0 (min 0.1), same as the native clap definition.
        assert!(WasmBallistics::new()
            .run_command("recoil -b 168 -c 43 -v 2700 -f 0")
            .is_err());
    }

    #[wasm_bindgen_test]
    fn test_power_factor_9mm_matches_native_worked_example() {
        // 147 gr @ 900 fps -> raw 132.30, scored 132: passes USPSA Minor/IDPA
        // SSP-ESP-CO, fails USPSA Major/IDPA PCC/Enhanced Revolver/CDP.
        let out = WasmBallistics::new()
            .run_command("power-factor -w 147 -v 900")
            .unwrap();
        assert!(out.contains("132.30"), "{}", out);
        assert!(out.contains("Power factor (scored): 132"), "{}", out);
        assert!(
            out.contains("USPSA     Minor                            125    PASS"),
            "{}",
            out
        );
        assert!(
            out.contains("USPSA     Major                            165    FAIL"),
            "{}",
            out
        );
        assert!(
            out.contains("IDPA      PCC                              135    FAIL"),
            "{}",
            out
        );
    }

    #[wasm_bindgen_test]
    fn test_power_factor_every_boundary_both_sides() {
        // USPSA Minor floor (125): weight 1000 makes velocity numerically equal PF.
        let at = WasmBallistics::new()
            .run_command("power-factor -w 1000 -v 125 --organization uspsa")
            .unwrap();
        assert!(
            at.contains("Minor                            125    PASS"),
            "{}",
            at
        );
        let below = WasmBallistics::new()
            .run_command("power-factor -w 1000 -v 124 --organization uspsa")
            .unwrap();
        assert!(
            below.contains("Minor                            125    FAIL"),
            "{}",
            below
        );

        // SASS floor (60) and minimum velocity (400 fps) boundary, isolated from each
        // other with a 200gr bullet (PF stays >= 60 across 399-400 fps).
        let sass_min_v_pass = WasmBallistics::new()
            .run_command("power-factor -w 200 -v 400 --organization sass")
            .unwrap();
        assert!(sass_min_v_pass.contains("PASS"), "{}", sass_min_v_pass);
        let sass_min_v_fail = WasmBallistics::new()
            .run_command("power-factor -w 200 -v 399 --organization sass")
            .unwrap();
        assert!(sass_min_v_fail.contains("FAIL"), "{}", sass_min_v_fail);
    }

    #[wasm_bindgen_test]
    fn test_power_factor_metric_converts_to_grains_fps_internally() {
        // 9.526 g == 147.0 gr (9.526 / 0.06479891); 900 fps == 274.32 m/s.
        let out = WasmBallistics::new()
            .run_command("--units metric power-factor -w 9.526 -v 274.32")
            .unwrap();
        assert!(out.contains("Power factor (raw):  132."), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_power_factor_organization_filter() {
        let out = WasmBallistics::new()
            .run_command("power-factor -w 147 -v 900 --organization sass")
            .unwrap();
        assert!(out.contains("SASS"), "{}", out);
        assert!(!out.contains("USPSA"), "{}", out);
        assert!(!out.contains("IDPA"), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_power_factor_unknown_organization_errors() {
        assert!(WasmBallistics::new()
            .run_command("power-factor -w 147 -v 900 --organization xyz")
            .is_err());
    }

    #[wasm_bindgen_test]
    fn test_power_factor_json_fields() {
        let out = WasmBallistics::new()
            .run_command("power-factor -w 147 -v 900 -o json")
            .unwrap();
        assert!(out.contains("\"power_factor_scored\": 132.0"), "{}", out);
        assert!(out.contains("\"organization\": \"SASS\""), "{}", out);
    }

    #[wasm_bindgen_test]
    fn test_power_factor_csv_has_no_embedded_commas_in_class_field() {
        // Every `class` value must be CSV-safe (no literal comma) since this handler
        // does no field quoting/escaping.
        let out = WasmBallistics::new()
            .run_command("power-factor -w 147 -v 900 -o csv")
            .unwrap();
        for line in out.lines().skip(1) {
            assert_eq!(
                line.split(',').count(),
                8,
                "row does not have exactly 8 CSV fields: {line}"
            );
        }
    }

    // -----------------------------------------------------------------------------
    // MBA-1343 Phase C: `true-velocity` (single- and multi-observation truing) and
    // `monte-carlo --wez`, both sharing the native compute cores
    // (ballistics_engine::truing / ballistics_engine::wez) with renderers that
    // replicate the native printers byte-for-byte.
    // -----------------------------------------------------------------------------

    /// Single-observation smoke: recovers an effective velocity via the shared
    /// binary-search core and prints the native table's headline strings. The
    /// pinned 2346.7 fps matches the native binary's `--offline` output for these
    /// exact args (deterministic solve, native parity pin; 2355.5 before 0.53.0, when
    /// the search stopped 0.0095 MIL short of the measured drop).
    #[wasm_bindgen_test]
    fn true_velocity_single_observation_recovers_a_velocity() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 300 --measured-drop 1.8 --bc 0.475 -m 168 -d 0.308 \
                 --zero-distance 100 --chrono-velocity 2700",
            )
            .unwrap();
        assert!(out.contains("VELOCITY TRUING RESULTS"), "{}", out);
        assert!(out.contains("Effective Muzzle Velocity:"), "{}", out);
        assert!(out.contains("2346.7"), "{}", out);
        assert!(out.contains("Adjustment from Chrono:"), "{}", out);
    }

    /// Multi-observation native parity pin: the 300/600/900 mil set must run the
    /// joint MV+BC calibration and land on the native binary's fitted MV (2514.5
    /// fps) — the compute core is shared and deterministic, so any drift here is a
    /// real cross-surface divergence.
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_matches_native_joint_fit() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 300 --measured-drop 1.8 --observed 600:5.1 \
                 --observed 900:10.9 --bc 0.475 -m 168 -d 0.308 --zero-distance 100 \
                 --chrono-velocity 2700",
            )
            .unwrap();
        assert!(out.contains("Joint MV+BC fit"), "{}", out);
        assert!(out.contains("2514.5"), "{}", out);
    }

    /// MBA-1405 Task 2: the MV-calibration window table line is byte-parity with
    /// the native CLI's `display_multi_truing_result` (same 300/600/900 fixture,
    /// same pinned 656.7-729.7 yd window — see
    /// `tests/truing_multi_obs.rs::mv_calibration_window_line_appears_for_a_transonic_fixture`
    /// for the native-side pin this mirrors) — plus the "run plan-truing"
    /// cross-reference line, always present in table mode.
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_mv_window_line_matches_native() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 300 --measured-drop 1.8 --observed 600:5.1 \
                 --observed 900:10.9 --bc 0.475 -m 168 -d 0.308 --zero-distance 100 \
                 --chrono-velocity 2700",
            )
            .unwrap();
        assert!(
            out.contains(
                "MV-calibration window: 656.7-729.7 yd (90-100% of the Mach 1.2 distance)"
            ),
            "{out}"
        );
        assert!(
            out.contains("for optimal observation ranges run: ballistics plan-truing"),
            "{out}"
        );
    }

    /// The "no MV window" note, table only — mirrors the native CLI's fully
    /// supersonic branch (same fixture/pin as
    /// `tests/truing_multi_obs.rs::no_mv_window_note_for_a_fully_supersonic_fixture`).
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_no_window_note_matches_native() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 300 --measured-drop 0.3 --observed 600:0.65 \
                 --bc 2.0 -m 750 -d 0.510 --zero-distance 300 --chrono-velocity 3300",
            )
            .unwrap();
        assert!(
            out.contains(
                "note: no MV window: trajectory is supersonic through 3109.4 yd; MV is identifiable at any range"
            ),
            "{out}"
        );
        assert!(!out.contains("MV-calibration window:"), "{out}");
    }

    /// MBA-1405 Task 2 fix pass: the OTHER "no MV window" cause — a load that
    /// launches BELOW Mach 1.2 and so never crosses downward at all (as opposed to
    /// `true_velocity_multi_observation_no_window_note_matches_native` above, which
    /// is still supersonic through the whole window envelope). These two causes
    /// need opposite report text; this pins the never-supersonic branch byte-parity
    /// with native (same fixture/pin as
    /// `tests/truing_multi_obs.rs::no_mv_window_note_for_a_never_supersonic_fixture`).
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_never_supersonic_note_matches_native() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 100.0 --measured-drop 1.834371 --observed \
                 400.0:17.880184 --bc 0.3 -m 220 -d 0.308 --zero-distance 25 \
                 --chrono-velocity 1050",
            )
            .unwrap();
        assert!(
            out.contains(
                "note: no MV window: trajectory never reaches Mach 1.2; calibrate muzzle \
                 velocity with a chronograph, then collect DSF points"
            ),
            "{out}"
        );
        assert!(!out.contains("MV-calibration window:"), "{out}");
        assert!(!out.contains("supersonic through"), "{out}");
    }

    /// JSON purity for the never-supersonic branch too — still additive-only null
    /// fields, no note text of either flavor (matches the native CLI exactly).
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_never_supersonic_json_window_fields_null() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 100.0 --measured-drop 1.834371 --observed \
                 400.0:17.880184 --bc 0.3 -m 220 -d 0.308 --zero-distance 25 \
                 --chrono-velocity 1050 -o json",
            )
            .unwrap();
        assert!(!out.to_lowercase().contains("calibration window"), "{out}");
        assert!(!out.to_lowercase().contains("mach 1.2"), "{out}");
        let v: serde_json::Value = serde_json::from_str(&out).expect("json");
        assert!(v["mv_window_start_m"].is_null(), "{v}");
        assert!(v["mv_window_end_m"].is_null(), "{v}");
    }

    /// JSON additive-only purity: the window fields are present and numeric for the
    /// transonic fixture, and no note text ever leaks into JSON (matches the native
    /// CLI's JSON purity rule exactly).
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_json_has_additive_window_fields_only() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 300 --measured-drop 1.8 --observed 600:5.1 \
                 --observed 900:10.9 --bc 0.475 -m 168 -d 0.308 --zero-distance 100 \
                 --chrono-velocity 2700 -o json",
            )
            .unwrap();
        assert!(!out.to_lowercase().contains("calibration window"), "{out}");
        let v: serde_json::Value = serde_json::from_str(&out).expect("json");
        let lo = v["mv_window_start_m"]
            .as_f64()
            .expect("mv_window_start_m present");
        let hi = v["mv_window_end_m"]
            .as_f64()
            .expect("mv_window_end_m present");
        assert!((lo - 656.7 * 0.9144).abs() < 0.5, "lo={lo}");
        assert!((hi - 729.7 * 0.9144).abs() < 0.5, "hi={hi}");
    }

    /// JSON window fields are `null` (not absent, not a note string) when there is
    /// no window — mirrors the native CLI exactly.
    #[wasm_bindgen_test]
    fn true_velocity_multi_observation_json_window_fields_null_when_absent() {
        let out = WasmBallistics::new()
            .run_command(
                "true-velocity --range 300 --measured-drop 0.3 --observed 600:0.65 \
                 --bc 2.0 -m 750 -d 0.510 --zero-distance 300 --chrono-velocity 3300 -o json",
            )
            .unwrap();
        let v: serde_json::Value = serde_json::from_str(&out).expect("json");
        assert!(v["mv_window_start_m"].is_null(), "{v}");
        assert!(v["mv_window_end_m"].is_null(), "{v}");
    }

    /// Every box the browser terminal draws lines up: each line of a table or summary box has
    /// the same display width, with its column edges where its top border's junctions are and
    /// no ASCII `|`. The WEZ table's `Range (yd)` header was one column wider than its rows,
    /// the truing box one short of its frame, `come-ups` drew two header edges as `|`, and
    /// `range-table`'s `(ft-lb)`/`(CLICKS)` labels overflowed (the last two through the code the
    /// CLI shares; `tests/table_borders.rs` holds the CLI's own tables to the same check).
    #[wasm_bindgen_test]
    fn every_box_the_browser_draws_lines_up() {
        let terminal = WasmBallistics::new();
        let mut commands = vec![
            "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --target-size 18x30 \
             -n 50 --wez-start 200 --wez-end 400 --wez-step 100"
                .to_string(),
            "--units metric monte-carlo -v 823 -b 0.475 -m 10.9 -d 7.82 --wez \
             --target-size 45x75 -n 50 --wez-start 200 --wez-end 400 --wez-step 100"
                .to_string(),
            "true-velocity --range 300 --measured-drop 1.8 --bc 0.475 -m 168 -d 0.308 \
             --zero-distance 100 --chrono-velocity 2700"
                .to_string(),
            "stability -m 168 -d 0.308 -l 1.215 -t 10".to_string(),
            "--units metric stability -m 10.9 -d 7.82 -l 31 -t 254".to_string(),
        ];
        for unit in ["mil", "moa", "smoa", "iphy", "clicks"] {
            for units in ["imperial", "metric"] {
                commands.push(format!(
                    "--units {units} come-ups -v 2650 -b 0.262 --drag-model g7 -m 175 -d 0.308 \
                     --zero-distance 100 --end 500 --step 100 --adjustment-unit {unit} \
                     --elevation-click-value 0.1mil"
                ));
                commands.push(format!(
                    "--units {units} range-table -v 2650 -b 0.262 --drag-model g7 -m 175 \
                     -d 0.308 --zero-distance 100 --end 500 --step 100 --adjustment-unit {unit} \
                     --elevation-click-value 0.1mil"
                ));
            }
        }
        for command in &commands {
            let out = terminal.run_command(command).unwrap();
            assert!(out.contains('┌') || out.contains('╔'), "{command}: {out}");
            let problems = crate::terminal_commands::boxes::misaligned_boxes(&out);
            assert!(problems.is_empty(), "{command}: {problems:?}\n{out}");
        }
        let wez = terminal.run_command(&commands[0]).unwrap();
        assert!(
            wez.contains(
                "│ Range (yd) │  P(hit)  │ Dominant      │ Wind call │  MV SD    │ Other/grp │"
            ),
            "{wez}"
        );
    }

    /// WEZ summary parity: the seeded sweep (fixed per-step seed in the shared core)
    /// is deterministic, so the sims/step banner and the 200 yd P(hit) row must
    /// match the native binary's output for identical args verbatim.
    #[wasm_bindgen_test]
    fn wez_summary_reports_sims_per_step_and_p_hit_rows() {
        let out = WasmBallistics::new()
            .run_command(
                "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --target-size 18x30 \
                 -n 300 --wez-start 200 --wez-end 500 --wez-step 100",
            )
            .unwrap();
        assert!(out.contains("WEZ sweep: 300 sims/step"), "{}", out);
        // A full P(hit) table row, byte-identical to the native summary printer.
        assert!(
            out.contains(
                "│      200.0 │    49.0% │ other         │      0.0% │      0.0% │    100.0% │"
            ),
            "{}",
            out
        );
    }

    /// `--wez` without `--target-size` must fail with the native dispatch's message.
    #[wasm_bindgen_test]
    fn wez_without_target_size_errors_like_native() {
        let err = WasmBallistics::new()
            .run_command("monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez -n 10")
            .unwrap_err();
        assert!(
            err.as_string()
                .unwrap_or_default()
                .contains("--target-size is required with --wez (e.g. --target-size 18x30)"),
            "{err:?}"
        );
    }

    /// `--drag-model` must actually reach the WEZ sweep (MBA-1343 review: it was
    /// parsed and then dropped, so a G7 user silently got a G1 sweep). G1 and G7
    /// referenced to the same BC value give materially different trajectories, so
    /// the two summaries must differ; the G1 run must equal the default-model run.
    #[wasm_bindgen_test]
    fn wez_drag_model_reaches_the_sweep() {
        let base = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --wez --target-size 18x30 \
                    -n 100 --wez-start 200 --wez-end 400 --wez-step 100";
        let default_out = WasmBallistics::new().run_command(base).unwrap();
        let g1_out = WasmBallistics::new()
            .run_command(&format!("{base} --drag-model g1"))
            .unwrap();
        let g7_out = WasmBallistics::new()
            .run_command(&format!("{base} --drag-model g7"))
            .unwrap();
        assert_eq!(default_out, g1_out, "explicit g1 must equal the default");
        assert_ne!(
            g1_out, g7_out,
            "a G7 sweep must not silently degrade to G1:\n{g7_out}"
        );
    }

    /// Bare (non-flag) tokens and dangling value-taking flags are hard errors on
    /// the truing/monte-carlo surfaces (MBA-1343 review: both were silently
    /// ignored, corrupting fits — `--observed 600:4.8 700:5.9` dropped the second
    /// point; a dangling `--observed` fell back to single-observation truing).
    #[wasm_bindgen_test]
    fn true_velocity_rejects_bare_tokens_and_dangling_flags() {
        let wasm = WasmBallistics::new();
        let err = wasm
            .run_command(
                "true-velocity --range 300 --measured-drop 1.8 --observed 600:4.8 700:5.9 \
                 --bc 0.475 -m 168 -d 0.308",
            )
            .unwrap_err();
        assert!(
            err.as_string()
                .unwrap_or_default()
                .contains("unexpected argument '700:5.9'"),
            "{err:?}"
        );
        let err = wasm
            .run_command("true-velocity --range 300 --measured-drop 1.8 --bc 0.475 --observed")
            .unwrap_err();
        assert!(
            err.as_string().unwrap_or_default().contains(
                "a value is required for '--observed <RANGE:DROP>' but none was supplied"
            ),
            "{err:?}"
        );
        let err = wasm
            .run_command("monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 300")
            .unwrap_err();
        assert!(
            err.as_string()
                .unwrap_or_default()
                .contains("unexpected argument '300'"),
            "{err:?}"
        );
        let err = wasm
            .run_command("monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 --velocity-std")
            .unwrap_err();
        assert!(
            err.as_string().unwrap_or_default().contains(
                "a value is required for '--velocity-std <VELOCITY_STD>' but none was supplied"
            ),
            "{err:?}"
        );
    }

    /// Native clap's f64_range bounds for the true-velocity bullet parameters
    /// (-b 0.001..=2, -m 0.1..=2000, -d 0.01..=60) now also apply on this surface.
    #[wasm_bindgen_test]
    fn true_velocity_range_validates_bullet_parameters() {
        let wasm = WasmBallistics::new();
        for (args, needle) in [
            ("-b 5 -m 168 -d 0.308", "for '--bc'"),
            ("-b 0.475 -m 0.05 -d 0.308", "for '--mass'"),
            ("-b 0.475 -m 168 -d 99", "for '--diameter'"),
        ] {
            let err = wasm
                .run_command(&format!(
                    "true-velocity --range 300 --measured-drop 1.8 {args}"
                ))
                .unwrap_err();
            assert!(
                err.as_string().unwrap_or_default().contains(needle),
                "{args}: {err:?}"
            );
        }
    }

    /// MBA-1386: every `DragModel` family — including G2/G5/GI/GS and the new RA4 —
    /// now has a real reference table (src/drag.rs); none of them fall back to G1
    /// anymore, so the fix-half "using the G1 curve" note this test used to check
    /// for is gone (`g1_fallback_note`/`is_g1_fallback` were retired). This
    /// replaces that check with proof g5 actually solves with its own table: no
    /// fallback text anywhere in the output, and its result differs from a g1 run
    /// under identical inputs (a silent G1 alias would make them identical).
    #[wasm_bindgen_test]
    fn test_g5_solves_with_its_own_real_table() {
        let g5 = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g5 --max-range 300",
            )
            .unwrap();
        assert!(!g5.contains("using the G1 curve"), "{}", g5);
        let g1 = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g1 --max-range 300",
            )
            .unwrap();
        assert!(!g1.contains("using the G1 curve"), "{}", g1);
        assert_ne!(
            g5, g1,
            "g5 must apply its own drag table, not silently alias g1"
        );
    }

    /// MBA-1386: RA4 (McCoy's British RA 1929 reference drag function) is the new
    /// ninth `DragModel` family. The WASM terminal's `--drag-model` parsing already
    /// goes through the shared `DragModel::from_str`, so `ra4` must be accepted and
    /// solve like any other family, with no fallback text in the output.
    #[wasm_bindgen_test]
    fn test_ra4_drag_model_accepted_and_solves() {
        let out = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model ra4 --max-range 300",
            )
            .unwrap();
        assert!(!out.contains("using the G1 curve"), "{}", out);
        assert!(
            out.contains("Range"),
            "expected a trajectory table, got: {}",
            out
        );
    }

    // MBA-1386: `test_g1_fallback_note_absent_from_structured_outputs` (formerly here)
    // guarded the table-only gating of the retired `g1_fallback_note` machinery across
    // trajectory/lead/monte-carlo --wez's JSON/CSV/table branches. That machinery no
    // longer exists (every family has a real table, so there is nothing left to gate),
    // so the test is deleted rather than adapted — there is no fallback note in any
    // output mode to assert absent.

    /// Serialize a minimal single-cell BC5D table into the v2 `.bin` byte layout so the
    /// coercion-warning tests below can exercise `loadBc5dTable` without an external file.
    /// Mirrors `bc_table_5d.rs`'s own (private-to-its-module) `serialize_test_table` test
    /// helper — duplicated here rather than shared since that one lives inside a `mod tests`
    /// this file cannot reach.
    fn synthetic_bc5d_bytes(correction: f32) -> Vec<u8> {
        synthetic_bc5d_bytes_for_caliber(correction, 0.308)
    }

    /// Same fixture with a chosen HEADER caliber, for the caliber-identity guard test.
    fn synthetic_bc5d_bytes_for_caliber(correction: f32, caliber: f32) -> Vec<u8> {
        let weight_bins = [168.0f32];
        let bc_bins = [0.4f32];
        let muzzle_vel_bins = [2500.0f32];
        let current_vel_bins = [2000.0f32];
        let data = [correction];

        let mut out = Vec::new();
        out.extend_from_slice(b"BC5D");
        out.extend_from_slice(&2u32.to_le_bytes()); // version
        out.extend_from_slice(&caliber.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes()); // flags
        out.extend_from_slice(&0u32.to_le_bytes()); // padding
        out.extend_from_slice(&(weight_bins.len() as u32).to_le_bytes());
        out.extend_from_slice(&(bc_bins.len() as u32).to_le_bytes());
        out.extend_from_slice(&(muzzle_vel_bins.len() as u32).to_le_bytes());
        out.extend_from_slice(&(current_vel_bins.len() as u32).to_le_bytes());
        out.extend_from_slice(&1u32.to_le_bytes()); // num_drag_types
        out.extend_from_slice(&0u64.to_le_bytes()); // timestamp

        let mut checksum_data = Vec::new();
        for v in weight_bins
            .iter()
            .chain(&bc_bins)
            .chain(&muzzle_vel_bins)
            .chain(&current_vel_bins)
            .chain(&data)
        {
            checksum_data.extend_from_slice(&v.to_le_bytes());
        }
        out.extend_from_slice(&crate::bc_table_5d::crc32_ieee(&checksum_data).to_le_bytes());

        let mut api = [0u8; 16];
        api[..4].copy_from_slice(b"test");
        out.extend_from_slice(&api);
        out.extend_from_slice(&[0u8; 12]); // reserved

        for v in weight_bins
            .iter()
            .chain(&bc_bins)
            .chain(&muzzle_vel_bins)
            .chain(&current_vel_bins)
            .chain(&data)
        {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }

    /// `loadBc5dTable` takes raw BYTES, so nothing before the solve ties the loaded table
    /// to the shot: a `.224` table applied to a `.308` bullet still clamped to its edge
    /// bins and silently biased every row. It must be refused, naming both calibers — and
    /// the same bytes must still be accepted for the caliber they actually describe.
    #[wasm_bindgen_test]
    fn bc5d_table_for_another_caliber_is_refused() {
        let wasm = WasmBallistics::new();
        wasm.load_bc5d_table(&synthetic_bc5d_bytes_for_caliber(0.9, 0.224))
            .unwrap();
        let error = wasm
            .run_command(
                "trajectory -v 2500 -b 0.4 -m 168 -d 0.308 --drag-model g1 --use-bc-segments \
                 --max-range 300",
            )
            .expect_err("a .224 table must not correct a .308 shot");
        let message = error.as_string().unwrap_or_default();
        assert!(
            message.contains("table is for 0.224, shot is 0.308"),
            "{message}"
        );

        // The same table is fine for a .224 shot.
        assert!(wasm
            .run_command(
                "trajectory -v 2500 -b 0.4 -m 55 -d 0.224 --drag-model g1 --use-bc-segments \
                 --max-range 300",
            )
            .is_ok());
    }

    /// 0.28.1 sweep: the BC5D G1/G7-coercion warning (MBA-1386, bcdd213) was only carried
    /// by the `Ok` arm of `match solver.solve()` in `handle_trajectory_command`; a solve
    /// that succeeds must show it in the table (and never in JSON/CSV).
    #[wasm_bindgen_test]
    fn bc5d_coercion_warning_survives_a_successful_solve() {
        let wasm = WasmBallistics::new();
        wasm.load_bc5d_table(&synthetic_bc5d_bytes(0.9)).unwrap();
        let table = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g5 --use-bc-segments \
                 --max-range 300",
            )
            .unwrap();
        assert!(
            table.contains("BC5D correction tables support G1/G7 only"),
            "{table}"
        );
        assert!(table.contains("treating drag model 'G5' as G1"), "{table}");

        let json = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g5 --use-bc-segments \
                 --max-range 300 -o json",
            )
            .unwrap();
        assert!(!json.contains("BC5D correction tables"), "{json}");
    }

    /// The same warning must survive the `Err` arm too: a solve that fails (here, an
    /// invalid `--bc` rejected by `validate_for_solve`) still computed the coercion warning
    /// up front, but the `Err` arm was dropping it on the floor instead of carrying it like
    /// the `Ok` arm does. Table-only, same as every warning in this formatter.
    ///
    /// The failed solve is THROWN (it was returned as `Ok` text, a success to a caller and
    /// no JSON under `-o json`), and the thrown message carries the warning exactly as the
    /// returned text did, then the solver's message with no `Error: ` of its own (0.53.0:
    /// every refusal is thrown as the message alone).
    #[wasm_bindgen_test]
    fn bc5d_coercion_warning_survives_a_failed_solve() {
        let wasm = WasmBallistics::new();
        wasm.load_bc5d_table(&synthetic_bc5d_bytes(0.9)).unwrap();
        let table = wasm
            .run_command(
                "trajectory -v 2700 -b -1 -m 168 -d 0.308 --drag-model g5 --use-bc-segments \
                 --max-range 300",
            )
            .unwrap_err()
            .as_string()
            .unwrap_or_default();
        assert!(
            table.starts_with("warning: BC5D correction tables support G1/G7 only"),
            "{table}"
        );
        assert!(
            table
                .trim_end()
                .ends_with("\n\nbc_value must be finite and greater than zero")
                && !table.contains("Error"),
            "{table}"
        );

        let json = wasm
            .run_command(
                "trajectory -v 2700 -b -1 -m 168 -d 0.308 --drag-model g5 --use-bc-segments \
                 --max-range 300 -o json",
            )
            .unwrap_err()
            .as_string()
            .unwrap_or_default();
        assert_eq!(json, "bc_value must be finite and greater than zero");
    }

    // -----------------------------------------------------------------------------
    // MBA-1411: `--dsf-point <MACH:DSF>` on `trajectory` — per-call parity with the
    // native CLI's saved-profile-carried DSF (drop-scale-factor) table (MBA-1357). WASM
    // has no profile storage, so the table is a repeatable per-call argument instead
    // (mirrors the MBA-1343 per-call pattern). Parsing/format errors are this command's
    // own; bounds/cap validation (0 < mach < 1.2, 0.5 < dsf < 2.0, <= 6 points) is NOT
    // reimplemented — `DsfTable::from_points`'s error text IS the user-facing error,
    // identical to native.
    // -----------------------------------------------------------------------------

    /// A malformed `MACH:DSF` token (wrong field count) is rejected with a message naming
    /// the bad token, before any solve.
    #[wasm_bindgen_test]
    fn dsf_point_bad_token_errors() {
        let err = WasmBallistics::new()
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --dsf-point abc")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("--dsf-point expects MACH:DSF") && msg.contains("'abc'"),
            "{msg}"
        );
    }

    /// A non-numeric MACH or DSF field is rejected naming which field and the offending
    /// token, before any solve.
    #[wasm_bindgen_test]
    fn dsf_point_non_numeric_fields_error() {
        let wasm = WasmBallistics::new();
        let err = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --dsf-point x:1.0")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("--dsf-point: invalid MACH in 'x:1.0'"),
            "{msg}"
        );

        let err = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --dsf-point 0.5:x")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(msg.contains("--dsf-point: invalid DSF in '0.5:x'"), "{msg}");
    }

    /// A Mach at/above the DSF ceiling (1.2 — MV-truing territory, not DSF's) surfaces
    /// `DsfTable::from_points`'s own error text verbatim, not a WASM-specific rewording.
    #[wasm_bindgen_test]
    fn dsf_point_out_of_range_mach_uses_engine_error_text() {
        let err = WasmBallistics::new()
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --dsf-point 1.5:1.1")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("DSF point Mach 1.5 is out of range") && msg.contains("0 < mach < 1.2"),
            "{msg}"
        );
    }

    /// A DSF ratio outside `(0.5, 2.0)` likewise surfaces the engine's own error text.
    #[wasm_bindgen_test]
    fn dsf_point_out_of_range_dsf_uses_engine_error_text() {
        let err = WasmBallistics::new()
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --dsf-point 0.5:3.0")
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("DSF value 3 is out of range") && msg.contains("0.5 < dsf < 2"),
            "{msg}"
        );
    }

    /// More than 6 distinct `--dsf-point` occurrences hits `DsfTable::from_points`'s cap,
    /// naming the 6-point limit — the WASM parser does not reimplement this check.
    #[wasm_bindgen_test]
    fn dsf_point_more_than_six_uses_engine_cap_error() {
        let err = WasmBallistics::new()
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
                 --dsf-point 0.1:1.0 --dsf-point 0.2:1.0 --dsf-point 0.3:1.0 \
                 --dsf-point 0.4:1.0 --dsf-point 0.5:1.0 --dsf-point 0.6:1.0 \
                 --dsf-point 0.7:1.0",
            )
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert!(
            msg.contains("DSF table supports at most 6 points") && msg.contains("got 7"),
            "{msg}"
        );
    }

    /// Drop-only invariant through the WASM command path (mirrors
    /// `tests/dsf_workflow.rs`'s end-to-end beat): an active DSF table changes drop and
    /// nothing else — velocity/energy/time/range/drift stay byte-identical, and the point
    /// objects' key sets are unchanged (no new field, matching the native purity rule).
    /// `--max-range 1500 --ignore-ground-impact` gets a .308/168gr/2700fps/0.475 G1 shot
    /// well down into the transonic/subsonic band (crosses Mach 1.2 around 860 yd, Mach
    /// 1.0 around 1090 yd — verified against the native CLI's own JSON at the same inputs)
    /// so the DSF point at Mach 0.9 has real points to correct.
    #[wasm_bindgen_test]
    fn dsf_point_applies_drop_only_correction() {
        let wasm = WasmBallistics::new();
        let base_cmd = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1500 \
             --ignore-ground-impact -o json";
        let dsf_cmd = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1500 \
             --ignore-ground-impact --dsf-point 0.9:1.3 -o json";

        let baseline = wasm.run_command(base_cmd).unwrap();
        let corrected = wasm.run_command(dsf_cmd).unwrap();
        assert_ne!(
            baseline, corrected,
            "an active DSF table must change trajectory JSON output"
        );

        let base_json: serde_json::Value = serde_json::from_str(&baseline).unwrap();
        let corr_json: serde_json::Value = serde_json::from_str(&corrected).unwrap();

        // Drop-only: the summary block (max_range/max_height/time_of_flight/impact
        // velocity) never reaches DSF at all.
        assert_eq!(
            base_json["summary"], corr_json["summary"],
            "summary must stay identical"
        );
        assert_eq!(
            base_json["legend"], corr_json["legend"],
            "legend must stay identical"
        );

        let base_points = base_json["trajectory"].as_array().unwrap();
        let corr_points = corr_json["trajectory"].as_array().unwrap();
        assert!(!base_points.is_empty(), "expected a non-empty trajectory");
        assert_eq!(base_points.len(), corr_points.len());
        let mut any_drop_changed = false;
        for (bp, cp) in base_points.iter().zip(corr_points.iter()) {
            assert_eq!(
                bp["range_yards"], cp["range_yards"],
                "range must stay identical"
            );
            assert_eq!(
                bp["drift_inches"], cp["drift_inches"],
                "drift must stay identical"
            );
            assert_eq!(
                bp["velocity_fps"], cp["velocity_fps"],
                "velocity must stay identical"
            );
            assert_eq!(
                bp["energy_ftlb"], cp["energy_ftlb"],
                "energy must stay identical"
            );
            assert_eq!(
                bp["time_seconds"], cp["time_seconds"],
                "time must stay identical"
            );
            // No new field: DSF is a pure value correction, not an additive one.
            let bp_keys: std::collections::BTreeSet<_> = bp.as_object().unwrap().keys().collect();
            let cp_keys: std::collections::BTreeSet<_> = cp.as_object().unwrap().keys().collect();
            assert_eq!(bp_keys, cp_keys, "point key set must stay identical");

            let bd = bp["drop_inches"].as_f64().unwrap();
            let cd = cp["drop_inches"].as_f64().unwrap();
            if (bd - cd).abs() > 1e-9 {
                any_drop_changed = true;
            }
        }
        assert!(
            any_drop_changed,
            "at least one point's drop must change under an active DSF table"
        );
    }

    /// The "DSF table active (...)" note appears in table output only, with the same
    /// wording native main.rs prints for a saved profile's table — and never leaks into
    /// JSON, which also keeps an unchanged key set (additive-field purity, same rule the
    /// cd_scale/bc5d warnings above already follow).
    #[wasm_bindgen_test]
    fn dsf_point_note_is_table_output_only() {
        let wasm = WasmBallistics::new();
        let table = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1500 \
                 --ignore-ground-impact --dsf-point 0.9:1.3",
            )
            .unwrap();
        assert!(
            table.contains("DSF table active (1 points, Mach 0.90-0.90)"),
            "{table}"
        );

        let json_without = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1500 \
                 --ignore-ground-impact -o json",
            )
            .unwrap();
        let json_with = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1500 \
                 --ignore-ground-impact --dsf-point 0.9:1.3 -o json",
            )
            .unwrap();
        assert!(
            !json_with.contains("DSF table active"),
            "note text must never leak into JSON: {json_with}"
        );

        // Unchanged top-level key set between the two JSON payloads (only values differ).
        let without_json: serde_json::Value = serde_json::from_str(&json_without).unwrap();
        let with_json: serde_json::Value = serde_json::from_str(&json_with).unwrap();
        let without_keys: std::collections::BTreeSet<_> =
            without_json.as_object().unwrap().keys().collect();
        let with_keys: std::collections::BTreeSet<_> =
            with_json.as_object().unwrap().keys().collect();
        assert_eq!(
            without_keys, with_keys,
            "top-level JSON key set must stay identical"
        );
    }

    // -----------------------------------------------------------------------------
    // MBA-1411 (carried from the MBA-1356 review, "WASM lead untrued-curve gap"):
    // `lead` already applies a loaded custom drag table unconditionally, but never wired
    // up `--cd-scale` alongside it, unlike trajectory/zero/monte-carlo — a table trued
    // via `--cd-scale` on those commands would silently revert to its untrued curve on
    // `lead`. This section pins the fix: same pairing requirement, same shift, same
    // table-only warning as the existing cd_scale tests above.
    // -----------------------------------------------------------------------------

    /// Without a loaded drag table, `lead --cd-scale` is rejected before any solve —
    /// same pairing requirement, same error text as trajectory/zero/monte-carlo.
    #[wasm_bindgen_test]
    fn lead_cd_scale_without_a_loaded_drag_table_errors() {
        let err = WasmBallistics::new()
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 --cd-scale 1.1",
            )
            .unwrap_err();
        let msg = err.as_string().unwrap_or_default();
        assert_eq!(msg, "--cd-scale requires --drag-table");
    }

    /// With a table loaded, `--cd-scale` is accepted and actually shifts `lead`'s output
    /// (more drag changes time of flight, which changes the lead) — the plumb-through
    /// smoke, mirroring `cd_scale_accepted_with_a_loaded_table_and_shifts_trajectory_output`.
    #[wasm_bindgen_test]
    fn lead_cd_scale_accepted_with_a_loaded_table_and_shifts_output() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();

        let neutral = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 --cd-scale 1.0 \
                 -o json",
            )
            .unwrap();
        let scaled = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 --cd-scale 1.1 \
                 -o json",
            )
            .unwrap();
        assert_ne!(
            neutral, scaled,
            "--cd-scale 1.1 must change lead output relative to the neutral 1.0"
        );

        let omitted = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 -o json",
            )
            .unwrap();
        assert_eq!(
            omitted, neutral,
            "omitting --cd-scale must be byte-identical to an explicit --cd-scale 1.0"
        );
    }

    /// A `--cd-scale` far outside the typical truing range warns once, table-only — the
    /// warning must never contaminate `lead`'s JSON output.
    #[wasm_bindgen_test]
    fn lead_cd_scale_out_of_range_warns_table_only() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();

        let table_output = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 --cd-scale 3.0",
            )
            .unwrap();
        assert!(
            table_output
                .contains("--cd-scale 3 is far outside the typical truing range (0.90-1.10)"),
            "{table_output}"
        );

        let json_output = wasm
            .run_command(
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 10 --range 300 --cd-scale 3.0 \
                 -o json",
            )
            .unwrap();
        assert!(
            !json_output.contains("far outside the typical truing range"),
            "the range warning must never contaminate JSON output: {json_output}"
        );
    }

    // ---- MBA-1397: --pressure-type <absolute|qnh> / --zero-pressure-type ------------------

    /// A scalar from the trajectory JSON's `summary` envelope.
    ///
    /// The browser terminal's own unit-suffixed scalars live in `summary`, not at the top
    /// level; the top-level `max_range`, `max_height`, ... beside it are native's keys
    /// (MBA-1575), with different names and, for `max_height`, a different unit. Panicking
    /// with the key and the available keys turns "unwrap on None" into a sentence, which
    /// is the difference between a five-minute fix and the state MBA-1535 found these in.
    fn summary_f64(v: &serde_json::Value, key: &str) -> f64 {
        let summary = v.get("summary").unwrap_or_else(|| {
            panic!(
                "trajectory JSON has no `summary`; top-level keys: {:?}",
                v.as_object().map(|o| o.keys().collect::<Vec<_>>())
            )
        });
        summary
            .get(key)
            .and_then(|x| x.as_f64())
            .unwrap_or_else(|| {
                panic!(
                    "`summary.{key}` is missing or not a number; summary keys: {:?}",
                    summary.as_object().map(|o| o.keys().collect::<Vec<_>>())
                )
            })
    }

    /// The browser terminal's trajectory JSON answers the NATIVE key names too,
    /// with the native meaning (MBA-1575).
    ///
    /// Not a cosmetic check. Before this, native answered `max_height` 1.6666666667
    /// for arguments where this surface answered `max_height_inches` 60.0000324 --
    /// yards against inches, a factor of 36, with nothing on the wire to say which
    /// you were holding. `impact_energy` was missing here entirely. The numbers
    /// below are the native binary's own output for the same command line.
    #[wasm_bindgen_test]
    fn the_trajectory_json_answers_the_native_key_names_too() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command(
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --units imperial \
                 --max-range 500 --ignore-ground-impact -o json",
            )
            .unwrap();
        let v: serde_json::Value = serde_json::from_str(&out).unwrap();

        assert_eq!(v["units"].as_str(), Some("imperial"));

        // Height in the RANGE unit, exactly as native converts it -- 1.667 yd, not
        // the 60.0 in that `summary.max_height_inches` reports. Both are in the
        // document; only one of them matches native's `max_height`.
        let height = v["max_height"].as_f64().expect("max_height is a number");
        assert!(
            (height - 1.6666666666666667).abs() < 1e-6,
            "max_height must be yards like native's, got {height}"
        );
        let inches = v["summary"]["max_height_inches"]
            .as_f64()
            .expect("the summary envelope is untouched");
        assert!(
            (inches / height - 36.0).abs() < 1e-3,
            "the two spellings must differ by exactly the yard, got {inches} vs {height}"
        );

        let velocity = v["impact_velocity"].as_f64().expect("impact_velocity");
        assert!((velocity - 1828.39).abs() < 0.1, "got {velocity}");

        // Absent from this surface until MBA-1575; native has always carried it.
        let energy = v["impact_energy"]
            .as_f64()
            .expect("impact_energy is present");
        assert!((energy - 1246.85).abs() < 0.5, "got {energy}");

        assert!((v["max_range"].as_f64().unwrap() - 500.0).abs() < 0.01);
        assert!((v["time_of_flight"].as_f64().unwrap() - 0.6757329).abs() < 1e-5);
    }

    /// The metric half of MBA-1575. Native's metric converters are the identity, so the
    /// flat keys are the solve's own numbers: the same f64s `summary` reports for range,
    /// time of flight and velocity, under native's names, with `max_height` in meters
    /// beside `summary.max_height_cm` and `impact_energy` in joules. Checked against the
    /// summary and the bullet's mass rather than against pinned solver output, so a physics
    /// change does not break it but a converter or unit mix-up does.
    #[wasm_bindgen_test]
    fn the_metric_trajectory_json_answers_the_native_key_names_in_si() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command(
                "trajectory -v 823 -b 0.475 -m 10.9 -d 7.82 --units metric \
                 --max-range 500 -o json",
            )
            .unwrap();
        let v: serde_json::Value = serde_json::from_str(&out).unwrap();
        let flat = |key: &str| {
            v[key].as_f64().unwrap_or_else(|| {
                panic!(
                    "`{key}` is missing or not a number; top-level keys: {:?}",
                    v.as_object().map(|o| o.keys().collect::<Vec<_>>())
                )
            })
        };

        assert_eq!(v["units"].as_str(), Some("metric"));
        assert_eq!(flat("max_range"), summary_f64(&v, "max_range_meters"));
        assert_eq!(
            flat("time_of_flight"),
            summary_f64(&v, "time_of_flight_seconds")
        );
        assert_eq!(
            flat("impact_velocity"),
            summary_f64(&v, "impact_velocity_mps")
        );

        // Meters, in the range unit as native reports it, not the summary's centimeters.
        let height = flat("max_height");
        let height_cm = summary_f64(&v, "max_height_cm");
        assert!(
            (height * 100.0 - height_cm).abs() < 1e-9,
            "max_height must be meters like native's, got {height} beside {height_cm} cm"
        );

        // Joules for the 10.9 g bullet at the impact velocity.
        let velocity = flat("impact_velocity");
        let expected_joules = 0.5 * 0.0109 * velocity * velocity;
        let energy = flat("impact_energy");
        assert!(
            (energy - expected_joules).abs() < 1e-9 * expected_joules,
            "impact_energy must be joules, got {energy}, expected {expected_joules}"
        );
    }

    const QNH_TRAJECTORY_BASE: &str = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
         --units metric --max-range 300 --ignore-ground-impact --altitude 1500 \
         --pressure 1030.0 -o json";

    #[wasm_bindgen_test]
    fn trajectory_omitted_pressure_type_is_identical_to_explicit_absolute() {
        let wasm = WasmBallistics::new();
        let omitted = wasm.run_command(QNH_TRAJECTORY_BASE).unwrap();
        let explicit = wasm
            .run_command(&format!("{QNH_TRAJECTORY_BASE} --pressure-type absolute"))
            .unwrap();
        assert_eq!(
            omitted, explicit,
            "omitted --pressure-type must be byte-identical to --pressure-type absolute"
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_qnh_mode_yields_a_higher_impact_velocity_than_absolute() {
        let wasm = WasmBallistics::new();
        let absolute_out = wasm.run_command(QNH_TRAJECTORY_BASE).unwrap();
        let qnh_out = wasm
            .run_command(&format!("{QNH_TRAJECTORY_BASE} --pressure-type qnh"))
            .unwrap();
        let absolute: serde_json::Value = serde_json::from_str(&absolute_out).unwrap();
        let qnh: serde_json::Value = serde_json::from_str(&qnh_out).unwrap();
        // MBA-1535: the browser terminal's trajectory JSON is {legend, summary, trajectory};
        // the scalars live under `summary`. Read through a helper that SAYS SO on a miss,
        // because `["impact_velocity"].as_f64().unwrap()` on the wrong level is an
        // unwrap-on-None whose panic names neither the key nor the shape.
        // `_mps`, because both commands are `--units metric` and the browser terminal puts
        // the unit in the key name (see the note on `WasmBallistics`). An unsuffixed
        // `impact_velocity` exists only in the imperial answer.
        let v_absolute = summary_f64(&absolute, "impact_velocity_mps");
        let v_qnh = summary_f64(&qnh, "impact_velocity_mps");
        assert!(
            v_qnh > v_absolute + 10.0,
            "QNH-reduced (lower) pressure must retain velocity better than treating the same \
             reading as absolute station pressure: absolute={v_absolute} qnh={v_qnh}"
        );
    }

    #[wasm_bindgen_test]
    fn zero_omitted_pressure_type_is_identical_to_explicit_absolute() {
        let wasm = WasmBallistics::new();
        // NO `-o json`, deliberately. The browser terminal's `zero` has no --output flag
        // at all (the native CLI does), so this asked for something that has never
        // existed here and died on "Unknown flag: -o" before testing anything. The
        // invariant is that omitting --pressure-type equals asking for `absolute`, and
        // the table output carries that just as well as JSON would. The native/browser
        // gap is real but separate; it is recorded on its own ticket rather than
        // smuggled in as a test expectation.
        let base = "zero -v 2700 -b 0.475 -m 168 -d 0.308 --units metric \
             --target-distance 300 --altitude 1500 --pressure 1030.0";
        let omitted = wasm.run_command(base).unwrap();
        let explicit = wasm
            .run_command(&format!("{base} --pressure-type absolute"))
            .unwrap();
        assert_eq!(
            omitted, explicit,
            "omitted --pressure-type must be byte-identical to --pressure-type absolute on zero"
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_auto_zero_omitted_zero_pressure_type_is_identical_to_explicit_absolute() {
        let wasm = WasmBallistics::new();
        let base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --units metric \
             --max-range 300 --ignore-ground-impact --altitude 1500 --pressure 1013.25 \
             --auto-zero 300 --zero-pressure 1030.0 -o json";
        let omitted = wasm.run_command(base).unwrap();
        let explicit = wasm
            .run_command(&format!("{base} --zero-pressure-type absolute"))
            .unwrap();
        assert_eq!(
            omitted, explicit,
            "omitted --zero-pressure-type must be byte-identical to --zero-pressure-type absolute"
        );
    }

    // ---- MBA-1366: --density-altitude -----------------------------------------------------

    const DA_TRAJECTORY_BASE: &str = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 \
         --units metric --max-range 500 --ignore-ground-impact -o json";

    #[wasm_bindgen_test]
    fn trajectory_without_density_altitude_is_unaffected_by_the_new_flag_existing() {
        // The mere existence of --density-altitude parsing must not change output for a run
        // that never references it -- omitting it twice must be byte-identical.
        let wasm = WasmBallistics::new();
        let a = wasm.run_command(DA_TRAJECTORY_BASE).unwrap();
        let b = wasm.run_command(DA_TRAJECTORY_BASE).unwrap();
        assert_eq!(a, b);
    }

    #[wasm_bindgen_test]
    fn trajectory_density_altitude_yields_lower_impact_velocity_than_sea_level() {
        let wasm = WasmBallistics::new();
        let sea_level = wasm.run_command(DA_TRAJECTORY_BASE).unwrap();
        let with_da = wasm
            .run_command(&format!("{DA_TRAJECTORY_BASE} --density-altitude 2000"))
            .unwrap();
        let sea_level: serde_json::Value = serde_json::from_str(&sea_level).unwrap();
        let with_da: serde_json::Value = serde_json::from_str(&with_da).unwrap();
        let v_sea = summary_f64(&sea_level, "impact_velocity_mps");
        let v_da = summary_f64(&with_da, "impact_velocity_mps");
        // Thinner air at altitude -> less drag -> higher retained velocity.
        assert!(
            v_da > v_sea,
            "density altitude must thin the air relative to sea level: sea={v_sea} da={v_da}"
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_density_altitude_supersedes_altitude_and_pressure() {
        let wasm = WasmBallistics::new();
        let da_only = wasm
            .run_command(&format!("{DA_TRAJECTORY_BASE} --density-altitude 2000"))
            .unwrap();
        let da_with_overrides = wasm
            .run_command(&format!(
                "{DA_TRAJECTORY_BASE} --density-altitude 2000 --altitude 50 --pressure 1013.25"
            ))
            .unwrap();
        assert_eq!(
            da_only, da_with_overrides,
            "--density-altitude must supersede --altitude/--pressure entirely"
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_density_altitude_supersedes_pressure_type_and_notes_it_table_only() {
        let wasm = WasmBallistics::new();
        let table_base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --units metric \
             --max-range 500 --ignore-ground-impact --density-altitude 2000 --pressure 1030.0 \
             --pressure-type qnh";
        let out = wasm.run_command(table_base).unwrap();
        assert!(
            out.contains("--density-altitude supersedes --pressure/--pressure-type"),
            "table output must carry the supersede note (WASM has no visible stderr): {out}"
        );

        // JSON output must stay pure machine output -- no note text.
        let json_out = wasm.run_command(&format!("{table_base} -o json")).unwrap();
        assert!(
            !json_out.contains("supersedes"),
            "JSON output must never be contaminated with the human-readable note: {json_out}"
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_explicit_temperature_overrides_isa_default_under_density_altitude() {
        let wasm = WasmBallistics::new();
        let default_temp = wasm
            .run_command(&format!("{DA_TRAJECTORY_BASE} --density-altitude 3000"))
            .unwrap();
        let explicit_temp = wasm
            .run_command(&format!(
                "{DA_TRAJECTORY_BASE} --density-altitude 3000 --temperature 35"
            ))
            .unwrap();
        assert_ne!(
            default_temp, explicit_temp,
            "an explicit --temperature must change the resolved atmosphere under \
             --density-altitude"
        );
    }

    // -----------------------------------------------------------------------------
    // MBA-1377: `--chrono-distance` (correct a downrange chronograph reading back to
    // muzzle velocity). Native parity with `tests/chrono_distance_correction.rs`: the
    // hand-computed solver math itself is covered natively
    // (`truing::chrono_correction_tests`, shared by both surfaces); this section
    // proves the WASM terminal's independent hand-rolled arg parser wires the flag
    // through identically -- same additive no-op guarantee, same unit conversion,
    // same error surfacing.
    // -----------------------------------------------------------------------------

    const CHRONO_DISTANCE_BASE: &str = "true-velocity --range 300 --measured-drop 1.8 -b 0.475 \
         --drag-model g7 -m 168 -d 0.308 --chrono-velocity 2680";

    #[wasm_bindgen_test]
    fn chrono_distance_absent_is_byte_identical_to_explicit_zero() {
        let wasm = WasmBallistics::new();
        let absent = wasm.run_command(CHRONO_DISTANCE_BASE).unwrap();
        let zero = wasm
            .run_command(&format!("{CHRONO_DISTANCE_BASE} --chrono-distance 0"))
            .unwrap();
        assert_eq!(
            absent, zero,
            "omitting --chrono-distance must be byte-identical to passing an explicit 0"
        );
    }

    #[wasm_bindgen_test]
    fn chrono_distance_nonzero_changes_the_displayed_adjustment() {
        let wasm = WasmBallistics::new();
        let baseline = wasm.run_command(CHRONO_DISTANCE_BASE).unwrap();
        let corrected = wasm
            .run_command(&format!("{CHRONO_DISTANCE_BASE} --chrono-distance 15"))
            .unwrap();
        assert_ne!(
            baseline, corrected,
            "a nonzero --chrono-distance must change the displayed comparison"
        );
    }

    #[wasm_bindgen_test]
    fn chrono_distance_requires_chrono_velocity() {
        let wasm = WasmBallistics::new();
        let err = wasm
            .run_command(
                "true-velocity --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308 \
                 --chrono-distance 15",
            )
            .unwrap_err();
        assert!(
            err.as_string()
                .unwrap_or_default()
                .contains("--chrono-distance requires --chrono-velocity"),
            "{err:?}"
        );
    }

    #[wasm_bindgen_test]
    fn chrono_distance_out_of_band_is_rejected() {
        let wasm = WasmBallistics::new();
        for bad in ["-5", "0.05", "1000"] {
            let err = wasm
                .run_command(&format!("{CHRONO_DISTANCE_BASE} --chrono-distance {bad}"))
                .unwrap_err();
            assert!(
                err.as_string().unwrap_or_default().contains("out of range"),
                "distance {bad}: {err:?}"
            );
        }
    }

    // --- one validator, one default, every command ---

    /// Every terminal command that takes a humidity, as `(base command, flag)`. 0.49.0
    /// range-checked only `true-velocity` and `true-wind`; every other command flew 150 % as
    /// 100 % (or passed it on unclamped), and `monte-carlo` had no `--humidity` at all.
    const HUMIDITY_COMMANDS: [(&str, &str); 8] = [
        ("trajectory -v 2700 -b 0.475 -m 168 -d 0.308", "--humidity"),
        (
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100",
            "--zero-humidity",
        ),
        (
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
            "--humidity",
        ),
        (
            "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400",
            "--humidity",
        ),
        (
            "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --seed 1",
            "--humidity",
        ),
        (
            "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 --offline",
            "--humidity",
        ),
        (
            "true-wind --miss 600:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 \
             -d 0.308",
            "--humidity",
        ),
        (
            "estimate-bc -v 2700 -m 168 -d 0.308 --data \"100,2.5;200,10.2;300,23.5\"",
            "--humidity",
        ),
    ];

    #[wasm_bindgen_test]
    fn every_humidity_flag_refuses_a_value_outside_zero_to_one_hundred() {
        let wasm = WasmBallistics::new();
        for (base, flag) in HUMIDITY_COMMANDS {
            // Beyond the 5-point sensor band (-5 and 100.0001 are readings, the next
            // test's).
            for bad in ["150", "-5.0000001", "105.0000001", "nan", "inf"] {
                let err = wasm
                    .run_command(&format!("{base} {flag} {bad}"))
                    .expect_err(&format!("`{base} {flag} {bad}` must be refused"));
                let message = err.as_string().unwrap_or_default();
                // The refusal states the band it enforces, NaN and infinities included.
                let band = "percent from 0 to 100 (a sensor reading from -5 to 105 is read as 0 \
                            or 100)";
                assert!(
                    message.contains(flag)
                        && (message.contains(&format!("relative humidity must be a {band}"))
                            || message
                                .contains(&format!("relative humidity must be a finite {band}"))),
                    "`{flag} {bad}`: the one validator's error: {message}"
                );
            }
            for good in ["0", "100"] {
                wasm.run_command(&format!("{base} {flag} {good}"))
                    .unwrap_or_else(|e| panic!("`{base} {flag} {good}` is valid: {e:?}"));
            }
        }
    }

    /// The sensor band (owner decision 2026-11-01): every humidity flag reads a sensor reading
    /// within 5 points of the range as the end it reads as, so each command's output is the end's,
    /// byte for byte (`monte-carlo`'s draws seeded).
    #[wasm_bindgen_test]
    fn every_humidity_flag_flies_a_sensor_reading_as_the_end_it_reads_as() {
        let wasm = WasmBallistics::new();
        for (base, flag) in HUMIDITY_COMMANDS {
            for (reading, end) in [
                ("100.0000001", "100"),
                ("101.7", "100"),
                ("105", "100"),
                ("-0", "0"),
                ("-2", "0"),
                ("-5", "0"),
            ] {
                let at = |value: &str| {
                    wasm.run_command(&format!("{base} {flag} {value}"))
                        .unwrap_or_else(|e| panic!("`{base} {flag} {value}` flies: {e:?}"))
                };
                assert_eq!(at(reading), at(end), "`{base} {flag} {reading}`");
            }
        }
    }

    /// Every command that takes a station temperature refuses air that cannot exist (212 °F,
    /// 29.92 inHg, 100 %: saturated air at the boiling point) with the solver's one rule, the
    /// way the native CLI does, and flies the same air at 50 %. `monte-carlo` has no
    /// `--temperature`, so it always flies 15 °C, where every humidity exists. The refusal
    /// is THROWN on every command (`trajectory` used to return it as an `Error...` line in place
    /// of the output, a success to a caller and no JSON under `-o json`), up front, naming the
    /// flag and the air: `--humidity = 100 at 212 °F and 29.92 inHg: no such air exists`, the
    /// zero day under its own `--zero-humidity`.
    #[wasm_bindgen_test]
    fn every_command_with_a_temperature_refuses_impossible_air() {
        let wasm = WasmBallistics::new();
        let commands = [
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308",
                "--temperature",
                "--humidity",
            ),
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100",
                "--zero-temperature",
                "--zero-humidity",
            ),
            (
                "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
                "--temperature",
                "--humidity",
            ),
            (
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400",
                "--temperature",
                "--humidity",
            ),
            (
                "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 --offline",
                "--temperature",
                "--humidity",
            ),
            (
                "true-wind --miss 600:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 \
                 -d 0.308",
                "--temperature",
                "--humidity",
            ),
            (
                "estimate-bc -v 2700 -m 168 -d 0.308 --data \"100,2.5;200,10.2;300,23.5\"",
                "--temperature",
                "--humidity",
            ),
        ];
        for (base, temperature, humidity) in commands {
            let message =
                match wasm.run_command(&format!("{base} {temperature} 212 {humidity} 100")) {
                    Err(err) => err.as_string().unwrap_or_default(),
                    Ok(text) => {
                        panic!("`{base}` at 212 F / 100 % must be refused by a throw:\n{text}")
                    }
                };
            assert!(
                message.starts_with(&format!(
                    "{humidity} = 100 at 212 °F and 29.92 inHg: no such air exists"
                )),
                "`{base}`: refused up front with StationAir's own reason: {message}"
            );
            let flown = wasm
                .run_command(&format!("{base} {temperature} 212 {humidity} 50"))
                .unwrap_or_else(|e| panic!("`{base}` at 212 F / 50 % exists: {e:?}"));
            assert!(
                !flown.trim_start().starts_with("Error"),
                "`{base}` at 212 F / 50 % exists, and flies: {flown}"
            );
        }
    }

    /// One air-temperature rule on every command, as on the native CLI: a station temperature is
    /// refused on its own only at or below absolute zero, in the flag's own words, and every
    /// other reading flies (482 °F, 250 °C, dry). `true-velocity` and `true-wind` used to refuse
    /// it as "out of range (expected ~-148..392 F)", while `trajectory`, `zero`, `lead` and
    /// `estimate-bc` flew it and refused -500 °F only in flight.
    #[wasm_bindgen_test]
    fn every_command_with_a_temperature_applies_the_one_temperature_rule() {
        let wasm = WasmBallistics::new();
        let commands = [
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308",
                "--temperature",
            ),
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100",
                "--zero-temperature",
            ),
            (
                "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
                "--temperature",
            ),
            (
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400",
                "--temperature",
            ),
            (
                "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 --offline",
                "--temperature",
            ),
            (
                "true-wind --miss 600:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 \
                 -d 0.308",
                "--temperature",
            ),
            (
                "estimate-bc -v 2700 -m 168 -d 0.308 --data \"100,2.5;200,10.2;300,23.5\"",
                "--temperature",
            ),
        ];
        for (base, temperature) in commands {
            let flown = wasm
                .run_command(&format!("{base} {temperature} 482 --humidity 0"))
                .unwrap_or_else(|e| panic!("`{base}` at 482 F dry flies: {e:?}"));
            assert!(
                !flown.trim_start().starts_with("Error"),
                "`{base}` at 482 F dry flies: {flown}"
            );
            let message = match wasm.run_command(&format!("{base} {temperature} -500")) {
                Err(err) => err.as_string().unwrap_or_default(),
                Ok(text) => panic!("`{base}` at -500 F must be refused by a throw:\n{text}"),
            };
            assert_eq!(
                message,
                format!("{temperature} -500 F is at or below absolute zero (-459.67 F)"),
                "`{base}`"
            );
        }
        // A lob from a 10 K station under 250 hPa reaches air below absolute zero: refused by a
        // throw naming the temperature by its flag, in the run's units, as the native CLI does,
        // never as a non-finite integration state. It used to read `temperature_c = -263.15` and
        // give the height in metres whatever --units said.
        for (command, refusal) in [
            (
                "trajectory --units metric -v 823 -b 1.05 -m 48.6 -d 12.7 --drag-model g1 \
                 --max-range 20000 --angle 40 --temperature -263.15 --pressure 250 --humidity 0",
                "--temperature = -263.15 °C: the air aloft would fall below absolute zero: from \
                 this temperature the standard lapse reaches 0 K at 1539 m above mean sea level, \
                 which this flight reaches (check the temperature and its unit)",
            ),
            (
                "trajectory -v 2700 -b 1.05 -m 750 -d 0.5 --drag-model g1 --max-range 21872 \
                 --angle 40 --temperature -441.67 --pressure 8 --humidity 0",
                "--temperature = -441.67 °F: the air aloft would fall below absolute zero: from \
                 this temperature the standard lapse reaches 0 K at 5049 ft above mean sea level, \
                 which this flight reaches (check the temperature and its unit)",
            ),
        ] {
            let message = match wasm.run_command(command) {
                Err(err) => err.as_string().unwrap_or_default(),
                Ok(text) => panic!("`{command}` must be refused by a throw:\n{text}"),
            };
            assert!(message.contains(refusal), "`{command}`:\n{message}");
            assert!(!message.contains("non-finite"), "`{command}`:\n{message}");
        }
    }

    /// A station above the troposphere because no pressure was given is the altitude's fault,
    /// as on the native CLI: the refusal says to check the altitude's unit, never the
    /// unit of a `--pressure` nobody typed. 65617 ft is 20 km, about 55 hPa of standard
    /// atmosphere, which saturated air at 104 °F exceeds. The zero day names each reading where
    /// it came from: its own flag when one was given, the shot day's when it is inherited.
    #[wasm_bindgen_test]
    fn every_command_blames_an_omitted_pressure_above_the_troposphere_on_the_altitude() {
        let wasm = WasmBallistics::new();
        let thrown = |command: &str| match wasm.run_command(command) {
            Err(err) => err.as_string().unwrap_or_default(),
            Ok(text) => panic!("`{command}` must be refused by a throw:\n{text}"),
        };
        for base in [
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308",
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
            "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400",
            "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 --offline",
            "true-wind --miss 600:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 \
             -d 0.308",
            "estimate-bc -v 2700 -m 168 -d 0.308 --data \"100,2.5;200,10.2;300,23.5\"",
        ] {
            let message = thrown(&format!(
                "{base} --altitude 65617 --temperature 104 --humidity 100"
            ));
            assert!(
                message.starts_with("--humidity = 100 at 104 °F and ")
                    && message.contains("no --pressure was given")
                    && message.contains("check the altitude's unit")
                    && !message.contains("check the pressure's unit"),
                "`{base}`: {message}"
            );
        }
        let base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100";
        let message = thrown(&format!(
            "{base} --zero-altitude 65617 --zero-temperature 104 --zero-humidity 100"
        ));
        assert!(
            message.starts_with("--zero-humidity = 100 at 104 °F and ")
                && message.contains("no --pressure was given")
                && message.contains("check the altitude's unit"),
            "{message}"
        );
        let message = thrown(&format!(
            "{base} --pressure 29.92 --pressure-type qnh --altitude 65617 --temperature 104 \
             --humidity 100"
        ));
        assert!(
            message.starts_with("--humidity = 100 at 104 °F and ")
                && message.contains("--pressure is a QNH")
                && message.contains("check the altitude's unit"),
            "{message}"
        );
        // A humidity the zero day inherits is named by the flag it came from.
        let message = thrown(&format!("{base} --zero-temperature 212 --humidity 100"));
        assert!(
            message.starts_with("--humidity = 100 at 212 °F and 29.92 inHg: no such air exists"),
            "{message}"
        );
    }

    #[wasm_bindgen_test]
    fn an_omitted_humidity_is_byte_for_byte_humidity_50() {
        let wasm = WasmBallistics::new();
        let deterministic = [
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 -o json",
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
            "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400 -o json",
            "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wez --target-size 6x6 \
             --wez-start 200 --wez-end 300 --wez-step 100 -o full",
        ];
        for base in deterministic {
            let omitted = wasm.run_command(base).unwrap();
            let typed = wasm.run_command(&format!("{base} --humidity 50")).unwrap();
            assert_eq!(omitted, typed, "{base}");
        }
    }

    /// One rule for each station pressure, altitude and density altitude, as on the native
    /// CLI, and every refusal names its flag.
    mod station_reading_rule {
        use super::*;

        /// The browser terminal's commands that take a station pressure, as the native CLI's: the
        /// command, its pressure flag, and the flags it needs to run.
        const PRESSURE_COMMANDS: [(&str, &str); 7] = [
            ("trajectory -v 2700 -b 0.475 -m 168 -d 0.308", "--pressure"),
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100",
                "--zero-pressure",
            ),
            (
                "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
                "--pressure",
            ),
            (
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 400",
                "--pressure",
            ),
            (
                "true-velocity --measured-drop 30 --range 500 -b 0.243 -m 175 -d 0.308 --offline",
                "--pressure",
            ),
            (
                "true-wind --miss 600:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 \
                 -d 0.308",
                "--pressure",
            ),
            (
                "estimate-bc -v 2700 -m 168 -d 0.308 --data \"100,2.5;200,10.2;300,23.5\"",
                "--pressure",
            ),
        ];

        /// One station-pressure rule on every command, as on the native CLI: a pressure is refused
        /// on its own only when it is not finite or at or below zero, in the flag's own words, and
        /// every other reading flies (5 and 40 inHg dry). `trajectory`, `zero`, `true-velocity` and
        /// `true-wind` used to refuse them as "out of range (expected ~8..33 inHg)", while `lead`,
        /// `estimate-bc` and `--zero-pressure` flew them.
        #[wasm_bindgen_test]
        fn every_command_with_a_pressure_applies_the_one_pressure_rule() {
            let wasm = WasmBallistics::new();
            for (base, pressure) in PRESSURE_COMMANDS {
                for good in ["5", "40"] {
                    let flown = wasm
                        .run_command(&format!("{base} {pressure} {good} --humidity 0"))
                        .unwrap_or_else(|e| panic!("`{base}` at {good} inHg dry flies: {e:?}"));
                    assert!(
                        !flown.trim_start().starts_with("Error"),
                        "`{base}` at {good} inHg dry flies: {flown}"
                    );
                }
                for (bad, refusal) in [
                    ("-1", format!("{pressure} -1 inHg is at or below zero")),
                    ("0", format!("{pressure} 0 inHg is at or below zero")),
                    ("NaN", format!("{pressure} NaN inHg is not a finite number")),
                ] {
                    let message = match wasm.run_command(&format!("{base} {pressure} {bad}")) {
                        Err(err) => err.as_string().unwrap_or_default(),
                        Ok(text) => {
                            panic!("`{base}` at {bad} inHg must be refused by a throw:\n{text}")
                        }
                    };
                    assert_eq!(message, refusal, "`{base}`");
                }
            }
        }

        /// A density altitude flies when the station it gives exists, on every command that takes
        /// one, and is refused naming its flag beyond that, in the run's units: the browser terminal
        /// passed one past the FAA rule's inverse to the solver, which failed as "atmosphere.pressure
        /// must be finite". -10000 ft flies, as it always did here.
        #[wasm_bindgen_test]
        fn every_density_altitude_flag_refuses_only_a_density_altitude_with_no_air() {
            let wasm = WasmBallistics::new();
            for (base, flag) in [
                (
                    "trajectory -v 2700 -b 0.475 -m 168 -d 0.308",
                    "--density-altitude",
                ),
                (
                    "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 100",
                    "--zero-density-altitude",
                ),
                (
                    "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 300",
                    "--density-altitude",
                ),
            ] {
                for good in ["-10000", "60000", "140000"] {
                    let flown = wasm
                        .run_command(&format!("{base} {flag} {good} --humidity 0"))
                        .unwrap_or_else(|e| panic!("`{base} {flag} {good}` flies: {e:?}"));
                    assert!(!flown.trim_start().starts_with("Error"), "{flown}");
                }
                let message = match wasm.run_command(&format!("{base} {flag} 200000")) {
                    Err(err) => err.as_string().unwrap_or_default(),
                    Ok(text) => {
                        panic!("`{base} {flag} 200000` must be refused by a throw:\n{text}")
                    }
                };
                assert!(
                    message.starts_with(&format!(
                        "{flag} = 200000 ft: no air has this density altitude"
                    )),
                    "`{base}`: {message}"
                );
            }
        }

        /// A refused altitude is named by its flag, in the run's units, on every command.
        #[wasm_bindgen_test]
        fn every_command_names_a_refused_altitude_by_its_flag() {
            let wasm = WasmBallistics::new();
            for (base, _) in PRESSURE_COMMANDS {
                let flag = if base.contains("--auto-zero") {
                    "--zero-altitude"
                } else {
                    "--altitude"
                };
                let message = match wasm.run_command(&format!("{base} {flag} NaN")) {
                    Err(err) => err.as_string().unwrap_or_default(),
                    Ok(text) => panic!("`{base} {flag} NaN` must be refused by a throw:\n{text}"),
                };
                assert_eq!(
                    message,
                    format!("{flag} NaN ft is not a finite number"),
                    "`{base}`"
                );
            }
        }

        /// The station flags of the command whose pressure flag is `pressure`: the zero day's own
        /// for `--zero-pressure`, the shot day's otherwise, as (pressure type, altitude,
        /// temperature, humidity, density altitude).
        fn station_flags(pressure: &str) -> [&'static str; 5] {
            if pressure == "--zero-pressure" {
                [
                    "--zero-pressure-type",
                    "--zero-altitude",
                    "--zero-temperature",
                    "--zero-humidity",
                    "--zero-density-altitude",
                ]
            } else {
                [
                    "--pressure-type",
                    "--altitude",
                    "--temperature",
                    "--humidity",
                    "--density-altitude",
                ]
            }
        }

        /// `command` thrown, as every refusal of the air is.
        fn thrown(wasm: &WasmBallistics, command: &str) -> String {
            match wasm.run_command(command) {
                Err(err) => err.as_string().unwrap_or_default(),
                Ok(text) => panic!("`{command}` must be refused by a throw:\n{text}"),
            }
        }

        /// A refused QNH is quoted as it was typed, with the station pressure it was reduced to,
        /// on every command that takes one, as on the native CLI: never the reduced station
        /// pressure as if it had been typed (`--pressure = 0.09 inHg` for a typed 0.15). The
        /// pressure is blamed when the QNH is no sea-level pressure, the altitude when it is one,
        /// and a QNH the altimeter-setting relation leaves no station pressure for is refused the
        /// same way, never as `--pressure = NaN inHg: must be finite`.
        #[wasm_bindgen_test]
        fn a_qnh_refusal_quotes_the_qnh_as_typed() {
            let wasm = WasmBallistics::new();
            for (base, pressure) in PRESSURE_COMMANDS {
                let [kind, altitude, temperature, humidity, _] = station_flags(pressure);
                let message = thrown(
                    &wasm,
                    &format!(
                        "{base} {pressure} 0.15 {kind} qnh {altitude} 4921 {temperature} 68 \
                         {humidity} 100"
                    ),
                );
                assert!(
                    message.contains(&format!(
                        "; {pressure} is a QNH of 0.15 inHg, and reduced to the station altitude \
                         of 4921 ft it is a station pressure of "
                    )) && message.ends_with(": check the pressure's unit")
                        && !message.contains(&format!("{pressure} = ")),
                    "`{base}`: {message}"
                );
                let message = thrown(
                    &wasm,
                    &format!(
                        "{base} {pressure} 29.92 {kind} qnh {altitude} 118110 {temperature} 68 \
                         {humidity} 100"
                    ),
                );
                assert!(
                    message.contains(&format!(
                        "; {pressure} is a QNH of 29.92 inHg, and reduced to the station altitude \
                         of 118110 ft it is a station pressure of "
                    )) && message.ends_with(": check the altitude's unit"),
                    "`{base}`: {message}"
                );
                let message = thrown(
                    &wasm,
                    &format!("{base} {pressure} 0.15 {kind} qnh {altitude} 65617 {humidity} 0"),
                );
                assert_eq!(
                    message,
                    format!(
                        "{pressure} is a QNH of 0.15 inHg, and reduced to the station altitude of \
                         65617 ft it leaves no station pressure: the altimeter-setting relation \
                         has none that high (check the pressure's unit)"
                    ),
                    "`{base}`"
                );
            }
        }

        /// Air that cannot exist, blamed on the temperature (outside -148 °F to 212 °F, where the
        /// humid-air formulas hold), names the temperature by its flag, or by the density
        /// altitude that gave it, as on the native CLI: the terminal named only the humidity.
        #[wasm_bindgen_test]
        fn impossible_air_blamed_on_the_temperature_names_where_it_came_from() {
            let wasm = WasmBallistics::new();
            let inherited = thrown(&wasm, "trajectory -u metric -v 823 -b 0.475 -m 10.9 -d 7.82 --density-altitude 44196 --humidity 0 --auto-zero 100 --zero-pressure 1e160");
            assert!(
                inherited.contains("--density-altitude gives a station temperature of "),
                "{inherited}"
            );
            assert!(inherited.contains("no such air exists"), "{inherited}");
            let inherited_pressure = thrown(&wasm, "trajectory -u metric -v 823 -b 0.475 -m 10.9 -d 7.82 --density-altitude 25000 --temperature 40 --humidity 0 --auto-zero 100 --zero-altitude 0 --zero-humidity 100");
            assert!(
                inherited_pressure.contains("--density-altitude gives a station pressure of "),
                "{inherited_pressure}"
            );
            assert!(
                !inherited_pressure.contains("--zero-altitude gives a station pressure"),
                "{inherited_pressure}"
            );
            for (base, pressure) in PRESSURE_COMMANDS {
                let [_, _, temperature, humidity, _] = station_flags(pressure);
                let message = thrown(&wasm, &format!("{base} {temperature} 214 {humidity} 100"));
                assert!(
                    message.contains("no such air exists")
                        && message.ends_with(&format!(
                            "; {temperature} = 214 °F is outside -148 °F to 212 °F, where the \
                             humid-air formulas hold: check the temperature and its unit"
                        )),
                    "`{base}`: {message}"
                );
            }
            for (base, pressure) in &PRESSURE_COMMANDS[..3] {
                let [_, _, _, _, density_altitude] = station_flags(pressure);
                let message = thrown(&wasm, &format!("{base} {density_altitude} 145000"));
                assert!(
                    message.contains("no such air exists")
                        && message.contains(&format!(
                            "; {density_altitude} gives a station temperature of "
                        ))
                        && message.ends_with(
                            ", outside -148 °F to 212 °F, where the humid-air formulas hold: \
                             check the density altitude's unit"
                        ),
                    "`{base}`: {message}"
                );
            }
        }

        #[wasm_bindgen_test]
        fn air_refused_in_flight_keeps_the_station_source() {
            let wasm = WasmBallistics::new();
            let load = "-v 823 -b 0.475 -m 10.9 -d 7.82 -u metric";
            for (command, source) in [
                ("trajectory --angle 40 --density-altitude 44196 --humidity 0 --max-range 20000", "--density-altitude"),
                ("zero --from-angle 40 --temperature -273.1435 --pressure 0.0187 --humidity 0", "--temperature"),
                ("zero --target-distance 600 --temperature -273.1435 --pressure 0.0187 --humidity 0", "--temperature"),
                ("trajectory --auto-zero 600 --zero-temperature -273.1435 --zero-pressure 0.0187 --zero-humidity 0", "--zero-temperature"),
                ("trajectory --auto-zero 600 --temperature -273.1435 --pressure 0.0187 --humidity 0", "--temperature"),
            ] {
                let message = thrown(&wasm, &format!("{command} {load}"));
                assert!(message.contains(source) && message.contains("air aloft would fall below absolute zero"), "{command}: {message}");
                if source == "--density-altitude" {
                    assert!(!message.contains("--temperature"), "{message}");
                }
            }
            for command in [
                "true-velocity --measured-drop 30 --range 900 -b 0.243 -m 175 -d 0.308 --offline --zero-distance 700",
                "true-wind --miss 900:12 --twist-rate 10 -v 2700 -b 0.243 --drag-model g7 -m 175 -d 0.308 --zero-distance 700",
                "estimate-bc -v 2700 -m 168 -d 0.308 --data \"800,2.5;900,10.2\" --zero-range 700",
            ] {
                let message = thrown(&wasm, &format!("{command} --temperature -459.6583 --pressure 0.000552211 --humidity 0"));
                assert!(message.contains("--temperature = -459.66 °F: the air aloft would fall below absolute zero"), "{command}: {message}");
                assert!(!message.contains("temperature_c ="), "{message}");
            }
        }

        /// An absurd reading is refused in a few characters, as on the native CLI: a reading,
        /// and every altitude its refusal quotes, beyond 10^7 in exponent form, never hundreds of
        /// digits, and a pressure that is not 0 never stated as 0.
        #[wasm_bindgen_test]
        fn absurd_readings_are_refused_in_a_few_characters() {
            let wasm = WasmBallistics::new();
            let base = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308";
            let large = format!("--pressure 1{} --humidity 0", "0".repeat(300));
            let tiny = format!("--pressure 0.{}1 --humidity 50", "0".repeat(299));
            let humidity = format!("--humidity 105.0000001{}", "0".repeat(300));
            let zero_humidity = format!("--auto-zero 100 --zero-humidity 150.{}", "0".repeat(300));
            for (flags, quotes) in [
                (large.as_str(), vec!["--pressure = 1e300 inHg"]),
                (tiny.as_str(), vec!["--pressure = 1e-300 inHg"]),
                (humidity.as_str(), vec!["--humidity = 105.0000001"]),
                (zero_humidity.as_str(), vec!["--zero-humidity = 150"]),
                (
                    "--pressure 1e160 --humidity 0",
                    vec![
                        "at 59 °F and 1e160 inHg",
                        "--pressure = 1e160 inHg is a pressure altitude of -",
                    ],
                ),
                (
                    "--pressure 1e-300 --humidity 50",
                    vec!["at 59 °F and 1e-300 inHg"],
                ),
                (
                    "--pressure -1e300",
                    vec!["--pressure -1e300 inHg is at or below zero"],
                ),
                (
                    "--temperature -1e300",
                    vec!["--temperature -1e300 F is at or below absolute zero (-459.67 F)"],
                ),
                (
                    "--density-altitude 1e300",
                    vec![
                        "--density-altitude = 1e300 ft: no air has this density altitude: at its \
                         pressure altitude by the FAA rule, 1e300 ft,",
                    ],
                ),
            ] {
                let message = match wasm.run_command(&format!("{base} {flags}")) {
                    Err(err) => err.as_string().unwrap_or_default(),
                    Ok(text) => panic!("`{flags}` must be refused by a throw:\n{text}"),
                };
                let longest = message
                    .split(|c: char| !c.is_ascii_digit())
                    .map(str::len)
                    .max()
                    .unwrap_or(0);
                assert!(longest <= 12, "`{flags}`: {message}");
                for quote in quotes {
                    assert!(message.contains(quote), "`{flags}`: `{quote}` in {message}");
                }
            }
        }
    }

    #[wasm_bindgen_test]
    fn monte_carlo_humidity_reaches_the_wez_sweep() {
        let wasm = WasmBallistics::new();
        let base = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --wez --target-size 6x6 \
                    --wez-start 200 --wez-end 300 --wez-step 100 -o full";
        let dry = wasm.run_command(&format!("{base} --humidity 0")).unwrap();
        let saturated = wasm.run_command(&format!("{base} --humidity 100")).unwrap();
        assert_ne!(dry, saturated, "--humidity never reached the WEZ sweep");
    }

    // -----------------------------------------------------------------------------
    // `come-ups`, `range-table`, `compare` and `stability`: the browser half of the parity
    // pins in tests/golden/browser_parity/cases.rs (tests/browser_terminal_parity.rs is the
    // native half). Both halves pass only when the two terminals print the same bytes.
    // -----------------------------------------------------------------------------

    mod browser_parity {
        include!("../tests/golden/browser_parity/cases.rs");
    }
    use browser_parity::{
        matches_golden, sample_value, ParityCase, CASE_CASES, DRAG_TABLE_CASE, DRAG_TABLE_CSV,
        FIT_CASES, PARITY_CASES, REFUSAL_CASES, SAMPLED_CASES, USAGE_CASES, VALUE_OPTIONS,
    };

    /// The browser half of `FIT_CASES`: the browser's `estimate-bc` fits the BCs the CLI does
    /// for the same command line (a metric drop in metres on both).
    #[wasm_bindgen_test]
    fn the_browser_fits_every_fit_case() {
        let wasm = WasmBallistics::new();
        for case in FIT_CASES {
            let out = wasm.run_command(case.command).expect(case.command);
            for (model, basis, bc) in case.fits {
                let label = format!("{model:<6} {basis}");
                let rest = &out[out
                    .find(&label)
                    .unwrap_or_else(|| panic!("{}: no {label:?} in {out}", case.command))
                    + label.len()..];
                let printed: f64 = rest
                    .split_whitespace()
                    .next()
                    .and_then(|t| t.parse().ok())
                    .unwrap_or_else(|| panic!("{}: no BC after {label:?}", case.command));
                assert_eq!(printed, *bc, "{} {model}: {out}", case.command);
            }
        }
    }

    /// What the browser terminal returns for a parity case: the native stdout for JSON and CSV
    /// (and `monte-carlo`'s `-o full` and `-o statistics`); for a table, the native stdout with
    /// the native stderr where the native terminal shows it.
    fn browser_expected(case: &ParityCase) -> String {
        let machine_output = ["-o json", "-o csv", "-o full", "-o statistics"]
            .iter()
            .any(|format| case.command.contains(format));
        if machine_output {
            case.stdout.to_string()
        } else if case.stderr_first {
            format!("{}{}", case.stderr, case.stdout)
        } else {
            format!("{}{}", case.stdout, case.stderr)
        }
    }

    /// Every parity case whose command line runs `command`, checked against its native golden,
    /// and how many of them were in each format.
    fn check_parity_cases(command: &str) -> (usize, usize, usize) {
        let wasm = WasmBallistics::new();
        let mut counts = (0, 0, 0);
        for case in PARITY_CASES
            .iter()
            .filter(|case| case.command.split_whitespace().any(|w| w == command))
        {
            let out = wasm
                .run_command(case.command)
                .unwrap_or_else(|e| panic!("{}: threw {:?}", case.name, e.as_string()));
            if let Err(parted) = matches_golden(case.command, &browser_expected(case), &out) {
                panic!("{}: {}: {parted}", case.name, case.command);
            }
            if case.command.contains("-o json") || case.command.contains("-o full") {
                counts.1 += 1;
            } else if case.command.contains("-o csv") || case.command.contains("-o statistics") {
                counts.2 += 1;
            } else {
                counts.0 += 1;
            }
        }
        counts
    }

    /// `monte-carlo`: the native bytes for the same flags and `--seed` in every format, its
    /// stderr notes above the summary (a shortfall, a sight height it cannot use, the flags a
    /// sweep ignores), with `--auto-zero` and `--target-distance`, a run too small for R90-R99
    /// (the `*` footnote), every wind flag, `--adaptive`, and the `--wez` sweep at a typed sight
    /// height, a typed `--drag-model g7` and an `--auto-zero`.
    #[wasm_bindgen_test]
    fn monte_carlo_prints_the_native_bytes() {
        let (table, json, statistics) = check_parity_cases("monte-carlo");
        assert!(
            table >= 11 && json >= 5 && statistics >= 1,
            "{table} {json} {statistics}"
        );
    }

    /// `--drag-table` reads a file, which the browser cannot: it is refused in one line that
    /// says how this terminal flies a drag table (`loadDragTable`), which a run here then flies.
    #[wasm_bindgen_test]
    fn monte_carlo_refuses_a_drag_table_file_and_flies_a_loaded_table() {
        let wasm = WasmBallistics::new();
        let line = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --seed 1";
        let thrown = wasm
            .run_command(&format!("{line} --drag-table deck.csv"))
            .unwrap_err()
            .as_string()
            .unwrap_or_default();
        assert_eq!(
            thrown,
            "--drag-table reads a drag table from a file, which the browser terminal cannot do: \
             load the table with loadDragTable instead, and every run flies it"
        );
        let unloaded = wasm.run_command(line).unwrap();
        wasm.load_drag_table(FLAT_CD_CSV.as_bytes()).unwrap();
        assert_ne!(wasm.run_command(line).unwrap(), unloaded);
    }

    /// The browser half of `DRAG_TABLE_CASE`: the table loaded, the CLI's stderr lines above the
    /// box in the CLI's order.
    #[wasm_bindgen_test]
    fn monte_carlo_flies_a_loaded_table_with_the_clis_notes() {
        let wasm = WasmBallistics::new();
        wasm.load_drag_table(DRAG_TABLE_CSV.as_bytes()).unwrap();
        assert_eq!(
            wasm.run_command(DRAG_TABLE_CASE.command).unwrap(),
            browser_expected(&DRAG_TABLE_CASE)
        );
    }

    /// As on the CLI, a flag only the other mode takes rides along unread when that mode's
    /// switch is given (`--min-samples` under `--wez`, `--target-size` under `--adaptive`), and
    /// is refused for want of its own switch when neither is.
    #[wasm_bindgen_test]
    fn monte_carlo_reads_only_the_given_modes_flags() {
        let wasm = WasmBallistics::new();
        let load = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308";
        let sweep = format!("{load} -n 20 --wez --target-size 18x30 --wez-start 200 --wez-end 200");
        assert_eq!(
            wasm.run_command(&format!("{sweep} --min-samples 5"))
                .unwrap(),
            wasm.run_command(&sweep).unwrap()
        );
        let adaptive = format!(
            "{load} --adaptive --seed 3 --min-samples 100 --max-samples 100 --mc-batch-size 100"
        );
        assert_eq!(
            wasm.run_command(&format!("{adaptive} --target-size 1x1 --wez-step 5"))
                .unwrap(),
            wasm.run_command(&adaptive).unwrap()
        );
        assert_eq!(
            wasm.run_command(&format!("{load} --target-size 1x1 --min-samples 4"))
                .unwrap_err()
                .as_string()
                .unwrap_or_default(),
            "the following required arguments were not provided:\n  --wez\n  --adaptive"
        );
    }

    /// On a level shot without `--auto-zero` or `--wez` a typed sight height cannot move the
    /// answer: the summary discloses it in the native note's words, on its own line above the
    /// box as the CLI's terminal shows its stderr, and an omitted one, a canted shot, a zeroed
    /// rifle and a sweep say nothing. `-o json` stays pure.
    #[wasm_bindgen_test]
    fn monte_carlo_discloses_a_sight_height_it_cannot_use() {
        let note = crate::terminal_commands::MONTE_CARLO_LEVEL_SIGHT_HEIGHT_NOTE;
        let wasm = WasmBallistics::new();
        let line = "monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 20 --seed 1";
        let omitted = wasm.run_command(line).unwrap();
        assert!(!omitted.contains(note), "{omitted}");
        let typed = wasm
            .run_command(&format!("{line} --sight-height 3"))
            .unwrap();
        assert_eq!(typed, format!("{note}\n{omitted}"));
        let json = wasm
            .run_command(&format!("{line} --sight-height 3 -o json"))
            .unwrap();
        assert!(json.starts_with('{'), "{json}");
        for used in [
            "--cant 2",
            "--auto-zero 300",
            "--wez --target-size 18x30 --wez-start 200 --wez-end 200",
        ] {
            let out = wasm
                .run_command(&format!("{line} --sight-height 3 {used}"))
                .unwrap();
            assert!(!out.contains(note), "{used}: {out}");
        }
    }

    #[wasm_bindgen_test]
    fn come_ups_prints_the_native_bytes() {
        let (table, json, csv) = check_parity_cases("come-ups");
        assert!(table >= 1 && json >= 1 && csv >= 1, "{table} {json} {csv}");
    }

    #[wasm_bindgen_test]
    fn range_table_prints_the_native_bytes() {
        let (table, json, csv) = check_parity_cases("range-table");
        assert!(table >= 1 && json >= 1 && csv >= 1, "{table} {json} {csv}");
    }

    #[wasm_bindgen_test]
    fn compare_prints_the_native_bytes() {
        let (table, json, csv) = check_parity_cases("compare");
        assert!(table >= 1 && json >= 1 && csv >= 1, "{table} {json} {csv}");
    }

    #[wasm_bindgen_test]
    fn stability_prints_the_native_bytes() {
        let (table, json, csv) = check_parity_cases("stability");
        assert!(table >= 1 && json >= 1 && csv >= 1, "{table} {json} {csv}");
    }

    /// Every refusal both surfaces make is thrown here in the native CLI's words, except the
    /// recorded deliberate differences: the browser never points at `--profile` or
    /// `--zero-set`, which it refuses.
    #[wasm_bindgen_test]
    fn every_parity_refusal_is_thrown_in_the_native_words() {
        let wasm = WasmBallistics::new();
        let mut differences = 0;
        for case in REFUSAL_CASES {
            let thrown = wasm
                .run_command(case.command)
                .expect_err(case.command)
                .as_string()
                .unwrap_or_default();
            assert_eq!(
                thrown,
                case.browser_message.unwrap_or(case.message),
                "{}",
                case.command
            );
            if let Some(browser) = case.browser_message {
                differences += 1;
                assert!(
                    case.message.contains("profile") && !browser.contains("--profile"),
                    "a recorded difference must be the CLI's profile pointer: {}",
                    case.command
                );
            }
        }
        assert!(differences >= 5, "only {differences} recorded differences");
    }

    /// A command line the CLI's parser refuses (an argument the command does not take, an
    /// option's value outside its set, given twice or missing) is thrown here in the CLI's
    /// words; tests/browser_terminal_parity.rs holds the CLI to the same lines.
    #[wasm_bindgen_test]
    fn every_usage_case_is_thrown_in_the_parsers_words() {
        let wasm = WasmBallistics::new();
        for case in USAGE_CASES {
            let thrown = wasm
                .run_command(case.command)
                .expect_err(case.command)
                .as_string()
                .unwrap_or_default();
            assert_eq!(thrown, case.message, "{}", case.command);
        }
    }

    /// `--twist-right` takes its value optionally, as the CLI's does, and `-o pdf` (a file the
    /// browser cannot write) is refused rather than printed as the table.
    #[wasm_bindgen_test]
    fn twist_right_takes_its_value_optionally_and_a_pdf_is_refused() {
        let wasm = WasmBallistics::new();
        let load = "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 \
                    --enable-spin-drift --twist-rate 10";
        let bare = wasm
            .run_command(&format!("{load} -o json --twist-right --latitude 45"))
            .unwrap();
        let explicit = wasm
            .run_command(&format!("{load} -o json --twist-right true --latitude 45"))
            .unwrap();
        assert_eq!(bare, explicit);
        let left = wasm
            .run_command(&format!("{load} -o json --twist-right false --latitude 45"))
            .unwrap();
        assert_ne!(bare, left);
        let thrown = wasm
            .run_command(&format!("{load} -o pdf"))
            .unwrap_err()
            .as_string()
            .unwrap_or_default();
        assert!(
            thrown.starts_with("-o pdf writes the dope card to a file"),
            "{thrown}"
        );
    }

    /// Every option a command takes with a value, given last with none, is refused in the
    /// CLI's words, never dropped.
    #[wasm_bindgen_test]
    fn every_value_option_given_no_value_is_refused_never_dropped() {
        let wasm = WasmBallistics::new();
        for (command, options) in VALUE_OPTIONS {
            for option in options.split_whitespace() {
                let line = format!("{command} {option}");
                let thrown = wasm
                    .run_command(&line)
                    .expect_err(&line)
                    .as_string()
                    .unwrap_or_default();
                assert_eq!(
                    thrown,
                    crate::terminal_commands::usage::value_required(command, option),
                    "{line}"
                );
            }
        }
    }

    /// Every option a command takes with a value, given twice, is refused at the second in the
    /// CLI's words, unless the command takes it as a list, as the CLI does
    /// (`tests/browser_terminal_parity.rs`); a list's second value is taken.
    #[wasm_bindgen_test]
    fn every_option_given_twice_is_refused_unless_it_is_a_list() {
        use crate::terminal_commands::usage::{repeatable, used_multiple_times};
        let wasm = WasmBallistics::new();
        for (command, options) in VALUE_OPTIONS {
            for option in options.split_whitespace() {
                let value = sample_value(option);
                let line = format!("{command} {option} {value} {option} {value}");
                let refusal = wasm
                    .run_command(&line)
                    .err()
                    .and_then(|thrown| thrown.as_string())
                    .unwrap_or_default();
                if repeatable(command, option) {
                    assert!(
                        !refusal.contains("cannot be used multiple times"),
                        "{line}: {refusal}"
                    );
                } else {
                    assert_eq!(refusal, used_multiple_times(command, option), "{line}");
                }
            }
        }
    }

    /// `--units` is given at most once before the command word and once after it, as on the
    /// CLI, and the later one is the run's: `-u metric trajectory -u imperial` flies imperial.
    #[wasm_bindgen_test]
    fn units_before_and_after_the_command_word_take_the_later() {
        let wasm = WasmBallistics::new();
        let load = "-v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300";
        for (both, later) in [
            ("-u metric trajectory -u imperial", "trajectory -u imperial"),
            (
                "--units imperial trajectory --units metric",
                "trajectory -u metric",
            ),
        ] {
            assert_eq!(
                wasm.run_command(&format!("{both} {load}")).unwrap(),
                wasm.run_command(&format!("{later} {load}")).unwrap(),
                "{both}"
            );
        }
    }

    /// Every value of every option with a fixed set is read in any case: with the value in
    /// capitals, each case's line prints and refuses exactly what it does with the value in
    /// lower case, as on the CLI (`tests/browser_terminal_parity.rs`).
    #[wasm_bindgen_test]
    fn every_enumerated_value_is_read_in_any_case() {
        let wasm = WasmBallistics::new();
        let run = |line: &str| {
            wasm.run_command(line)
                .map_err(|thrown| thrown.as_string().unwrap_or_default())
        };
        for case in CASE_CASES {
            for value in case.values.split_whitespace() {
                let lower = run(&format!("{} {} {value}", case.line, case.option));
                let upper = format!("{} {} {}", case.line, case.option, value.to_uppercase());
                assert_eq!(run(&upper), lower, "{upper}");
            }
        }
    }

    /// A table's truncation warning rides after the card and a JSON card carries it as its
    /// `truncated` block, never as text; CSV stays pure.
    #[wasm_bindgen_test]
    fn a_truncated_card_says_so_in_the_table_and_the_json_only() {
        let wasm = WasmBallistics::new();
        let base = "come-ups -v 1050 -m 40 -d 0.224 -b 0.13 --zero-distance 50";
        let table = wasm.run_command(base).unwrap();
        assert!(
            table.ends_with("rather than filled in from a range the bullet does reach\n"),
            "{table}"
        );
        let json: serde_json::Value =
            serde_json::from_str(&wasm.run_command(&format!("{base} -o json")).unwrap())
                .expect("pure JSON");
        assert_eq!(json["truncated"]["requested_end"], 1200.0);
        let csv = wasm.run_command(&format!("{base} -o csv")).unwrap();
        assert!(!csv.contains("warning"), "{csv}");
    }

    /// `--profile` (and `--zero-set`, a saved profile's zero set) reads a saved profile from
    /// disk, which this terminal cannot do: refused in one line that says where profiles are.
    #[wasm_bindgen_test]
    fn a_saved_profile_is_refused_as_a_cli_feature() {
        let wasm = WasmBallistics::new();
        for (line, instead) in [
            (
                "come-ups --profile p308 --zero-distance 100",
                "-v, -b, -m and -d",
            ),
            (
                "range-table --profile p308 --zero-distance 100",
                "-v, -b, -m and -d",
            ),
            (
                "compare --profile a --profile b --zero-distance 100",
                "--load NAME:DRAG:BC:MASS:VELOCITY[:DIAMETER] for each load",
            ),
            ("stability --profile p308 -l 1.2 -t 10", "-m and -d"),
            ("stability -l 1.2 -t 10 --profile=p308", "-m and -d"),
        ] {
            let thrown = wasm
                .run_command(line)
                .expect_err(line)
                .as_string()
                .unwrap_or_default();
            assert_eq!(
                thrown,
                format!(
                    "--profile reads a saved profile from disk, which the browser terminal \
                     cannot do: saved profiles are in the installed `ballistics` CLI. Type \
                     {instead} instead"
                ),
                "{line}"
            );
            assert!(!thrown.contains('\n'), "one line: {thrown}");
        }
        for line in [
            "come-ups -v 2700 -b 0.5 -m 168 -d 0.308 --zero-distance 100 --zero-set cold",
            "range-table -v 2700 -b 0.5 -m 168 -d 0.308 --zero-distance 100 --zero-set cold",
        ] {
            let thrown = wasm
                .run_command(line)
                .expect_err(line)
                .as_string()
                .unwrap_or_default();
            assert!(
                thrown.starts_with("--zero-set picks a zero set out of a saved profile")
                    && thrown.contains("installed `ballistics` CLI"),
                "{line}: {thrown}"
            );
        }
    }

    /// A negative value typed the CLI's way (`--temperature=-10`, the only spelling clap takes
    /// for one) and the terminal's way (`--temperature -10`) fly the same air.
    #[wasm_bindgen_test]
    fn a_flag_typed_with_an_equals_sign_is_the_same_flag() {
        let wasm = WasmBallistics::new();
        let base = "come-ups -v 2700 -m 168 -d 0.308 -b 0.5 --zero-distance 100 --end 300 \
                    --step 100 -o json";
        let spaced = wasm
            .run_command(&format!("{base} --temperature -10 --altitude 5000"))
            .unwrap();
        let equals = wasm
            .run_command(&format!("{base} --temperature=-10 --altitude=5000"))
            .unwrap();
        assert_eq!(spaced, equals);
        let standard = wasm.run_command(base).unwrap();
        assert_ne!(spaced, standard, "the typed air must fly");
    }

    /// The four commands are in the help's index and each has its own section; `--help` on
    /// one prints the help.
    #[wasm_bindgen_test]
    fn the_help_lists_the_shared_commands_and_the_cli_only_ones() {
        let wasm = WasmBallistics::new();
        let help = wasm.run_command("help").unwrap();
        let index = help.split("Global Options:").next().unwrap();
        for (word, title) in [
            ("come-ups", "Come-Ups Command:"),
            ("range-table", "Range Table Command:"),
            ("compare", "Compare Command:"),
            ("stability", "Stability Command:"),
        ] {
            assert!(index.contains(&format!("\n  {word} ")), "{word}: {index}");
            assert!(help.contains(&format!("\n{title}\n")), "{title}");
            let own = wasm.run_command(&format!("{word} --help")).unwrap();
            assert!(own.contains(title), "{word} --help");
        }
        assert!(
            index.contains("they run there, not here")
                && index.contains("cargo install ballistics-engine"),
            "{index}"
        );
    }

    /// Every browser command prints its own help, as the CLI prints a subcommand's: for
    /// `<command> --help`, `-h` after the command word and `help <command>`, the command's
    /// section of the help, the global options and its examples. 0.52.0 threw "unexpected
    /// argument '--help' found" for twelve of them and printed the whole help for the other five.
    #[wasm_bindgen_test]
    fn every_browser_command_prints_its_own_help() {
        use crate::terminal_commands::{CommandAvailability, CLI_COMMANDS};
        let wasm = WasmBallistics::new();
        let full = wasm.run_command("help").unwrap();
        let mut checked = 0;
        for command in CLI_COMMANDS {
            if !matches!(command.availability, CommandAvailability::Browser { .. }) {
                continue;
            }
            let name = command.name;
            let own = wasm
                .run_command(&format!("{name} --help"))
                .unwrap_or_else(|e| panic!("{name} --help threw {:?}", e.as_string()));
            let title = own.lines().next().unwrap_or_default();
            assert!(
                title.ends_with(" Command:") && full.contains(&format!("\n\n{title}\n")),
                "{name}: {own}"
            );
            assert!(
                own.contains(&format!("  ballistics {name}")),
                "{name}: {own}"
            );
            assert!(
                own.contains("\n\nGlobal Options:\n  -u, --units <SYSTEM>"),
                "{name}: {own}"
            );
            assert!(
                !own.contains("\nCommands:\n") && !own.contains("\nHost API"),
                "{name} --help printed the whole help"
            );
            // Its section and nothing of another's.
            assert_eq!(own.matches(" Command:\n").count(), 1, "{name}: {own}");
            for line in [
                format!("{name} -h"),
                format!("help {name}"),
                format!("ballistics {name} -v 800 --help"),
                format!("--units metric {name} --help"),
                format!("{name} --units metric -h"),
            ] {
                assert_eq!(wasm.run_command(&line).unwrap(), own, "{line}");
            }
            checked += 1;
        }
        assert_eq!(checked, 17, "every browser command");
        assert_eq!(
            wasm.run_command("montecarlo --help").unwrap(),
            wasm.run_command("monte-carlo --help").unwrap()
        );
        let trajectory = wasm.run_command("trajectory --help").unwrap();
        assert!(
            trajectory.contains("--sample-interval <DIST>"),
            "{trajectory}"
        );
        assert!(
            trajectory.contains("\nExamples:\n  ballistics trajectory -v 2700")
                && trajectory.contains("  ballistics --units metric trajectory -v 823"),
            "{trajectory}"
        );
        // The whole help is still the whole help.
        for line in ["help", "--help", "-h", "--units metric --help", "help help"] {
            assert_eq!(wasm.run_command(line).unwrap(), full, "{line}");
        }
        // A word with no section answers as it answers alone.
        assert_eq!(
            wasm.run_command("help mpbr").unwrap(),
            wasm.run_command("mpbr").unwrap()
        );
        assert_eq!(
            wasm.run_command("help come-upz")
                .unwrap_err()
                .as_string()
                .as_deref(),
            Some("unrecognized subcommand 'come-upz'")
        );
    }

    /// `--version` and `-V` print the CLI's version line (0.52.0 called them unknown commands);
    /// `trajectory --version` is refused, as the CLI refuses it. tests/browser_terminal_parity.rs
    /// holds the CLI to the same line.
    #[wasm_bindgen_test]
    fn the_version_flags_print_the_clis_version_line() {
        let wasm = WasmBallistics::new();
        let line = format!("ballistics {}\n", env!("CARGO_PKG_VERSION"));
        for command in [
            "--version",
            "-V",
            "ballistics --version",
            "--units metric -V",
        ] {
            assert_eq!(wasm.run_command(command).unwrap(), line, "{command}");
        }
        assert!(wasm
            .run_command("version")
            .unwrap()
            .starts_with("Ballistics Engine v"));
        assert_eq!(
            wasm.run_command("trajectory --version")
                .unwrap_err()
                .as_string()
                .as_deref(),
            Some("unexpected argument '--version' found")
        );
    }

    /// `--sample-trajectory` makes the rows the solver's samples, every `--sample-interval`
    /// meters as on the CLI: the CSV's drop column is the CLI's sampled CSV's, digit for digit
    /// (`SAMPLED_CASES`), and the table prints the same rows with the CLI's Flags column. 0.52.0
    /// ignored both flags and printed rows at its own 50/100 yd spacing (55, 106, 155 yd ...).
    #[wasm_bindgen_test]
    fn sample_trajectory_rows_follow_the_sample_interval() {
        let wasm = WasmBallistics::new();
        let table_ranges = |table: &str| -> Vec<String> {
            table
                .lines()
                .skip_while(|line| !line.starts_with("------|"))
                .skip(1)
                .take_while(|line| !line.is_empty())
                .map(|line| line.split('|').next().unwrap().trim().to_string())
                .collect()
        };
        for case in SAMPLED_CASES {
            let csv = wasm
                .run_command(&format!("{} -o csv", case.command))
                .unwrap();
            let rows: Vec<Vec<&str>> = csv
                .lines()
                .skip(1)
                .map(|l| l.split(',').collect())
                .collect();
            let column = |i: usize| rows.iter().map(|row| row[i]).collect::<Vec<_>>();
            assert_eq!(column(0), case.ranges, "{csv}");
            assert_eq!(column(1), case.drops, "{csv}");

            let table = wasm.run_command(case.command).unwrap();
            assert!(
                table.contains(
                    "Sampled Trajectory (every 100 yd)\n\
                     Range | Drop | Drift | Velocity | Energy | Time | Flags\n"
                ),
                "{table}"
            );
            let expected: Vec<String> = case
                .ranges
                .iter()
                .map(|range| format!("{:.0} yd", range.parse::<f64>().unwrap()))
                .collect();
            assert_eq!(table_ranges(&table), expected, "{table}");
            // The page appends --full to every trajectory; the samples still decide the rows.
            assert_eq!(
                wasm.run_command(&format!("{} --full", case.command))
                    .unwrap(),
                table
            );
            // --sample-interval without --sample-trajectory does nothing, as on the CLI (the
            // page appends `--sample-interval 10` to every trajectory it runs).
            let interval_only = case.command.replace(" --sample-trajectory", "");
            let neither = interval_only.replace(" --sample-interval 91.44", "");
            assert_ne!(interval_only, neither);
            assert_eq!(
                wasm.run_command(&interval_only).unwrap(),
                wasm.run_command(&neither).unwrap()
            );
            // A mover ring keeps its column, ahead of the flags.
            let ring = wasm
                .run_command(&format!("{} --target-speed 5", case.command))
                .unwrap();
            assert!(ring.contains("| Time | Ring(mil) | Flags\n"), "{ring}");
        }
        // Meters under either unit system: 100 is 100 m here.
        let metric = wasm
            .run_command(
                "--units metric trajectory -v 823 -b 0.475 -m 10.9 -d 7.82 --max-range 300 \
                 --sample-trajectory --sample-interval 100",
            )
            .unwrap();
        assert!(
            metric.contains("Sampled Trajectory (every 100 m)\n"),
            "{metric}"
        );
        assert_eq!(
            table_ranges(&metric),
            ["0 m", "100 m", "200 m", "300 m"],
            "{metric}"
        );
    }

    /// Every refusal is thrown as the message alone, in the CLI's words where it has them: no
    /// `Error: ` or `error: ` of its own, which the page showing it adds (it showed "Error:
    /// Error: ..." for these).
    #[wasm_bindgen_test]
    fn no_refusal_carries_a_prefix_of_its_own() {
        let wasm = WasmBallistics::new();
        for (line, message) in [
            (
                "true-velocity --range 300 --measured-drop 1.8 -b 5 -m 168 -d 0.308",
                "invalid value '5' for '--bc': must be in range 0.001..=2",
            ),
            (
                "true-velocity --range 300 --measured-drop 1.8 -b 0.475 -m 0.01 -d 0.308",
                "invalid value '0.01' for '--mass': must be in range 0.1..=2000",
            ),
            (
                "true-wind --miss 500:12 -v 9000 -b 0.475 -m 168 -d 0.308 --twist-rate 10",
                "invalid value '9000' for '--velocity': must be in range 0..=6000",
            ),
            (
                "true-wind --miss 500:12 -v 2700 -b 0.475 -m 168 -d 0.308 --twist-rate 10 \
                 --latitude 95",
                "invalid value for '--latitude': must be in range -90..=90",
            ),
            (
                "zero -v 900 -b 0.2 -m 168 -d 0.308 --target-distance 3000",
                "Cannot find zero angle: trajectory cannot reach target distance at any angle",
            ),
        ] {
            let thrown = wasm.run_command(line).expect_err(line).as_string();
            assert_eq!(thrown.as_deref(), Some(message), "{line}");
        }
        for line in [
            "come-upz",
            "--bogus",
            "estimate-bc -v 2700 -m 168 -d 0.308",
            "trajectory --wind-ref bogus",
            "trajectory --wind-direction bogus",
            "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 3 --wind-direction bogus",
            "trajectory -v 900 -b 0.2 -m 168 -d 0.308 --auto-zero 3000",
        ] {
            let thrown = wasm.run_command(line).expect_err(line).as_string().unwrap();
            assert!(
                !thrown.to_ascii_lowercase().starts_with("error"),
                "{line}: {thrown}"
            );
        }
    }

    /// An argument a command does not take is refused, never ignored.
    #[wasm_bindgen_test]
    fn an_unknown_argument_is_refused() {
        let wasm = WasmBallistics::new();
        for (line, word) in [
            (
                "come-ups -v 2700 -b 0.5 -m 168 -d 0.308 --zero-distance 100 --max-range 500",
                "--max-range",
            ),
            (
                "stability -m 168 -d 0.308 -l 1.2 -t 10 --humidity 50",
                "--humidity",
            ),
            ("compare --load a:g7:0.3:150:2700 extra", "extra"),
        ] {
            let thrown = wasm
                .run_command(line)
                .expect_err(line)
                .as_string()
                .unwrap_or_default();
            assert_eq!(
                thrown,
                format!("unexpected argument '{word}' found"),
                "{line}"
            );
        }
    }

    /// A negative number typed as its own token is a value on every command, as it is after
    /// `=`: the CLI now takes both spellings too.
    #[wasm_bindgen_test]
    fn a_negative_number_is_a_value_in_either_spelling_on_every_command() {
        let wasm = WasmBallistics::new();
        for (base, flags) in [
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 -o json",
                vec![
                    ("--temperature", "-10"),
                    ("--shooting-angle", "-15"),
                    ("--altitude", "-200"),
                    ("--wind-vertical", "-2"),
                    ("--wind-direction", "-90"),
                ],
            ),
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --auto-zero 100 \
                 -o json",
                vec![("--zero-poi-up", "-0.5"), ("--sight-offset", "-0.4")],
            ),
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 \
                 --enable-coriolis --shot-direction 90 -o json",
                vec![("--latitude", "-33.9")],
            ),
            (
                "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 200",
                vec![("--temperature", "-20"), ("--altitude", "-100")],
            ),
            (
                "lead -v 2700 -b 0.475 -m 168 -d 0.308 --target-speed 5 --range 300 -o json",
                vec![("--temperature", "-5")],
            ),
            (
                "powder -v 2700 --temperature 10",
                vec![("--powder-temp", "-15")],
            ),
            (
                "come-ups -v 2700 -b 0.5 -m 168 -d 0.308 --zero-distance 100 --end 300 \
                 --step 100 -o json",
                vec![("--temperature", "-10"), ("--zero-poi-up", "-1")],
            ),
            (
                "stability -m 168 -d 0.308 -l 1.215 -t 10 -o json",
                vec![("--temperature", "-25")],
            ),
        ] {
            for (flag, value) in flags {
                let spaced = wasm
                    .run_command(&format!("{base} {flag} {value}"))
                    .unwrap_or_else(|e| panic!("{base} {flag} {value}: {:?}", e.as_string()));
                let equals = wasm
                    .run_command(&format!("{base} {flag}={value}"))
                    .unwrap_or_else(|e| panic!("{base} {flag}={value}: {:?}", e.as_string()));
                assert_eq!(spaced, equals, "{base} {flag} {value}");
            }
        }
        let curve = wasm
            .run_command("powder -v 2700 --powder-temp-curve -10:2650,20:2700 --temperature -5")
            .unwrap();
        assert!(curve.contains("measured curve"), "{curve}");
    }

    /// A twist of zero or less is no barrel: refused on every command that takes one, in the
    /// library's words, as the CLI refuses it.
    #[wasm_bindgen_test]
    fn a_non_positive_twist_is_refused_on_every_command_that_takes_one() {
        let wasm = WasmBallistics::new();
        for (base, twist) in [
            ("stability -m 168 -d 0.308 -l 1.215", "-t"),
            (
                "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --enable-spin-drift",
                "--twist-rate",
            ),
            (
                "true-wind --miss 500:12 -v 2700 -b 0.475 -m 168 -d 0.308",
                "--twist-rate",
            ),
        ] {
            for value in ["0", "-10"] {
                let line = format!("{base} {twist} {value}");
                let thrown = wasm
                    .run_command(&line)
                    .expect_err(&line)
                    .as_string()
                    .unwrap_or_default();
                assert_eq!(
                    thrown,
                    format!(
                        "Invalid value '{value}' for --twist-rate: twist rate must be positive \
                         and finite"
                    ),
                    "{line}"
                );
            }
        }
        // A slow metric twist (1:48" is 1219 mm) is a real barrel.
        assert!(wasm
            .run_command("--units metric stability -m 15 -d 11.43 -l 30 -t 1219")
            .is_ok());
    }

    /// `compare`'s default sight height is 2 in / 50 mm, as every other command's is; it used to
    /// be a bare 1.5, flown as 1.5 in or 1.5 mm.
    #[wasm_bindgen_test]
    fn compare_defaults_to_fifty_millimetres_in_metric() {
        let out = WasmBallistics::new()
            .run_command(
                "--units metric compare --load a:g7:0.243:11.3:808 --load b:g1:0.475:10.9:823 \
                 --zero-distance 100 --end 300 -o json",
            )
            .unwrap();
        let json: serde_json::Value = serde_json::from_str(&out).unwrap();
        assert_eq!(json["compare"]["conditions"]["sight_height"], 50.0);
        let imperial = WasmBallistics::new()
            .run_command(
                "compare --load a:g7:0.243:175:2650 --load b:g7:0.523:168:2700 \
                 --zero-distance 100 --end 300 -o json",
            )
            .unwrap();
        let imperial: serde_json::Value = serde_json::from_str(&imperial).unwrap();
        assert_eq!(imperial["compare"]["conditions"]["sight_height"], 2.0);
    }

    /// `trajectory`'s fallback load is the native CLI's: 2800 fps (853.44 m/s), BC 0.5, out to
    /// 1000 yd or 1000 m. It used to be 2700 fps / 823 m/s, 0.475 and 914.4 m.
    #[wasm_bindgen_test]
    fn trajectory_falls_back_to_the_native_load() {
        let wasm = WasmBallistics::new();
        let omitted = wasm
            .run_command("trajectory -m 168 -d 0.308 --max-range 300 -o json")
            .unwrap();
        let typed = wasm
            .run_command("trajectory -v 2800 -b 0.5 -m 168 -d 0.308 --max-range 300 -o json")
            .unwrap();
        assert_eq!(omitted, typed);
        let metric = wasm
            .run_command("--units metric trajectory -m 10.9 -d 7.82 --ignore-ground-impact -o json")
            .unwrap();
        let metric: serde_json::Value = serde_json::from_str(&metric).unwrap();
        assert_eq!(metric["summary"]["max_range_meters"], 1000.0);
        assert_eq!(metric["trajectory"][0]["velocity_mps"], 853.44);
    }

    /// Sentences the browser prints read with single spaces. The true-wind reason no interval
    /// can be given (the shared formatter's line, pinned natively in `tests/wind_truing_cli.rs`)
    /// used to carry a run of 22 spaces mid-sentence, where a line continuation had lost its
    /// backslash. The compass-wind refusals that had the same fault are pinned word for word
    /// against the CLI in `REFUSAL_CASES`.
    #[wasm_bindgen_test]
    fn messages_read_without_runs_of_spaces_mid_sentence() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command(
                "true-wind --miss 500:10 -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model g7 \
                 --twist-rate 11",
            )
            .unwrap();
        let line = "  95% interval:        none — a single observation with no measurement \
                    sigma gives nothing to estimate an interval from — shoot more observations, \
                    or supply a sigma on this one";
        assert!(out.lines().any(|l| l == line), "{out}");
    }
}

/// Coverage for the surface that survives every command gate: the `Calculator` API, the
/// ungated `trajectory`/`version` commands, and the dispatcher's handling of a command that
/// was gated out. Unlike `tests` above, this module compiles under ANY feature combination,
/// so a minimal (`--no-default-features`, no `wasm-*`) build is not shipped untested.
#[cfg(test)]
#[cfg(target_arch = "wasm32")]
mod minimal_surface_tests {
    use crate::wasm::*;
    use wasm_bindgen_test::*;

    wasm_bindgen_test_configure!(run_in_browser);

    fn field(v: &wasm_bindgen::JsValue, key: &str) -> f64 {
        js_sys::Reflect::get(v, &key.into())
            .expect("field present")
            .as_f64()
            .expect("field is a number")
    }

    /// The `Calculator` refuses air that cannot exist with the engine's own message, named
    /// by its setters, thrown from `calculateTrajectory` and `getFullTrajectory` alike (it was a
    /// "JSON parse error" wrapping a returned `Error: ...` string), and `setHumidity` refuses a
    /// humidity beyond the sensor band itself, naming itself rather than a terminal flag.
    #[wasm_bindgen_test]
    fn calculator_refusals_name_the_api_and_carry_the_engines_message() {
        let boiling = || {
            Calculator::new()
                .set_temperature(212.0)
                .set_humidity(100.0)
                .expect("100 % is a humidity")
        };
        let cause = "setHumidity = 100 at 212 °F and 29.92 inHg: no such air exists";
        for (label, message) in [
            (
                "calculateTrajectory",
                boiling().calculate_trajectory(500.0).err(),
            ),
            (
                "calculateTrajectory with a zero",
                boiling()
                    .set_zero_range(100.0)
                    .calculate_trajectory(500.0)
                    .err(),
            ),
            ("getFullTrajectory", boiling().get_full_trajectory().err()),
        ] {
            let message = message
                .and_then(|error| error.as_string())
                .unwrap_or_else(|| panic!("{label}: refused"));
            assert!(message.starts_with(cause), "{label}: {message}");
            assert!(!message.contains("JSON parse error"), "{label}: {message}");
        }
        let half = Calculator::new()
            .set_temperature(212.0)
            .set_humidity(50.0)
            .expect("50 % is a humidity");
        half.calculate_trajectory(500.0)
            .expect("212 °F at 50 % exists, and flies");

        let band = "percent from 0 to 100 (a sensor reading from -5 to 105 is read as 0 or 100)";
        for (bad, reason) in [
            ("150", format!("relative humidity must be a {band}")),
            ("NaN", format!("relative humidity must be a finite {band}")),
        ] {
            let message = Calculator::new()
                .set_humidity(bad.parse().unwrap())
                .err()
                .and_then(|error| error.as_string())
                .unwrap_or_else(|| panic!("setHumidity({bad}) is refused"));
            assert_eq!(message, format!("setHumidity = {bad}: {reason}"));
        }
        // A sensor reading in the band is the end it reads as.
        Calculator::new()
            .set_humidity(103.0)
            .expect("103 % is a reading of saturated air")
            .calculate_trajectory(300.0)
            .expect("and flies");

        // Every other station reading the solve refuses is named by its setter too, never by
        // the solver's field (`atmosphere.temperature`) behind a "JSON parse error".
        for (label, calculator, cause) in [
            (
                "setTemperature(NaN)",
                Calculator::new().set_temperature(f64::NAN),
                "setTemperature = NaN °F: must be finite",
            ),
            (
                "setPressure(-1)",
                Calculator::new().set_pressure(-1.0),
                "setPressure = -1 inHg: pressure must be greater than 0",
            ),
            (
                "setAltitude(NaN)",
                Calculator::new().set_altitude(f64::NAN),
                "setAltitude = NaN: must be finite",
            ),
        ] {
            let message = calculator
                .calculate_trajectory(300.0)
                .err()
                .and_then(|error| error.as_string())
                .unwrap_or_else(|| panic!("{label}: refused"));
            assert_eq!(message, cause, "{label}");
        }
    }

    /// The terminal's `trajectory -o json` either answers with JSON or throws; a solve
    /// failure is never a returned `Error: ...` string a JSON reader cannot parse.
    #[wasm_bindgen_test]
    fn trajectory_json_failures_are_thrown_never_returned_as_text() {
        let wasm = WasmBallistics::new();
        for command in [
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --temperature 212 --humidity 100 -o json",
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --auto-zero 99999 -o json",
        ] {
            match wasm.run_command(command) {
                Err(_) => {}
                Ok(text) => {
                    serde_json::from_str::<serde_json::Value>(&text).unwrap_or_else(|e| {
                        panic!("`{command}` answered with text that is not JSON ({e}): {text}")
                    });
                }
            }
        }
    }

    /// The `Calculator` fluent API resolves a trajectory without any `wasm-*` command
    /// feature — it builds a `trajectory` command line internally, and `trajectory` is
    /// ungated.
    #[wasm_bindgen_test]
    fn calculator_solves_with_no_command_features() {
        let result = Calculator::new()
            .set_bc(0.475)
            .set_velocity(2700.0)
            .set_mass(168.0)
            .set_diameter(0.308)
            .set_drag_model("G7")
            .set_zero_range(100.0)
            .calculate_trajectory(500.0)
            .expect("trajectory solves");

        // 500 yd from a 2700 fps .308: still supersonic, and dropping below the sight line.
        let velocity = field(&result, "velocity_fps");
        assert!(
            velocity > 1200.0 && velocity < 2700.0,
            "implausible retained velocity: {velocity}"
        );
        // POSITIVE IS DOWN. `drop_inches` is built as `los_height - y` (src/wasm.rs), so it
        // is drop BELOW the line of sight and a dropping bullet gives a positive number.
        // The `< 0.0` this replaces encoded the opposite convention and could never have
        // passed -- measured at +47.4 in at 500 yd, which agrees with the native CLI's
        // impact velocity to the digit.
        let drop = field(&result, "drop_inches");
        assert!(
            drop > 10.0 && drop < 120.0,
            "500 yd drop below the line of sight should be tens of inches, got {drop}"
        );
        assert!(field(&result, "time_seconds") > 0.0);
    }

    /// The physics setters Bero-style embedders rely on stay wired with no command features:
    /// each one must move the answer.
    #[wasm_bindgen_test]
    fn physics_setters_affect_the_solution() {
        let base = Calculator::new().set_zero_range(100.0);
        let plain = base.calculate_trajectory(800.0).expect("baseline solves");

        let windy = Calculator::new()
            .set_zero_range(100.0)
            .set_wind(10.0, 90.0)
            .calculate_trajectory(800.0)
            .expect("wind solves");
        assert!(
            (field(&windy, "drift_inches") - field(&plain, "drift_inches")).abs() > 1.0,
            "a 10 mph full-value crosswind must move windage"
        );

        let spun = Calculator::new()
            .set_zero_range(100.0)
            .enable_spin_drift_opt(true, Some(11.0))
            .calculate_trajectory(800.0)
            .expect("spin drift solves");
        assert!(
            (field(&spun, "drift_inches") - field(&plain, "drift_inches")).abs() > 0.1,
            "spin drift must move windage"
        );

        let coriolis = Calculator::new()
            .set_zero_range(100.0)
            .enable_coriolis_opt(true, Some(45.0))
            .calculate_trajectory(800.0)
            .expect("coriolis solves");
        assert!(
            (field(&coriolis, "drop_inches") - field(&plain, "drop_inches")).abs() > 0.001
                || (field(&coriolis, "drift_inches") - field(&plain, "drift_inches")).abs() > 0.001,
            "coriolis must perturb the solution"
        );

        let thin_air = Calculator::new()
            .set_zero_range(100.0)
            .set_altitude(10_000.0)
            .calculate_trajectory(800.0)
            .expect("altitude solves");
        assert!(
            field(&thin_air, "velocity_fps") > field(&plain, "velocity_fps"),
            "thinner air must retain more velocity"
        );
    }

    /// The solve stops at the ground plane (60 in below the muzzle by default), which for a
    /// typical .308 lands around 516 yd — so a 1000 yd request came back short with no signal
    /// beyond the returned `range_yards`. Both escape hatches must reach the requested range.
    #[wasm_bindgen_test]
    fn ground_impact_can_be_pushed_out_or_ignored() {
        let cfg = || {
            Calculator::new()
                .set_bc(0.243)
                .set_velocity(2700.0)
                .set_mass(168.0)
                .set_diameter(0.308)
                .set_drag_model("G7")
                .set_sight_height(2.0)
                .set_zero_range(100.0)
                .set_max_range(1400.0)
        };

        // Default: terminates at ground impact, well short of the request.
        let capped = cfg().calculate_trajectory(1000.0).expect("solves");
        let capped_range = field(&capped, "range_yards");
        assert!(
            capped_range < 900.0,
            "expected a ground-impact cutoff short of 1000 yd, got {capped_range}"
        );

        // ignoreGroundImpact reaches the requested range.
        let ignored = cfg()
            .ignore_ground_impact(true)
            .calculate_trajectory(1000.0)
            .expect("solves");
        assert!(
            (field(&ignored, "range_yards") - 1000.0).abs() < 5.0,
            "ignoreGroundImpact should reach 1000 yd, got {}",
            field(&ignored, "range_yards")
        );

        // A taller bore height moves the cutoff downrange without removing it.
        let raised = cfg()
            .set_bore_height(300.0)
            .calculate_trajectory(1000.0)
            .expect("solves");
        let raised_range = field(&raised, "range_yards");
        assert!(
            raised_range > capped_range,
            "a taller bore height must push the cutoff out: {raised_range} vs {capped_range}"
        );
    }

    /// Neither knob may perturb a solve that never reaches the ground plane — callers who
    /// don't touch them must see byte-identical numbers.
    #[wasm_bindgen_test]
    fn ground_impact_knobs_are_inert_within_range() {
        let cfg = || Calculator::new().set_zero_range(100.0).set_max_range(500.0);
        let base = cfg().calculate_trajectory(300.0).expect("solves");
        let ignored = cfg()
            .ignore_ground_impact(true)
            .calculate_trajectory(300.0)
            .expect("solves");
        for key in ["range_yards", "drop_inches", "velocity_fps", "time_seconds"] {
            assert_eq!(
                field(&base, key),
                field(&ignored, key),
                "ignoreGroundImpact perturbed {key} on a solve that never hit the ground"
            );
        }
    }

    #[wasm_bindgen_test]
    fn full_trajectory_table_is_available() {
        let table = Calculator::new()
            .set_zero_range(100.0)
            .set_max_range(600.0)
            .get_full_trajectory()
            .expect("full trajectory solves");
        let rows = js_sys::Array::from(&table);
        assert!(rows.length() > 2, "expected a multi-row table");
    }

    /// `trajectory` and `version` are never gated out.
    #[wasm_bindgen_test]
    fn ungated_commands_survive_every_gate() {
        let wasm = WasmBallistics::new();
        assert!(wasm
            .run_command("version")
            .unwrap()
            .contains("Ballistics Engine"));
        let out = wasm
            .run_command("trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300")
            .expect("trajectory runs");
        assert!(out.contains("300"), "expected the 300 yd row: {out}");
    }

    /// A command compiled out says this terminal was built without it, names its feature and
    /// points at the installed CLI, which has it (and the help text names only the commands
    /// actually present), rather than panicking, returning nothing or calling a real command
    /// unknown.
    #[cfg(not(feature = "wasm-recoil"))]
    #[wasm_bindgen_test]
    fn a_gated_out_command_says_it_was_built_out() {
        let wasm = WasmBallistics::new();
        let out = wasm
            .run_command("recoil -b 168 -c 43 -v 2700 -f 8.5")
            .unwrap();
        assert!(
            out.starts_with(
                "'recoil' is not built into this browser terminal (it needs the `wasm-recoil` \
                 feature)."
            ),
            "got: {out}"
        );
        assert!(
            out.contains("cargo install ballistics-engine"),
            "got: {out}"
        );
        assert!(
            !wasm
                .run_command("help")
                .unwrap()
                .contains("Recoil Command:"),
            "help must not advertise a command that was compiled out"
        );
    }

    /// A command of the installed CLI the browser terminal does not run answers so, with how to
    /// install the CLI, under every feature combination; only a word the CLI does not know
    /// either is unknown.
    #[wasm_bindgen_test]
    fn a_cli_only_command_points_at_the_installed_cli() {
        let wasm = WasmBallistics::new();
        for line in [
            "mpbr -v 2700 -b 0.475 -m 168 -d 0.308",
            "ballistics wind-card --help",
            "--units metric profile list",
            "hold-corridor",
            "solve-json",
        ] {
            let word = line
                .split_whitespace()
                .find(|w| !w.starts_with('-') && *w != "ballistics" && *w != "metric")
                .unwrap();
            let out = wasm.run_command(line).unwrap();
            assert_eq!(
                out,
                format!(
                    "'{word}' runs in the installed `ballistics` CLI, not in the browser \
                     terminal.\nDownload it for your system at https://ballistics.zip, or \
                     install it with `cargo install ballistics-engine`.\nIn a Unix shell: curl \
                     --proto '=https' --tlsv1.2 -sSf https://ballistics.zip/install.sh | sh\n"
                ),
                "{line}"
            );
        }
        let unknown = wasm.run_command("come-upz").unwrap_err().as_string();
        assert_eq!(
            unknown.as_deref(),
            Some("unrecognized subcommand 'come-upz'")
        );
    }
}

/// 0.49.0: a station temperature or pressure typed into the browser terminal is never read as
/// omitted. Each end-to-end check puts a supplied in-band value strictly between out-of-band
/// neighbours and away from the omitted run (which still flies ICAO air). Commands that print
/// rounded text use neighbours 10 hPa / 2 °C away so the rounding cannot hide the order. The
/// helper checks pin, bit for bit, the mode an OMITTED pressure is resolved in: those three
/// commands never reduced an omitted pressure, and their text output cannot show a last-bit
/// difference.
#[cfg(test)]
#[cfg(target_arch = "wasm32")]
#[cfg(feature = "wasm-terminal")]
mod station_presence_tests {
    use crate::atmosphere::{
        calculate_icao_standard_atmosphere, reduce_qnh_to_station_pressure,
        resolve_station_conditions_with_presence, PressureReferenceMode, StationAtmospherePresence,
    };
    use crate::cli_api::AtmosphericConditions;
    use crate::wasm::*;
    use wasm_bindgen_test::*;

    wasm_bindgen_test_configure!(run_in_browser);

    const LOAD: &str = "--units metric -v 823 -b 0.475 -m 10.9 -d 7.82";

    fn run(cmd: &str) -> String {
        WasmBallistics::new()
            .run_command(cmd)
            .unwrap_or_else(|e| panic!("{cmd}: {e:?}"))
    }

    fn json(cmd: &str) -> serde_json::Value {
        let out = run(cmd);
        let start = out
            .find('{')
            .unwrap_or_else(|| panic!("{cmd}: no JSON in {out}"));
        serde_json::from_str(&out[start..]).unwrap_or_else(|e| panic!("{cmd}: {e}: {out}"))
    }

    /// The first number printed after `label` in a text report.
    fn number_after(out: &str, label: &str) -> f64 {
        let rest = &out[out
            .find(label)
            .unwrap_or_else(|| panic!("no {label:?} in {out}"))
            + label.len()..];
        let token: String = rest
            .trim_start()
            .chars()
            .take_while(|c| c.is_ascii_digit() || *c == '.' || *c == '-')
            .collect();
        token
            .parse()
            .unwrap_or_else(|_| panic!("no number after {label:?} in {out}"))
    }

    fn strictly_between(low: f64, value: f64, high: f64, what: &str) {
        assert!(
            low.min(high) < value && value < low.max(high),
            "{what}: {value} is not strictly between {low} and {high}"
        );
    }

    /// `f(extra)` for the supplied in-band value, its two neighbours and the omitted run.
    fn check(
        what: &str,
        f: impl Fn(&str) -> f64,
        low: &str,
        supplied: &str,
        high: &str,
        omitted: &str,
    ) {
        let s = f(supplied);
        strictly_between(f(low), s, f(high), what);
        assert_ne!(
            s.to_bits(),
            f(omitted).to_bits(),
            "{what}: supplied equals omitted"
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_shot_day_flies_a_typed_reading() {
        let impact = |x: &str| {
            json(&format!("trajectory {LOAD} --max-range 600 -o json {x}"))["impact_velocity"]
                .as_f64()
                .unwrap()
        };
        check(
            "pressure",
            impact,
            "--temperature 20 --altitude 150 --pressure 1012",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1014",
            "--temperature 20 --altitude 150",
        );
        check(
            "temperature",
            impact,
            "--pressure 850 --altitude 1500 --temperature 14.8",
            "--pressure 850 --altitude 1500 --temperature 15",
            "--pressure 850 --altitude 1500 --temperature 15.2",
            "--pressure 850 --altitude 1500",
        );
        // A QNH that reduces into the band flies its reduced value.
        assert_eq!(
            impact("--temperature 20 --altitude 150 --pressure 1031 --pressure-type qnh").to_bits(),
            impact("--temperature 20 --altitude 150 --pressure 1012.8562053925472").to_bits()
        );
    }

    #[wasm_bindgen_test]
    fn trajectory_zero_day_flies_a_typed_reading() {
        let zero = |x: &str| {
            json(&format!(
                "trajectory {LOAD} --max-range 600 --auto-zero 500 -o json --temperature 20 {x}"
            ))["zero_angle_degrees"]
                .as_f64()
                .unwrap()
        };
        check(
            "zero-day pressure",
            zero,
            "--zero-altitude 150 --zero-pressure 1008",
            "--zero-altitude 150 --zero-pressure 1013",
            "--zero-altitude 150 --zero-pressure 1018",
            "--zero-altitude 150",
        );
        // The zero day inherits a typed shot-day pressure WITH its presence.
        assert_ne!(
            zero("--pressure 1013.25 --zero-altitude 150").to_bits(),
            zero("--zero-altitude 150").to_bits()
        );
        check(
            "zero-day temperature",
            zero,
            "--zero-altitude 1500 --zero-pressure 850 --zero-temperature 13",
            "--zero-altitude 1500 --zero-pressure 850 --zero-temperature 15",
            "--zero-altitude 1500 --zero-pressure 850 --zero-temperature 17",
            "--zero-altitude 1500 --zero-pressure 850",
        );
    }

    #[wasm_bindgen_test]
    fn zero_command_flies_a_typed_reading() {
        let moa = |x: &str| {
            number_after(
                &run(&format!("zero {LOAD} --target-distance 600 {x}")),
                "MOA Adjustment:",
            )
        };
        check(
            "zero pressure",
            moa,
            "--temperature 20 --altitude 150 --pressure 1003",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1023",
            "--temperature 20 --altitude 150",
        );
        check(
            "zero temperature",
            moa,
            "--pressure 850 --altitude 1500 --temperature 13",
            "--pressure 850 --altitude 1500 --temperature 15",
            "--pressure 850 --altitude 1500 --temperature 17",
            "--pressure 850 --altitude 1500",
        );
        let far = |x: &str| {
            number_after(
                &run(&format!("zero {LOAD} --from-angle 0.1 {x}")),
                "Far Zero (descending):",
            )
        };
        check(
            "zero --from-angle pressure",
            far,
            "--temperature 20 --altitude 150 --pressure 1003",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1023",
            "--temperature 20 --altitude 150",
        );
    }

    #[wasm_bindgen_test]
    fn lead_flies_a_typed_reading() {
        let lead_moa = |x: &str| {
            let out = run(&format!("lead {LOAD} --target-speed 4 --range 500 {x}"));
            number_after(&out, "MIL /")
        };
        check(
            "lead pressure",
            lead_moa,
            "--temperature 20 --altitude 150 --pressure 1003",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1023",
            "--temperature 20 --altitude 150",
        );
        // QNH 1031 at 150 m, captured from ab4eb0c with the sentinels compiled out: 3.01 m (was
        // 2.99 m, the ICAO air).
        let out = run(&format!(
            "lead {LOAD} --target-speed 4 --range 500 --temperature 20 --altitude 150 \
             --pressure 1031 --pressure-type qnh"
        ));
        assert!(out.contains("Lead: 3.01 m"), "{out}");
        assert!(out.contains("Time of Flight: 0.751 s"), "{out}");
    }

    #[wasm_bindgen_test]
    fn true_velocity_flies_a_typed_reading() {
        let effective = |x: &str| {
            json(&format!(
                "true-velocity --units metric --measured-drop 8 --range 500 -b 0.475 -m 10.9 \
                 -d 7.82 --offline -o json {x}"
            ))["effective_velocity"]
                .as_f64()
                .unwrap()
        };
        // Captured from ab4eb0c with the sentinels compiled out: 586.68046875 m/s (was
        // 585.7875, the ICAO air). Re-captured in 0.53.0 from the native CLI, when the search
        // began reading the drop exactly at the range and running until it reproduces the
        // measurement: 586.68046875 -> 586.4397857666016.
        assert_eq!(
            effective("--temperature 20 --altitude 150 --pressure 1031 --pressure-type qnh")
                .to_bits(),
            586.4397857666016_f64.to_bits()
        );
        check(
            "true-velocity pressure",
            effective,
            "--temperature 20 --altitude 150 --pressure 1003",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1023",
            "--temperature 20 --altitude 150",
        );
    }

    /// The multi-observation fit (`--observed`) and the chrono back-solve (`--chrono-velocity`)
    /// each resolve the air on their own, so each is checked on its own output.
    #[wasm_bindgen_test]
    fn true_velocity_observed_and_chrono_fly_a_typed_reading() {
        const OFFLINE: &str = "--units metric -b 0.475 -m 10.9 -d 7.82 --offline -o json";
        let observed = |x: &str| {
            json(&format!(
                "true-velocity --measured-drop 3.6 --range 500 --observed 700:6.6 {OFFLINE} {x}"
            ))
        };
        let chrono = |x: &str| {
            json(&format!(
                "true-velocity --measured-drop 8 --range 500 --chrono-velocity 823 \
                 --chrono-distance 5 {OFFLINE} {x}"
            ))
        };
        let field = |doc: &serde_json::Value, key: &str| doc[key].as_f64().unwrap();
        // The muzzle velocity the chrono reading is back-solved to: what the 5 m correction
        // flies, apart from the drop fit's search grid.
        let chrono_muzzle = |x: &str| {
            let doc = chrono(x);
            field(&doc, "effective_velocity") - field(&doc, "velocity_adjustment")
        };
        // Captured from ab4eb0c with the sentinels compiled out: 1013 hPa typed at 150 m.
        // ab4eb0c flew ICAO 995.36 hPa there: -29.092691771258945, the omitted run's value.
        // Re-captured once, in 0.50.0, from a headless-Chrome run of the unified aloft vapour
        // model (this solve flies the default 50 %): -28.989396602165147 ->
        // -28.98939660215317 (+4.1e-13 relative). The native CLI gives the same bits, before
        // and after. Re-captured in 0.53.0 from the native CLI, when the drop search began
        // reading the drop exactly at the range: -28.98939660215317 -> -29.01641737970182, and
        // again for 0.53.0's exact unit constants (m/s to fps is 1 / 0.3048; the native CLI
        // gives the old bits with the rounded factors put back and the new bits with them):
        // -29.01641737970182 -> -29.016417362156087 (+6.0e-10 relative).
        assert_eq!(
            field(
                &chrono("--temperature 20 --altitude 150 --pressure 1013"),
                "adjustment_percent"
            )
            .to_bits(),
            (-29.016417362156087_f64).to_bits()
        );
        check(
            "true-velocity --observed pressure",
            |x| field(&observed(x), "fitted_bc"),
            "--temperature 20 --altitude 150 --pressure 1012",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1014",
            "--temperature 20 --altitude 150",
        );
        check(
            "true-velocity --observed temperature",
            |x| field(&observed(x), "fitted_muzzle_velocity"),
            "--altitude 1500 --pressure 846 --temperature 14.8",
            "--altitude 1500 --pressure 846 --temperature 15",
            "--altitude 1500 --pressure 846 --temperature 15.2",
            "--altitude 1500 --pressure 846",
        );
        check(
            "true-velocity --chrono-velocity pressure",
            chrono_muzzle,
            "--temperature 20 --altitude 150 --pressure 1012",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1014",
            "--temperature 20 --altitude 150",
        );
        check(
            "true-velocity --chrono-velocity temperature",
            chrono_muzzle,
            "--altitude 1500 --pressure 846 --temperature 14.8",
            "--altitude 1500 --pressure 846 --temperature 15",
            "--altitude 1500 --pressure 846 --temperature 15.2",
            "--altitude 1500 --pressure 846",
        );
    }

    #[wasm_bindgen_test]
    fn true_wind_flies_a_typed_reading() {
        let crosswind = |x: &str| {
            json(&format!(
                "true-wind --miss 500:15 --twist-rate 254 {LOAD} -o json {x}"
            ))["effective_crosswind"]
                .as_f64()
                .unwrap()
        };
        check(
            "true-wind pressure",
            crosswind,
            "--temperature 20 --altitude 150 --pressure 1012",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1014",
            "--temperature 20 --altitude 150",
        );
    }

    #[wasm_bindgen_test]
    fn estimate_bc_flies_a_typed_reading() {
        let g1 = |x: &str| {
            let out = run(&format!(
                "estimate-bc --units metric --velocity 823 --mass 10.9 --diameter 7.82 \
                 --velocity-data 300,650;500,560 {x}"
            ));
            number_after(&out, "G1     velocity (2 pts)")
        };
        check(
            "estimate-bc pressure",
            g1,
            "--temperature 20 --altitude 150 --pressure 1003",
            "--temperature 20 --altitude 150 --pressure 1013",
            "--temperature 20 --altitude 150 --pressure 1023",
            "--temperature 20 --altitude 150",
        );
    }

    fn icao_pressure_hpa(altitude_m: f64) -> f64 {
        calculate_icao_standard_atmosphere(altitude_m).1 / 100.0
    }

    #[wasm_bindgen_test]
    fn zero_resolves_an_omitted_pressure_in_absolute_mode_even_under_qnh() {
        for altitude_m in [1524.0, 10.0] {
            let air = AtmosphericConditions {
                altitude: altitude_m,
                ..AtmosphericConditions::default()
            };
            let (_, p) =
                zero_station_air(&air, false, false, false, Some(PressureReferenceMode::Qnh));
            assert_eq!(
                p.to_bits(),
                icao_pressure_hpa(altitude_m).to_bits(),
                "{altitude_m} m"
            );
            assert_ne!(
                p.to_bits(),
                reduce_qnh_to_station_pressure(1013.25, altitude_m).to_bits(),
                "{altitude_m} m: an omitted pressure must not be reduced"
            );
        }
        // A typed 29.92 inHg declared as QNH is reduced, through the command's own factor.
        let typed = AtmosphericConditions {
            pressure: 29.92 * crate::constants::HPA_PER_INHG,
            altitude: 1524.0,
            ..AtmosphericConditions::default()
        };
        let (_, p) = zero_station_air(&typed, false, true, false, Some(PressureReferenceMode::Qnh));
        assert_eq!(
            p.to_bits(),
            reduce_qnh_to_station_pressure(29.92 * crate::constants::HPA_PER_INHG, 1524.0)
                .to_bits()
        );
        // A typed absolute 1013.25 at altitude flies as typed; a density-altitude pressure is
        // derived, never "typed", while the explicit DA temperature is.
        let (t, p) = zero_station_air(
            &AtmosphericConditions {
                altitude: 1524.0,
                ..AtmosphericConditions::default()
            },
            true,
            true,
            false,
            None,
        );
        assert_eq!(
            (t.to_bits(), p.to_bits()),
            (15.0_f64.to_bits(), 1013.25_f64.to_bits())
        );
        let (t, p) = zero_station_air(
            &AtmosphericConditions {
                altitude: 1524.0,
                ..AtmosphericConditions::default()
            },
            true,
            true,
            true,
            None,
        );
        assert_eq!(t.to_bits(), 15.0_f64.to_bits());
        assert_eq!(p.to_bits(), icao_pressure_hpa(1524.0).to_bits());
    }

    #[wasm_bindgen_test]
    fn lead_never_reduces_an_omitted_pressure() {
        let (air, presence) = lead_station_air(
            None,
            None,
            None,
            Some(5000.0),
            Some(PressureReferenceMode::Qnh),
            true,
        );
        assert_eq!(air.pressure.to_bits(), 1013.25_f64.to_bits());
        assert_eq!(presence, StationAtmospherePresence::NEITHER);
        let (_, flown) = resolve_station_conditions_with_presence(
            air.temperature,
            air.pressure,
            air.altitude,
            PressureReferenceMode::Absolute,
            presence,
        );
        assert_eq!(flown.to_bits(), icao_pressure_hpa(1524.0).to_bits());
        let (air, presence) = lead_station_air(
            None,
            Some(29.92),
            None,
            Some(5000.0),
            Some(PressureReferenceMode::Qnh),
            true,
        );
        assert_eq!(
            air.pressure.to_bits(),
            reduce_qnh_to_station_pressure(29.92 * crate::constants::HPA_PER_INHG, 1524.0)
                .to_bits()
        );
        assert_eq!(presence, StationAtmospherePresence::new(false, true));
        let (air, presence) = lead_station_air(
            None,
            None,
            None,
            Some(10.0),
            Some(PressureReferenceMode::Qnh),
            false,
        );
        assert_eq!(air.pressure.to_bits(), 1013.25_f64.to_bits());
        assert_eq!(presence, StationAtmospherePresence::NEITHER);
    }

    #[wasm_bindgen_test]
    fn estimate_bc_never_reduces_an_omitted_pressure() {
        for (altitude, imperial) in [(5000.0, true), (10.0, false)] {
            let (air, presence) = estimate_bc_station_air(
                None,
                None,
                50.0,
                altitude,
                Some(PressureReferenceMode::Qnh),
                imperial,
            );
            assert_eq!(air.pressure.to_bits(), 1013.25_f64.to_bits(), "{altitude}");
            assert_eq!(presence, StationAtmospherePresence::NEITHER);
        }
        let (air, presence) = estimate_bc_station_air(
            Some(59.0),
            Some(29.92),
            50.0,
            5000.0,
            Some(PressureReferenceMode::Qnh),
            true,
        );
        assert_eq!(
            air.pressure.to_bits(),
            reduce_qnh_to_station_pressure(29.92 * crate::constants::HPA_PER_INHG, 1524.0)
                .to_bits()
        );
        assert_eq!(air.temperature.to_bits(), 15.0_f64.to_bits());
        assert_eq!(presence, StationAtmospherePresence::BOTH);
    }

    fn field(v: &wasm_bindgen::JsValue, key: &str) -> f64 {
        js_sys::Reflect::get(v, &key.into())
            .unwrap()
            .as_f64()
            .unwrap()
    }

    #[wasm_bindgen_test]
    fn calculator_sends_temperature_and_pressure_only_when_set() {
        let never_set = Calculator::new()
            .set_altitude(500.0)
            .set_zero_range(100.0)
            .calculate_trajectory(600.0)
            .unwrap();
        // The terminal with both flags omitted, read at the same point the Calculator reads.
        let doc = json(
            "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --drag-model G1 --max-range 600 \
             --humidity 50 --altitude 500 --sight-height 2 --auto-zero 100 -o json",
        );
        let point = doc["trajectory"]
            .as_array()
            .unwrap()
            .iter()
            .min_by_key(|p| ((p["range_yards"].as_f64().unwrap() - 600.0).abs() * 100.0) as i64)
            .unwrap()
            .clone();
        assert_eq!(
            field(&never_set, "velocity_fps").to_bits(),
            point["velocity_fps"].as_f64().unwrap().to_bits()
        );
        let typed = Calculator::new()
            .set_altitude(500.0)
            .set_zero_range(100.0)
            .set_pressure(29.92)
            .calculate_trajectory(600.0)
            .unwrap();
        assert_ne!(
            field(&typed, "velocity_fps").to_bits(),
            field(&never_set, "velocity_fps").to_bits(),
            "a set pressure is a reading"
        );
    }
}
