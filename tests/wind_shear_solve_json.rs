//! `effects.wind_shear_model` on the solve-json v1 wire (0.36.0).
//!
//! The engine has modelled altitude-dependent wind since MBA-728, and the CLI
//! (`--enable-wind-shear --wind-shear-model ...`) and the C ABI both reach it. The JSON solve
//! path — the mobile embedding surface — hard-coded `enable_wind_shear: false` instead, so an
//! app built on it had no shear at all. This pins the wire contract that closes that gap:
//!
//!   (a) omitting the field is byte-identical to every pre-0.36.0 response, echo included:
//!       the key does not appear anywhere in the envelope;
//!   (b) an explicit `"none"` solves identically to omitting it — the one state that must
//!       NOT quietly become power-law shear, because `cli_api`'s shear branch maps every
//!       unrecognized model name (including `"none"`) to the power law, so deriving
//!       `enable_wind_shear` from the model rather than carrying a separate flag is what
//!       keeps that state unreachable;
//!   (c) every model is applied and echoed back in its canonical spelling: `"ekman_spiral"`
//!       (0.52.0: needs `atmosphere.latitude_rad`) is `"logarithmic"` inside the surface layer
//!       and turns the wind above it, and `"custom_layers"` (0.52.0) flies `wind.layers` as
//!       the wind; until 0.52.0 the first flew unsheared and the second was refused;
//!   (d) the shear actually MOVES the numbers: on a lofted shot the terminal windage shifts
//!       by tens of percent, and the logarithmic and power-law profiles differ from each
//!       other, so this cannot pass on a field that merely parses;
//!   (e) an unknown model is a structured `invalid_value` at the exact path, never a silent
//!       fall back to no shear — the failure mode this whole feature exists to avoid;
//!   (f) the model survives the resolved-request round trip;
//!   (g) downrange segments plus shear is a `conflicting_fields` error, matching the CLI and
//!       WASM front ends: the solver's wind sock takes precedence over its shear branch, so
//!       accepting the pair would drop the shear while still echoing a model as applied.

use ballistics_engine::solve_json::{
    decode_solve_request_v1, ResolvedWindV1, SolveRequestV1, SolveSuccessV1, WindLayerV1,
    WindShearModelV1,
};
use ballistics_engine::solve_v1;
use std::f64::consts::FRAC_PI_2;

/// A flat 900 m shot: the boundary-layer ratio is floored at 1.0 below the 10 m
/// meteorological reference height, so this trajectory is deliberately one where shear is
/// inert. Used for the contract-shape assertions, never for the "numbers move" one.
fn flat_request_json(effects: &str) -> String {
    format!(
        r#"{{
            "schema_version": 1,
            "projectile": {{"mass_kg": 0.01134, "diameter_m": 0.00782, "length_m": 0.0338,
                            "drag_model": "G7", "ballistic_coefficient": 0.243}},
            "rifle": {{"muzzle_velocity_mps": 823.0, "sight_height_m": 0.0381}},
            "shot": {{"max_range_m": 900.0, "zero_distance_m": 100.0}},
            "atmosphere": {{"altitude_m": 0.0, "temperature_k": 288.15, "pressure_pa": 101325.0,
                            "relative_humidity": 0.5}},
            "wind": {{"speed_mps": 4.4704, "direction_from_rad": 1.5707963267948966}},
            "solver": {{}},
            "effects": {{{effects}}},
            "sampling": {{"interval_m": 100.0}}
        }}"#
    )
}

/// A lofted 2500 m shot whose apex is ~186 m above the muzzle, well clear of the 10 m
/// reference height, so the boundary-layer profile is genuinely engaged. `muzzle_angle_rad`
/// is supplied directly (no zero search) to keep the launch angle identical across models —
/// otherwise a re-converged zero would confound the comparison.
fn lofted_request_json(effects: &str) -> String {
    format!(
        r#"{{
            "schema_version": 1,
            "projectile": {{"mass_kg": 0.01134, "diameter_m": 0.00782, "length_m": 0.0338,
                            "drag_model": "G7", "ballistic_coefficient": 0.243}},
            "rifle": {{"muzzle_velocity_mps": 823.0, "sight_height_m": 0.0381}},
            "shot": {{"max_range_m": 2500.0, "muzzle_angle_rad": 0.15,
                      "ground_threshold_m": -2000.0}},
            "atmosphere": {{"altitude_m": 0.0, "temperature_k": 288.15, "pressure_pa": 101325.0,
                            "relative_humidity": 0.5}},
            "wind": {{"speed_mps": 4.4704, "direction_from_rad": 1.5707963267948966}},
            "solver": {{}},
            "effects": {{{effects}}},
            "sampling": {{"interval_m": 250.0}}
        }}"#
    )
}

fn solve(json: &str) -> SolveSuccessV1 {
    let request = decode_solve_request_v1(json).expect("request must decode");
    solve_v1(request).expect("request must solve")
}

fn model_clause(model: &str) -> String {
    format!(r#""wind_shear_model": "{model}""#)
}

// (a) + (b)
#[test]
fn omitted_field_is_byte_identical_and_explicit_none_solves_the_same() {
    let omitted = solve(&flat_request_json(""));

    // The echo is absent, and so is any trace of the key anywhere in the envelope: a
    // response to a request written before this field existed serializes exactly as it did.
    assert!(omitted.resolved_request.effects.wind_shear_model.is_none());
    let omitted_wire = serde_json::to_string(&omitted).unwrap();
    assert!(
        !omitted_wire.contains("wind_shear_model"),
        "omitting the field must leave the whole envelope byte-identical to pre-0.36.0, \
         including the resolved echo"
    );

    // An explicit "none" differs from omission ONLY by that echo. This is the assertion that
    // would fail if `enable_wind_shear` were set true alongside a "none" model name, because
    // cli_api's shear branch would then quietly run the power law.
    let mut explicit_none = solve(&flat_request_json(&model_clause("none")));
    assert_eq!(
        explicit_none.resolved_request.effects.wind_shear_model,
        Some(WindShearModelV1::None)
    );
    explicit_none.resolved_request.effects.wind_shear_model = None;
    assert_eq!(
        serde_json::to_string(&explicit_none).unwrap(),
        omitted_wire,
        "explicit \"none\" must solve identically to omitting the field, differing only in \
         the resolved echo of the field itself"
    );
}

/// A request with `atmosphere`'s and `wind`'s members as given, otherwise
/// [`lofted_request_json`]'s (`max_range_m` and `muzzle_angle_rad` as given).
fn request_json(
    max_range_m: f64,
    muzzle_angle_rad: f64,
    atmosphere: &str,
    wind: &str,
    effects: &str,
) -> String {
    format!(
        r#"{{
            "schema_version": 1,
            "projectile": {{"mass_kg": 0.01134, "diameter_m": 0.00782, "length_m": 0.0338,
                            "drag_model": "G7", "ballistic_coefficient": 0.243}},
            "rifle": {{"muzzle_velocity_mps": 823.0, "sight_height_m": 0.0381}},
            "shot": {{"max_range_m": {max_range_m}, "muzzle_angle_rad": {muzzle_angle_rad},
                      "ground_threshold_m": -2000.0}},
            "atmosphere": {{"altitude_m": 0.0, "temperature_k": 288.15, "pressure_pa": 101325.0,
                            "relative_humidity": 0.5{atmosphere}}},
            "wind": {{{wind}}},
            "solver": {{}},
            "effects": {{{effects}}},
            "sampling": {{"interval_m": 100.0}}
        }}"#
    )
}

const CROSSWIND: &str = r#""speed_mps": 4.4704, "direction_from_rad": 1.5707963267948966"#;
const HEADWIND: &str = r#""speed_mps": 4.4704, "direction_from_rad": 0.0"#;
const NORTH: &str = r#", "latitude_rad": 0.7853981633974483"#;
const SOUTH: &str = r#", "latitude_rad": -0.7853981633974483"#;

/// A flat 900 m shot at 0.2 degrees: inside the surface layer all the way.
fn flat(atmosphere: &str, wind: &str, effects: &str) -> String {
    request_json(900.0, 0.0035, atmosphere, wind, effects)
}

/// A 0.15 rad 2500 m shot: apex about 186 m, above the 104.5 m surface layer of a 10 mph wind
/// at 45 degrees.
fn lofted(atmosphere: &str, wind: &str, effects: &str) -> String {
    request_json(2500.0, 0.15, atmosphere, wind, effects)
}

fn error_of(json: &str) -> serde_json::Value {
    let error = match decode_solve_request_v1(json) {
        Err(error) => error,
        Ok(request) => solve_v1(request).expect_err("the request must be refused"),
    };
    serde_json::to_value(&error).unwrap()["error"].clone()
}

// (c)
#[test]
fn every_accepted_model_is_applied_and_echoed_canonically() {
    for (requested, expected, atmosphere, wind) in [
        ("none", WindShearModelV1::None, "", CROSSWIND),
        ("logarithmic", WindShearModelV1::Logarithmic, "", CROSSWIND),
        ("power_law", WindShearModelV1::PowerLaw, "", CROSSWIND),
        (
            "ekman_spiral",
            WindShearModelV1::EkmanSpiral,
            NORTH,
            CROSSWIND,
        ),
        ("ekman", WindShearModelV1::EkmanSpiral, SOUTH, CROSSWIND),
        (
            "custom_layers",
            WindShearModelV1::CustomLayers,
            "",
            r#""layers": [{"height_m": 0.0, "speed_mps": 4.4704, "direction_from_rad": 1.57}]"#,
        ),
        (
            "custom",
            WindShearModelV1::CustomLayers,
            "",
            r#""layers": [{"height_m": 0.0, "speed_mps": 4.4704, "direction_from_rad": 1.57}]"#,
        ),
    ] {
        let success = solve(&flat(atmosphere, wind, &model_clause(requested)));
        assert_eq!(
            success.resolved_request.effects.wind_shear_model,
            Some(expected),
            "`{requested}` must be accepted and echoed as `{}`",
            expected.as_engine_str()
        );
        // The echo is what a front end reads to tell the user what took effect, so it has to
        // survive serialization as the canonical name too.
        let wire = serde_json::to_value(&success.resolved_request).unwrap();
        assert_eq!(
            wire["effects"]["wind_shear_model"],
            serde_json::Value::from(expected.as_engine_str()),
            "`{requested}` must serialize as its canonical spelling"
        );
        assert!(
            !success
                .warnings
                .iter()
                .any(|w| w.code == "wind_shear_model_not_modeled"),
            "`{requested}` must not carry the retired not-modeled warning"
        );
    }
}

/// The Ekman spiral is the logarithmic profile inside the surface layer, bit for bit: a flat
/// shot flies identically. Above it the wind turns: veering north of the equator, so a
/// headwind aloft comes from the right and pushes the bullet left (negative windage), and
/// backing south of it, pushing it right by the same amount. Until 0.52.0 it flew unsheared.
#[test]
fn the_ekman_spiral_is_logarithmic_flat_and_turns_aloft() {
    let logarithmic = solve(&flat("", CROSSWIND, &model_clause("logarithmic"))).samples;
    for latitude in [NORTH, SOUTH] {
        let ekman = solve(&flat(latitude, CROSSWIND, &model_clause("ekman_spiral"))).samples;
        assert_eq!(ekman, logarithmic, "{latitude}");
    }

    // A zeroed request too: the zero search keeps the latitude the model needs.
    let zeroed_log = solve(&flat_request_json(&model_clause("logarithmic")));
    let zeroed_ekman = solve(&flat_request_json(&model_clause("ekman_spiral")).replace(
        r#""relative_humidity": 0.5"#,
        &format!(r#""relative_humidity": 0.5{NORTH}"#),
    ));
    assert_eq!(zeroed_ekman.samples, zeroed_log.samples);
    assert_eq!(
        zeroed_ekman.resolved_request.shot.muzzle_angle_rad,
        zeroed_log.resolved_request.shot.muzzle_angle_rad
    );

    let windage = |atmosphere: &str, model: &str| {
        solve(&lofted(atmosphere, HEADWIND, &model_clause(model)))
            .samples
            .last()
            .unwrap()
            .windage_m
    };
    let unsheared = windage(NORTH, "none");
    let log = windage(NORTH, "logarithmic");
    let north = windage(NORTH, "ekman_spiral");
    let south = windage(SOUTH, "ekman_spiral");
    assert!(
        north < unsheared - 0.5 && south > unsheared + 0.5,
        "north {north}, south {south}, unsheared {unsheared}, logarithmic {log}"
    );
    assert!(
        ((north - unsheared) + (south - unsheared)).abs() < 1e-6,
        "north {north}, south {south}"
    );
}

fn layer(height_m: f64, speed_mps: f64, direction_from_rad: f64) -> String {
    format!(
        r#"{{"height_m": {height_m}, "speed_mps": {speed_mps}, "direction_from_rad": {direction_from_rad}}}"#
    )
}

/// `wind.layers` are the wind: one layer flies as the same constant wind entered as a speed and
/// a direction; two are interpolated between their heights and held beyond them, in either
/// order, and echoed sorted by height.
#[test]
fn custom_layers_are_the_wind() {
    let custom = model_clause("custom_layers");
    let constant = solve(&lofted("", CROSSWIND, "")).samples;
    let one = solve(&lofted(
        "",
        &format!(r#""layers": [{}]"#, layer(40.0, 4.4704, FRAC_PI_2)),
        &custom,
    ));
    assert_eq!(one.samples, constant);

    let (low, high) = (layer(0.0, 2.0, FRAC_PI_2), layer(150.0, 8.0, FRAC_PI_2));
    let ascending = solve(&lofted(
        "",
        &format!(r#""layers": [{low}, {high}]"#),
        &custom,
    ));
    let descending = solve(&lofted(
        "",
        &format!(r#""layers": [{high}, {low}]"#),
        &custom,
    ));
    assert_eq!(ascending.samples, descending.samples);
    let ResolvedWindV1::Layered(echo) = &descending.resolved_request.wind else {
        panic!(
            "layered echo expected: {:?}",
            descending.resolved_request.wind
        );
    };
    assert_eq!(
        echo.layers,
        vec![
            WindLayerV1 {
                height_m: 0.0,
                speed_mps: 2.0,
                direction_from_rad: FRAC_PI_2
            },
            WindLayerV1 {
                height_m: 150.0,
                speed_mps: 8.0,
                direction_from_rad: FRAC_PI_2
            },
        ]
    );
    // Held at 2 m/s near the ground and rising to 8 m/s aloft: more than 2 m/s throughout.
    let calm_low = solve(&lofted(
        "",
        &format!(r#""layers": [{}]"#, layer(0.0, 2.0, FRAC_PI_2)),
        &custom,
    ));
    let windage = |s: &SolveSuccessV1| s.samples.last().unwrap().windage_m;
    assert!(windage(&ascending) < windage(&calm_low) - 1.0);
}

#[test]
fn what_the_models_need_is_refused_at_its_path() {
    let custom = model_clause("custom_layers");
    let one_layer = format!(r#""layers": [{}]"#, layer(0.0, 4.0, 1.0));
    for (json, code, path, says) in [
        (
            lofted("", CROSSWIND, &model_clause("ekman_spiral")),
            "invalid_value",
            "$.atmosphere.latitude_rad".to_string(),
            "needs atmosphere.latitude_rad",
        ),
        (
            lofted(
                r#", "latitude_rad": 0.05"#,
                CROSSWIND,
                &model_clause("ekman"),
            ),
            "invalid_value",
            "$.atmosphere.latitude_rad".to_string(),
            "at least 5 degrees from the equator",
        ),
        (
            lofted("", CROSSWIND, &custom),
            "invalid_value",
            "$.wind.layers".to_string(),
            "custom_layers",
        ),
        (
            lofted("", &one_layer, &model_clause("logarithmic")),
            "conflicting_fields",
            "$.wind.layers".to_string(),
            "custom_layers",
        ),
        (
            lofted("", &one_layer, ""),
            "conflicting_fields",
            "$.wind.layers".to_string(),
            "custom_layers",
        ),
        (
            lofted("", &format!(r#"{CROSSWIND}, {one_layer}"#), &custom),
            "conflicting_fields",
            "$.wind".to_string(),
            "layers",
        ),
        (
            lofted("", r#""layers": []"#, &custom),
            "invalid_value",
            "$.wind.layers".to_string(),
            "",
        ),
        (
            lofted(
                "",
                &format!(
                    r#""layers": [{}, {}]"#,
                    layer(20.0, 1.0, 0.0),
                    layer(20.0, 2.0, 0.0)
                ),
                &custom,
            ),
            "invalid_value",
            "$.wind.layers[1].height_m".to_string(),
            "",
        ),
        (
            lofted(
                "",
                &format!(r#""layers": [{}]"#, layer(-1.0, 1.0, 0.0)),
                &custom,
            ),
            "invalid_value",
            "$.wind.layers[0].height_m".to_string(),
            "",
        ),
        (
            lofted(
                "",
                &format!(r#""layers": [{}]"#, layer(1.0, -1.0, 0.0)),
                &custom,
            ),
            "invalid_value",
            "$.wind.layers[0].speed_mps".to_string(),
            "",
        ),
    ] {
        let error = error_of(&json);
        assert_eq!(error["code"], code, "{error}");
        let path_found = error["path"].as_str().map(str::to_string).or_else(|| {
            error["paths"]
                .as_array()
                .and_then(|paths| paths.first())
                .and_then(|p| p.as_str())
                .map(str::to_string)
        });
        assert!(
            path_found.as_deref().is_some_and(|p| p.starts_with(&path)),
            "{path}: {error}"
        );
        assert!(
            error["message"].as_str().unwrap_or_default().contains(says),
            "{says}: {error}"
        );
    }
}

// (d) The point of the whole feature: the numbers move.
#[test]
fn shear_moves_the_trajectory_on_a_lofted_shot() {
    let windage_at_terminal = |effects: &str| -> f64 {
        let success = solve(&lofted_request_json(effects));
        success.samples.last().expect("samples").windage_m
    };

    let unsheared = windage_at_terminal("");
    let power_law = windage_at_terminal(&model_clause("power_law"));
    let logarithmic = windage_at_terminal(&model_clause("logarithmic"));

    // Shear only ever increases the operative wind (the profile ratio is floored at 1.0), and
    // this crosswind pushes windage negative, so both sheared solves must be further from
    // zero than the unsheared one.
    for (name, sheared) in [("power_law", power_law), ("logarithmic", logarithmic)] {
        let shift = (sheared - unsheared).abs();
        assert!(
            shift > 1.0,
            "{name} shear must move terminal windage by more than a metre on a lofted shot, \
             got {sheared} vs unsheared {unsheared} (shift {shift} m)"
        );
        assert!(
            sheared.abs() > unsheared.abs(),
            "{name} shear can only increase the operative wind: {sheared} vs {unsheared}"
        );
    }

    // The two profiles are different physics and must not collapse onto one another — a
    // single shared code path that ignored the model name would pass everything above.
    assert!(
        (power_law - logarithmic).abs() > 1.0e-6,
        "the logarithmic and power-law profiles must produce different answers, got \
         {power_law} and {logarithmic}"
    );

    // A flat shot stays inside the boundary layer's floored region, so the same models are
    // correctly inert there. Pinned so a future change to the profile cannot start perturbing
    // ordinary flat-fire solves unnoticed.
    let flat_unsheared = solve(&flat_request_json("")).samples;
    let flat_sheared = solve(&flat_request_json(&model_clause("power_law"))).samples;
    assert_eq!(
        flat_unsheared, flat_sheared,
        "below the 10 m reference height the profile is floored at 1.0, so a flat-fire solve \
         must be unaffected"
    );
}

// (e)
#[test]
fn unknown_models_are_structured_errors_not_silent_fallbacks() {
    for bogus in ["gibberish", "", "POWER_LAW", "power-law"] {
        let error = decode_solve_request_v1(&flat_request_json(&model_clause(bogus)))
            .expect_err("an unknown wind_shear_model must be rejected");
        let rendered = serde_json::to_string(&error).unwrap();
        assert!(
            rendered.contains("invalid_value"),
            "`{bogus}` must be an invalid_value: {rendered}"
        );
        assert!(
            rendered.contains("$.effects.wind_shear_model"),
            "`{bogus}` must be reported at the exact request path: {rendered}"
        );
        assert!(
            [
                "none",
                "logarithmic",
                "power_law",
                "ekman_spiral",
                "custom_layers"
            ]
            .iter()
            .all(|name| rendered.contains(name)),
            "the error must list the accepted spellings so a typo is self-correcting: \
             {rendered}"
        );
    }

    // Wrong JSON type, same treatment.
    let error = decode_solve_request_v1(&flat_request_json(r#""wind_shear_model": true"#))
        .expect_err("a non-string wind_shear_model must be rejected");
    assert!(serde_json::to_string(&error)
        .unwrap()
        .contains("$.effects.wind_shear_model"));
}

// (f)
#[test]
fn the_model_survives_a_resolved_request_round_trip() {
    for (model, atmosphere, wind) in [
        ("none", "", CROSSWIND),
        ("logarithmic", "", CROSSWIND),
        ("power_law", "", CROSSWIND),
        ("ekman_spiral", NORTH, HEADWIND),
        (
            "custom_layers",
            "",
            r#""layers": [{"height_m": 90.0, "speed_mps": 6.0, "direction_from_rad": 1.2},
                          {"height_m": 3.0, "speed_mps": 2.0, "direction_from_rad": 1.5}]"#,
        ),
    ] {
        let first = solve(&lofted(atmosphere, wind, &model_clause(model)));
        let rebuilt: SolveRequestV1 = (&first.resolved_request).into();
        assert_eq!(
            rebuilt.effects.wind_shear_model, first.resolved_request.effects.wind_shear_model,
            "`{model}` must be carried onto the rebuilt request"
        );

        let second = solve_v1(rebuilt).expect("the rebuilt request must solve");
        assert_eq!(
            serde_json::to_value(&first.resolved_request).unwrap(),
            serde_json::to_value(&second.resolved_request).unwrap(),
            "`{model}`: the resolved request changed after a round trip"
        );
        assert_eq!(
            first.samples, second.samples,
            "`{model}`: re-solving a round-tripped request must reproduce the trajectory, \
             not silently drop the shear"
        );
    }

    // An omitted model round-trips as still omitted, rather than materializing an echo.
    let first = solve(&flat_request_json(""));
    let rebuilt: SolveRequestV1 = (&first.resolved_request).into();
    assert!(rebuilt.effects.wind_shear_model.is_none());
    let second = solve_v1(rebuilt).expect("solve");
    assert!(second.resolved_request.effects.wind_shear_model.is_none());
}

// (g)
#[test]
fn segmented_wind_and_shear_are_a_conflict_not_a_silently_dropped_model() {
    let segmented = |effects: &str| -> String {
        format!(
            r#"{{
                "schema_version": 1,
                "projectile": {{"mass_kg": 0.01134, "diameter_m": 0.00782, "length_m": 0.0338,
                                "drag_model": "G7", "ballistic_coefficient": 0.243}},
                "rifle": {{"muzzle_velocity_mps": 823.0, "sight_height_m": 0.0381}},
                "shot": {{"max_range_m": 900.0, "zero_distance_m": 100.0}},
                "atmosphere": {{}},
                "wind": {{"segments": [
                    {{"until_distance_m": 450.0, "speed_mps": 3.0, "direction_from_rad": 1.57}},
                    {{"until_distance_m": 900.0, "speed_mps": 6.0, "direction_from_rad": 1.57}}
                ]}},
                "solver": {{}},
                "effects": {{{effects}}},
                "sampling": {{"interval_m": 100.0}}
            }}"#
        )
    };

    for model in ["logarithmic", "power_law"] {
        let request = decode_solve_request_v1(&segmented(&model_clause(model)))
            .expect("the pair is structurally valid; it is refused semantically");
        let error = solve_v1(request).expect_err("segments plus shear must be refused");
        let rendered = serde_json::to_string(&error).unwrap();
        assert!(
            rendered.contains("conflicting_fields")
                && rendered.contains("$.effects.wind_shear_model"),
            "`{model}` with segments must be a conflicting_fields error at the model's path: \
             {rendered}"
        );
    }

    // Segments with no shear asked for stay valid, both omitted and explicitly "none".
    for effects in [String::new(), model_clause("none")] {
        let request = decode_solve_request_v1(&segmented(&effects)).expect("decode");
        solve_v1(request).expect("segmented wind without shear must still solve");
    }
}
