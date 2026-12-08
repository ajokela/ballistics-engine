//! # Ballistics Engine
//!
//! High-performance ballistics trajectory calculation engine with comprehensive physics modeling.
//!
//! ## Interactive Web Demo
//!
//! Try the ballistics engine directly in your browser at [https://ballistics.rs/](https://ballistics.rs/)
//!
//! ## Features
//!
//! - Professional-grade trajectory calculations with multiple drag models
//! - Advanced physics including spin drift, Coriolis effect, and Magnus force
//! - Monte Carlo simulations for uncertainty analysis
//! - WebAssembly support for browser-based applications
//! - FFI bindings for iOS and Android development
//!
//! ## Station air on every surface
//!
//! A station pressure must be finite and positive, a station altitude finite, and a
//! temperature finite and above absolute zero. A density altitude must be finite and resolve
//! to a station that can exist. [`RelativeHumidity`] applies the sensor band; [`StationAir`]
//! checks the combined air. CLI flags (including the zero day), CSV columns, saved profiles,
//! the browser terminal, C FFI, bridge cards and truing, solve-json and MCP share these rules.
//! No surface adds a narrower weather range. A file format can: `profile.export_a7p` keeps
//! the `.a7p` format's -100..100 °C and 300..1500 hPa bounds.
//!
//! [`atmosphere::pressure_altitude_m`] walks the same ICAO layers as [`air_at`] outside
//! the troposphere band. [`atmosphere::nws_pressure_altitude_ft`] continues the NWS
//! troposphere formula everywhere, and [`atmosphere::faa_rule_density_altitude_ft`] keeps
//! that continuation so density-altitude entry remains its inverse. The bridge reports
//! the layered pressure altitude and both FAA and density-matched altitudes wherever they land.
//!
//! [`AtmosphereError::refusal_in`] and [`AtmosphereError::temperature_refusal_from`] let a
//! boundary name the originating flag, CSV column, profile field or request member in its
//! own units, including a refusal discovered aloft. [`StationOrigin`] retains independent
//! temperature and pressure sources; a QNH is quoted as sent with its reduced pressure.
//! The JSON C bridge carries the request field path. Scalar and struct C APIs keep their
//! existing NULL, NaN or status failure signals.

// Re-export the main types and functions
pub use atmosphere::{
    air_at, resolve_station_conditions_with_presence, AirField, AirRefusal, AirSpelling,
    AltitudeUnit, AtmoSegment, AtmoSock, AtmosphereError, AtmosphereErrorReason,
    FlightAboveAtmosphere, KernelAtmosphere, LocalAir, RelativeHumidity, StationAir,
    StationAtmospherePresence, StationOrigin, StationPressureOrigin, StationReading,
    StationTemperatureOrigin, DEFAULT_HUMIDITY_PERCENT, HUMIDITY_SENSOR_TOLERANCE_PERCENT,
};
pub use cli_api::{
    calculate_zero_angle, calculate_zero_angle_with_conditions,
    calculate_zero_angle_with_resolved_conditions, calculate_zero_angle_with_station_presence,
    calculate_zero_range_from_angle_with_conditions,
    calculate_zero_range_from_angle_with_resolved_conditions,
    calculate_zero_range_from_angle_with_station_presence, estimate_bc_fit,
    estimate_bc_fit_with_station_presence, estimate_bc_from_trajectory,
    interpolate_powder_temp_curve, resolve_powder_adjusted_velocity, run_monte_carlo,
    run_monte_carlo_adaptive_seeded, run_monte_carlo_adaptive_seeded_with_station_presence,
    run_monte_carlo_with_direction_std_dev, run_monte_carlo_with_station_presence,
    run_monte_carlo_with_wind, run_monte_carlo_with_wind_and_direction_std_dev,
    run_monte_carlo_with_wind_and_direction_std_dev_seeded, AdaptiveMcReportV1,
    AtmosphericConditions, BallisticInputs, BallisticsError, BcEstimate, BcFitMode,
    BcReferenceStandard, DropsReference, McConvergence, McStopReason, MonteCarloParams,
    MonteCarloResults, TrajectoryPoint, TrajectoryResult, TrajectorySolver, WindConditions,
    ZeroCrossings, DEFAULT_HIT_RADIUS_M, MAX_TRAJECTORY_POINTS, MC_ADAPTIVE_ASSUMPTIONS_V1,
    MC_ADAPTIVE_METHOD_V1, MC_ADAPTIVE_SCHEMA_VERSION_V1, TARGET_NOT_REACHED_SENTINEL_M,
    ZERO_RANGE_FROM_ANGLE_MAX_RANGE_M,
};
pub use drag_model::DragModel;
pub use mc_stats::{wilson_interval, ConfidenceLevel};
pub use moving_target::{
    calculate_lead, calculate_lead_with_station_presence, lead_from_tof, mover_ring,
    LeadComponents, LeadError, LeadSolution,
};
pub use solve_json::{
    decode_solve_request_v1, ResolvedSolveRequestV1, SolveErrorCodeV1, SolveErrorEnvelopeV1,
    SolveRequestV1, SolveSuccessV1, MAX_SOLVE_JSON_SAMPLES_V1, SOLVE_JSON_SCHEMA_VERSION_V1,
};
pub use solve_v1::solve_v1;
pub use trajectory_observation::{
    TrajectoryObservation, TrajectoryObservationError, TrajectoryObservationFlag,
    TrajectoryTermination,
};
pub use trajectory_sampling::MAX_TRAJECTORY_SAMPLES;

// Module declarations
pub mod cli_api;
// MBA-1375: deterministic reference-family BC conversion and banded least-squares family
// recommendation, shared by native and WASM front ends. Pure table math; no filesystem I/O.
pub mod bc_conversion;
mod drag_model;
mod gravity;
pub mod moving_target;
// The C ABI. Gated behind the default-on `ffi` feature so a binary that links two versions of
// this crate can disable it on one edge and avoid duplicate #[no_mangle] symbols.
#[cfg(feature = "ffi")]
pub mod ffi;
pub mod solve_json;
pub mod solve_v1;
// 0.33.0 decision-support Task 2: reverse conversion from a resolved request back into a
// solvable one (`impl From<&ResolvedSolveRequestV1> for SolveRequestV1`), the direction the
// perturbation kernel needs to take a resolved request, change one input, and re-solve. No
// public items of its own -- the trait impl is usable wherever solve_json's public types are.
mod request_roundtrip;
pub mod terminal_plot;
// MBA-1343: multi-observation velocity/BC truing core, shared by the CLI and the WASM terminal.
pub mod truing;
// MBA-1346: observation-range experiment design for identifiable MV/BC truing.
pub mod truing_plan;
// MBA-1353: opt-in uncertainty-aware joint MV/BC truing.
pub mod truing_uncertainty;
// MBA-1357: Mach-keyed DSF (drop-scale-factor) truing table — a drop-only post-processing
// correction applied to a solved TrajectoryResult. No feature gate: must compile for wasm32;
// fs-free (profile persistence lives in main.rs).
pub mod truing_dsf;
// MBA-1392: back-solve the effective crosswind from an observed horizontal miss (wind-call
// truing). Carries its own shared table/JSON/CSV formatter so the native CLI and the WASM
// terminal render identical bytes. No feature gate: must compile for wasm32.
pub mod truing_wind;
// Task 6 (truing JSON bridge): the tall-target correction-factor arithmetic, extracted out
// of the CLI's `Commands::TallTarget` arm so the CLI and a future bridge command share one
// implementation. No feature gate: must compile for wasm32; fs-free (the CLI keeps its
// println! formatting, only the arithmetic and validation moved here).
pub mod truing_service;
// MBA-1349: robust hold corridors across named segmented-wind scenarios. No feature gate:
// must compile for wasm32 (the CLI surface is native-only this train, but the core and its
// shared formatter are ready for the WASM follow-up); fs-free — file reading stays in
// main.rs, this module parses TEXT.
pub mod wind_scenarios;
// MBA-1361: reticle schema, parametric generators, and the hold-point-in-reticle API,
// shared by the CLI, the WASM terminal and the FFI. No feature gate: must compile for
// wasm32; pure math + serde, no I/O (file reading stays in main.rs/wasm.rs).
pub mod reticle;
// MBA-1440: import Bero's "Ventum" reticle spec into `reticle::ReticleDescription` so a
// reticle drawn in that tool can be hold-solved by `reticle::hold_point_in_reticle`. Pure
// transform + serde, no I/O; must compile for wasm32. Reached through the CLI's
// `reticle import` and the bridge's `reticle.import`; not through solve-json, the WASM
// terminal or the C ABI.
pub mod reticle_import;
// MBA-1545: named reticles by id — the per-vendor catalog `reticle`'s header defers
// to, kept in its own module so that module's "no vendor reticle catalog" statement
// stays true of the module it was made about. Provenance per entry is mandatory.
pub mod reticle_catalog;
// Cleanroom import of the third-party `.reticle` XML drawing format into
// `reticle::ReticleDescription`, the sibling of `reticle_import` for a format that is a
// picture rather than a mark list: its `<bdc>` entries are the holds, its `<elements>`
// drawing is dropped (and counted, so the rule is visible). Pure transform, no I/O; must
// compile for wasm32. Reached only through the bridge's `reticle.import`; not through the
// CLI, solve-json, the WASM terminal or the C ABI.
pub mod reticle_document_import;
// MBA-1343 Phase B: WEZ (`monte-carlo --wez`) sweep core, shared by the CLI and the WASM terminal.
pub mod wez;
// One grammar for every target-size input (WEZ --target-size and the --target of
// hold-corridor/error-budget/tolerance): WxH, rect:WxH, circle:DIAMETER. No feature gate.
pub mod target_shape;
// MBA-1355: turret adjustment-unit conversions (SMOA/IPHY/clicks) and click-value parsing,
// shared by the CLI and the WASM terminal. No feature gate: must compile for wasm32.
pub mod adjustment;
// MBA-1409: cleanroom `.drg` (Doppler drag-curve text file) parser, shared by the CLI and
// the WASM terminal. No feature gate: must compile for wasm32; parses TEXT only (no
// std::fs — file I/O stays in main.rs/wasm.rs).
pub mod drag_file;
// MBA-1372: SAAMI free-recoil momentum-balance calculator, shared by the CLI and the
// WASM terminal. No feature gate: must compile for wasm32; pure math, no I/O.
pub mod recoil;
// MBA-1372: power-factor arithmetic and per-organization (USPSA/IDPA/SASS) rulebook
// pass/fail thresholds, shared by the CLI and the WASM terminal. No feature gate: must
// compile for wasm32; pure math + a data table, no I/O.
pub mod power_factor;
// `come-ups`, `range-table`, `compare` and `stability`, solved and printed once for both
// terminals (the CLI and the browser terminal), plus the list of every CLI subcommand and
// whether the browser terminal runs it. No feature gate: compiles for wasm32.
pub mod terminal_commands;
pub mod trajectory_observation;
#[cfg(target_arch = "wasm32")]
pub mod wasm;
#[cfg(test)]
mod wasm_tests;
// The 0.50.0 humidity work's byte-identity pins for the pub(crate) gravity-aware entry points,
// beside the public-API pins in tests/humidity_byte_identity.rs.
#[cfg(test)]
mod humidity_byte_identity_tests;
// MBA-154: Make constants public for ballistics_rust wrapping
pub mod atmosphere;
// `atmosphere.density_altitude`: describe an atmosphere the way a solve resolves it.
// Unconditional -- pure arithmetic over the solve-json schema, so it exists on every
// target the bridge does, including wasm32, which has no PDF card.
pub mod atmosphere_service;
pub mod constants;
pub mod drag;
pub mod wind;
// MBA-153: Make wind_shear public for ballistics_rust wrapping
pub mod wind_shear;
// MBA-154: Make derivatives public for ballistics_rust wrapping
pub mod derivatives;
pub mod trajectory_sampling;
// MBA-154: Make fast_trajectory public for ballistics_rust wrapping
pub mod fast_trajectory;
// MBA-155: Add advanced integration methods (RK4, RK45)
pub mod trajectory_integration;
// MBA-149 Phase 5 Priority 2: Export enhanced spin_drift
pub mod pitch_damping;
pub mod spin_decay;
pub mod spin_drift;
pub mod spin_drift_advanced;
// MBA-149 Phase 5 Priority 2: Export enhanced precession_nutation
pub mod precession_nutation;
// MBA-153: Make aerodynamic_jump public for ballistics_rust wrapping
pub mod aerodynamic_jump;
// MBA-149 Phase 5 Priority 2: Export enhanced angle_calculations
pub mod angle_calculations;
pub mod transonic_drag;
// MBA-153: Make reynolds public for ballistics_rust wrapping
pub mod reynolds;
// MBA-149 Phase 5 Priority 2: Export enhanced form_factor
pub mod form_factor;
// MBA-153: Make monte_carlo public for ballistics_rust wrapping
pub mod bc_estimation;
pub mod cluster_bc;
// MBA-1352 Task 2: Monte Carlo hit-statistics foundation -- Welford streaming moments and
// fixed-n Wilson score intervals. The anytime-valid confidence sequence (Task 3) extends this
// module. No feature gate: must compile for wasm32; pure std math, no randomness.
pub mod mc_stats;
pub mod monte_carlo;
pub mod stability;
pub mod stability_advanced;
// 0.33.0 decision-support Phase 1: shared input taxonomy for perturbation kernel and
// uncertainty propagation. No feature gate: must compile for wasm32 (pure data + serde).
pub mod perturbation;
// MBA-1345: explain why two fully resolved solve results differ, by symmetric counterfactual
// swap of each input group (built on `perturbation`'s Tasks 5-8 kernel). No feature gate: must
// compile for wasm32 (depends only on perturbation/solve_json/solve_v1, all unconditional).
pub mod explain;
// MBA-1347: erf/erfc/normal_cdf for hit-probability integration (mass of a bivariate
// normal over a target). In-crate rather than a dependency: the crate ships to thirteen
// platforms including big-endian MIPS and wasm32 and already hand-rolls its statistical
// constants. No feature gate: must compile for wasm32; pure std float math, no I/O.
pub mod special;
// 0.33.0 decision-support Task 10, MBA-1347: propagate declared per-input uncertainty to
// impact covariance via the perturbation kernel's central differences, and rank sources by
// variance share into a measurement-priority report. Built on `perturbation` (Tasks 5-8) and
// reuses `truing_uncertainty::Symmetric2` for the 2x2 covariance/eigenvalue arithmetic. No
// feature gate: must compile for wasm32 (depends only on perturbation/solve_json/
// truing_uncertainty, all unconditional).
pub mod error_budget;
// 0.33.0 decision-support Task 12, MBA-1350: one-variable tolerance envelopes -- how far a
// single input may drift from its own current value before the impact leaves an explicit
// target, by monotone bisection outward from the nominal (`perturbation::bisect_axis`, Task 7).
// Reuses `error_budget::TargetGeometryV1` and its unavailable-axis classification verbatim. No
// feature gate: must compile for wasm32 (depends only on perturbation/error_budget/solve_json,
// all unconditional).
pub mod tolerance;
// 0.33.0 decision-support Task 3, MBA-1348: turret + reticle geometry model (click
// detents/revolutions, zero stop, travel limits, current turret state, reticle hold
// bounds) that a later dial/hold/hybrid engagement planner will read. Pure data +
// validation; no feature gate: must compile for wasm32 (depends only on `adjustment`,
// itself unconditional).
pub mod optic;
// 0.33.0 decision-support Task 8: `HoldCurve`, the drop-vs-range interpolation core shared
// by `mark-to-range`, `bdc-match`, `optimal-zero` and `reticle hold --range`, promoted out of
// the CLI binary (together with the sampled-trajectory helpers it solves through) so the
// range-card work its own doc comment already nominates can reuse it as a library dependency.
// No feature gate: must compile for wasm32 (pure math over already-resolved inputs; no fs, no
// clap -- CLI argument resolution stays in `main.rs`).
pub mod card_service;
pub mod hold_curve;
// 0.33.0 decision-support Task 9: `CardRow`, the shared display-ready row type behind the
// come-ups/range-table/wind-card/compare CLI surfaces, replacing four function-local row
// structs that each said the same thing a different way. Pure data; no feature gate: must
// compile for wasm32 (no fs, no clap, no pdf -- those stay in main.rs). Task 10 rewrites the
// PDF dope card on `&[CardRow]`; Task 11 grows an adaptive-card engine here.
pub mod card;
// 0.33.0 decision-support Task 10: the PDF dope card, promoted out of the `ballistics`
// binary (it was `mod pdf_dope_card;`, private to `main.rs`) so it can consume
// `card::CardRow` directly instead of its own `DopeCardRow { range_yd: u32, .. }` -- that
// u32-yards field couldn't express the non-integer ranges Task 11's adaptive card engine
// produces. Feature-gated (unlike `card`): pulls in `printpdf` (PDF generation) and `dirs`
// (font-file lookup), neither wasm32-safe nor free -- `pdf` is on by default but the
// wasm32 build always passes `--no-default-features`.
#[cfg(feature = "pdf")]
pub mod pdf_dope_card;

// Online mode: HTTP client for online API (feature-gated)
#[cfg(feature = "online")]
pub mod api_client;

#[cfg(feature = "online")]
pub mod credentials;

// BC5D table auto-download (feature-gated)
#[cfg(feature = "online")]
pub mod bc_table_download;

// What keeps this package's tests off the network and out of the user's home directory: the
// CLI and the library ask it for the home and cache directories and before every request.
#[cfg(any(feature = "online", feature = "pdf", feature = "cli"))]
#[doc(hidden)]
pub mod harness_guard;

// BC correction table for offline mode
pub mod bc_table;

// 5D BC correction tables (caliber-specific, ML-derived)
pub mod bc_table_5d;

// Saved-profile data model (ProfileData & friends), moved from main.rs so the bridge's
// profile.validate/profile.normalize/profile.import_a7p commands and the CLI share one
// serde wire shape. No feature gate: must compile for wasm32; fs-free (profile
// persistence and unit conversion of loaded profiles stay in main.rs).
pub mod profile;

// Import of third-party ballistic profile files (.a7p), feature-gated
#[cfg(feature = "profile-import")]
pub mod profile_import;

// MBA-1556: the outbound direction — ProfileData -> .a7p — with the list of every
// ProfileData field the format cannot carry. Its own feature because writing a
// third-party format is a separate capability from reading one; it implies
// `profile-import`, whose MD5 envelope helper (`wrap_payload`) it shares so both
// directions agree on the envelope by construction rather than by review.
#[cfg(feature = "profile-export")]
pub mod profile_export;

// Versioned JSON command bridge for embedded (mobile/FFI) consumers
#[cfg(feature = "bridge")]
pub mod bridge;

// Internal type alias for compatibility
pub(crate) type InternalBallisticInputs = BallisticInputs;

// BC segment data for velocity-dependent BC
#[derive(Debug, Clone)]
pub struct BCSegmentData {
    pub velocity_min: f64,
    pub velocity_max: f64,
    pub bc_value: f64,
}
