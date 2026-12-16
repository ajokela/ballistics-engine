# Changelog

All notable changes to the ballistics-engine project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.54.0] - 2026-12-12

### Changed

- **Below 1120 ft/s the Miller stability factor keeps its 1120 ft/s velocity term** (Miller
  2005; Courtney & Miller 2012). Through 0.53.0 the velocity term kept falling below the speed
  of sound, so a subsonic load read less stable than it is. A 300 BLK 220 gr, 1.5 in, 1:8 at
  1000 fps went from Sg 1.97 to 2.05 in `stability` (minimum twist 9.18 / 11.24 → 9.35 / 11.45
  in), and a 155 gr .308 at 900 fps from 0.97 to 1.04. The same Sg feeds Litz spin drift, the
  aerodynamic jump, the assumed twist and the in-flight Magnus term. For that 300 BLK load, 200
  yd spin drift goes 1.6529 → 1.6924 in, the jump in a 10 mph crosswind 0.8386 → 0.8545 in, and
  the twist assumed without `--twist-rate` 1:7.7 → 1:7.8. Supersonic launches are
  byte-identical, except under `--enable-magnus`, where the subsonic tail of a long flight moves
  in its last digits (.308 175 gr G7 at 1500 yd: drop 1316.0044 → 1316.0056 in).
- **The public jump helpers run the solver's jump model.** `calculate_aerodynamic_jump` and
  `calculate_crosswind_jump_sensitivity` ran a legacy heuristic that the solver does not use. A
  175 gr .308 at 2650 fps, 1:10, in a 10 mph crosswind read 0.070 MOA where the solver flies
  0.465 MOA (4.87 in at 1000 yd), and the old figure barely moved with twist. They now run
  Litz's estimator on the engine's Miller Sg: 0.618 / 0.477 / 0.353 MOA at 1:8 / 1:10 / 1:14,
  with the length estimated (1.222 in). The sensitivity goes from 0.0069 to 0.0477 MOA per mph.
  The `_for_bullet` variants take the bullet length and plastic tip and equal the solver to
  1e-12 (0.4649 MOA at 1:10 with 1.24 in). The old `spin_rate`, `barrel_length` and
  `initial_yaw` arguments are ignored.
- **`monte-carlo` prints its shortfall note only when most shots fall short**, as the 0.53.0
  entry said. It printed at any shortfall (notes at 0.9 %, 1.2 % and 6.3 % were seen). In an
  imperial run the note gives the bore height as 4.9 ft, and the `--bore-height` warning gives
  feet (it printed `1270 m`).

### Breaking (Rust API)

- **New public fields** (struct literals must add them):
  `BallisticInputs::plastic_tip_length` (metres, 0 = none);
  `terminal_commands::StabilityRequest::plastic_tip_length`;
  `solve_json::{ProjectileV1, ResolvedProjectileV1}::plastic_tip_length_m`;
  `cli_api::TrajectoryResult::line_of_sight_crossings_m`;
  `trajectory_integration::TrajectoryParams::plastic_tip_length` (metres, 0 = none);
  `profile::ProfileData::plastic_tip_length`;
  `monte_carlo::RadialDispersion` gains `sigma_confidence`, `rayleigh_sigma_lower` and
  `rayleigh_sigma_upper`. It is `#[non_exhaustive]`, so only code inside the crate builds it.
- **Changed behaviour:** `aerodynamic_jump::calculate_aerodynamic_jump` and
  `calculate_crosswind_jump_sensitivity` return the solver's figures (see Changed), and ignore
  `spin_rate`, `barrel_length` and `initial_yaw`.
- **Added:**
  - `stability::MILLER_SUBSONIC_FLOOR_FPS` and `stability::plastic_tip_length_refusal`;
  - `aerodynamic_jump::{calculate_aerodynamic_jump_for_bullet,
    calculate_crosswind_jump_sensitivity_for_bullet}`;
  - `terminal_commands::resolve_plastic_tip_length_m`;
  - `trajectory_sampling::sample_trajectory_with_crossings`;
  - `monte_carlo::RadialDispersion::sigma_interval` and `DEFAULT_SIGMA_CONFIDENCE`;
  - `monte_carlo::MONTE_CARLO_SHORTFALL_NOTE_ABOVE`;
  - `special::{gamma_p, chi_square_cdf, chi_square_quantile}`;
  - `terminal_commands::boxes::{unsign_zero, crossings_line}`;
  - `terminal_commands::ESTIMATE_BC_NO_DATA_REFUSAL`.

### Breaking (CLI)

- **Calls that now exit 1:**
  - A `--plastic-tip-length` (or CSV `PLASTIC_TIP_LENGTH`) that is negative, not a number, not
    shorter than the bullet, or given without a bullet length. solve-json answers
    `invalid_value` at `$.projectile.plastic_tip_length_m`.
  - `--online` with a plastic tip, because the API would fly the untipped bullet.
  - A typed bullet length that is 0, negative or not a number, on `trajectory`, `stability`,
    `true-velocity` and `profile save` (CLI and browser terminal). It flew an Sg of 0 or below:
    no Sg in the output, and 5.0 in of jump dropped at 1000 yd in a 10 mph crosswind. A negative
    CSV `BULLET_LENGTH` is refused too, naming the column. A CSV cell or saved profile holding 0
    still means no length, and now flies the estimate (a saved 0 gave Sg 0).
  - `profile save --plastic-tip-length` without a bullet length, or with a tip as long as the
    bullet.
- **`try_integrate_trajectory`** refuses a bad tip with `KernelInputError::PlasticTip`
  (`KernelInputError` is `#[non_exhaustive]`).

### Fixed

- **The sampled zero flag finds the crossings on the solver's dense trajectory** and flags the
  sample nearest each one. It looked for a change of sign between neighbouring samples, which
  misses two crossings inside one sample interval. Example: a 100 yd zero (`-v 2700 -b 0.475
  -m 168 -d 0.308`) sampled every 91.44 m:
  - Before, the 100 yd row read 0.00 in and was flagged `Apex` with no `Zero`.
  - Now it reads `Zero,Apex`, and the table ends with `Line-of-sight crossings (exact): 77.46
    yd, 99.66 yd`.
  - The JSON carries `sampled_trajectory.line_of_sight_crossings`, and the browser terminal
    prints the same line.
  - With a 200 yd zero and a 2 in sight, the flags move from the 100 yd row to the muzzle row
    (crossings at 37.30 and 200.00 yd).
  - A zero at the very end of the flight is found. When the maximum range equals the zero
    distance, the flight ends within the zero search's 0.1 mm of the line of sight, so whether a
    change of sign showed was chance. The last point now counts as a crossing when it is within
    that tolerance (`cli_api::ZERO_HEIGHT_TOLERANCE_M`). This also applies to
    `cli_api::ZeroCrossings`. Example: a .338 zeroed at 2500 yd and sampled every 2286 m reported
    only `1.33 yd` without wind shear. It now reports `1.33 yd, 2500.00 yd` and flags the 2500 yd
    row, with and without shear.
- **No output prints a negative zero.** The 0.53.0 entry's "Tables and CSV never print -0.00"
  was wrong: the sampled CSV (`200.00,-0.00,...`), the `dial-plan` hold and residual lines
  (`-0.000 mil`) and the `bdc-match` drop column still printed it. Every CLI and browser
  terminal writer now goes through one path. solve-json and the MCP server are byte-for-byte
  unchanged.
- **A CSV profile's `PLASTIC_TIP_LENGTH` is read, and its `BULLET_LENGTH` reaches the flight.**
  The tip column was accepted and ignored. The length reached only the BC tables, so the Sg used
  an estimated length. For a row with 1.40 in and a 0.12 in tip, Sg goes from 2.44 (estimated
  length, no tip) to 2.05; the same row untipped reads 1.73.
- **The browser terminal's `estimate-bc` without data gives the CLI's message**, and the browser
  now accepts the `--distance1`, `--drop1`, `--distance2` and `--drop2` flags that message
  names.
- **`monte-carlo --help`** says a zero is solved only with `--auto-zero`.
- **`enable_spin_drift` works on the raw integrator.** `try_integrate_trajectory`,
  `integrate_trajectory`, `try_solve_trajectory_rust` and `solve_trajectory_rust` turned Magnus
  off and added no drift. They now add the Litz drift for the launch Sg, as every other solver
  does. A 175 gr .308 at 2650 fps, 1:10, now drifts 0.285 m at 900 m, where it drifted 0. With
  the switch off, output is unchanged.
- **Saved profiles keep a plastic tip** (`profile save --plastic-tip-length`; `profile show`
  prints it; the bridge validates it). A profile without one loads as before. `.a7p` has no tip
  field, so the export lists it as not carried.
- **Signed columns print a value that rounds to zero as `+0.000`.** This covers `true-wind`
  (table and CSV), `estimate-bc`, `true-velocity`, `explain` and the dial lines, which printed
  `-0.000`.
- **The `true-velocity --bullet-length` and `profile save --bullet-length` help** said the length
  was for BC table lookup. `CLI_USAGE.md` said `true-velocity` read it in mm in a metric run; it
  reads inches.
- **`trajectory --profile` flies every CSV column it recognises.** It read only some. A row with
  `TWIST_RATE` 10 (or `BARREL_TWIST`, `TWIST`) flew the assumed 1:12 twist: Sg 2.1078 for a 175
  gr .308 at 2700 fps, where `--twist-rate 10` gives 2.6714. It now gives 2.6714.
  - The same holds for `BULLET_WEIGHT` and `CALIBER` (as `-m` and `-d`, so a row can supply the
    load where it failed with "--mass is required"), and for `SIGHT_HEIGHT`, `WIND_SPEED`,
    `WIND_ANGLE`, `TARGET_SPEED`, `LATITUDE`, `LONGITUDE`, `RANGE_MAX` and `SPIN_DRIFT`.
  - `LATITUDE` now satisfies `--enable-coriolis`.
  - Each column flies as its flag does, in the run's units. A typed flag beats the row, and the
    row beats a saved profile. A `--location` row's `WIND_DIR` beats a profile's `WIND_ANGLE`.
  - A row carrying any of these columns now moves results it silently ignored.
  - A cell that cannot be read, or that the flag would refuse, stops the run and names the
    column.
  - `RANGE_MIN`, `RANGE_INCR`, `GUN_MPH`, `COA`, `POWDER_CHARGE`, `JBM_BULLET_ID`, `CHART_TYPE` and
    `REGENERATE` correspond to no flag. They are no longer recognised, and a row that fills one
    gets a warning that it is ignored.

### Added

- **`--plastic-tip-length` on `stability` and `trajectory`** (inches, or mm with `--units
  metric`), in the CLI and the browser terminal, and `projectile.plastic_tip_length_m` in
  solve-json and the bridge. It applies Courtney & Miller's correction, which uses the metal
  length for the inertia term (Courtney & Miller 2012). A tipped 178 gr .308, 1.40 in long with a
  0.12 in tip, at 1:10 and 2650 fps goes from Sg 1.73 to 2.05. In `trajectory` at 1000 yd, with
  spin drift and jump on in a 10 mph wind, drift goes from −96.3217 to −95.2208 in. The browser
  terminal's `trajectory` also gains `--bullet-length`, which it always estimated before.
- **A 90 % confidence interval for sigma.** `monte-carlo` prints `Sigma 90% CI:` under `Sigma:`.
  This is the chi-square interval for the true sigma, with 2(n−1) degrees of freedom. The JSON
  `dispersion` object gains `sigma_confidence`, `rayleigh_sigma_lower` and
  `rayleigh_sigma_upper`. The quantile matches R's `qchisq` to 2e-13 relative, from 2 to 9998
  degrees of freedom. Example: a 10-shot group with sigma 0.518 in gives 0.403 to 0.707 in at
  90 %. No existing figure moved.

## [0.53.0] - 2026-12-09

### Changed

- **An omitted imperial `--pressure` is the ICAO 1013.25 hPa, as the help says.** It was 29.92
  inHg, which the CLI converted to 1013.2079 hPa, so the same shot flew different air in the two
  unit systems: 175 gr G7 0.262 at 2650 fps with a 60 in bore reached 1000 yd at
  1202.2505967611962 fps in imperial and 1202.2024611173993 fps in metric. Both now fly
  1202.2025350209005 fps, identical to the bit. This holds on the CLI, the browser terminal,
  card requests, truing JSON and saved profiles. Sea-level imperial results move by up to about
  8e-5 relative (energy; velocity about 4e-5), and card headers read DA 0 ft where they read 1 ft. Type `--pressure 29.92` for
  the old air. A profile saved without a pressure still stores 29.92, byte-identical to 0.52.0,
  and every reader flies it as 1013.25.
- **Every unit conversion uses its exact constant.** m/s to fps is 1/0.3048 (it was 3.28084), the
  inch of mercury is 33.86388640341 hPa (33.8639 in the CLI, 33.863886666667 in the browser), and
  the spin rate uses 1/0.0254 in per m (39.3701). Results move in their last digits: an imperial
  run at `--pressure 29.92` goes from 1202.2505967611962 to 1202.251135670344 fps, solve-json
  outputs by at most 7.1e-8 relative (one drop 35 µm from its zero crossing moved 0.26 nm). A test now refuses a rounded factor anywhere outside
  `constants.rs`.
- **`range-table`, `compare` and the card service's range table read every column from the
  flight through the wind.** They read drop, velocity, energy and time from a second, windless
  flight, so a head- or tailwind moved only the Wind column. A 20 mph headwind at 1000 yd moves
  the drop from 398.9 to 408.6 in and the velocity from 1175 to 1144 fps; a tailwind gives
  389.9 in. The default 10 mph crosswind moves values slightly (.22 LR at 1000 yd: 3776.0 to
  3776.8 in). The header names a wind from any bearing but 90° or 270° (`20 mph from 0°`) where
  it called every wind a crosswind. Card numbers from the card service move with a head- or
  tailwind too.
- **Every command that reads a saved profile flies its whole drag description as `trajectory`
  does:** drag model, BC segments (stored, or estimated under `use_bc_segments`), drag curve, BC
  reference and DSF table, in the zero and the flight. Through 0.52.0 `range-table`,
  `wind-card`, `mpbr`, `hold-corridor`, `reticle hold`, `mark-to-range`, `bdc-match`,
  `optimal-zero` and `adaptive-card` flew the scalar BC alone, and six of them on G1 whatever
  the profile's model: a G7 0.326 profile held 5.49 mil at 600 yd in `reticle hold`, now 3.94,
  as `range-table` shows. A profile's DSF table now scales the drop everywhere a drop is
  printed (a 300 yd `range-table` drop 7.272 → 7.738 mil in the test profile; `mpbr` 147.0 →
  144.5 yd). `range-table`, `come-ups`, `wind-card` and `compare` take the zero from the
  profile when `--zero-distance` is not typed, and every command reads a stored zero in one
  order: a typed flag, the zero set, `auto_zero`, then `zero_distance`. A profile that stores
  two different zeros flies `auto_zero` everywhere, and `profile.export_a7p` writes `auto_zero`
  into the file's one zero slot with a warning (through 0.52.0 `plan-truing` and the `.a7p`
  export read `zero_distance` first, and five commands read it alone, so one profile zeroed at
  two ranges).
- **A typed `--bc` replaces a saved profile's whole drag description.** Through 0.52.0
  `trajectory`, `come-ups` and `lead` flew the profile's segments, curve or DSF table under it
  (a BC-segments profile with `--bc 0.326 --drag-model g7` reached 500 yd at 1956.65 fps; now
  2051.20). A typed `--drag-model` alone keeps the profile's BC and flies it on that model. A
  stderr note says when a typed BC overrides a profile's model.
- **A CSV `--profile` row flies its `DRAG_MODEL` or `BC_TYPE`** (any case): a G7 row reaches
  500 yd at 2051.20 fps where it flew G1 at 1508.11 fps (with `--ignore-ground-impact`). A saved profile's drag model flies with its BC when `-v` is
  typed (`come-ups` at 500 yd 3.790 → 2.843 mil).
- **G6 and G8 always fly their compiled-in tables.** A `drag_tables/` folder near the working
  directory replaced them (955.05 → 1206.58 fps in the test case). `--drag-table` is the only
  way another curve flies.
- **`TrajectorySolver` and `fast_trajectory::fast_integrate` fly the ladder `use_bc_segments`
  estimates when no ladder is given,** as the RK45 path always did. They flew the scalar BC: a
  140 gr .264 G7 0.326 at 2710 fps reaches 500 yd at 2044.7 fps instead of 2051.1. The browser's
  `trajectory --use-bc-segments` with no BC5D table follows. The C ABI cannot set the flag.
- **The trajectory sampler's zero-crossing flag marks the sample nearest each crossing** of the
  line of sight. It marked the first sample past each crossing: a 200 yd zero sampled every
  100 yd flagged its 300 yd sample, 8.25 in low, and now flags 200 yd. `TrajectorySample::flags`
  moves for Rust callers and the Python and Ruby bindings; sampled distances, drops, drifts and
  times do not. The C ABI and solve-json carry no zero flag; the browser terminal's sampled table shows the corrected one.
- **`zero` and `zero --from-angle` report the max ordinate above the line of sight,** labelled
  `Max Ord. above LOS`; it was the height above the bore (0.100 → 0.058 yd for a 200 yd zero
  with a 1.5 in sight). JSON adds `max_ordinate_reference: "line_of_sight"`.
- **`stability` treats an omitted temperature or pressure as ICAO standard at `--altitude`,** as
  `trajectory` does: `--altitude 10000` gives Sg 3.35, not 2.47, and the minimum twist for
  Sg 1.5 is 1:14.9" instead of 1:12.8".
- **`monte-carlo` prints its summary in `--units`** (imperial by default: yd, fps, in); JSON and
  the statistics stay SI. A stderr note says when most shots fall short with no zero solved.
- **The pitch-damping summary prints its least-damped coefficient** (`Min -5.000 / Max 1.981 /
  UNSTABLE` where it read `Min -5.000 / STABLE`), JSON gains `max_pitch_damping`, and `Max
  Precession` becomes `Precession Phase`, to 2 decimals.
- **Sampled output.** `-o json --sample-trajectory` carries a `sampled_trajectory` block with
  each sample's flags, and `-o csv --sample-trajectory` prints the sampled rows without `--full`
  with a trailing `flags` column (a breaking change for CSV readers that count columns).
- **`come-ups` prints a Wind column** (JSON `wind`, CSV `wind_<unit>`) when wind, a horizontal
  zero offset, a lateral sight offset or a zero-set windage moves the bullet sideways, and gains
  `--windage-cf`. With a 10 mph wind from 90° it reads -0.208 … -1.522 mil, as `range-table`.
- **solve-json, card requests and the MCP schema read a drag model in any case** (`"g7"` was
  refused).
- **The single-observation `true-velocity --offline` search reproduces the measured drop.** It
  read the drop at the first integration step past the range, so whole bands of velocity gave
  the same drop: 4.66 MIL at 600 yd (.308 168 gr G1 0.462, 1.5 in sight height) gave 2676.09 fps with a
  0.028 MIL error, now 2665.51 fps with 0.0001 MIL. Confidence reads "high" below 0.005 MIL, "medium"
  below 0.01, "low" otherwise.
- **The online service is used only under an acceptance of the terms in force.** The acceptance
  records the exact terms text, so any edit to the terms asks again. Terms that
  changed since they were accepted are shown and asked again, once, at a terminal; anyone who
  accepted before the terms last changed sees this on their first online run (`trajectory
  --online` or `--compare`, `true-velocity`, and the online reverse solvers). The reverse
  solvers `recommend-powder`, `recommend-twist`, `recommend-col` and `calibrate-bc` ask for the
  terms too: they sent their request without asking. A run that cannot fetch the terms is refused when
  no acceptance is on file, where it went on. A run with no terminal to answer (a script, cron,
  CI) is refused without sending or recording anything and says to run once in a terminal.
- **`trajectory --online` without `--auto-zero` notes on stderr that the service zeroed the shot
  at 100 yd** (100 m in metric), since the service always zeroes; `--auto-zero RANGE` chooses
  another.
- **The browser terminal's `monte-carlo` runs the CLI's code,** so the same flags and `--seed`
  print the same summary box, JSON and statistics. Its defaults were its own: a 10 fps velocity
  spread (now the CLI's 1 fps), a 2 mph wind spread (now 1 mph) and a fixed 1 mrad sideways aim
  spread (now half `--angle-std`, as the CLI). `--angle 1 --angle-std 0 -n 2000` moves its
  sigma from 0.92 to 0.18 yd. It takes every CLI flag but `--drag-table` (load a table with
  `loadDragTable` instead): `--seed`, `--target-distance`, `--target-radius`, the wind flags,
  `--cant`, `--sight-offset`, `--confidence`, `--adaptive`, `-o json` and `-o statistics`.
- **`stability` finds each minimum twist where Sg crosses 1.5 or 1.0.** The search stopped
  within 0.001 of the target Sg and returned a point past it, so a faster bullet could get a
  faster minimum twist (175 gr, 1.24 in: 1:12.8" at 2775 fps, 1:12.7" at 2900 fps; now
  1:12.8" and 1:12.9"). A 77 gr .224 at 2750 fps from 1:9 (Sg 1.37) moves from 1:8.46" to 1:8.61" for Sg
  1.5; other answers move by up to 0.07 in or 0.4 mm.
- **Browser terminal refusals are thrown as the CLI's message alone,** without `Error:` or
  `Error calculating …:` prefixes. An unknown command word, a leading unknown flag and
  `estimate-bc` with no data now throw where they returned text, and a bad `--wind-ref` or
  `--wind-direction` reads the CLI's `invalid value …` line.

### Breaking (Rust API)

- **New public fields** (struct literals must add them):
  `api_client::TrajectoryRequest::sight_height: Option<f64>`;
  `api_client::TrajectoryResponse::max_range` and `end_point`;
  `cli_api::TrajectoryResult::max_pitch_damping`;
  `terminal_commands::StabilityRequest::presence`;
  `terminal_commands::ComeUpsRequest::{windage_click, windage_cf, zero_set_windage_bias_mil}`;
  `terminal_commands::RangeTableRequest::drag: LoadDrag`.
- **Replaced fields:** `ComeUpsRequest` replaces `bc_segments_data`, `custom_drag_table` and
  `dsf_table`, and `CompareLoad` replaces `bc_segments_data` and `custom_drag_table`, with
  `drag: LoadDrag`, which also carries `use_bc_segments`, `bc_reference_standard` and `dsf`.
- **New enum variants:** `Bc5dDownloadError::ServerError { status, url }`;
  `KernelInputError::FlightAboveAtmosphere` and `KernelInputError::UnknownMethod`
  (`KernelInputError` is `#[non_exhaustive]`).
- **Changed signatures and behaviour:**
  - `try_solve_trajectory_rust` returns `KernelInputError` as its error type.
  - `integrate_trajectory`, `solve_trajectory_rust` and their `try_*` forms refuse a method
    other than RK4 or RK45 (read in any case): the `try_*` forms with `UnknownMethod`, the
    unchecked forms by returning the launch state alone. `"Euler"` and typos flew RK45, and
    `"rk4"` flew RK45 where it now flies RK4. RK45 rows end with the state at the end of the
    time span or at the ground.
  - `ApiClient` methods return `ApiError::ServerError(status, reason)` for an HTTP status, where
    they returned `NetworkError`. `TrajectoryRequest::ground_threshold` is measured from the
    muzzle and sent in yards.
  - `terminal_commands::windage_click_value_noop_warning` takes a second `bool`.
  - The library's turret and hold refusals (`profile::require_angular_pair`,
    `require_hold_bounds`, the optic profile) name profile fields, not CLI flags; the CLI's own
    messages are unchanged. The DSF supersonic refusal no longer names a bridge command.
- **Added:** `api_client::ApiError::from_status`, `TrajectoryRequestBuilder::sight_height`,
  `TrajectoryResponse::end_at_ground`, `wind_shear::try_get_wind_at_position` (the wind the
  solvers fly, with latitude and layers), `constants::STANDARD_PRESSURE_HPA` and
  `STANDARD_PRESSURE_INHG`, `BallisticsError::flight_above_atmosphere()`,
  `FlightAboveAtmosphere`, `MODELLED_ATMOSPHERE_TOP_M`, `BallisticInputs::velocity_bc_schedule`,
  `hold_curve::LoadDrag`, `HoldCurve::solve_with_drag`, `hold_curve::run_sampled_flight_with_drag`,
  `wind_scenarios::solve_robust_hold_with_drag`, `pdf_dope_card::flown_bc_label`,
  `terminal_commands::boxes::fixed`, `terminal_commands::{check_click_value_flags,
  check_trajectory_coriolis, CORIOLIS_NEEDS_LATITUDE, monte_carlo_zero_angle_deg}`, and
  `profile::TURRET_WITHOUT_ELEVATION_CLICK`.

### Breaking (CLI)

- **Calls that now exit 1:**
  - `trajectory --enable-coriolis` without `--latitude` (it flew no Coriolis drift); the browser
    terminal throws the same message.
  - A malformed `--elevation-click-value` or `--windage-click-value` beside a non-clicks unit, on
    `trajectory`, `come-ups`, `range-table`, `compare`, `lead` and `wind-card`.
  - `--use-cluster-bc` with a non-G7 BC, BC segments or a drag table (it did nothing there; a
    single G7 BC it corrects as before: 1801.56 → 1801.16 fps at 1000 yd).
  - A CSV `--profile` whose `DRAG_MODEL` and `BC_TYPE` cannot be read or disagree, or whose first
    non-`#` row holds a number (the old `#RIFLE_NAME` header).
- **solve-json:** a flight carried above the modelled atmosphere (84 km, from an absurd muzzle
  velocity or wind) is `solve_failed`, exit 3, naming the muzzle velocity and the wind. It was
  `invalid_value` at `$.atmosphere.temperature_k`, exit 2, blaming the station temperature. The
  CLI's `trajectory` and `monte-carlo` say the same.

### Fixed

- **`trajectory --online` works.** Every run without `--ignore-ground-impact` failed with HTTP
  400: the request put the ground at the muzzle, where the service can find no zero. It now
  sends the ground at `--bore-height` below the muzzle, the CLI's sight height and a typed
  `--bullet-length`. The service refuses a flight that reaches its ground short of the target,
  which the default 1000 yd and 60 in bore always does, so the CLI asks for the whole flight and
  ends it at the ground as a local trajectory does: the table says `Bullet struck ground at
  512 yd`, JSON gains `max_range` and `truncated`. `--compare` ends both legs at the ground,
  lists every point the service returns (it stopped at 10) and shows its BC confidence.
- **API errors print as their status and the service's reason,** with the sign-in and
  subscription hints (`Server error 401: A valid sign-in is required for this endpoint.`), not
  `Network error: http status: 401`; the same for BC5D table downloads (`Server error 404 for
  <url>`). A BC5D download that times out reports `Timeout`.
- **The browser terminal reads `<command> --help`, `-h` and `help <command>`** and prints that
  command's help, as the CLI does: 12 commands threw `unexpected argument '--help' found` and
  the other 5 printed the whole help. It reads `--version` and `-V` and prints `ballistics
  0.53.0`, where it answered `Error: Unknown command '--version'`.
- **The browser terminal's `trajectory --sample-trajectory --sample-interval <m>`** prints rows
  every interval with the CLI's Flags column, digit for digit the CLI's (drops 2.00, 0.00, 3.53,
  13.48, 30.94, 57.22 in at 0–500 yd), where it printed rows at its own spacing; its CSV carries
  the CLI's `flags` column.
- **Tables and CSV never print `-0.00`:** `compare`, `come-ups`, `range-table`, the wind card, the
  sampled table, the online tables, `true-velocity`'s error and the browser's trajectory tables,
  and the `compare`, `come-ups` and `range-table` CSV (`compare -o csv` printed
  `100,-0.00,-0.00,…` at the zero range).
- **Wind shear.** RK45 with wind shear no longer raises the caller's `max_step` within 800 m, and
  `"None"` in any case is no shear: a one-layer custom wind now equals a constant wind exactly
  through `integrate_trajectory` (it differed by up to 5.1e-4 relative, by range and step). A logarithmic or power-law profile scales the
  wind when there is no surface wind (at 100 m: 10.0 → 13.989 m/s).
- **A metric profile file with no temperature or pressure flies 15 °C and 1013.25 hPa.** It was
  read as 59 °C and 29.92 hPa: it flew a near vacuum or was refused (`no such air exists`), and
  its `.a7p` export failed. Profiles, the bridge and `.a7p` export follow.
- **`tolerance --target <bare number>`** no longer cites `--target-size`'s pre-0.52.0 meaning.
- **`trajectory -o pdf`** refuses a missing `--sample-trajectory`, metadata or `--output-file`
  before solving, with no warning ahead of it, and its footer names the drag that flew
  (`BC:0.450-0.470 (g1 ladder)`, `BC:drag curve`) where it printed the scalar BC.
- **The `.a7p` velocity rounding warning prints once.**
- **Help text:** `-b` states its 0.5 fallback; `-o pdf` says it needs `--sample-trajectory`;
  `true-velocity` says a single observation uses the online service unless `--offline`; Army
  Standard Metro is "less dense", not "denser"; no help names `--elevation-click-value` where the
  command lacks it; `--drag-model`, `--use-cluster-bc`, `-o`, `--full` and `compare --profile`
  are corrected.
- **The path-cache tests no longer flake.**

### Added

- **Miss radii beside CEP.** `monte-carlo`'s summary box and `-o json` report the group's miss
  radii about its own mean point of impact, as Ballistipedia and mcgs do: the measured mean
  radius and R50, R90, R95 and R99 beside the Rayleigh (circular normal) figures, with sigma
  from Ballistipedia's unbiased estimator for a sample center. Only shots that reach the target
  count. A measured radius with fewer than 10 shots beyond it (R99 below 1000 arrivals) is
  marked `*` with a footnote, since the Rayleigh figure is then the better estimate: across
  10-shot groups the measured R99 averages 0.72 of the true R99. The JSON gains `dispersion`
  (metres, with `measured_supported`); `CEP (arrivals)` and every existing key are unchanged.
  The browser terminal prints the same rows.
- **Library:** `monte_carlo::{radial_dispersion, radial_percentile, RadialDispersion,
  MEASURED_PERCENTILE_MIN_SHOTS_BEYOND}`, `RadialDispersion::measured_is_supported`,
  `MonteCarloResults::target_plane_dispersion()`, and `terminal_commands::monte_carlo`, the
  `monte-carlo` command both the CLI and the browser terminal run. `RadialDispersion` is
  `#[non_exhaustive]`.

- `monte-carlo --auto-zero RANGE`, on the CLI and in the browser terminal: it overrides `--angle`
  and zeroes at the target first (at 600 yd the share of shots falling short drops from 96.7 % to
  6.0 %).

### Docs

- The README's feature table lists all seven default features, the offline build line is
  `--no-default-features --features cli,pdf,profile-import`, and its timings are measured (CPU
  time, median of 50 runs (20 for `monte-carlo`) on an Apple M3 Max, about 7 ms of it process start-up): trajectory
  9 ms, `monte-carlo` 1000 runs 97 ms, `estimate-bc` 207 ms, `zero` 10 ms.
- The README and CLI_USAGE `true-velocity` example quote the engine's output (2469.4 fps).
- Corrections to the 0.52.0 entry, made in place: one sentence still said the browser terminal
  took a flag given twice at its last value and read option values in any case where the CLI
  refused them, though the entry's first items say both surfaces refuse a repeated flag and read
  any case; and the Ekman example's apex is 259.23 yd (about 237 m), 258.55 yd under
  `ekman_spiral`, not 260 m.

## [0.52.0] - 2026-12-08

### Changed

- **The CLI reads an option's value in any case, on every command.** `--drag-model G7`,
  `-o JSON`, `--units METRIC`, `--adjustment-unit MIL` and every other option with a fixed set
  of values was refused unless typed in lower case (`invalid value 'G7' for '--drag-model
  <DRAG_MODEL>'`), though some help text prints the values in capitals (`G1, G7, ...`). They
  are now read as their lower-case spelling; a value outside the set is still refused. The
  browser terminal reads them in any case too, where `--units`, `trajectory --plot`,
  `--drops-reference`, and `-o` on `powder`, `recoil` and `power-factor` were lower case only.
  Shared cases run every value of every such option on both surfaces in capitals and in lower
  case and hold the two to the same output.
- **The browser terminal refuses an option given twice, as the CLI does**
  (`the argument '--bc <BC>' cannot be used multiple times`, `the argument '--full' cannot be
  used multiple times`), at the second occurrence and under any of its spellings, where it took
  the last value on every command but `bc-convert`. The lists the CLI takes again (`--load`,
  `--miss`, `--observed`, `--bc-segment`, `--wind-segment`, `reticle generate bdc --drop`)
  still repeat. `--units` follows the CLI's rule: once before the command word and once after
  it, the later one the run's (the browser flew the first, so `-u metric trajectory -u
  imperial` ran metric where the CLI runs imperial). `lead --sight-height` is refused after the
  line parses, as on the CLI, so a second `--sight-height` is refused as a repeat first.

- **Every target size reads one way: `WIDTHxHEIGHT`, `rect:WIDTHxHEIGHT` or `circle:DIAMETER`
  (breaking for a bare `--target-size` number).** `monte-carlo --wez --target-size 12` read a
  bare number as a circle's RADIUS, while `hold-corridor`, `error-budget` and `tolerance`
  `--target circle:12` mean a DIAMETER, so "12" was a target twice as wide on one command as on
  the other. One parser now reads every target-size input, in the CLI and the browser terminal:
  `WIDTHxHEIGHT` or `rect:WIDTHxHEIGHT` is a rectangle (full width by full height), and
  `circle:DIAMETER` a circle by its diameter. `--target-size` gains `circle:` and `rect:`, and
  `--target` gains the bare `WIDTHxHEIGHT`. A bare number is refused rather than read either
  way, and the refusal gives the conversion: `--target-size 12` meant a circle of radius 12,
  which is now `circle:24`, and `circle:24` gives exactly the hit probabilities the bare `12`
  gave. Units are unchanged (inches imperial, cm metric), and `WIDTHxHEIGHT` results do not
  change. `monte-carlo --target-radius` (a radius in range units) and `mpbr --vital-zone` (a
  diameter) are separate flags and unchanged. The WEZ JSON's `target_size` keeps `radius_m` for
  a circle and adds `diameter_m` beside it.
- **Every zero leaves out the shot's Coriolis, as `trajectory --auto-zero` does.** A rifle is
  zeroed once and carried to every shot, so the Earth's rotation belongs to the shot. The CLI's
  `trajectory --auto-zero` and the browser terminal always zeroed without it; the engine's own zero
  search did not, so solve-json with `effects.coriolis` on and a `zero_distance_m` solved a
  different zero from the CLI's for the same load. The search now flies its trials without
  Coriolis, latitude and shot bearing, and the trajectory after the zero still carries them. For
  a .308 168 gr G1 0.475 at 2700 ft/s with a 2 in sight, zeroed at 100 yd and shot East at 45
  degrees north in ICAO sea-level air, solve-json's zero moves from 0.0713400 to 0.0716897 degrees,
  the CLI's number, and its drops from 13.339 to 13.273 in at 300 yd and from 93.193 to 93.061 in
  at 600 yd, which are the CLI's 13.27 and 93.06 in. What moves: solve-json and everything that
  solves v1 requests (the bridge's `solve`, the WASM `bridge_call`, MCP, and the perturbation
  kernel behind `error-budget`, `tolerance` and `explain`), the C ABI's
  `ballistics_calculate_zero_angle*`, the Rust `calculate_zero_angle*` functions, and the truing
  forward model when it is given an Earth frame (`true-wind --latitude --shot-direction`, where
  the solved wind moves by about 1e-7 mph at 1000 yd). Shot West, the same load's zero moves from
  0.0720394 to 0.0716897 degrees and its 600 yd drop from 94.667 to 94.799 in; shot North or
  South, where the vertical Coriolis term vanishes, it does not move. Requests without Coriolis are
  byte-identical, and so is everything that never modelled it (`zero`, the cards, `hold-corridor`,
  `dsf`, `monte-carlo`). Slope handling is unchanged, including solve-json's `zero_frame`. The new
  `BallisticInputs::rifle_zero_inputs()` and `clear_shot_coriolis()` state the rule for callers
  that build their own zero inputs.
- **solve-json zeroes an inclined shot the way the CLI does.** A request with a nonzero
  `shot.shooting_angle_rad`, a `zero_distance_m` and no `target_height_m` now zeroes the rifle
  level against its line of sight and then flies the shot inclined, as `ballistics trajectory
  --auto-zero --shooting-angle` does. It used to search the inclined shot against the world height
  of a level line of sight, which cancelled the incline, with no warning: for a .308 175 gr G7
  0.243 at 807.72 m/s with a 0.05 m sight and a 100 m zero, `shooting_angle_rad: 0.3` solved a
  muzzle angle of -0.2987 rad and a drop of 30.9 m at the zero, and `-0.3` solved +0.3013 rad and
  -30.9 m. Both now solve the level zero, 0.0012939 rad, and pass 3.6 mm above the sight line at
  100 m, with drops of 0.1115, 0.4258, 0.9762 and 1.8087 m at 200 to 500 m uphill (0.1113, 0.4245,
  0.9727 and 1.8011 m downhill), within 0.7 mm of the CLI's. Only inclined requests that omit
  `target_height_m` move. A stated `target_height_m` still zeroes on the incline in the
  world-vertical frame, and level shots and requests that supply `muzzle_angle_rad` are
  byte-identical. Every surface that solves v1 requests agrees: the bridge's `solve`, the C ABI,
  the WASM `bridge_call`, MCP, and the perturbation kernel behind `error-budget`, `tolerance` and
  `explain`, which re-zeroes from the resolved request in the same frame. The earlier
  documentation said an uphill request of this kind failed to converge; it converged on the
  wrong zero.

### Breaking (Rust API)

- **`wez::WezTargetSizeJson` gained a public field, `diameter_m: Option<f64>`** (set beside
  `radius_m` for a circle target, `None` for a rectangle). It is not `#[non_exhaustive]`, so
  code that builds it with a struct literal must add the field. `wez::parse_target_size` now
  refuses a bare number, which it used to return as `TargetSize::Radius(n)`; `circle:D` returns
  `TargetSize::Radius(D / 2)`, so the enum is unchanged. Its grammar lives in the new
  `target_shape` module (`parse_target_shape`, `TargetShape`), which
  `wind_scenarios::parse_target_spec` uses too.
- **`solve_json::ShotV1` and `solve_json::ResolvedShotV1` gain the public field `zero_frame:
  Option<ZeroFrameV1>`.** Neither struct is `#[non_exhaustive]` or implements `Default`, so Rust
  code that builds either with a struct literal must add `zero_frame: None` (or fill the rest
  from an existing value with `..`). `None` is the old behaviour except for the inclined zero
  under Changed. JSON requests are unaffected: the field is optional on the wire.
- **Wind shear: new public fields and variants** for the models under Fixed.
  `BallisticInputs::wind_layers: Vec<wind_shear::WindLayer>`, `TrajectoryParams::latitude_deg:
  Option<f64>` and `TrajectoryParams::wind_layers`, `wind_shear::WindShearProfile::latitude_deg:
  Option<f64>` and `solve_json::WindV1::layers: Option<Vec<WindLayerV1>>` are new fields, and
  `solve_json::ResolvedWindV1::Layered` and `solve_json::WindShearModelV1::CustomLayers` new
  variants of exhaustive enums. Struct literals must add the fields (`..Default::default()`
  covers `BallisticInputs` and `WindShearProfile`; `latitude_deg: None, wind_layers: Vec::new()`
  and `layers: None` keep the old behaviour), and exhaustive matches the variants.
- **Wind shear: what the Rust API does with a model.**
  - `TrajectorySolver` reads `wind_shear_model` as the CLI does, in any case and with its aliases
    (`"Logarithmic"` flew as `power_law`), and with `enable_wind_shear` refuses an unknown name,
    which it flew as `power_law`, with `wind_shear::WindShearError::UnknownModel` listing the
    accepted names. Given wind segments (`set_wind_segments`) and shear, it applies the shear to
    each segment's wind, where it dropped the shear; the CLI and solve-json still refuse the pair.
  - `try_integrate_trajectory` refuses shear it cannot fly (an unknown name, `ekman_spiral`
    without a usable `latitude_deg`, `custom_layers` without layers or beside an entered wind or
    a segment with wind, layers without the model) with the new
    `KernelInputError::WindShear`. The unchecked `integrate_trajectory`, `fast_integrate` and
    `fast_integrate_with_segments` return only the launch point for the same inputs, where they
    flew an unknown name unsheared.
  - `WindShearProfile`'s `EkmanSpiral` is the boundary layer above, and needs `latitude_deg`;
    `geostrophic_wind`, when set, overrides the drag law (G is its speed, the turn its direction,
    `h` its height). It was a fixed profile, the geostrophic wind assumed 1.5 times the surface
    speed and veered 30 degrees. The new `try_wind_at_altitude` refuses what the model cannot
    fly; `get_wind_at_altitude` gives the logarithmic profile, unturned, for an Ekman profile
    without a latitude, and interpolates `custom_layers` in height order whatever their order.
  - `wind_shear::get_wind_at_position` takes no latitude, so for `ekman_spiral` it gives the
    model's surface layer, the `logarithmic` profile, where it gave the unsheared wind.

### Breaking (CLI)

- **`lead` refuses `--sight-height`, on the CLI and in the browser terminal.** Lead flies the
  bore level and solves no zero, so the flag never changed its answer: `lead --target-speed 5
  -v 2700 -b 0.475 -m 168 -d 0.308` printed the same bytes with any `--sight-height`. A typed
  value now exits 1 with "lead solves no zero, so a sight height cannot change its answer; leave
  --sight-height off". A saved profile's sight height is not refused. The flag is gone from
  lead's help and CLI_USAGE's list of its options.

### Fixed

- **The `ekman_spiral` and `custom_layers` wind shear models are flown.** Every surface accepted
  them (`--wind-shear-model ekman_spiral|custom_layers` and the aliases `ekman` and `custom` on
  the CLI, `effects.wind_shear_model: "ekman_spiral"` in solve-json, either name in
  `BallisticInputs::wind_shear_model`) and then flew the wind exactly as entered, bit-identical
  to `none`; solve-json refused `custom_layers` as an unknown model, and no input could carry a
  layer. Both are now applied wherever shear is: the CLI's `trajectory`, the browser terminal,
  `TrajectorySolver`, solve-json (and so the bridge's `solve`, the WASM `bridge_call` and MCP),
  Monte Carlo and the integration kernels.
  - `ekman_spiral` is the neutral two-layer atmospheric boundary layer (Stull 1988, *An
    Introduction to Boundary Layer Meteorology*, ch. 1; Garratt 1992, *The Atmospheric Boundary
    Layer*, ch. 3; Holton & Hakim 2013, *An Introduction to Dynamic Meteorology*, ch. 8). The
    entered wind (each segment's, for a solver given segments) is the 10 m wind U10. The friction
    velocity is `u* = 0.4 U10 / ln(10 / 0.03)`, the Coriolis parameter `f = 2 Omega sin(latitude)`,
    the depth `h = 0.35 u* / |f|` (Hess 2004, Boundary-Layer Meteorol. 110) and the surface layer's
    top `h_s = 0.1 h`; the geostrophic wind G and its angle alpha0 to the surface wind come from the
    neutral geostrophic drag law with A = 1.3 and B = 4.4 (Hess & Garratt 2002, Boundary-Layer
    Meteorol. 104): with `m = ln(u* / (|f| 0.03)) - A`, `G = (u* / 0.4) sqrt(m^2 + B^2)` and
    `alpha0 = atan2(B, m)`. Up to `h_s` the wind is `logarithmic`, bit for bit; from `h_s` to `h`
    it follows the constant-eddy-viscosity (modified) Ekman spiral that meets the surface layer at
    `h_s` and reaches G at alpha0 at `h`, and above `h` it is G. North of the equator it veers
    with height, south of it it backs. For 10 mph at 45 degrees, `h` = 1045 m, `h_s` = 104.5 m,
    G = 8.55 m/s (1.91 U10) and alpha0 = 23.3 degrees. It needs a latitude (`--latitude`,
    `atmosphere.latitude_rad`, `BallisticInputs::latitude`) at least 5 degrees from the equator,
    and is refused without one: the CLI and the browser terminal exit with "--wind-shear-model
    ekman_spiral needs --latitude: ...", solve-json gives an `invalid_value` at
    `$.atmosphere.latitude_rad`, and `TrajectorySolver::solve` an error. Coriolis need not be
    enabled.
  - `custom_layers` flies a table of winds by height, given with the new `--wind-layer
    SPEED:ANGLE:HEIGHT` (repeatable; mph and feet imperial, m/s and metres metric; the angle in
    `--wind-ref`'s frame) on the CLI and in the browser terminal, `wind.layers` in solve-json and
    `BallisticInputs::wind_layers`. The layers are the wind: interpolated linearly in components
    between their heights above the ground and held beyond them. They are refused with an entered
    wind or segments, without the model, and the model without them, as are two layers at one
    height and a negative or non-finite height or speed.
  - Lateral at 1200 yd for a .308 168 gr G1 0.475 at 2700 ft/s launched at 2 degrees in a 10 mph
    full-value crosswind (`trajectory ... --angle 2 --max-range 1200 --wind-speed 10
    --wind-direction 90 --ignore-ground-impact --enable-wind-shear --wind-shear-model ...`;
    apex 22 m):

    | Model | 0.51.0 | 0.52.0 |
    | --- | --- | --- |
    | `none` | -4.4077 yd | -4.4077 yd |
    | `power_law` | -4.6462 yd | -4.6462 yd |
    | `logarithmic` | -4.6824 yd | -4.6824 yd |
    | `ekman_spiral --latitude 45` (or `-45`) | -4.4077 yd | -4.6824 yd |
    | `custom_layers --wind-layer 10:90:0 --wind-layer 20:90:100` | not expressible (the model alone: -4.4077 yd) | -6.4038 yd |

    The shot never leaves the 104.5 m surface layer, so `ekman_spiral` is `logarithmic` there at
    either latitude; one layer, `--wind-layer 10:90:33`, flies as the 10 mph crosswind exactly
    (-4.4077 yd). Launched at 10 degrees to 2500 yd (apex 259.23 yd, about 237 m) into a 10 mph
    headwind (`--wind-direction 0`), the lateral is 0 under every model in 0.51.0 and under
    `logarithmic` in 0.52.0; `ekman_spiral --latitude 45` reads -1.2951 yd (left: the wind aloft
    veers to come from the right) and `--latitude -45` +1.2951 yd. In the 10 mph crosswind from 90
    degrees the same shot reads -20.5197 yd unsheared (0.51.0's `ekman_spiral`), -28.6143 under
    `logarithmic`, and -29.9140 and -30.0967 under `ekman_spiral` at 45 and -45 degrees.
  - `none`, `logarithmic` and `power_law` are unchanged: CLI output under each, in JSON, CSV and
    table form, flat, lofted, with a vertical wind, an auto zero, an inclined shot and metric
    units, is byte-identical to 0.51.0's.

- **The browser terminal's `--enable-wind-shear` applies shear.** It set the flag and left the
  model at `none`, so it changed nothing; it now applies the CLI's default, `power_law`, and
  takes `--wind-shear-model` as the CLI does, every model, in any case and with the CLI's
  aliases. The 1200 yd shot above moves from -158.678 in (-4.4077 yd) to -167.264 in
  (-4.6462 yd) with `--enable-wind-shear`, and to -168.567 in (-4.6824 yd) with `logarithmic`,
  each within 2e-7 yd of the CLI.
- **The browser terminal's `zero` and `estimate-bc` take `-o`**, which they refused as an
  argument the command does not take (`unexpected argument '-o' found`), though the CLI takes it.
  Their browser output is the browser's own table, so `-o table` (any case) prints it, `-o json`
  and `-o csv` are refused saying only the installed CLI prints them, `-o pdf` is refused in
  the CLI's words (neither surface prints one), and a value outside the CLI's set is refused in
  its words (`invalid value 'bogus' for '--output <OUTPUT>'`).

- **`-o pdf` on a report with no PDF form exits 1.** `zero` (both `--target-distance` and
  `--from-angle`), `estimate-bc`, `generate-bc-segments` and `true-velocity` (one drop or
  `--observed` points) printed `Error: PDF output is not supported for ...` and its hint, then
  exited 0, so a script saw success. The message is unchanged; the exit status is 1, as every
  other refusal's. `trajectory --online -o pdf` sent its request, then printed the same kind of
  refusal and exited 0; it is refused now before the terms prompt and before any request, with
  exit 1. A test holds every such path to exit 1 and an empty stdout.

- **The browser terminal refuses a line that leaves out an argument the CLI requires**, in the
  CLI's words (`the following required arguments were not provided:` and a line per argument,
  as the CLI lists them), where it flew a default the CLI never would. `zero` ran with no load and
  no `--target-distance` (2700 fps, 0.475, 168 gr, 0.308 in, 100 yd), `monte-carlo` with no load,
  `estimate-bc` with no `-v -m -d`, `true-velocity` with no `-b -m -d`, `true-wind` with no
  `-v -b -m -d`, and `lead` with no `-v -b -m -d` (refused now as the CLI does, `--velocity is
  required`, without the CLI's "or use --profile" since the browser has no saved profiles). A
  loaded drag table no longer excuses `-b` on `zero`, `lead` and `monte-carlo`; the CLI requires
  it there too, though the table replaces it for drag. The
  commands that already refused a missing argument (`true-wind --miss` and `--twist-rate`,
  `bc-convert`, `recoil`, `power-factor`, `stability`, `come-ups`, `range-table`, `compare`,
  `reticle generate bdc --drop`) now refuse it in the CLI's words too. The browser help marks
  them required and its examples supply them. Shared usage cases hold both terminals to the
  same words for every command.

- **A zero set's windage correction is dialed the way it says.** `profile zero-set add
  --poi-right` is a dial correction, positive = dial RIGHT more, so a load that impacts 0.1 mil
  right of the master zero stores `-0.1`, as the help says. It was added to the windage
  columns, which carry the drift's sign (positive = the bullet goes right, dialed left), so it
  moved them the wrong way: on a 100 yd zero at 300 yd with 10 mph from the right, that set
  read -0.75 MIL where the same load described by `--zero-poi-right 0.36` reads -0.55, and the
  shooter dialed 0.1 mil further right instead of 0.1 mil left. The correction is now
  subtracted from every windage column that takes it (`range-table`'s Wind, `wind-card`, the
  PDF dope card's Wind, and the card service's `range_table` and `wind` cards), so the set and
  the zero offset agree on both axes. Elevation was right and does not change. **Numbers
  change** for any run that selects a set with a nonzero windage correction, including the
  `a7p-zero` set `profile import --zero-click` writes and the set a profile CSV's
  `H_OFFSET_MIL` column forms; a set whose sign was flipped by hand to make the old output come
  out right must be flipped back. `profile zero-set list` now prints "dial up"/"dial right".
- **A range card ignores a click graduation unless that axis's unit is `clicks`, as the CLI
  does.** `card.come_ups`, `card.range_table` and `card.wind` (through the bridge, the WASM
  `bridge_call` and the C ABI) and `card.pdf` (through the bridge and the C ABI; the WASM build
  has no PDF) quantized an axis to whole clicks whenever a graduation came with the request,
  whatever unit the axis was in. A MIL card sent with
  `elevation_click_value: "0.1mil"` printed click counts under its MIL heading: for 2650 fps, G7
  0.262, 175 gr, 0.308 in, a 1.5 in sight height and a 100 yd zero, 6, 14, 23 and 33 at 200, 300,
  400 and 500 yd, where the card now prints 0.578, 1.373, 2.291 and 3.325 MIL, the CLI's
  `come-ups` values. A click value sent with a MIL, MOA, SMOA or IPHY unit is now ignored, as the
  CLI ignores it; a malformed one is still refused, and so is `clicks` without a graduation. The
  rule lives in `adjustment::adjustment_display`, which `windage_adjustment_display` and every
  card and table call, so the elevation and windage axes follow it on every surface. A stored
  card request that carried a graduation beside an angular unit reprints in that unit.
- **A wind card in clicks takes the windage graduation alone.** `card.wind` (through the
  bridge, the WASM `bridge_call` and the C ABI) prints one matrix of crosswind drift, quantized
  in clicks with `windage_click_value`, falling back to `elevation_click_value`, as the CLI's
  `wind-card` uses `--windage-click-value`. It nonetheless refused a request in clicks that gave
  only `windage_click_value` ("adjustment_unit 'clicks' requires elevation_click_value"). It now
  takes either graduation alone: for 2650 fps, G7 0.262, 175 gr, 0.308 in, a 1.5 in sight and a
  100 yd zero, `windage_click_value: "0.25moa"` prints -1/-3, -3/-5, -4/-8, -6/-11 and -7/-15
  clicks for 5 and 10 mph at 100 to 500 yd, the CLI's values. A request that gives only
  `elevation_click_value` prints the card it always did, and one that gives both is quantized
  with the windage graduation, as it already was. With neither it is still refused, now naming
  both fields; `card.come_ups` and `card.range_table` in clicks still need
  `elevation_click_value` for their elevation axis.
- **`dsf` and the bridge's `true.dsf` no longer end their flight at the ground.** The flight a
  DSF point is derived from stopped where the bullet fell to the ground under the profile's
  bore height (60 in for a saved profile and for `true.dsf`), so the transonic ranges DSF exists
  for were refused as out of reach on any load that falls that far first: a 2800 fps .308, G7
  0.25, 175 gr, with a 1.5 in sight and a 100 yd zero, "hit the ground" at 527 yd, and `dsf` at
  600, 900 and 1100 yd failed with `trajectory does not reach 600 yd (solved to 527 yd)`. An
  observed impact proves the bullet got there, so the flight now runs to the solve envelope
  (1000 yd, or 5% past a farther observation): 600 and 900 yd are refused only as supersonic
  (Mach 1.60 and 1.23), and 1100 yd derives a point (Mach 1.01). The zero is solved as before,
  and the flight is the same step for step up to where it used to stop, so a point that derived
  before derives the same values and saves the same profile.

  The 90%-of-solved-range warning ("solution reliability degrades") now fires only for a
  flight that ended short of its solve envelope (with no ground stop, in practice the 100 s
  time limit on a very high-drag load), for an observation past both its Mach 1.0 crossing and
  90% of where it ended. A flight that reaches the envelope interpolates the observation
  between solved points on both sides, so it does not warn: a 1300 fps G1 0.4 load zeroed at
  300 yd no longer warns at 380 yd, as it did against its old ground stop at 403 yd, and a
  subsonic observation past 1000 yd no longer trips the check because the envelope sits 5% past
  it. The DSF window note can now name a window the ground used to hide (a 1700 fps load of the
  bullet above reports "at or beyond 583.6 yd" instead of "no subsonic window inside the solved
  range"). `trajectory` keeps its ground-impact stop.
- **`compare` states the sign of each column.** The line under its table read "Drop/Drift in
  MIL (- is down/left)", which is right for drift and backwards for drop: on a 100 yd zero a
  bullet below the line of sight prints a positive drop (175 gr G7 0.243 at 2650 fps: 0.52 and
  1.31 MIL at 200 and 300 yd), so a shooter who believed the legend would dial down. It now
  reads "drop + = the bullet is BELOW the line of sight (dial UP), drift + = it drifts RIGHT
  (hold LEFT)", the convention `hold-corridor` states, in the CLI and the browser terminal
  alike. No number changes, in the table, `-o json` or `-o csv`.
- **`wind-card`'s help states the sign its drift has.** `--wind-angle`'s help said "Positive
  drift = dial right", and CLI_USAGE said "positive = rightward (dial right), negative =
  leftward (dial left)". The values are drift, where the bullet goes: the default wind from
  the right prints negative (-0.7 MIL at 300 yd for 168 gr at 2700 fps), a bullet blown left
  that the shooter dials RIGHT to correct. Both now say positive = the bullet drifts RIGHT
  (dial LEFT). No number changes.
- **`reticle hold` says which way its hold point aims.** The table printed the point's
  coordinates as "Hold down: 1.248 mil" and "Hold right: -0.651 mil" (300 yd, 100 yd zero,
  10 mph from the right). They are where the point sits in the reticle, below and left of
  center, and the shooter puts that point on the target, so the aim goes the other way: over
  the target and right of it. Read as the aim, both lines pointed backwards. They now read
  "Hold point (put this reticle point on the target), mil from center:", then "Down: ... (+ =
  below center: the bullet falls, you hold OVER)" and "Right: ... (+ = right of center: the
  bullet drifts RIGHT, you hold LEFT)", in the CLI and the browser terminal alike. No number
  changes; `-o json` is unchanged.
- **`hold-corridor` labels its windage by where the bullet goes.** Its table legend, its
  documentation and the `RobustHoldReportV1` field docs said "windage positive = hold RIGHT",
  but the windage it reports is the drift: positive when the bullet drifts right of the line of
  sight, which the shooter holds LEFT. A 10 mph wind from the right reads -0.651 mil at 300 yd
  (2700 fps, G1 0.475, 168 gr, 100 yd zero): the bullet drifts left, and the old legend told the
  shooter to read that as a hold to the left, the same way the wind pushes the bullet, doubling
  the miss instead of cancelling it. The legend now reads "elevation positive = the
  bullet fell (hold UP), windage positive = the bullet drifts RIGHT (hold LEFT)". No number
  changes, in the table or in `-o json`.
- **Every CLI table lines up.** Each line of a box-drawn table now has the same width, with
  its column edges under the junctions of its top border:
  - `come-ups` drew the first two column edges of its header as an ASCII `|`;
  - `wind-card`'s speed headers (`5 mph`) were three columns wider than the drift cells under
    them;
  - header labels overflowed their columns in `range-table` and `adaptive-card` (`(ft-lb)`,
    `(SMOA)`, `(IPHY)`, `(CLICKS)`), `lead` (`Lead (SMOA)`, `Lead (CLICKS)`), `trajectory
    --full` (`Energy(ft-lb)`, `Ring(clicks)`) and `monte-carlo --wez` (`Range ( yd)`), and cells
    overflowed in `trajectory --sample-trajectory` (a sample with two flags) and `profile list`
    (a name longer than 18 characters);
  - most lines of the summary boxes of `trajectory`, `zero`, `mpbr`, `stability`,
    `monte-carlo`, `generate-bc-segments`, `true-velocity` and `profile show` were a column
    short of their frame, and `trajectory --compare`'s frame was three columns narrower than
    its grid of drops.

  A column is now as wide as its widest header or cell, so some tables are wider than before:
  in imperial units `trajectory --full`'s Energy column is 13 wide. The values printed do not
  change, only the spaces and box characters around them, and CSV and JSON output does not
  change at all. The browser terminal's `come-ups`, `range-table` and `stability` print the
  CLI's new bytes, as before, and its `monte-carlo --wez` and `true-velocity` tables are fixed
  the same way.
- **The PDF dope card states the sign of its Drop, Wind and Lead columns.** Wind (positive =
  the bullet drifts right, held left, so a wind from the right prints negative) and
  Lead (positive = hold ahead of the crossing target) printed side by side with nothing on the
  paper saying which way either went. Every page now carries one line under the table, each
  statement in its column's colour: "Drop + = the bullet is BELOW the line of sight (dial UP)",
  "Wind + = it drifts RIGHT (hold LEFT)", "Lead + = hold AHEAD of the target", in the words
  `compare` and `hold-corridor` use. It is on every card (`trajectory -o pdf`, `adaptive-card -o
  pdf`, and `card.pdf` through the bridge and the C ABI), at every font scale, range unit and
  dial unit. No number changes and the pagination does not change: the legend is the only text
  added. Where it and the footer lines sit is in the next entry.
- **The PDF dope card fits inside its margins at every font scale, whatever the names.** Each
  line was centred on a guess at its width rather than its measured width, and:
  - the `Powder:`/`Bullet:` line was never shortened, so a long powder or bullet name ran off
    the page;
  - header line 1 was cut at 77 characters, so a rifle and location of 11 and 10 characters
    were enough to lose its wind reading (`Alt:0 Wind...`), while 77 wide capitals still ran
    past the margins; the solver label on header line 2 was never shortened;
  - at the large font scales the column headings ran up into header line 2, the Range heading
    and cells started inside the left margin, a `CLICKS` or `SMOA` unit label ran into the next
    column's, and header line 1 always rose into the top margin;
  - at scales near 2.92 a truncated card's note sat inside the bottom margin.

  Every line is now measured in the face that draws it and centred on the page or its column.
  A header or footer line too wide for the margins shortens the names in it (rifle and
  location, solver, powder and bullet, engine and table versions), each ending `...`, never the
  readings, which always print whole: such a header now ends `Alt:0 Wind:10 Mph`. No name
  prints more than 1000 characters, since the font draws combining marks with no width at all.
  So a long label no longer makes `card.pdf` refuse a card as too large; a title still can,
  because the document's metadata carries it whole. A heading,
  unit label or cell too wide for its column prints smaller instead of reaching the next.
  Header line 1 starts under the top margin; from a font scale of 1.57 the headings drop as they
  grow, clear of the rule above them (by 3.7 mm at 3.0); and at 81 of the 251 hundredths from
  0.50 to 3.00, from 1.46 up, the rows close up, by at most 4.9 % (at 2.92) and not at all at
  0.5, 0.8, 1.0, 1.4 and 2.0, so that every line under the table stays above the bottom margin.
  No number changes and the pagination does not change at any scale: every card prints the same
  rows on the same pages. On every surface: `trajectory -o pdf`, `adaptive-card -o pdf`, and
  `card.pdf` through the bridge and the C ABI.
- **A dope card's `Solver:` label says where its numbers were computed, the same on every
  build.** It named the build instead: `online` whenever the `online` feature was compiled in,
  which the release CLI's default features include. So `trajectory -o pdf` and
  `adaptive-card -o pdf` printed `Solver: online` on cards they had solved on the machine (an
  `--online` trajectory has no PDF form), and the bridge's `card.pdf` printed `online` or
  `offline` for the same card depending on the build that embedded it. Every card now reads
  `Solver: offline`, the word builds without the feature already printed, from the new public
  `pdf_dope_card::LOCAL_SOLVER_LABEL`. No other text and no number changes.
- **A `trajectory` that ends short of `--max-range` says so, and why, in every output form.**
  The flight stops at the requested range, at the ground plane (`--bore-height` below the bore),
  or at the 100 s integration cap. Only the table said which; `-o json` and `-o csv` gave a
  shorter `max_range` and nothing else, and `-o pdf` printed the rows the flight reached with no
  note, so `trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 1000 --auto-zero 100
  --sample-trajectory -o pdf` printed rows 109 to 514 yd as if that were the card. Now:
  - `-o json`, `-o csv` and `-o pdf` print `warning: trajectory ends at 515 yd: 1000 yd was
    requested, but the bullet strikes the ground there, 60 in below the bore; raise
    --bore-height, or pass --ignore-ground-impact to fly on through the ground plane` to stderr
    (or the time cap in its place);
  - the JSON gains a `truncated` block (`requested_end`, `reach`, `cause` `"ground"` or
    `"time_cap"`, and that `message`), present only on a short flight, in the browser terminal
    too;
  - the dope card prints `TRUNCATED at 514 yd: 1000 yd requested, the bullet strikes the ground
    at 515 yd from a 60 in bore (--bore-height, --ignore-ground-impact)` in red in its footer on
    every page, as the `adaptive-card` and `card.pdf` cards do.

  Both tables now take their closing line from the same rule, what actually ended the flight,
  instead of the last point's height. So a full-range `--ignore-ground-impact` flight that ends
  below the ground plane no longer reads `Bullet struck ground at 1000 yd` (`... 1000 yards` in
  the browser), as both tables said. No number and no row changes, and a flight that reaches
  its range prints nothing new. The browser's CSV stays pure, as all its CSV does, with no
  warning.
- **The browser terminal refuses an argument the CLI refuses, in the CLI's words, on every
  command.** Its own parsers ran some of it as if it had not been typed:
  - a stray word on `trajectory`, `zero`, `lead`, `estimate-bc`, `powder`, `recoil` and
    `power-factor` (a `300` left after `lead`'s flags was ignored), and an unknown flag on the
    last three;
  - an option given last with no value on those seven, 147 options in all (`trajectory ...
    --max-range` flew the default 1000 yd);
  - `--units` with no value or a word other than `metric` or `imperial` (read as imperial), and
    `trajectory -o` with an unknown format or `pdf` (printed the table);
  - a `reticle generate` layout's flag given to another layout (`reticle generate mil-grid
    --rows 5` dropped `--rows`).

  It also took three spellings the CLI never had: `trajectory -z`, `monte-carlo
  --wind-speed-std` (the CLI's is `--wind-std`, which the browser's help now names) and
  `true-wind --offline`. Each is now refused. Every refusal of this kind, on every browser
  command, is the first line of the CLI's: `unexpected argument '--bogus' found`, `a value is
  required for '--velocity <VELOCITY>' but none was supplied`, `invalid value 'bogus' for
  '--units <UNITS>'`, `unrecognized subcommand 'bogus'`, `the argument '--bc <BC>' cannot be used
  multiple times`. It used to be `Unknown flag: --bogus`, `Unknown come-ups argument '--bogus'`,
  `Error: a value is required for '--velocity'` and the like. The new public
  `terminal_commands::usage` words them. Shared parity cases hold the CLI and the browser to the
  same line for each command and for each of the 362 options the browser takes with a value.
  `trajectory --twist-right` takes its value optionally, as the CLI's does, so `--twist-right
  --latitude 45` no longer fails.
- **`estimate-bc` without `--sight-height` fits with 2 in, as its help says.** It fitted with
  0.05 m (1.9685 in) in imperial, on the CLI and in the browser terminal, while its help and
  every other command's default are 2 in (50 mm metric, which it already used). Fitting the
  CLI's own 2 in card for a 2700 fps, 168 gr, 0.308 in, G1 0.475 load zeroed at 100 yd (its
  200, 300 and 400 yd drops, `--zero-range 100`) gave G1 0.480 and G7 0.242; it now gives
  0.475 and 0.239, the same as with `--sight-height 2`. An explicit `--sight-height`, a metric
  fit, and a fit without `--zero-range` are unchanged. The README and CLI_USAGE examples that
  gave `--sight-height 0.055` "in yards" (0.055 in) now give `2.2` inches, and the trajectory
  options table says 2 in / 50 mm instead of 0.05 yards.
- **The browser terminal's `estimate-bc` reads a metric drop in metres, as the CLI does.** It
  read `--data` drops as millimetres under `--units metric` (its help and CLI_USAGE said
  `m,mm`), a thousandth of what the CLI reads from the same line. `--units metric estimate-bc
  -v 823 -m 10.9 -d 7.82 --zero-range 100 --data "200,0.12012;300,0.44123;400,1.00113"` fitted
  G1 1.200 and G7 0.700 in the browser, both at the search limit and flagged UNRELIABLE; it now
  fits G1 0.475 and G7 0.239, the CLI's answer. The help and CLI_USAGE say `m,m`. A shared fit
  case holds both terminals to the CLI's BC for that line and an imperial one.
- **`true-wind` says why it has no interval in one sentence.** When no 95% interval can be
  given, the line read `95% interval:        none — a single observation with no measurement
  sigma gives nothing to`, then a run of 22 spaces, then the rest of the sentence, with another
  run before its last words; a set of observations with zero spread printed its reason the same
  way. Both reasons now read with single spaces, in the CLI table, in the browser terminal
  (which prints the same line), and in `-o json`'s `uncertainty.message`; the `code` and the
  numbers do not change.
- **The browser terminal refuses a compass wind in the CLI's words.** `trajectory --wind-ref
  compass` with a clock position, or without `--shot-direction`, threw `Error: ` and its own
  wording, with runs of spaces mid-sentence, and the second refusal dropped the CLI's reason:
  "omitting it would silently treat bearings as shooter-relative". Both refusals, for
  `--wind-direction` and for a `--wind-segment` angle, now come from the resolver the CLI uses
  and throw the CLI's message itself, word for word, as the browser's other refusals checked
  against the CLI do. Every run that solves is unchanged.
- **The test suite never reaches the network or reads your home directory.** One CLI test ran
  `true-velocity` without `--offline`, so `cargo test` called the live online service, reading
  the Terms of Service acceptance and any saved token from the real home directory, and on a
  machine that had not accepted the terms it downloaded them. It now compares the local solve
  with a loopback stand-in for the service. A guard keeps the whole class out: while Cargo runs
  this package's tests (it marks each one with `CARGO_BIN_EXE_ballistics`, which every
  `ballistics` process a test spawns inherits, and which `cargo run` and an installed binary
  never have), the CLI and the library refuse every host but loopback, before connecting, use a
  home or cache directory only inside the temp dir, and ignore `BALLISTICS_API_TOKEN`. A test
  that forgets `--offline`, a mock `--api-url` or a private `HOME` now fails instead of
  reaching out. Nothing changes outside the test harness.

### Added

- **`--wind-layer SPEED:ANGLE:HEIGHT`**, on the CLI's `trajectory` and in the browser terminal,
  and **`wind.layers`** in solve-json v1 (with MCP's schema), for the `custom_layers` wind shear
  model under Fixed. `--wind-shear-model` lists every model in both terminals' help.
- `ballistics_engine::wind_shear`: `EkmanBoundaryLayer` (the Ekman model's parameters and its
  wind at a height), `WindShearError`, `WindShearModel::from_name` and `canonical_name`,
  `WIND_SHEAR_MODEL_NAMES`, `check_ekman_latitude`, `validate_wind_layers`, `wind_from_layers`,
  `parse_wind_layer_str_detailed`, `validate_wind_shear_inputs` and
  `WindShearProfile::try_wind_at_altitude`; `terminal_commands::parse_wind_layer_flags` and
  `check_trajectory_wind_shear`, which the CLI and the browser terminal share; and
  `solve_json::WindLayerV1` and `ResolvedLayeredWindV1`.
- **`shot.zero_frame` in solve-json v1** (`"level"` or `"world"`): the frame the elevation search
  reads `target_height_m` in. It defaults to `"level"` for an inclined zero that omits
  `target_height_m`, with a `default_applied` assumption, and to `"world"` otherwise.
  `resolved_request.shot.zero_frame` echoes it when it was supplied or defaulted to `"level"`, so a
  request rebuilt from a `resolved_request` re-zeroes the same way; level shots, stated heights
  and supplied muzzle angles never carry it. `"world"` keeps the old search for an inclined
  request that omits the height. Source-breaking for Rust callers: see Breaking (Rust API).
- `ballistics_engine::terminal_commands::boxes`: the box-drawing helpers the CLI and the
  browser terminal now draw their tables with (`grid_rule`, `grid_row`, `SummaryBox`), and
  `misaligned_boxes`, which names every box in a text whose lines do not line up.
  `terminal_commands::range_table_unit_line` is the unit row `range-table` and `adaptive-card`
  share.
- `ballistics_engine::terminal_commands::resolve_wind_reference`: one entered wind direction in
  the `--wind-ref` frame as the shooter-relative degrees the solvers take, with the refusals of
  a clock position and of a missing `--shot-direction` in compass mode. The CLI and the browser
  terminal both call it.
- **`monte-carlo --drag-model`** on the CLI (default `g1`), as the browser terminal's
  `monte-carlo` already had. The CLI flew every BC as G1 with no way to say otherwise, so a G7 BC
  flew as a G1 bullet: `monte-carlo -v 2700 -b 0.243 -m 168 -d 0.308 -n 300 --seed 7
  --target-distance 500` gives a mean range of 363.96 m and a hit probability of 0.3 %, and
  6.3 % over 408.61 m with `--drag-model g7`. It reaches the fixed-count run, `--adaptive` and
  `--wez`; an omitted model prints the bytes it did before. A shared parity case holds the
  browser's `--wez --drag-model g7` output to the CLI's bytes.
- **`monte-carlo --sight-height`** (inches imperial, mm metric), on the CLI and in the browser
  terminal. It defaults to 2 in / 50 mm, as on every other command; `monte-carlo` had no such
  flag and always flew 0.05 m, so a metric run is byte-identical and an imperial one flies
  0.0508 m, which can move an imperial `--wez` row or a canted run's last digits: `monte-carlo
  -v 2700 -b 0.475 -m 168 -d 0.308 -a 0.1432 -n 200 --angle-std 0.02 --wind-std 2
  --velocity-std 10 --wez --target-size circle:10 --wez-start 100 --wez-end 300` gave P(hit)
  61.5 / 39.5 / 79.5 % and now gives 62.0 / 41.5 / 79.5 %; `--sight-height 1.968503937007874`
  flies the old 0.05 m exactly. It reaches the fixed-count run, `--adaptive` and `--wez`. The command solves no zero
  and reports each shot's departure from the unperturbed one, so the sight height cancels on a
  level shot, and a typed one there prints a one-line note to stderr. It acts in two places:
  - under `--cant`: `monte-carlo -v 2700 -b 0.475 -m 168 -d 0.308 -n 500 --seed 7
    --target-distance 500 --cant 5` gives a mean range of 408.4124 m at `--sight-height 0`,
    408.4348 m at the 2 in default and 408.5247 m at 10 in, and a hit probability of 5.6, 5.6
    and 5.4 %. The 0.05 m flown before gave 408.4345 m and the same printed summary as 2 in;
  - under `--wez`, whose target box is centered on the line of sight, the sight height above
    the bore: with `-n 300 -a 0.1 --target-size 18x30`, P(hit) from 200 to 600 yd is 64.3 /
    35.3 / 16.7 / 7.0 / 1.7 % at 0 in, 65.0 / 34.7 / 15.0 / 6.7 / 1.7 % at 2 in (the rows the
    0.05 m gave) and 63.3 / 32.7 / 14.7 / 5.0 / 1.3 % at 4 in.

  The browser terminal has no `--cant`, so its sight height moves only `--wez`, and a typed one
  outside `--wez` prints the same note above the summary. Two shared parity cases hold the
  browser's `--wez` output to the CLI's bytes at a typed sight height.
- `ballistics_engine::wez::compute_wez_with_sight_height`: `compute_wez_with_humidity` with the
  sight height as its last argument. `compute_wez_with_humidity` is unchanged; it flies the
  0.05 m `BallisticInputs` defaults to.

### Docs

- A card request that omits `sight_height` flies 1.5 in (38 mm), the card contract's own
  default; the CLI's `--sight-height` defaults to 2 in (50 mm). The card's documentation called
  1.5 in the CLI default. A caller that wants a card to match the CLI's output for a load sends
  `sight_height`. The card default does not change.
- A card request that omits `drag_model` flies G7, where the CLI's `come-ups`, `range-table` and
  `wind-card` default to `--drag-model g1`, so a G1 BC sent without its model is flown as a G7 BC:
  2700 fps, BC 0.475, 168 gr, 0.308 in, 2 in sight height, 100 yd zero reads 3.490 MIL at
  2151 fps at 600 yd from such a request and 4.349 MIL at 1679 fps from the CLI. Nothing said
  so. The field, the drag-model type, the bridge documentation, the C header and CLI_USAGE now
  do, beside the card's other defaults that are not the CLI's: still air for a `range_table`
  that omits its wind (the CLI's `range-table` flies 10 mph, or 10 m/s metric, from 90°), and
  an altitude in metres whatever `units` says. Solve-json's documentation, and the MCP `solve`
  tool's schema, now say the same of its `sight_height_m` (0.05 m, not the CLI's imperial
  2 in: 94.10 in of drop at 600 yd for that load where the CLI's is 93.93 in) and of its
  `muzzle_height_m` and `ground_threshold_m` (a flight to `max_range_m`, where the CLI's
  `trajectory` ends at the ground 60 in below its bore). No default changes: saved cards
  replay their stored requests.

## [0.51.0] - 2026-12-02

### Added

- **The browser terminal runs `come-ups`, `range-table`, `compare` and `stability`.** At
  ballistics.sh and ballistics.rs (and in the npm package's `runCommand`), the four commands take
  the installed CLI's flags and print the same table, CSV and JSON, byte for byte, in both unit
  systems, with the same warnings and the same refusals in the same words. A table carries the
  warnings the CLI writes to stderr (a card cut short of its `--end`, an unused
  `--windage-click-value`) where the CLI's terminal shows them; JSON and CSV stay pure.
  `--profile` and `--zero-set` need a saved profile on disk, which a browser does not have, so
  they are refused in one line that says saved profiles are in the installed CLI. For the same
  reason the browser's refusals never point at them: where the CLI says `--velocity is required
  (or use --profile)`, the browser says `--velocity is required`.
- **Every other CLI command answers in the browser.** `mpbr`, `wind-card`, `profile`,
  `hold-corridor`, `explain` and the rest of the installed CLI's commands that the browser
  terminal does not run now say so, and where to get the CLI (the download page,
  https://ballistics.zip, or `cargo install ballistics-engine`), instead of `Unknown command` and
  the help, which read like a typo. Only a word the CLI does not know either is still unknown. A
  command an embedder built out of the module says it was built without it and names its
  feature.
- The browser terminal takes the CLI's `--flag=value` spelling on every command.
- Four Cargo features gate the new commands for embedders: `wasm-come-ups`, `wasm-range-table`,
  `wasm-compare` and `wasm-stability`. `wasm-terminal`, the full browser terminal, includes all
  four.
- `ballistics_engine::terminal_commands`: the four commands' solve and output, which the CLI
  and the browser terminal both call, the display-unit converter they share, and `CLI_COMMANDS`,
  every CLI subcommand marked as run by the browser terminal or by the CLI only. The CLI's own
  tests hold that list to its command set, so a command added to the CLI later cannot fall
  through to `Unknown command` in the browser.
- README and CLI_USAGE lead their installation sections with the prebuilt binaries (the
  installer one-liner, the download page and the GitHub Releases) ahead of crates.io:

  ```bash
  curl --proto '=https' --tlsv1.2 -sSf https://ballistics.zip/install.sh | sh
  ```

### Changed

- The CLI's `come-ups`, `range-table`, `compare` and `stability` now print through the shared
  library code. Their output is unchanged, byte for byte, apart from `compare`'s default sight
  height under Fixed.

### Fixed

- **`compare`'s output changes: its default sight height is now 2 in / 50 mm, as every other
  command's.** Without `--sight-height`, `compare` used the bare number 1.5 in both unit systems:
  1.5 in in imperial, where every other command defaults to 2 in, and 1.5 mm in metric. It now
  flies 2 in / 50 mm, so one load gives the same answer on `compare` as on `come-ups`,
  `range-table` or `trajectory`. Every `compare` that does not type `--sight-height` moves: the
  conditions line reads `Sight: 2 in` or `Sight: 50 mm`, JSON's `conditions.sight_height` is
  `2.0` or `50.0`, and the zero angles, drops and drop dials change. Imperial, zeroed at 100 yd:
  a G7 0.243, 175 gr load at 2650 fps drops 1.31 mil at 300 yd (was 1.40) and 0.52 at 200 yd
  (was 0.59); a G7 0.523, 168 gr load at 2700 fps 1.08 at 300 yd (was 1.17). Metric: a G7
  0.243, 11.3 g load at 808 m/s zeroed at 100 m drops 5.24 mil at 600 m (was 5.64) and 1.53 at
  300 m (was 1.86). Drift, velocity and energy move only in digits the table does not print (the
  metric 100 m velocity, 746.5262 m/s before, is 746.5257 m/s after). Type `--sight-height 1.5`
  for the old imperial result.
- **`mpbr`'s metric default vital zone is now 20 cm.** Without `--vital-zone`, `mpbr` used 8 in
  both unit systems, so a metric run solved for an 8 cm vital zone instead of the intended
  8 in. Metric `mpbr` without `--vital-zone` now solves for 20 cm: for a 10.9 g load at 823 m/s,
  G1 0.475, the maximum point-blank range goes from 199 m (optimal zero 172 m) to 277 m (237 m).
- **`trajectory`'s fallback velocity is 2800 fps in metric too.** With no `-v` from the flags, a
  CSV profile or a saved profile, `trajectory` used 2800 in both unit systems, so a metric run
  flew 2800 m/s. It now flies 853.44 m/s, which is 2800 fps.
- **The browser terminal's `trajectory` falls back to the CLI's load.** With no `-v`, `-b` or
  `--max-range`, the browser flew 2700 fps / 823 m/s, a BC of 0.475 and 914.4 m in metric, where
  the CLI flies 2800 fps / 853.44 m/s, 0.5 and 1000 yd / 1000 m. Both now use one shared set of
  fallbacks. In the browser, `trajectory --max-range 300` (its default 168 gr .308) now reaches
  300 yd at 2268 fps in 0.36 s (was 2154 fps, 0.37 s), the CLI's answer for the same load;
  metric at 300 m, 677 m/s (was 642 m/s).
- **A negative value can be typed as its own token on every command.** `--temperature -10`,
  `--shooting-angle -5`, `--latitude -33.9`, `--zero-poi-up -0.5`, `--altitude -200` and every
  other flag that takes a number now read the number as the value, exactly as `--flag=-10` does.
  Before, the CLI read `-10` as a short flag and refused the command, so every cold
  temperature, southern latitude, downhill angle or left or low offset needed the `=` spelling.
  A flag missing its value still does not take the next flag as its value.
  `--powder-temp-curve` and `powder --sweep`, whose values can start with a negative
  temperature, take one too.
- **A barrel twist of zero or less is refused on every command that takes one.**
  `stability -t 0` printed a stability factor of 0.00 and a negative twist the stability of its
  magnitude; `trajectory --twist-rate` and `profile save --twist-rate` took either, and the
  trajectory then flew with no spin drift. All four twist flags (those three and `true-wind`'s)
  now refuse it as `twist rate must be positive and finite`, the words the library's truing
  validation uses, in the browser terminal too. `true-wind` no longer caps a twist at 1000 in
  either unit system, so a slow metric twist such as 1219 mm (1:48 in) is accepted.
- The install command printed in the GitHub release notes fetched the download page instead of
  the installer. It now fetches `https://ballistics.zip/install.sh`.

## [0.50.1] - 2026-11-03

A patch release: no API change and no numeric change.

### Security

- **The engine no longer depends on `zip`.** `ndarray-npy` is now built without its default
  `compressed_npz` feature: the engine only reads plain `.npy` drag tables (`read_npy`), never
  `.npz` archives. `zip` 6 carries open advisories (a critical archive-cloaking / file-overwrite
  issue, unbounded symlink targets, an AES HMAC bypass and a legacy-decoder denial of service),
  none of which the engine could reach, but every crate, binding and app that built
  ballistics-engine 0.50.0 compiled it and its lockfile flagged it. Building 0.50.1 removes it.
  This repository's own lockfiles still list `zip` through two test-only reference crates (the
  released 0.49.0 engine used by the byte-identity tests, and the 0.21.5 engine the differential
  fuzzer compares against); neither is shipped.

## [0.50.0] - 2026-11-03

A minor bump, because the Rust API breaks below.

**Humidity is handled one way on every path and surface.** The same physics, units, default
and validation now apply wherever a relative humidity enters the engine.

- **Physics.** Every solver family flies the same humid air through one per-step lookup,
  `atmosphere::air_at`. That covers `TrajectorySolver`, `compute_derivatives`,
  `try_integrate_trajectory`, `try_solve_trajectory_rust`, `fast_integrate*` and the lean Monte
  Carlo.
- **Units.** A humidity is a percent on every Rust field, `--humidity` flag and app surface.
  Only the SI JSON's `relative_humidity` carries a fraction, and so do the request-file axes
  that follow it: `error-budget --sigma relative-humidity=`, `tolerance --domain
  relative-humidity=` and the perturbation API's `InputAxis::RelativeHumidity`.
- **Default.** An omitted humidity is 50 %, unless another reading supplies it (a saved profile, the
  shot day for `--zero-humidity`), with two exceptions: an `.a7p` file's absent humidity is 0 % (the
  format's own meaning), and the bridge's `true.*` commands require `humidity_pct`.
- **Validation.** One rule applies at every boundary: `RelativeHumidity::try_percent` and
  `RelativeHumidity::try_fraction`.

One model change moves every surface, apps and services that embed the engine included, and is
disclosed on its own under **Changed (physics): one vapour model aloft**. The air above and below
the station now holds the station's water-vapour mole fraction for its sound speed, its density and
its pressure lapse alike. Nothing moves at 0 % humidity, or at the station's own height. Flat fire
moves by under 0.1 mm at 1000 m. High-angle fire, and shots far above or below the station, move by
tenths of a metre to metres.

Apart from that change, `TrajectorySolver` output is byte-identical at every humidity from 0 to
100 %, so the CLI, the browser terminal, the C ABI, the bridge and the apps built on them fly
exactly as before. The kernels' own change is listed under Numeric shifts.

One CLI behaviour changes on its own, under **Changed (behaviour)**: every command that takes a
saved profile now flies the profile's stored weather (temperature, pressure and its type,
humidity, altitude, density altitude), field by field. In 0.49.0 only `trajectory`,
`plan-truing` and `dsf` did; the other thirteen flew the flags' defaults.

### Breaking (Rust API)
- **The kernels take a `KernelAtmosphere`, which carries the humidity.** It replaces the
  `(f64, f64, f64, f64)` atmosphere tuple, which had no humidity in it:
  - `trajectory_integration::TrajectoryParams.atmos_params` becomes `atmosphere: KernelAtmosphere`.
  - `fast_trajectory::FastIntegrationParams.atmo_params` becomes `atmosphere: KernelAtmosphere`.
  - The tuple parameter of `derivatives::compute_derivatives`, `try_solve_trajectory_rust`,
    `solve_trajectory_rust` and `fast_trajectory::aerodynamic_jump_launch_offset_rad` becomes
    `&KernelAtmosphere` (`KernelAtmosphere` for the two `solve_trajectory_rust` functions).

  Build the atmosphere with `KernelAtmosphere::Station(StationAir::new(alt, t_c, p_hpa,
  RelativeHumidity::try_percent(rh)?)?)` or `KernelAtmosphere::uniform(density, sound_speed)?`.
  A legacy tuple converts in one line with `KernelAtmosphere::from_legacy_params(tuple,
  humidity)?`. [MCCOY_MIGRATION.md](MCCOY_MIGRATION.md) has the migration.
- **Some legacy tuples that 0.49.0 flew are refused by `from_legacy_params`.**
  `tests/kernel_atmosphere_legacy_tuples.rs` lists every class, measured on 0.49.0's
  `compute_derivatives`, with the error each one now gets:
  - Direct mode `(density, sound speed, 0, 0)`:
    - a negative density, which 0.49.0 flew as a forward drag, is `UniformDensityOutOfRange`;
    - an infinite sound speed, which it flew as Mach 0, is `NotFinite`.
  - Standard mode `(altitude, temperature, pressure, ratio)`:
    - a NaN or -inf ratio, flown as 1.0, is `NotFinite` on `density_ratio`;
    - a ratio of 2 or more is `DensityRatioOutOfRange` (`compute_derivatives` flew any ratio
      above 0; `fast_integrate` already refused it);
    - a negative pressure, flown on its ratio alone, is `NonPositivePressure`;
    - a temperature at or below -273.15 °C is `AtOrBelowAbsoluteZero`;
    - a temperature above water's critical point (373.946 °C) is `ImpossibleAir` when the air
      is humid, where 0.49.0 flew pure steam's sound speed at any humidity. Dry air there flies
      (see Changed (behaviour));
    - air that cannot exist at the stated humidity is `ImpossibleAir`. 0.49.0's kernels flew
      every station dry, so they never saw it.
  - A finite ratio of 0 or less still means "not supplied" and flies 1.0.
  - Exact vacuum still converts: see `KernelAtmosphere::uniform` under Changed.
  - The tuples 0.49.0 flew to a NaN acceleration are each a named refusal now. These are a
    direct density of NaN or of 2 or more, a direct sound speed of 200 m/s or less, a standard
    pressure of 0, NaN or +inf, a +inf ratio, and a NaN or infinite altitude or temperature.
- **`tolerance::ToleranceAxisV1` gains `near_at_physical_boundary` and
  `far_at_physical_boundary`**, so a struct literal must name them (they deserialize as
  `false` when absent). `perturbation::physical_domain` and `PhysicalDomain` are new, and the
  `RelativeHumidity` axis's `AxisKind::Continuous` unit is `"fraction"`, where it was `""`.
- **`ProfileData` gains `flown_humidity`, `flown_humidity_note` and
  `ProfileData::validate_humidity`.** They give the humidity a flight of the profile flies, what a
  stored band reading flies as, and the one validator's verdict on the stored humidity.
- **`try_integrate_trajectory` returns `KernelInputError`**, not `WindSegmentError`. The new type
  is a malformed wind segment or a refused atmosphere zone. `try_solve_trajectory_rust` still
  returns `WindSegmentError`.
- **`compute_derivatives` and `fast_integrate*` measure a point's height from the
  `KernelAtmosphere` station's altitude**, not from `inputs.altitude`, so the inputs cannot fly a
  different station from the atmosphere. The integrating entries (`try_integrate_trajectory`,
  `try_solve_trajectory_rust`, `fast_integrate*`) copy the station's altitude, temperature,
  pressure and humidity into the inputs they fly.
- **`BallisticInputs.humidity`, a 0-1 FRACTION, is renamed `humidity_percent`, a PERCENT**
  (default 50). Write the percent, or delete the `/ 100`. The
  `BallisticInputs::humidity_percent()` accessor is `#[deprecated]`, kept for one release: it
  returns the field, a percent. 0.49.0's clamped into 0-100; 0.50.0 clamps a humidity nowhere,
  so from 0 to 100 the two return the same percent. A `..Default::default()` literal that never
  names the field compiles unchanged and keeps 50 %. Every `TrajectorySolver` constructor sets the
  field from its `AtmosphericConditions.humidity`.
- **`wez::compute_wez_with_humidity` is the WEZ sweep with a final `humidity:
  RelativeHumidity`.** In 0.49.0 the sweep always flew 50 %. `wez::compute_wez`, the 24-argument
  form, is `#[deprecated]`, kept for one release: it is `compute_wez_with_humidity` at
  `RelativeHumidity::DEFAULT`, the 50 % 0.49.0 flew.
- **`atmosphere::get_local_atmosphere` is `#[deprecated]`.** It is dry by contract; use
  `air_at(&KernelAtmosphere::Station(StationAir::new(..)?), None, 0.0, altitude_m)`, or
  `StationAir::with_density_ratio` for a caller-held density ratio. Its sound speed is now the
  engine's one dry value, `sqrt(1.4 · 287.0531 · T)`, where it was `sqrt(401.874 · T)`. That is
  +4.23e-7 relative, +0.00014 m/s at 15 °C. Under `clippy -D warnings` the deprecation is an error.
- **New crate-root names.** These are now exported from the crate root: `RelativeHumidity`,
  `StationAir`, `KernelAtmosphere`, `LocalAir`, `air_at`, `AtmosphereError`,
  `AtmosphereErrorReason`, `DEFAULT_HUMIDITY_PERCENT` and `HUMIDITY_SENSOR_TOLERANCE_PERCENT`.
  `trajectory_integration::KernelInputError` and `AtmoSock::validate` are new too.
  `perturbation::InputAxis` has a `RelativeHumidity` variant, so a glob import of both
  `ballistics_engine::*` and `InputAxis::*` makes `RelativeHumidity` ambiguous. Name one of them.
- **`wind_scenarios::WindScenarioError` gains `InvalidHumidity(AtmosphereError)`
  and `ZeroFailed { message }`**, so an exhaustive `match` needs an arm for each. Its new
  `Atmosphere` variant is described with the other typed flight errors below.
  - A load's `humidity_pct` beyond the sensor band, NaN or infinite, is `InvalidHumidity`, at the
    field `humidity_pct`. 0.49.0 reported a NaN as `InvalidLoad { field: "humidity", .. }` and
    flew 150 as 100 %.
  - A load whose zero cannot be solved for a non-atmospheric reason is `ZeroFailed`. It was
    a `SolveFailed` of a scenario named `<zero>`, a placeholder no scenario set contains.
- **Typed air refusals survive service boundaries.** The new variants
  `card_service::CardServiceError::Atmosphere`, `truing_service::DsfServiceErrorV1::Atmosphere`,
  `truing_uncertainty::UncertaintyTruingErrorV1::Atmosphere` and
  `wind_scenarios::WindScenarioError::Atmosphere` each carry an `AtmosphereError`; exhaustive
  matches need an arm for them. `TruingPlanErrorV1::atmosphere_error` is a new optional field
  that struct literals must supply; serialization skips it. These retain a refusal found in
  flight until the calling surface can name its originating station reading and units.
  `UncertaintyTruingErrorV1` retains its `Eq` contract, including for a refused NaN.
  `AtmosphereError::in_error` follows typed error causes;
  `temperature_refusal` and `temperature_refusal_from` format a late temperature refusal,
  with the latter retaining a density-altitude origin. `card_service::air_refusal_for_error`
  provides the same formatting for card requests. `truing_dsf::solve_for_dsf_checked` keeps
  the typed cause; the existing `solve_for_dsf` still returns its string error.
- **`wasm::Calculator::set_humidity` returns `Result<Calculator, JsValue>`** (wasm32 only). It
  refuses a humidity beyond the sensor band itself; JavaScript chains as before and catches the
  throw.
- **New refusal API.** `AirField`, `AirSpelling` and `AirRefusal` are exported from the crate
  root. `AtmosphereError::refusal_in` states a refused station air in a surface's own words and
  locates the field to blame; `AtmosphereError::explanation` is the reason alone, and
  `atmosphere::parse_humidity_percent_text` parses a typed percent through the one validator,
  and `atmosphere::reading_text` writes a reading the way a refusal quotes it.
  `AtmosphericConditions` gains `resolved_station`, `station_air`, `station_origin`,
  `air_refusal`, `air_refusal_from`, `air_refusal_named` and `air_refusal_named_from`;
  `ProfileData` gains `stored_station`, `air_refusal` and `air_refusal_in`;
  `TruingModelInputsV1` and `WindTruingRequest` gain `air_refusal`;
  `card_service::air_refusal` and `profile_import::a7p_air_refusal` are new.
  `StationPressureOrigin` (exported from the crate root) says where a station pressure came
  from (a reading, the standard pressure at the altitude, a QNH reduced there), so every
  surface blames a station above the troposphere on the reading that put it there.
  `AirSpelling::altitude_unit` (an `AltitudeUnit`, `Meters` or `Feet`, exported from the crate
  root) is the unit every altitude a refusal quotes is stated in, and
  `AtmosphereError::explanation_in` gives the reason with its altitude in a chosen unit.
  `AtmosphericConditions::air_refusal` and `air_refusal_from` take the surface's `AirUnits`
  (a `TemperatureUnit`, a `PressureUnit` and an `AltitudeUnit`), and `AirSpelling` carries its
  `temperature_unit`. `AtmosphericConditions::for_density_altitude_named` states a density
  altitude no air has in a terminal's words, and `StationPressureOrigin::DensityAltitude` marks a
  density altitude's station. `StationOrigin` (exported from the crate root) is what a surface
  that resolved its own station states to `air_refusal_from` and `air_refusal_named_from`: the
  pressure's origin, the QNH as it was given (so a refusal quotes it, never the station pressure
  reduced from it), and a `StationTemperatureOrigin` saying whether a density altitude gave the
  temperature; `AirSpelling` carries the same as `qnh_text` and `temperature_origin`, and
  `ProfileData::stored_station` returns it. The one rule for each station reading has its own
  functions in `atmosphere`: `check_station_temperature_c`, `check_station_pressure_hpa`,
  `check_temperature_flag`, `check_pressure_flag`, `check_altitude_flag` and
  `station_for_density_altitude` (with `AtmosphereErrorReason::NoAirAtDensityAltitude`), and
  `pressure_altitude_m` is the pressure altitude of any station pressure.
  `BallisticsError::in_terminal_words` states a refusal of air aloft, found in flight, the way a
  terminal states every refusal of its air.

### Changed (physics): one vapour model aloft, on every surface
- **What changed.** In 0.49.0 the air away from the station's height modelled its water vapour
  two ways at once:
  - the density kept the station's water-vapour mole fraction `x_v`;
  - the sound speed kept the station's relative humidity, so it re-derived a smaller `x_v` in
    the colder air aloft;
  - the pressure lapse was dry.

  Now the station's air is well mixed. One `x_v` is held at every height for all three, and the
  lapse is the moist (virtual-temperature) one: the dry hydrostatic exponent times
  `M_m / M_a = 1 - x_v (1 - M_v / M_a)`, the molar-mass factor the CIPM-2007 density already
  applies. Humid air is lighter, so its pressure falls a little more slowly with height. A
  downrange atmosphere zone (`AtmoSock`) is the governing air within its stretch of range, with
  its own `x_v`. Held aloft, `x_v` exceeds saturation in the colder air: at every height above a
  saturated station, and from about 2.2 km above a 15 °C / 50 % station and 0.4 km above a 35 °C /
  90 % one. At +3 km it is 1.35 times saturation over the first and 2.06 times over the second, and
  at +10 km 34 and 29 times. Condensation is not modelled.
- **What it moves.** Every solver path at a humidity above 0, off the station's height:
  - `TrajectorySolver`, and so the CLI, the browser terminal, the C ABI, the bridge, solve-json,
    explain, error-budget, the cards and PDFs, truing, Monte Carlo, WEZ and hold-corridor;
  - the kernels and the lean Monte Carlo;
  - rockets-engine, the Python and Ruby bindings, and apps and services that embed the engine,
    once they move to 0.50.0.
- **What it does not move.** Everything at 0 % humidity, bit for bit; the station's own air
  (its density and sound speed); density altitude; and the muzzle Miller Sg, Litz spin drift
  and the Litz aerodynamic jump formulas.

The air over a sea-level station at 1013.25 hPa, 0.49.0 → 0.50.0:

| Station | Height | Sound speed | Density |
|---|---|---|---|
| 15 °C / 50 % | +1 km | 336.764 → 336.883 m/s (+0.035%) | 1.1086 → 1.1090 kg/m³ (+0.038%) |
| 15 °C / 50 % | +3 km | 328.746 → 329.022 m/s (+0.084%) | 0.9068 → 0.9078 kg/m³ (+0.118%) |
| 35 °C / 90 % | +1 km | 350.299 → 350.917 m/s (+0.176%) | 1.0267 → 1.0289 kg/m³ (+0.213%) |
| 35 °C / 90 % | +3 km | 341.782 → 343.277 m/s (+0.437%) | 0.8513 → 0.8569 kg/m³ (+0.654%) |

`TrajectorySolver` shots, 0.50.0 minus 0.49.0. They use RK4 and a .308 175 gr bullet (G7 0.243,
2600 fps, 1.24 in, 1:10 twist, 1.5 in sight height). The flat shot is zeroed at 100 m and flown
to 1000 m. The lob is fired at 30° and flown until it falls 100 m below the muzzle.

| Shot | 15 °C / 50 % | 35 °C / 90 % |
|---|---|---|
| Sea level, flat: drop at 1000 m | -0.007 mm | -0.035 mm |
| Sea level, flat: speed at 1000 m | -0.0006 m/s | -0.0027 m/s |
| Sea level, 30° lob: range | -0.383 m (4643.83 → 4643.44 m) | -2.656 m (4967.34 → 4964.68 m) |
| Sea level, 30° lob: apex | -0.008 m | -0.102 m |
| Sea level, 30° lob: impact speed | -0.008 m/s | -0.054 m/s |
| 1500 m station (845.6 hPa), flat: drop at 1000 m | -0.007 mm | -0.029 mm |
| 1500 m station, flat: speed at 1000 m | +0.0007 m/s | +0.0038 m/s |
| 1500 m station, 30° lob: range | -0.489 m (5241.57 → 5241.08 m) | -3.477 m (5613.81 → 5610.33 m) |

The flat shot barely moves because the bullet stays within metres of the station's height. A
1500 m station is the governing air for its own shots, so its flat fire barely moves either. Its
lob moves a little more than at sea level, because the same relative humidity holds more vapour
at the lower pressure. A golden diff of the CLI corpus against the 0.49.0 binary, run once,
measured this: 70 of its 418 runs move, every one at a humidity above 0, by at most 3.4e-4
relative (the 30° lob's time of flight at 100 %). Every run at 0 % is byte-identical, and most
table outputs round the change away.

### Changed (behaviour)
- **BEHAVIOUR CHANGE: every command that takes a saved profile flies its stored weather.**
  `profile save` stores a temperature, a pressure and its type, a humidity, an altitude and,
  if one is given, a density altitude. In 0.49.0 only `trajectory --saved-profile`,
  `plan-truing --profile` and `dsf --saved-profile` flew them. `come-ups`, `range-table`,
  `wind-card`, `mpbr`, `lead`, `compare`, `hold-corridor`, `mark-to-range`, `bdc-match`,
  `optimal-zero`, `adaptive-card`, `reticle hold` and `stability` loaded the profile's bullet
  and zero and flew the flags' defaults (59 °F, 29.92 inHg, 50 %, sea level) with nothing said,
  so one profile gave different dope on different commands. Now all sixteen resolve each
  station field by one rule, in one resolver: a typed flag wins (a typed value equal to the
  default too), then the stored value, then the command's documented default.
  - Engine output, for a profile saved with `-v 2700 -b 0.475 -m 168 -d 0.308 --zero-distance
    100 --temperature 95 --humidity 100`:

    | `come-ups --profile hot`, 1000 yd | velocity | come-up |
    |---|---|---|
    | 0.49.0: the flags' defaults, 59 °F and 50 % | 1199.56 fps | 10.83 mil |
    | 0.50.0: the stored weather, 95 °F and 100 % | 1273.61 fps | 10.27 mil |

    `trajectory --saved-profile hot` flew the stored weather already and does not move. Typing
    `--temperature 59 --humidity 50` gives the 0.49.0 numbers back.
  - The qualifiers keep their MBA-1417 rules, now on every command. The stored pressure type
    applies to the stored pressure only, never to a typed `--pressure`. A stored density
    altitude flies its derived station unless the run gives a pressure or an altitude of its
    own. A stored temperature or pressure keeps its presence marker. The zero is solved in the
    same air.
  - `compare` flies each `--profile` load in its own stored weather and each `--load` spec in
    the typed or default air. When the loads fly different air it says so on stderr, and in
    `-o json` each load that flies other air than the first carries an `air` object
    (`temperature`, `pressure`, `humidity`, `altitude`). A run whose loads share one air is
    byte-identical.
  - `stability` flies the stored temperature, pressure, altitude and density altitude; its
    Miller correction reads no humidity.
  - A profile saved with no weather flags flies exactly what no profile flies, on every
    command. The 59 °F / 29.92 inHg `profile save` stores for an omitted flag is no reading, so
    the run's own default flies in its place. Output for such a profile, flown in the unit
    system it was saved in, was byte-compared against the build before this change on all
    seventeen commands that take a saved profile (`dial-plan` included), in both unit systems,
    at sea level and at 5000 ft: identical. One case moves on `trajectory`,
    `plan-truing` and `dsf`, which flew the stored value before: a profile saved in imperial
    with no pressure, flown in a metric run, now flies the metric default of 1013.25 hPa, as no
    profile does, instead of 29.92 inHg converted (1013.21 hPa). At sea level, where the
    standard air does not replace it, `-u metric trajectory --saved-profile` of such a profile
    moves from 551.2776 to 551.2691 m/s at 600 m.
  - A stored value is checked where it flies, and only there.
    - A stored humidity outside the sensor band is refused by every command that flies it,
      naming the field and the file to edit. `trajectory` now prints that refusal as
      `Error: ...`, not `Error loading saved profile: ...`.
    - A run that types `--humidity`, `stability`, `dial-plan` and `reticle hold --drop-mil`
      never read the stored humidity, and no longer refuse the profile for it.
    - Stored air that cannot exist is refused naming the profile field each reading came from
      (`profile 'p' field temperature`, `field pressure`, `field altitude`, or `field
      density_altitude` for a stored density altitude's station). `trajectory` and
      `plan-truing` named the `--temperature`, `--pressure` and `--altitude` flags for a
      stored reading.
    - `plan-truing` no longer range-checks a stored temperature or pressure against the typed
      flags' ranges under the flag's name. It checks it as every command does, by the
      impossible-air rule.
  - On `trajectory`, a `--profile` CSV `ZERO_ALT` cell now stops a saved profile's stored
    density altitude, as a typed `--altitude` or a `--location` CSV altitude does. In 0.49.0 the
    stored density altitude superseded it.
  - `hold-corridor`, `mark-to-range`, `bdc-match`, `optimal-zero`, `adaptive-card` and
    `reticle hold` now convert a saved profile to the run's units, as every other command does.
    They read a profile saved in the other unit system as if it were in the run's: a metric
    profile's 823 m/s flew as 823 fps in an imperial run. For a profile saved with `-u metric -v
    823 -b 0.475 -m 10.9 -d 7.82 --zero-distance 91.44`, `reticle hold --range 300` held 15.62
    mil; it now holds 1.25 mil.
  - Every consumer's `--help` names the profile as the fallback for each station flag
    ("Omitted: the --profile's stored temperature, else ICAO standard at --altitude ...").
- **A humidity outside the sensor band is refused, never clamped.**
  - The band is `HUMIDITY_SENSOR_TOLERANCE_PERCENT` = 5 points around 0-100 %, so a percent from
    -5 to 105, or a fraction from -0.05 to 1.05.
  - Outside the band means above 105 % or below -5 %, a fraction above 1.05 or below -0.05,
    NaN or infinite. These are now an error naming the field on every surface. The surfaces are
    `TrajectorySolver` (solve, zero, Monte Carlo, BC fit), every CLI command and `--location`
    CSV, saved profiles, the browser terminal, the C ABI (`NULL` or an error code), the bridge
    (`solve`, `card.*`, `profile.*`, `true.*`), hold-curve, corridor, truing, the WEZ sweep, the
    lean Monte Carlo and every kernel's `AtmoSock` zones.
  - 0.49.0 clamped such a value into 0-100 on the solver surfaces, so 150 % flew as 100 %. That
    covered the library, `wind-card`, `compare`, a `--location` CSV, the C ABI and most
    browser-terminal commands. Most other CLI commands already refused anything outside 0-100
    at the flag.
- **Air that cannot exist is refused on every solve.** That is a humidity needing a
  water-vapour mole fraction of 1 or more: more vapour pressure than the air has in total, such
  as saturated air at 101 °C and 1013.25 hPa. A station or zone whose pressure is 0 or less, or
  whose temperature is at or below -273.15 °C, is refused too. 0.49.0 capped such air, or flew
  NaN. It is the test `atmosphere.density_altitude` already applied, and both now state the same
  reason.
  - The online client applies the whole rule too, before any request is sent. That covers
    `true-velocity`'s default API path and `trajectory --online` or `--compare`, through
    `ApiClient::true_velocity` and `calculate_trajectory`. A humidity beyond the band, or air
    that cannot exist, is an `ApiError::RequestError` in the request's own words, and nothing
    is sent. 0.49.0's client checked neither.
  - Every surface refuses it before any work, with the cause first, naming the reading where it
    was given and the air it cannot exist in. The CLI names the flag:
    `--humidity = 100 at 101 °C and 1013.25 hPa: no such air exists: ...`. It names
    `--zero-humidity` for `trajectory --auto-zero`'s zero day when the zero day has a humidity
    of its own (an inherited one keeps the shot day's name), `--location CSV column HUMIDITY`,
    or `profile 'NAME' field humidity` for a saved profile's air. `card.*` names `humidity` in
    the card's units, `true.*` names `humidity_pct`, solve-json names
    `relative_humidity = 1 at 373.15 K and 100000 Pa`, the browser terminal names its flag, and
    the npm `Calculator` names its setter (`setHumidity = 100 at 212 °F and 29.92 inHg`).
  - Such air at a station above the troposphere because no pressure was given, or because a
    plausible QNH was reduced there, is blamed on the altitude on every surface: "...; no
    --pressure was given, and the standard pressure at the station altitude of 20000 m is a
    pressure altitude of ... m, outside the troposphere (-5000 m to 11000 m): check the
    altitude's unit", never "check the pressure's unit" for a pressure nobody typed.
  - A command that solves many rows or candidates exits 1 with the cause, never a table of
    failed rows or a wrong suspect. `lead` printed every row as failed and exited 0.
    `plan-truing` reported a shortage of reachable ranges, `optimal-zero` a "fitted zero" no
    search found, `adaptive-card` blamed `--end`, `hold-corridor` a scenario named `<zero>`,
    and `compare`, the cards and `true.fit` a failed zero solve or forward model.
    `true-velocity`, `true-wind` and `plan-truing` no longer print a progress line first.
  - The profile commands apply the same rule. `profile.validate` reports stored air that cannot
    exist as a warning (`valid: false`). `profile.export_a7p`, `profile.import_a7p` and the CLI's
    `profile save` and `profile import` refuse it, so no stored profile is one every solve
    refuses.
- **A reading inside the band flies exactly as its end.** A reading is stored as exactly 100 %
  or 0 %, so it flies exactly as 0.49.0's clamp flew it. Weather meters and phone sensors read a
  little above 100 % in fog.
  - **One echo rule.** A surface that reports the air a run flies states the end it flies as.
    A surface that displays stored data shows the stored value and, when that is outside 0-100,
    says what it flies as:
    - `trajectory`'s stderr `Effective values` line gains the humidity flown:
      `altitude=0, temp=95.0, pressure=29.92, humidity=100.0%`, whether it came from a flag, a
      `--location` CSV or a saved profile;
    - every flight of a saved profile flies, and echoes, a stored 102 as 100, and `dsf`, which
      re-saves the profile it trues, stores 100;
    - `profile show` prints the stored `Humidity: 102.0%` and a `flies as: 100.0%` line below
      it, and prints a stored -0 as `0.0%`, not `-0.0%`;
    - the bridge's `profile.validate` and `profile.normalize` echo the stored 102 unchanged and
      add `"flown_humidity": 100`. The member is absent for a stored value in 0-100, and for one
      that does not fly.
  - CLI `--humidity 102`, `105`, `-3` and `-5` are byte-identical to `100` or `0` on every
    command. Most commands refused them in 0.49.0.
  - `profile save --humidity 102` stores 100.
  - `.a7p` export writes a stored band value as 100 % or 0 %.
  - The online client sends the end it reads as, at full precision: 37.375 % used to be sent as
    37.4.
- **solve-json and the bridge accept a `relative_humidity` from 1.0 to 1.05, and from -0.05 to
  0.** 0.49.0 refused them with `invalid_value`, so a phone or weather-meter reading of 101.7 % in
  fog, sent as 1.017, failed the solve. The value flies exactly as 1 (or 0), and `resolved_request`
  echoes the end it flew. The MCP solve schema states the band: minimum -0.05, maximum 1.05.
- **Every numeric `--location` and `--profile` CSV cell is read one way.** A cell is trimmed,
  so ` 70` is 70, as it is on `--humidity`. An empty or blank cell is absent. Any other cell
  that is not a finite number stops the run with an error naming the column and quoting the
  cell: `--location CSV column HUMIDITY = '65%': not a number; relative humidity is a percent
  from 0 to 100 (...)`. In 0.49.0 such a cell was read as absent, so `65%` silently flew 50 %
  (or a saved profile's humidity), `5g` in a TEMPERATURE column flew 59 °F, and a ` 95` padded
  temperature flew 59 °F too. A literal `nan` DA cell was read as absent; it is now refused.
  This covers every numeric column `trajectory` reads, in both files. Every cell is read before
  any is used, so a bad cell stops the run even when a flag overrides its column. The same rule
  now holds for `wind-card --wind-speeds`: an entry that is no number is refused by name, as
  `--wind-angles` already refused one, where 0.49.0 dropped it from the card.
- **The humidity axis of `error-budget --sigma` and `tolerance --domain` says it is a
  fraction.** These are request-file axes, and a request file's humidity is a fraction, so they
  stay fractions. There is no percent alias.
  - `--sigma relative-humidity=S` refuses an `S` of 1 or more, naming the unit. 0.49.0 took
    `relative-humidity=5` (a percent meant as 5 points) as a 500-point sigma that dominated the
    ranking.
  - `--domain` refuses a bound outside the axis's physical range (a humidity outside 0 to 1, a
    negative wind speed) for that, naming the unit, before it looks at the nominal. 0.49.0
    refused `relative-humidity=20:80` for where the nominal sat.
  - The missing-domain hint reads `(as a fraction, 0.5 = 50 %)`, and the table prints the
    nominal as `nominal 0.500000 fraction`. Both commands' `--help` give a humidity example.
- **`tolerance` searches a saturated or dry humidity, and a calm wind.** Every 100-105 % (or
  -5-0 %) reading resolves to a humidity of exactly 1 (or 0), the edge of the axis, and every
  domain was refused for such a nominal. Now the nominal may sit on its domain's matching
  bound, such as `relative-humidity=0.5:1` at saturation or `wind-speed=0:20` in calm air.
  Only the other direction is searched. The closed side is reported as
  `near_at_physical_boundary` or `far_at_physical_boundary` (`-o json`), or as `not searched --
  the nominal is at the axis's physical boundary` in the table. It is never reported as a bound
  or as "no effect". `error-budget` already took a one-sided difference there. A nominal on
  any other bound is still refused.
- **`KernelAtmosphere::uniform(0.0, c)` is an exact vacuum again.** Its density may be 0, and
  is refused only when negative, NaN or 2 or more. The flight feels gravity and nothing else:
  `compute_derivatives` gives exactly `[0, -9.80665, 0]` at 800 m/s, as 0.49.0's did for the
  `(0, c, 0, 0)` tuple, and it is the one way to switch drag off. `fast_integrate` flies it too (0.49.0's refused a density of 0), and `-0.0` is stored as
  `0.0`. The refusal reads "air density must be at least 0 (a vacuum) and less than 2
  kg/m^3".
- **A NaN humidity is NaN air on the raw primitives, never steam.** `calculate_atmosphere`,
  `calculate_air_density_cimp` and its `cipm` alias, `moist_speed_of_sound`,
  `get_local_atmosphere_humid`, `density_matched_altitude_m` and an unvalidated `AtmoSock` zone
  flown through `air_at`, `compute_derivatives` or `integrate_trajectory` now return NaN for a
  NaN humidity. So do a NaN pressure and air above water's critical point. 0.49.0 capped the NaN water-vapour
  mole fraction at 1 and flew pure steam: 0.811 kg/m³ and 386.9 m/s at 15 °C and 1013.25 hPa.
  Every finite result is bit for bit unchanged. These functions are documented as raw
  primitives: a number outside 0-100 is clamped, and a NaN propagates. Validate with
  `RelativeHumidity` and build a `StationAir`. Every validated surface already refused a NaN.
- **The browser terminal's help lists every flag it parses.** `trajectory` gains entries for
  `--pressure-type`, `--density-altitude`, a Zero Day group (`--zero-temperature`,
  `--zero-pressure`, `--zero-pressure-type`, `--zero-humidity`, `--zero-altitude`,
  `--zero-density-altitude`, `--zero-velocity`, `--zero-powder-temp`), `--powder-temp-curve`
  and `--bc-reference`. `zero` and `monte-carlo` gain `--bc-reference`.
  `tests/wasm_help_drift.rs` checks every command's parsed flags against its help.
- **`monte-carlo --humidity`**, a percent with default 50, is new on the CLI and the browser
  terminal. It reaches the fixed-count run, `--adaptive` and `--wez`. Without the flag the
  output is byte-identical: 0.49.0 always flew 50 %.
- **Text changes.**
  - The solve-json default notice reads "Relative humidity defaulted to 0.5 (50%).". Its path,
    `$.atmosphere.relative_humidity`, is unchanged.
  - `compare -o json` echoes the humidity it flew: 100 for a typed 102, where 0.49.0 echoed 102.
  - A refused humidity states the band it enforces, in one wording per unit:
    "relative humidity must be a percent from 0 to 100 (a sensor reading from -5 to 105 is read
    as 0 or 100)", and on the SI wire "relative humidity must be a fraction from 0 to 1
    (0.5 = 50 %; a sensor reading from -0.05 to 1.05 is read as 0 or 1)". A NaN or infinity
    says "relative humidity must be a finite percent from 0 to 100 (...)", and text that is no
    number "not a number; relative humidity is a percent from 0 to 100 (...)". 0.49.0's CLI
    message was clap's range message, and solve-json's was "value must be finite and in the
    inclusive range [0, 1]".
  - `include/ballistics_bridge.h` and the bridge module docs list each command's humidity field,
    its unit and its default.
  - **Every CLI error prints its message.** `Error: ` and the message, exit status 1, where an
    error that reached the top of the CLI printed as a Rust value:
    `Error: BallisticsError { message: "..." }`, a quoted and escaped `Error: "..."`, or a
    typed error with every field (`AtmosphereError { ... }`, `TruingPlanErrorV1 { ... }`).
    Paths print as themselves (`Loaded location 'HOT' from loc.csv`, `Profile 'p' saved to
    /path`). `explain`, `tolerance` and `error-budget` name a request file's error code by its
    wire name: `invalid_value at $.atmosphere.relative_humidity: ...`, not `InvalidValue at`
    or `SolveFailed:`.
  - `profile show` and `profile zero-set list|add|remove` read a profile whose stored humidity a
    flight would refuse, and print each check a flight would fail as a `warning:` on stderr
    beside the stored values.
  - `optimal-zero` whose every candidate zero fails says so after the cause, where it named
    the midpoint of the search as a "fitted zero": "Cannot find zero angle: trajectory cannot
    reach target distance at any angle; no zero distance from 30.0 to 2187.2 yd could be
    solved". `hold-corridor` whose zero fails reads "...; the zero solve failed, so no scenario
    was flown". `adaptive-card` names `--end` only for an error about `--end`.
- **Wire changes.** The bridge and the browser terminal report a refused humidity or air one
  way, within `api_version` 1. A caller that shows the bridge's message now shows the cause
  first, in the request's own field and units, where it read
  `zero solve failed: atmosphere.humidity = 100: ...`.
  - `solve` (bridge, `solve-json`, the MCP `solve` tool, and the `explain`, `tolerance` and
    `error-budget` request files) refuses air that cannot exist before any flight as
    `invalid_value`. The path is `$.atmosphere.relative_humidity`, or `temperature_k` when the
    temperature is outside 173.15-373.15 K, the message then naming it ("...; temperature_k =
    400 K is outside 173.15 K to 373.15 K, where the humid-air formulas hold: check the
    temperature and its unit"). When the station pressure is outside the troposphere it is the
    reading that put it there, with a hint to check that reading's unit: `pressure_pa` for a
    pressure sent as a station pressure (hPa sent as pascals) or as a QNH that is itself outside
    the troposphere, and `altitude_m` for one omitted or sent as a plausible QNH ("no
    pressure_pa was given, and the standard pressure at the station altitude of 20000 m is a
    pressure altitude of ... m, outside the troposphere (-5000 m to 11000 m): check the
    altitude's unit"). A QNH is quoted as it was sent, with the station pressure it was reduced
    to ("pressure_pa is a QNH of 1013.25 Pa, and reduced to the station altitude of 1500 m it is
    a station pressure of ... Pa, ..."), never the reduced pressure as if it had been sent. `atmosphere.density_altitude` asks the same rule
    and has no check of its own, so the two commands give the same code, path and message for
    every atmosphere `solve` refuses. `solve-json` exits 2 for it, as for any invalid value.
  - A QNH that leaves no station pressure at its altitude (MBA-1605: its pressure altitude plus
    the station height at or past 44,331 m, such as 500 hPa at 40 km) is refused by `solve` and
    `atmosphere.density_altitude` alike, with one message: "a QNH of 50000 Pa leaves no station
    pressure at 40000 m: ...". The path is `$.atmosphere.altitude_m` for a QNH that is itself a
    pressure inside the troposphere, and `pressure_pa` otherwise. `solve` located every one at
    `pressure_pa`, with the message "pressure conversion to hectopascals overflowed".
  - `card.come_ups`, `card.range_table`, `card.wind`, `card.pdf`, `true.fit`, `true.dsf`,
    `true.plan`, `true.wind`, `profile.import_a7p` and `profile.export_a7p` carry the
    solve-json error envelope in `error.details` for a refused humidity or air:
    `details.error.code` `invalid_value` at the member to blame in the command's own request
    (`$.humidity`, `$.model.humidity_pct`, `$.humidity_pct`, `a7p:c_zero_air_humidity`). Air
    that cannot exist is blamed by the rule `solve` blames by: the temperature member
    (`$.temperature`, `$.model.temperature_f`) outside 173.15-373.15 K, the altitude member
    (`$.altitude`, `$.model.altitude_ft`) for an omitted pressure that leaves the station above
    the troposphere, the pressure member for a pressure reading that does. The first four had
    no `details` for it, nor did `true.fit`, `true.wind` and `profile.import_a7p`. The outer
    message leads with the cause; `profile.export_a7p`'s is the refusal itself
    (`profile 'NAME' field humidity = 100 at 100 °C and 1013.25 hPa: no such air exists: ...`),
    naming the field once.
  - `card.pdf` with a `stored_card` (a reprint) refuses its request's air like every card
    command, before it reads the stored card: a reprint whose request carries air that cannot
    exist (212 °F at 100 %) is refused, where 0.49.0 reprinted it.
  - The flat `reason` stays beside it. For impossible air, `true.dsf`'s moves from
    `forward_model` to `invalid_input`, and `true.plan`'s from
    `insufficient_reachable_candidates`, with every candidate `unreachable`, to
    `invalid_request` with no rejected candidates.
  - `true.plan` reports any failure of the whole candidate batch (a zero the model cannot
    solve) as `invalid_request` with the cause first, never as every candidate `unreachable`.
  - `profile.export_a7p` refuses a stored humidity beyond the band with the engine's own
    message (`reason` `field`, `field` `humidity`), not the format's bound.
  - `include/ballistics_bridge.h` names `profile.import_a7p`'s humidity field
    `a7p:c_zero_air_humidity`, as the import report's `mapped` rows and the refusal do.
  - `profile.validate` and `profile.normalize` add `"flown_humidity"` for a stored band
    reading (see the echo rule above). The member is additive.
  - The browser terminal's `trajectory` (with or without `--auto-zero`), `zero` and
    `monte-carlo` throw a failed solve, as every other command does. They returned it as
    `Error: ...` text, a success to a caller and not JSON under `-o json`.
  - The npm `Calculator` refuses a humidity beyond the band in `setHumidity`, naming it. Its
    `calculateTrajectory` and `getFullTrajectory` throw refused station air naming the setter
    (`setTemperature`, `setPressure`, `setAltitude`), never a "JSON parse error" around the
    terminal's text.
- **BEHAVIOUR CHANGE: one air-temperature rule on every surface.** A station temperature is
  refused on its own only when it is not finite or is at or below absolute zero
  (`atmosphere::check_station_temperature_c`, which `StationAir::new` applies), and otherwise only
  when the air it describes cannot exist. Nothing narrower anywhere, so a reading flies, or is
  refused, alike wherever it enters. Each narrower bound 0.49.0 had is gone:
  - the CLI's `--temperature` range, -148..392 °F (-100..200 °C), on `trajectory`, `zero`,
    `true-velocity`, `true-wind`, `plan-truing`, `mpbr`, `come-ups`, `lead`, `wind-card`,
    `stability`, `range-table`, `compare`, `hold-corridor`, `mark-to-range`, `bdc-match`,
    `optimal-zero`, `adaptive-card`, `reticle hold` and `profile save`. A `--zero-temperature`,
    a `--location` CSV cell, a saved profile and `estimate-bc` flew such a reading already;
  - the browser terminal's same range on `true-velocity` and `true-wind` (its `trajectory`,
    `zero`, `lead` and `estimate-bc` flew such a reading already);
  - `atmosphere.density_altitude`'s 173.15-373.15 K, and its refusal of a density altitude
    outside -5000 m to 11000 m at `$.atmosphere`, which refused air `solve` flies for its
    temperature (100 K, 150 K and 173.15 K at sea level; 647 K and 700 K dry at any station
    pressure). It now answers for every temperature `solve` flies (`solve` required only more
    than 0 K), with both density altitudes wherever they land: °C sent as `temperature_k`
    (15 K) reads `faa_rule` -9991 m and `density_matched` -44505 m, dry air at 700 K 15064 m
    and 8337 m. Air that cannot exist, which it blamed on the temperature with a message of its
    own, now gets `solve`'s message, at the same path. Its last check of its own, on the station
    pressure, is gone too (see the one rule for each station pressure, altitude and density
    altitude below).

  `atmosphere::density_matched_altitude_m`, behind `density_matched`, now follows the standard
  atmosphere's upper layers for air thinner than the standard tropopause's, so standard air
  reads its own altitude in every layer: 0.49.0's closed-form troposphere read standard air at
  20 km as 20453 m, where it now reads 20002 m. Up to 11 km it is the closed form, bit for bit.

  Under `--units imperial`, the CLI's and the browser terminal's refusals of their air state
  every altitude they quote in feet: a pressure altitude outside the troposphere, the
  troposphere's bounds (-16404 ft to 36089 ft) and the station altitude. They were in metres.

  One temperature bound is left, and it is a file format's, not the air's:
  `profile.export_a7p` refuses a temperature outside -100..100 °C, the range the `.a7p`
  ecosystem's validator accepts, because a file outside it cannot be opened by its recipient.

  Every flag that takes a station temperature refuses what the rule refuses, up front and in its
  own words and unit: `--temperature -500 F is at or below absolute zero (-459.67 F)`,
  `--temperature NaN F is not a finite number`. `--zero-temperature`, `estimate-bc
  --temperature` and the browser terminal's `trajectory`, `zero`, `lead` and `estimate-bc`
  temperature flags now refuse such a reading that way too, before any work, where they left it
  to the solver. `atmosphere::check_temperature_flag` is the shared check. Outside -100 °C to 100 °C
  (173.15-373.15 K) the humidity terms are extrapolated, not refused: below -100 °C the
  saturation vapour pressure and the CIPM-2007 compressibility are evaluated at -100 °C (they
  clamp their temperature there), and above 100 °C they are carried past the range they are
  fitted to. Engine output: `trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300
  --temperature 482 --humidity 0` (250 °C) reaches 300 yd at 2350.18 fps, where 0.49.0 refused
  the flag.
- **BEHAVIOUR CHANGE: dry air above water's critical point flies.** At 0 % the water-vapour
  mole fraction is exactly 0 at any temperature, so dry air above 647.096 K (373.946 °C) is
  ordinary hot air, no longer air that cannot exist: at 400 °C and 1013.25 hPa, 0.52498 kg/m³
  (within 0.2 % of the ideal gas) and 520.117 m/s, the dry sound speed. 0.49.0 flew it as pure
  steam, 0.29325 kg/m³ and 591.326 m/s, at any humidity. Humid air there cannot exist and is
  `ImpossibleAir` on the temperature, whose message now reads "... or the air is humid above
  water's critical point, or too hot or too dense to have a density". "Too hot" is dry air the
  CIPM-2007 compressibility gives no positive density, from about 90,000 K at 1013.25 hPa, which
  is refused at the temperature too; "too dense" is a pressure beyond any air's (see the one
  rule for each station pressure below). Below the critical point every result is bit-identical:
  the zero-humidity vapour fraction is the very value the full formula gave.
- **BEHAVIOUR CHANGE: a flight into air that cannot exist aloft is refused, naming the
  temperature.** The standard lapse from a station temperature (6.5 K per km in the troposphere)
  reaches 0 K at a finite height: 183 km above 15 °C at sea level, but 1539 m above a 10 K
  station. A flight that reaches it is refused at the step that gets there, on every kernel,
  with the new `AtmosphereErrorReason::AirAloftBelowAbsoluteZero` on the temperature
  (`AtmosphereError::altitude_m` is where the air reaches 0 K). A flight that stays below that
  height flies bit for bit as before: the check runs only once a step has failed.
  - `TrajectorySolver`, and so the C ABI and the bridge: the error is `temperature_c = -263.15:
    the air aloft would fall below absolute zero: from this temperature the standard lapse
    reaches 0 K at 1539 m above mean sea level, which this flight reaches (check the temperature
    and its unit)`, and the new `BallisticsError::atmosphere_error` carries the refusal. 0.49.0
    failed with "trajectory integration produced a non-finite state (often from physically
    extreme inputs — e.g. an absurd bore/muzzle height ...)".
  - The CLI and the browser terminal state it in their own words and units, as they state every
    refusal of their air: `--temperature = -263.15 °C: ... at 1539 m above mean sea level ...`,
    and under `--units imperial` `--temperature = -441.67 °F: ... at 5049 ft above mean sea level
    ...` (the new `BallisticsError::in_terminal_words`). Every CLI command names a saved
    profile's field, a `--location` column or a density altitude where the reading came from
    one (`profile 'p' field temperature = -273.14 °C: the air aloft would fall below absolute
    zero: ...` on `come-ups --profile p`), and `trajectory` the zero day's own temperature as
    `--zero-temperature`.
  - A zero search whose steeper trials climb there is refused with it too. It used to discard
    those trials and report "Cannot find zero angle: target beyond effective range even at
    maximum angle".
  - `solve`: `invalid_value` at `$.atmosphere.temperature_k`, `temperature_k = 10 K: the air
    aloft would fall below absolute zero: ...`, where 0.49.0 gave `solve_failed` with no path.
  - `try_integrate_trajectory`: `KernelInputError::Atmosphere`. 0.49.0 returned the climb up
    to that height as a trajectory (RK45) or 60 s of NaN states (RK4).
  - `fast_integrate` and `fast_integrate_with_segments`: a failed solution (`success = false`)
    holding the states before that step. 0.49.0 returned NaN states with `success = true`. Any
    step that fails to a non-finite state, for any cause, now ends both the same way:
    `fast_integrate_with_segments` used to stop its RK45 flight there and still report
    `success = true` (a muzzle velocity of 1e200 m/s, which overflows the drag, is one).
  - The lean Monte Carlo (`monte_carlo::solve_trajectory_for_monte_carlo*`): an `Err` with the
    refusal, where 0.49.0 returned a NaN impact.
  - The unchecked `integrate_trajectory`, `try_solve_trajectory_rust` and
    `solve_trajectory_rust` end the trajectory at the state before the failing step, so they
    return no NaN state (RK45 always stopped there; RK4 ran on). `try_solve_trajectory_rust`
    cannot name the cause: its error type is still `WindSegmentError`.

- **BEHAVIOUR CHANGE: one rule for each station pressure, altitude and density altitude on every
  surface.** A station pressure flies when it is finite and above 0, an altitude when it is
  finite, and a density altitude when it is finite and the station the FAA rule's inverse gives
  for it can exist; beyond that each is refused only when the air it describes cannot exist.
  Nothing narrower anywhere, so a reading flies, or is refused, alike wherever it enters, as the
  one temperature rule above does for a temperature. Each narrower bound 0.49.0 had is gone:
  - the CLI's `--pressure` range, 8..33 inHg (250..1100 hPa), on `trajectory`, `zero`,
    `true-velocity`, `true-wind`, `plan-truing`, `mpbr`, `come-ups`, `lead`, `wind-card`,
    `stability`, `range-table`, `compare`, `hold-corridor`, `mark-to-range`, `bdc-match`,
    `optimal-zero`, `adaptive-card`, `reticle hold` and `profile save`. A `--location` CSV cell,
    `--zero-pressure`, `estimate-bc --pressure` and a saved profile flew such a reading already.
    The 5 inHg trajectory below now flies;
  - the browser terminal's same range on `true-velocity` and `true-wind` (its `trajectory`,
    `zero`, `lead`, `estimate-bc` and `--zero-pressure` flew such a reading already).
    It accepts the same 5 inHg station as the native run below;
  - the CLI's `--density-altitude` and `--zero-density-altitude` range, -5000..120000 (feet or
    metres), on `trajectory`, `zero` and `profile save`, which a `--location` CSV `DA` cell, a
    saved profile and the browser terminal flew. The -60000 ft shot-day and zero-day runs
    below now fly;
  - solve-json's `altitude_m` range, -5000..84000 m, on `solve` (the bridge, `solve-json`, the
    MCP `solve` tool, and the `explain`, `tolerance` and `error-budget` request files) and
    `atmosphere.density_altitude`. Every other surface flew any finite altitude. The standard
    air an omitted temperature or pressure defaults to is still that of the ICAO table's ends,
    -5 km and 84 km, beyond them. The explicit-air solves below now fly at -6000 m and
    90000 m; the MCP schema no longer advertises either altitude bound;
  - `atmosphere.density_altitude`'s refusal of a station pressure whose pressure altitude is
    outside -5 km to 11 km, which refused air `solve` flies (twice sea level, the stratosphere,
    a near vacuum). It now answers for every station `solve` flies, and refuses what `solve`
    refuses with `solve`'s code, path and message, word for word. Its `pressure_altitude` is the
    NWS formula inside -5 km to 11 km, bit for bit as before, and outside that band the standard
    atmosphere's own altitude of the pressure, its ICAO layers walked as `air_at` walks them
    (`atmosphere::pressure_altitude_m`, new): standard pressure at 20 km reads 20000 m, where the
    NWS formula continued reads 18879 m, and hPa sent as `pressure_pa` (1013.25 Pa, dry) reads
    30967 m, where it was refused. `faa_rule` is the NWS formula plus the FAA rule's straight
    line wherever it lands, as before, so it stays the exact inverse of density-altitude entry;
    outside the band it is that formula's figure, not the standard atmosphere's.
    `nws_pressure_altitude_ft` is unchanged, and says what it reports outside the band.

  Engine output for the newly accepted CLI readings (impact line only; warnings remain on
  stderr):

  ```text
  $ ballistics trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --pressure 5 | grep "Impact Vel"
  ║ Impact Velocity:    2605.18 fps       ║
  $ ballistics trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --density-altitude=-60000 --humidity 0 | grep "Impact Vel"
  ║ Impact Velocity:    1088.15 fps       ║
  $ ballistics trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --max-range 300 --auto-zero 100 --zero-density-altitude=-60000 --zero-humidity 0 | grep "Impact Vel"
  ║ Impact Velocity:    2153.92 fps       ║
  ```

  The same explicit-air solve at either altitude below reaches its requested range; output
  rounded to three decimals. The full runnable request is in
  [SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#station-altitudes-outside-the-former-range).

  | `altitude_m` | `summary.actual_range_m` | `summary.terminal_speed_mps` |
  | ---: | ---: | ---: |
  | -6000 | 300.000 | 641.558 |
  | 90000 | 300.000 | 641.558 |

  `atmosphere.density_altitude` output outside the former pressure-altitude band, dry in
  every row, altitudes rounded to metres. The first row uses the engine's standard air at
  20 km. `NWS continuation` is `nws_pressure_altitude_ft` converted to metres, not the
  bridge's layered `pressure_altitude` result:

  | Temperature (K) | Station pressure (Pa) | `pressure_altitude` (m) | NWS continuation (m) | `faa_rule` (m) | `density_matched` (m) |
  | ---: | ---: | ---: | ---: | ---: | ---: |
  | 216.65 | 5474.89023 | 20000 | 18879 | 20757 | 20002 |
  | 288.15 | 1013.25000 | 30967 | 25861 | 32016 | 32478 |
  | 288.15 | 202650.00000 | -6249 | -6247 | -7734 | -7846 |

  Every flag that takes a station reading refuses what its rule refuses, up front, in its own
  words and unit, the zero day's flags and `estimate-bc`'s included: `--pressure -1 inHg is at
  or below zero`, `--pressure NaN hPa is not a finite number`, `--altitude NaN ft is not a
  finite number`. `atmosphere::check_station_pressure_hpa`, `check_pressure_flag` and
  `check_altitude_flag` (new) are the shared checks. A density altitude no air has is refused
  naming the reading that carried it, in the run's units:
  `--density-altitude = 200000 ft: no air has this density altitude: at its pressure altitude by
  the FAA rule, 200000 ft, the NWS pressure formula gives no finite pressure above 0 (check the
  density altitude and its unit)`, where 0.49.0 failed it as "atmosphere.pressure must be
  finite". `atmosphere::station_for_density_altitude` (new) is the rule, and
  `AtmosphereErrorReason::NoAirAtDensityAltitude` (new) its refusal. With no temperature a
  density altitude flies up to a pressure altitude of 145286 ft (44283 m), where the FAA rule's
  standard temperature reaches 0 K; with one, up to 145366 ft (44308 m), where the NWS pressure
  formula reaches 0 hPa.

  A pressure so far beyond any air's (above about 4e156 Pa) that the CIPM-2007 density comes
  out 0 is air that cannot exist, refused at the pressure; 0.49.0 flew it as a vacuum. The
  `ImpossibleAir` message now reads "... (more vapour pressure than the total), or the air is
  humid above water's critical point, or too hot or too dense to have a density".

  The `.a7p` file format's own bounds stay, and are the format's, not the air's:
  `profile.export_a7p` refuses a pressure outside 300..1500 hPa, as it refuses a temperature
  outside -100..100 °C, because its recipient cannot open a file outside them. The format has no
  altitude or density altitude. `profile.import_a7p` and `profile import` accept an absent or
  explicitly zero `c_zero_air_pressure` (0 hPa) as no pressure reading. The imported profile
  stores the metric default, 1013.25 hPa, without a `pressure_supplied` marker, so its flight
  uses the documented default pressure at the station altitude. This preserves import
  compatibility and replaces the supplied vacuum that flights previously refused.
  The mapping report now identifies the absent reading and its default. Nonzero pressure
  remains supplied and impossible air is refused by the flight's rule, naming the file's
  field and units. Other proto3 weather zeros keep their meanings: absent air temperature
  imports as a supplied 0 °C and absent humidity as 0 %. Export writes the default pressure
  with the format's normal quantization; re-import reads it as supplied, with the lost
  omission marker named in export's `not_carried` report.

  The MCP `solve` tool's schema states the rule: `temperature_k` and `pressure_pa` carry
  `exclusiveMinimum: 0`, and `altitude_m` no bound.

  The C ABI's density-altitude conversions, `ballistics_density_altitude_altitude_m`,
  `ballistics_density_altitude_temperature_c` and `ballistics_density_altitude_pressure_hpa`,
  apply the same rule: each returns NaN, the "no station" signal it gave only for a density
  altitude that is not finite, wherever `station_for_density_altitude` refuses, including an
  explicit temperature that is not finite or not above absolute zero. They returned a station
  no air has: DA 44300 m gave -273.26 °C at 1.8e-17 hPa, and DA 50000 m -310.35 °C beside a NaN
  pressure. Every station they return is bit-identical.
- **Every refused station reading is named where it came from, on every surface, in that
  surface's units**, a humidity, a temperature, a pressure, an altitude and a density altitude
  alike:
  - every CLI command names the flag, the `--location` or `--profile` CSV column (`--location
    CSV column PRESSURE = -1 inHg: pressure must be greater than 0`), the saved profile's field
    (`profile 'p' field temperature = -500 °F: temperature must be above absolute zero (-459.67
    °F)`), the zero day's own flag, or the density altitude that gave the reading
    (`--density-altitude`, `--location CSV column DA`, `profile 'p' field density_altitude`).
    In 0.49.0 only `trajectory` named the source, and only of a humidity or of air that cannot
    exist: a CSV or stored pressure of -1 came back from the solver as `atmosphere.pressure =
    -33.86 hPa: pressure must be greater than 0`, a `--location` temperature, pressure or
    altitude was named as its flag, and `stability` printed a NaN for a stored pressure of 0;
  - the browser terminal names its flags the same way, the zero day's and a density altitude's
    included;
  - the bridge's `card.*` and `true.*` commands, and the C ABI that carries them
    (`ballistics_bridge_call`), name the request's own member in its own units, with the
    solve-json error envelope in `error.details` at its path, as `solve` does:
    `pressure = -1 inHg: pressure must be greater than 0` at `$.pressure`,
    `temperature_f = -500 °F: temperature must be above absolute zero (-459.67 °F)` at
    `$.model.temperature_f`. `true.*` read "pressure must be positive and finite", naming no
    member, and `card.*` the solver's message, with no path;
  - `profile.validate`, `profile.export_a7p`, `profile save` and `profile show` refuse, or warn
    of, a stored temperature, pressure or density altitude no air has, as they did of a
    humidity, and the online client refuses one before any request is sent, in the request's
    words;
  - a refusal of a temperature at or below absolute zero states absolute zero in the surface's
    own unit: `-459.67 °F`, `-273.15 °C`, `0 K`;
  - air that cannot exist, blamed on the temperature (outside -100 °C to 100 °C, where the
    humid-air formulas hold), names the temperature where it came from, as every other blamed
    reading is: `; profile 'hot' field temperature = 214 °F is outside -148 °F to 212 °F, where
    the humid-air formulas hold: check the temperature and its unit`, or the density altitude
    that gave it: `; --density-altitude gives a station temperature of -458.65 °F, outside -148
    °F to 212 °F, where the humid-air formulas hold: check the density altitude's unit`. The
    bridge's `card.*` and `true.*` commands name their own member (`; temperature = 214 °F is
    outside ...`) at the path they blame;
  - a QNH is quoted as it was given, with the station pressure it was reduced to, on every
    surface (a flag, the zero day's flag, a `--location` column, a saved profile's stored QNH,
    the browser terminal, solve-json): `--pressure is a QNH of 5 hPa, and reduced to the station
    altitude of 1500 m it is a station pressure of 2.99 hPa, a pressure altitude of 39443 m,
    outside the troposphere (-5000 m to 11000 m): check the pressure's unit`, never the reduced
    pressure as if it had been typed. A QNH the altimeter-setting relation leaves no station
    pressure for reads `--pressure is a QNH of 5 hPa, and reduced to the station altitude of
    20000 m it leaves no station pressure: the altimeter-setting relation has none that high
    (check the pressure's unit)` on every command, `stability` included, where 0.49.0 read
    `atmosphere.pressure must be finite` for such a QNH (500 hPa at 40 km; `stability` had a
    wording of its own, with no units).
    Every command, the calculator commands (`come-ups`, `lead`, `mpbr`, `plan-truing` and the
    rest) included, blames a plausible QNH reduced at too high an altitude on the altitude.
    `atmosphere::StationOrigin` and `StationTemperatureOrigin` (new) carry where a station's
    readings came from, and `AirSpelling` carries `temperature_origin` and `qnh_text`;
  - air that cannot exist at a density altitude's station above the troposphere is blamed on
    the density altitude, "check the density altitude's unit";
  - an absurd reading is refused in a few characters, as the SI wire's echo already was
    (`1e300 K`): a reading, and every altitude a refusal quotes, from 10^7 on is written in
    exponent form to six significant digits, a typed value from 10^7 on or below 0.001 is
    echoed in exponent form exactly (`--pressure -1e300 hPa is at or below zero`), and a
    pressure that is not 0 is never stated as 0 (`at 15 °C and 1e-300 hPa`). `--pressure
    1e160` was refused with the pressure written out twice in 161 digits and its pressure
    altitude in 35.

### Fixed
- **A profile re-save no longer drops stored data.** In 0.49.0, a profile that failed to load
  looked absent to `profile save`, and the re-save dropped its DSF table, zero POI, CFs, zero
  sets, reticle, click graduations and turret fields. Now the stored file is carried forward
  even when a load would refuse one of its values.
  - A stored profile that cannot be parsed is refused, with the file left as it was.
  - A stored CF outside its band is refused, with the file left as it was.
- **`estimate-bc` and `optimal-zero` give the solver's reason.** Impossible air, or a humidity
  outside the band, used to come back from `estimate-bc` as "Unable to estimate BC" and from
  `optimal-zero` as an unexplained failure. Both now refuse it before the search, with the
  cause as the message.
- **The lean Monte Carlo reports Mach against the sound speed it flew.**
  `monte_carlo::solve_trajectory_for_monte_carlo` flew a 0 % sound speed but divided its final
  Mach by the station's moist one. It now flies and reports one station sound speed.

### Numeric shifts (kernel users at a humidity above 0)
These are measured by running the engine, 0.50.0 against the 0.49.0 build (main 261c1eb).
`tests/humidity_docs.rs` recomputes every number in the tables below, row by row, and the
`fast_integrate` and lean Monte Carlo figures, by running this engine and the released 0.49.0
crate side by side. The aloft change's own share is the one figure measured once instead.

Only library callers of the kernels at a humidity above 0 see a change:
- `compute_derivatives`, `try_integrate_trajectory`, `try_solve_trajectory_rust`,
  `fast_integrate` and `fast_integrate_with_segments`;
- the lean Monte Carlo (`monte_carlo::solve_trajectory_for_monte_carlo*`);
- `AtmoSock` zones on those paths.

That is rockets-engine's drag, the Python binding's `fast_integrate`, `derivatives()` and fast
Monte Carlo, and any service that calls them. In 0.49.0 their sound speed was the 0 % value
whatever the station's humidity, while their density was the humid one. Now the sound speed is
the station's own moist value (inside an `AtmoSock` zone the zone's own, at the zone's height
too), so Mach falls and the drag coefficient moves along the drag curve. The density at the station
is unchanged, bit for bit; away from it, the kernels move with every other path under the aloft
change above.

| Station, 1013.25 hPa | Kernel sound speed, 0.49.0 | 0.50.0 | Change |
|---|---|---|---|
| -10 °C / 50 % | 325.197 m/s | 325.270 m/s | +0.022% |
| 15 °C / 50 % | 340.294 m/s | 340.748 m/s | +0.133% |
| 15 °C / 100 % | 340.294 m/s | 341.200 m/s | +0.266% |
| 30 °C / 50 % | 349.039 m/s | 350.196 m/s | +0.331% |
| 35 °C / 90 % | 351.906 m/s | 354.677 m/s | +0.787% |

The trajectory shifts below are 0.50.0 minus 0.49.0. They come from `try_integrate_trajectory`
RK4 at 1 ms, for a .308 175 gr bullet (G7 0.243, 2600 fps, 1.24 in) at sea level with every
effect off. `fast_integrate` moves the same on the flat shot: -0.169 m at 15 °C / 50 % and
-1.007 m at 35 °C / 90 %. The totals include the aloft change. On the 30° lob that change alone
was measured at -0.385 m of the downrange at 15 °C / 50 %, -1.020 m at 30 °C / 50 % and
-2.515 m at 35 °C / 90 %, against the development build just before it; no released engine
reproduces that build, so these are not recomputed. On the flat shot it was under a millimetre.

| Shot | 15 °C / 50 % | 30 °C / 50 % | 35 °C / 90 % |
|---|---|---|---|
| 2 s flat (0.11°): downrange at 2 s | -0.169 m | -0.418 m | -1.007 m |
| 2 s flat: height at 2 s | -0.8 mm | -1.8 mm | -3.5 mm |
| 2 s flat: speed at 2 s | +0.182 m/s | +0.459 m/s | +1.078 m/s |
| 30° lob: downrange at 30 s | +0.967 m | +2.601 m | +6.338 m |
| 30° lob: height at 30 s | +0.844 m | +2.229 m | +5.410 m |

The lean Monte Carlo runs at its default 50 %, with the same bullet at 15 °C and sea level:
- at 500 m, drop +0.507 mm (2.61837 to 2.61888 m), speed -0.155 m/s and Mach 1.51212 to 1.51167;
- at 1000 m, drop +8.08 mm (15.4428 to 15.4509 m), speed +0.168 m/s and Mach 0.92664 to 0.92713.

The aloft change is part of these numbers too, though a small one: on its own it was measured,
the same way, at -0.13 µm of drop and +0.0001 m/s of speed at 500 m, and -0.010 mm and
-0.0007 m/s at 1000 m.

With the station and every `AtmoSock` zone at 0 %, every kernel is bit-identical to 0.49.0.
`KernelAtmosphere::from_legacy_params((alt, t, p, ratio), RelativeHumidity::DRY)` rebuilds 0.49.0's
kernel air, the humid density with the 0 % sound speed, for a flight with no `AtmoSock` zones or
only dry ones; that was checked bit for bit against the 0.49.0 build. Use it to re-baseline such a
stored kernel result, not for new work. A zone with a humidity above 0 flies its own moist sound
speed and lapse, at its own height too, which 0.49.0's kernels never did, so no API rebuilds 0.49.0
there: under this recipe a zone at the station's own 15 °C / 50 % still moves the 2 s flat shot by
-0.169 m, the shift in the table above. A zoned caller migrates with `StationAir::new` at the
station's humidity, so the station and its zones fly one model.

### Byte-identical
- **Every `TrajectorySolver` surface at every humidity from 0 to 100 %, apart from the aloft
  change and a saved profile's stored weather (under Changed (behaviour)).** These are the CLI,
  the browser terminal and its JS builder, the C ABI (single solve
  and Monte Carlo), the bridge (`solve`, `card.*`, `true.*`, `profile.*`,
  `atmosphere.density_altitude`), solve-json, explain, error-budget, the cards and PDFs, truing,
  WEZ, moving target and BC estimation. Apps and services that fly through these surfaces see
  only the aloft change. At 0 % they do not move at all.
  - 7,802 values were pinned before the humidity work (`tests/humidity_byte_identity.rs`,
    `src/humidity_byte_identity_tests.rs`). Every value at 0 %, and every value at the station's
    own height, is unchanged through 0.50.0. The aloft change re-pinned 2,278 others, all at a
    humidity above 0 off the station's height. Each re-pinned group's note there gives the old
    and new values.
  - `cargo test` checks every group that must equal 0.49.0 against the released 0.49.0 crate,
    run beside this one (a dev-dependency fetched from crates.io), bit for bit on the platform
    running the tests, whatever its libm. The literal pins hold bit for bit on macOS aarch64
    and Linux glibc (aarch64, x86_64). On the other platforms (FreeBSD, NetBSD, OpenBSD, musl,
    Windows, macOS x86_64) the values only this engine computes, the groups the aloft change
    re-pinned and the few 0.49.0 cannot run beside it, hold within 2 ulps: the farthest any of
    those libms rounds them. Pins captured on one machine had failed there, on the BSDs even
    for values 0.50.0 computes exactly as 0.49.0 does.
  - Before the aloft change, a golden diff of 418 CLI runs against the 0.49.0 binary covered trajectory (tables, JSON,
    CSV, every effect, RK4, Euler, a 30° lob, `--zero-humidity`, density altitude and a
    `--location` CSV), zero, come-ups, range tables, wind-card, compare, monte-carlo (seeded,
    `--adaptive`, `--wez`) and solve-json. It also covered explain, error-budget, tolerance,
    profiles, reticle hold and every other `--humidity` command. Runs were at the default, 0,
    30, 50, 80 and 100 %, at sea level and at a 1500 m station. Every one of those in-range
    runs was byte-identical. The only differences were the band and rejection cases,
    `monte-carlo --humidity` and the text changes listed under Changed. The same corpus run
    across the aloft change alone differs in the 70 runs counted under Changed (physics).
- **Station air and stability.** These do not move:
  - the station density and sound speed on every path;
  - direct (uniform) mode on every kernel;
  - the muzzle Miller Sg, and the Litz spin-drift and aerodynamic-jump formulas (a trajectory's
    spin drift follows its time of flight, which the aloft change can move);
  - density altitude;
  - `get_local_atmosphere_humid` at 0 % and at the station's height (it shares `air_at`'s
    composition, so above 0 % it moves aloft like every other path).
- **The muzzle Miller Sg stays dry, deliberately.** It keeps Miller's published
  `(T / 288.15 K) · (1013.25 hPa / P)` correction, with no humidity term. That keeps the
  reported Sg, spin drift and aerodynamic jump on the numbers Miller's rule, Litz's spin-drift
  fit and the published Miller calculators give.
  - A humid correction would multiply Sg by 1.0032 at 15 °C / 50 %, 1.0064 at 15 °C / 100 %,
    1.0080 at 30 °C / 50 % and 1.0192 at 35 °C / 90 %.
  - For the bullet above, spin drift at 1000 yd would go from 13.04 to 13.07 in at 15 °C / 50 %,
    and from 12.83 to 13.00 in at 35 °C / 90 %.
  - The aerodynamic jump in a 10 mph crosswind would go from 0.4631 to 0.4639 MOA, and from
    0.4797 to 0.4846 MOA.

  The in-flight yaw of repose already uses the local humid density.

### Performance (output-identical)
- **A flight computes its air's water-vapour mole fraction once, not at every step.** That mole
  fraction, which the air aloft holds at every height, and a downrange zone's CIPM-2007 density
  ratio are fixed for the whole flight. `StationAir` and `AtmoSock::new` now compute them when
  they are built, and `air_at` only reads them, so a step evaluates no saturation pressure at
  any humidity, 0 % included. Every result is bit for bit what computing them at each step
  gives.
- **The kernels are faster than 0.49.0, at every humidity.** These are measured on one machine
  (Apple M3 Max, release build) for a 1000 m flat shot, with 0.50.0 and 0.49.0 linked into one
  binary and timed in alternating blocks. Each figure is the median of three runs, and is the
  same at 0 % and 50 %:
  - `fast_integrate`: 49 % less time;
  - the lean Monte Carlo trial: 49 % less;
  - `TrajectorySolver` RK4: 48 % less;
  - `TrajectorySolver` RK45: 46 % less;
  - `TrajectorySolver` Euler: 37 % less.
- **`benches/humidity_air_bench.rs`** times `fast_integrate`, the lean Monte Carlo trial and
  `TrajectorySolver` RK4 and RK45 at 0 % and 50 % side by side: `cargo bench --bench
  humidity_air_bench`.
- **Build a `StationAir` or an `AtmoSock` once per flight**, as every kernel does. Building one
  now also computes its mole fraction, and each zone's density ratio, so a caller that rebuilt
  a sock for every lookup would pay for that at every lookup.

### Docs
- CLI_USAGE.md gains a "Humidity: units, defaults and validation" section, with a table for
  every command and surface. It also corrects the model description: the saturation vapour
  pressure is the Wagner-Pruss equation over liquid water, not Arden Buck.
- The rustdoc of `atmosphere`, `SPEED_OF_SOUND_MPS` and `compute_stability_coefficient` is
  updated, along with README.md, MCCOY_MIGRATION.md and docs/ATMOSPHERE_DENSITY_ALTITUDE.md.
- `air_at`, the `atmosphere` module doc and CLI_USAGE.md describe the aloft model: one held
  water-vapour mole fraction and the virtual-temperature lapse.

### Downstream follow-ups
These consumers pin or embed the engine and are not changed here:
- **rockets-engine**: does not compile against 0.50.0 unchanged.
  - `Atmosphere::parameters` becomes a `KernelAtmosphere`, and `Air::at` becomes `air_at`. The
    deprecation of `get_local_atmosphere` is a `-D warnings` error there.
  - `compute_derivatives` now measures a point's height from the `KernelAtmosphere` station, so
    `pos.y` is the height above the station's altitude. rockets-engine passes the absolute
    altitude in `pos.y` (with `inputs.altitude` at 0): subtract `StationAir::altitude_m()` from
    it, and a dry flight's acceleration is 0.49.0's to the bit. Without the shift the air is read
    one station altitude too high: at a 1500 m pad, 14 % too little drag. `air_at`, which
    `Air::at` moves to, still takes the absolute altitude.
  - `Atmosphere::default` should fly the engine's 50 % default, while `icao_standard` stays dry;
    its test that `icao_standard(0.0)` equals the default changes with it.
  - Recheck the OpenRocket parity job: a humid rocket flight climbs kilometres, so the aloft
    change moves it.
  - Its `Atmosphere::Uniform { density_kg_m3: 0.0, .. }` ("zero disables drag") converts to
    `KernelAtmosphere::uniform(0.0, c)`, the exact vacuum; a negative density is refused.
  - Move after winds-engine (below).
- **winds-engine**: requires `ballistics-engine = "0.49"`, which does not accept 0.50.0, and
  re-exports the engine's `wind` types. Release it on `"0.50"` before rockets-engine moves, or a
  build with both carries two engine copies whose wind types do not match.
- **ballistics-engine-py**: does not compile unchanged.
  - Build `KernelAtmosphere::from_legacy_params` in `fast_integrate` and `derivatives`. A
    `(0, c, 0, 0)` vacuum tuple still converts; the classes listed under Breaking are refused,
    and `derivatives()` should surface that refusal.
  - `derivatives()` takes its inputs' altitude from the dict and the station from the tuple.
    0.50.0 measures the height from the tuple's station, so a call whose two altitudes differ
    moves.
  - Rename to `humidity_percent` and delete its `/ 100` lines; its `humidity_percent()` calls
    compile, deprecated. Its dict `humidity` default moves from 0 to 50, which must be
    disclosed.
  - Give `get_local_atmosphere` a humidity.
  - Expose `station_speed_of_sound_mps`.
  - Surface a `fast_integrate*` solution's `success = false`: a flight into air that cannot exist
    aloft, or any step that fails to a non-finite state, now ends there instead of returning NaN
    states.
- **ballistics-engine-rb**: compiles unchanged. Its `monte_carlo` should map the atmosphere hash
  into the inputs instead of ignoring it.
- **handbook**: describe the engine's vapour model. Replace the Arden Buck saturation pressure
  with the Wagner-Pruss equation, its 0.11 / 0.6078 coefficients with 0.062 / 0.378, and drop
  `R_DRY` 287.05 and `R_VAPOR` 461.495, which the engine does not have. Replace the
  humidity-as-ratio kernel snippets and the `atmos_params` / `atmo_params` tuples with `air_at`
  and `KernelAtmosphere`, and note that `get_local_atmosphere` is deprecated (dry by contract),
  not gone. Describe the aloft model: the station's water-vapour mole fraction held at every
  height, with the virtual-temperature lapse. The chapters that carry the old model are the
  primer, the atmosphere, the trajectory solver, weather integration, architecture, performance
  and the physics-constants appendix. The stability chapter's dry Miller listing stays: it is the
  deliberate exception. Wherever it describes a command's `--profile`, say that every command
  that takes a saved profile flies the profile's stored weather, flag by flag.
- **Apps and services that embed the engine**: their numbers move with the aloft change at a
  humidity above 0, in high-angle fire and in shots far above or below the station. Re-baseline
  their goldens against 0.50.0, and fill a missing humidity with the 50 % default.

## [0.49.0] - 2026-10-27

### Added
- **Wind fields in the `wind` module.** A deterministic, stateless `WindField` trait (the wind at
  a time and a world-frame position, in m/s) with four implementations: `ConstantField`,
  `ProfileField` (a piecewise-linear vertical profile of `ProfileLevel`s, speed linear in
  altitude and direction along the shortest arc), `LogProfile` (log-law boundary layer) and
  `EkmanProfile` (the constant-eddy-viscosity Ekman spiral, backed near the surface in the
  northern hemisphere and veered in the southern). `WindSock` implements the trait as exactly
  `vector_for_range_stateless(position.x)`. Directions use the module's wind-FROM convention
  (0° headwind, 90° from the right), and every profile level gives exactly the vector
  `wind_vector` gives for its speed and direction. `LogProfile` and `EkmanProfile` take the
  height above the ground; `ProfileField` uses its levels' datum. `HeightOffset` reads any
  field at a shifted height, the one place two datums meet: its offset is the height of the
  caller's y = 0 in the field's datum, so in a sea-level frame a log or Ekman profile takes
  minus the ground elevation (a sea-level sounding needs nothing). `TrajectorySolver` measures
  y from the level `muzzle_height` is measured from and takes the ground to run along the line
  of sight, as its ground check and built-in shear do, so there a log or Ekman profile takes the
  bore's real height above the ground minus `muzzle_height` on any shot (nothing when
  `muzzle_height` is the real bore height). Sea level stays level: a sea-level sounding takes
  the atmosphere's `altitude` on a level shot and the solver's own air altitude on an inclined
  one. Constructors return a typed `WindFieldError`.
  Purely additive: `WindSegment`, `WindSock`, `wind_vector` and every other existing API are
  unchanged. Design record: [docs/WIND_FIELD_MODELING.md](docs/WIND_FIELD_MODELING.md).
- **The WASM terminal's `trajectory -o json` also carries the native CLI's six scalar keys.**
  The browser terminal (ballistics.sh, ballistics.rs) and npm's `WasmBallistics.runCommand` put
  the trajectory's scalars under `summary` with unit-suffixed names, while the native CLI's are
  top-level and bare, and the two documents did not hold the same quantities. For a .308 (168
  gr, 2700 fps, G1 0.475) to 500 yd, native's `max_height` is 1.6666666666666667, in yards like
  `max_range`, where the terminal's `summary.max_height_inches` is 60.0000324, and the terminal
  had no `impact_energy` at all. Its document now also carries `units`, `max_range`,
  `max_height` (yd or m, like native's), `time_of_flight`, `impact_velocity` and
  `impact_energy` at the top level, converted with native's factors (MBA-1575). Additive and
  WASM/npm only: `summary`, `legend`, `trajectory[]` and `zero_angle_degrees` are byte-identical
  on 33 terminal commands compared before and after, and the native CLI, solve-json, the bridge,
  the FFI, the Python and Ruby bindings, the WASM `Calculator` API and the terminal's table and
  CSV output are unchanged. A consumer that rejects unknown keys will see six new ones.
  In metric the new keys are bit-identical to native's `-o json` for the same command (14 of 16
  commands; the other two are the fixed-step zeros below). In imperial they differ from native's
  from about the seventh significant digit, because the terminal converts `--pressure` from inHg
  with 33.863886666667 hPa/inHg and native with 33.8639: `impact_velocity` is 1828.3912814919443
  fps for the shot above, native's 1828.3909765751007. Given the equivalent pressure,
  29.92001178049429 inHg, the terminal matches native bit for bit (6 of 7 imperial commands).
  Gaps that remain: the terminal emits no `stability_coefficient` or `spin_drift` (it computes
  neither on any output); its `trajectory[]` points and `legend` keep their line-of-sight,
  unit-suffixed shape, where native's points are world-frame `x`/`y`/`z` and appear only with
  `--full`; the inHg constant above; and under `--use-euler` or `--use-rk4-fixed` the terminal
  can solve a different `--auto-zero` angle from native's (0.07273878258496781° against
  0.07247650332083931° under `--use-euler` for a 10.9 g, 823 m/s, G1 0.475 load zeroed at
  100 m), which these keys carry, as `summary` and `zero_angle_degrees` already did.
- **A warning for a station pressure that does not fit the altitude.** solve-json flies an
  explicit absolute `pressure_pa` as the station reading whatever `altitude_m` says, so a bridge
  app that always sent 101325 Pa beside Cusco's 3310.128 m flew sea-level air there, 1.503 times
  the standard pressure, with nothing in the response to say so. A new warning code,
  `station_pressure_implausible_for_altitude` at `$.atmosphere.pressure_pa`, is raised when an
  absolute `pressure_pa` (sent, or by the default reference) is outside 0.85 to 1.08 times the
  ICAO standard pressure at the resolved `altitude_m`. Its message gives the pressure, the
  altitude and whether it was defaulted, the standard there, and the likely causes for its side:
  a sea-level placeholder or an altimeter setting sent without `"pressure_reference": "qnh"`
  above the band, an `altitude_m` that is not the station elevation or a unit error below it.
  The WMO's sea-level pressure records, 870 hPa and 1089.1 hPa, are 0.859 and 1.075 times
  standard, so weather does not raise it; a `"qnh"` or omitted pressure never does. Bridge and
  mobile apps get it through `solve`, as do the C ABI's bridge call, the MCP tool and the CLI's
  `solve-json`. The CLI's `trajectory` (shot day, and the zero day when `--zero-pressure` or
  `--zero-altitude` is given) and `zero` print the same check as a `warning:` line on stderr,
  and never for the default pressure, which the CLI already replaces with the ICAO pressure at
  a real altitude. The test is the new `atmosphere::station_pressure_plausibility`, with its
  band in `STATION_PRESSURE_MIN_PLAUSIBLE_RATIO` and `STATION_PRESSURE_MAX_PLAUSIBLE_RATIO`.
  Additive: only requests outside the band see it, and no number changes. 15 solve-json
  requests in and out of the band match the 0.48.0 code byte for byte apart from the new
  `warnings` entry, and 14 CLI runs have identical stdout. `atmosphere.density_altitude` and the
  `card.*` commands, which have no `warnings` array, the other CLI subcommands and the browser
  terminal do not check. See [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#atmosphere) and
  [CLI_USAGE.md](CLI_USAGE.md).

### Fixed
- **A temperature or pressure you typed is always flown, on every surface.** Before 0.49.0 the
  engine read a station pressure within 0.5 hPa of 1013.25 hPa, or a temperature within 0.1 °C
  of 15 °C, at an altitude above 1 m as "not given", and flew ICAO standard air there instead.
  A real reading was replaced:
  - a QNH of 1031 hPa at 150 m reduces to 1012.86 hPa (see the QNH entry below) and flew as
    995.36 hPa on `come-ups`, `mpbr`, `lead`, `wind-card`, `range-table`, `compare`,
    `true-velocity`, `true-wind`, `plan-truing`, `estimate-bc`, `mark-to-range`, `bdc-match`,
    `optimal-zero`, `adaptive-card`, `hold-corridor` and `reticle hold`, and on the browser
    terminal's `true-velocity`, `true-wind`, `lead` and `estimate-bc`;
  - a station pressure typed as 1012.9 hPa or 29.92 inHg at altitude, or a temperature typed as
    15 °C or 59 °F, was replaced on every one of those and on `trajectory` (shot day and zero
    day), `zero`, a `--density-altitude` zero, `--location` / `--profile` CSV rows and saved
    profiles; and on the bridge's `card.*` (rows and the PDF header) and `true.*` commands, and
    the browser terminal's `trajectory`, `zero` and `Calculator`.

  Each now flies exactly as given. **Numeric change:** only for a supplied value inside those
  bands at an altitude above 1 m. An omitted value still flies ICAO air at the altitude, and a
  value outside the bands is unchanged, bit for bit (checked against the previous engine on
  238 CLI, 42 bridge, 7 C ABI and 114 browser-terminal cases, each omitted, in band and out of
  band). For example,
  `come-ups` at 600 m with QNH 1031 hPa at 150 m now gives 491.61 m/s and 5.020 mil (was
  496.40 m/s, 4.976 mil); 29.92 inHg typed at 5000 ft with 70 °F, `trajectory --auto-zero 100`
  now strikes the ground at 516 yd at 1817.4 fps (was 529 yd at 1935.0 fps, the ICAO 24.90
  inHg); 1012.9 hPa typed at 150 m now gives a 300 m `zero` of 9.3817 MOA (was 9.3542). A
  `--density-altitude` with a typed 15 °C or 59 °F now keeps it on the zero day and on `zero`
  (DA 1500 m: 9.1942 MOA, was 9.1850). `trajectory` and `zero` now also warn for such a typed
  pressure when it cannot be a reading at that altitude (29.92 inHg at 5000 ft is 1.202 times
  standard); an omitted pressure is never warned.
- **Bridge `true.*`: `temperature_f` and `pressure_inhg` are optional.** Omit them, or send
  `null`, when there is no reading: the engine flies ICAO standard air at `altitude_ft`, which is
  what sending 59 °F / 29.92 inHg produced before (`card.*` already read `null` as omitted; on
  `true.*` it used to be refused). **An app that sends 59 / 29.92 as a "no reading" placeholder
  must omit the field instead**, because a sent number is now a reading and flies as sea-level
  air at altitude: `true.wind` at 5000 ft and 68 °F with `pressure_inhg` 29.92 now solves 5.054
  mph, and 6.197 mph (the old answer) with the field left out or `null`.
- **Saved profiles record whether their temperature and pressure were typed.** `profile save`
  writes `temperature_supplied` / `pressure_supplied` (only when true; a profile saved without
  them is byte-identical to before) and `.a7p` import sets both. A profile saved before 0.49.0
  carries neither, so its stored 59 °F / 29.92 inHg keeps the old meaning (standard air at a real
  altitude); re-save it with the flags to mark a real reading. `profile.import_a7p` and
  `profile.normalize` responses carry the new keys. `profile.export_a7p` lists both under
  `not_carried` for every profile, so that response gains two entries. They are populated for an
  unmarked value inside the old rule's band (15 ± 0.1 °C, which holds 59 °F, or
  1013.25 ± 0.5 hPa, which holds 29.92 inHg), whatever the profile's altitude and whether or not
  the pressure is a QNH: an import reads the value back as a typed reading, and the file carries
  no altitude, so a run at a real altitude (`--altitude`) flies it as typed where the unmarked
  value flew standard air (a QNH flew its reduction, about the same). The `.a7p` bytes do not
  change.
- **`dsf --saved-profile` and `plan-truing --profile` honour a profile's stored
  `--pressure-type qnh`, and `plan-truing` reduces any declared QNH at the altitude it flies.**
  A profile's pressure reading flown as a QNH (its stored mode, or `--pressure-type qnh` typed
  for it) is reduced at the altitude the run flies and flies as a reading, as
  `trajectory --saved-profile` already flew it. That includes a profile saved before 0.49.0,
  which has no presence marker: its QNH of 1031 hPa at 150 m reduces to 1012.86 hPa and flies,
  where the old rule would have swapped it for ICAO air. A profile saved without `--pressure`
  stores 29.92 inHg / 1013.25 hPa, recognised in either unit system; that is still an omitted
  pressure, resolved exactly as `--pressure-type qnh` with no `--pressure` and no profile.
  `plan-truing` used to reduce a QNH, stored or typed, at `--altitude` alone, which is sea level
  (no reduction) when only the profile gives the altitude; it now reduces at the altitude the run
  flies, the profile's when `--altitude` is not given.
  **Numeric change** for a profile that stores `qnh`, and for any `plan-truing --profile` run
  with `--pressure-type qnh` and no `--altitude`, whether the profile stores `qnh` or not (a
  profile at 5000 ft with `--pressure 30.40 --pressure-type qnh` typed: condition number 161.03,
  was 158.27).
- **`trajectory --density-altitude`: a temperature from a `--location` CSV, a `--profile` CSV
  `ZERO_TEMP` cell or a saved profile now counts as the real temperature**, exactly like
  `--temperature`. Before, only the flag counted, and any other temperature was dropped in favour
  of the standard temperature at that density altitude (at DA 6000 ft a CSV `TEMPERATURE` of 40,
  90 or nothing all gave 2024.19 fps). **Numeric change** for any such temperature combined with
  a density altitude. A profile saved before 0.49.0 has no marker, so its stored temperature is
  still ignored under a density altitude; re-save it to mark it.
- **`plan-truing --profile` and `dsf --saved-profile` honour a profile's stored density
  altitude**, as `trajectory --saved-profile` already did, when the run supplies no pressure or
  altitude of its own. Before, it was ignored and the stored sea-level placeholders were flown.
  **Numeric change** for profiles that store one.
- **`card.pdf` reprints state the air their rows flew.** For stored rows from engine 0.49.0 or
  later (`engine_version` on the stored card), the header follows the new rule. For older,
  absent, empty or unreadable versions it is resolved as before 0.49.0, because those rows were
  solved that way. A `card.pdf` solve with 1012.86 hPa at 150 m and 20 °C prints
  `DA:613 ft Pressure:29.91/1013 Temp:68` (was `DA:1209 ft Pressure:29.39/995 Temp:68`).
- **`trajectory --online`: a declared QNH is sent as station pressure**, and `--compare`'s local
  leg reduces it and resolves the air like the offline solve. A typed temperature or pressure is
  now sent with `temperature_supplied` / `pressure_supplied` set to `true`, so the online service
  can fly it as typed once it supports those fields. Until then, the online service still
  replaces an in-band value, including a QNH that reduces to about 1013 hPa. An omitted value's
  request is unchanged. `true-velocity` online sends the same markers.
- **`trajectory`: a typed `--altitude 0` or `--humidity 50` now beats a `--location` or saved
  profile value**; before, they were indistinguishable from the defaults.
- **Python and Ruby bindings** (released with this engine) follow the same rule. Python:
  `AtmosphericConditions(temperature_f=None, pressure_inhg=None)` is the new default, and a
  value passed or assigned is a reading, so an explicit 59 °F or 29.92 inHg at altitude now flies
  as typed; leave it out (or clear the new `temperature_supplied` / `pressure_supplied`
  attributes) for "no reading". `calculate_zero_angle`'s `temperature_f` / `pressure_inhg`
  default to `None`. An inputs dict reads a present, non-`None` `temperature` / `pressure` key
  as a reading, and takes optional bool `temperature_supplied` / `pressure_supplied` keys that
  override that (a marker that is not a bool raises `TypeError`); a column `monte_carlo_parallel`
  samples counts as supplied. Ruby: `solve` and `calculate_zero_angle` fly a `temperature_f` /
  `pressure_inhg` key that is present as typed and keep the old rule for a key left out; a `nil`
  value, which raised `TypeError`, now reads as omitted. `monte_carlo` has no atmosphere input
  and is unchanged.

  **New API:**
  - `atmosphere::StationAtmospherePresence`, `atmosphere::StationReading` and
    `atmosphere::resolve_station_conditions_with_presence` (also at the crate root);
  - `TrajectorySolver::new_with_station_presence`;
  - `calculate_zero_angle_with_station_presence` and
    `calculate_zero_range_from_angle_with_station_presence`;
  - `run_monte_carlo_with_station_presence` and
    `run_monte_carlo_adaptive_seeded_with_station_presence`;
  - `monte_carlo::solve_trajectory_for_monte_carlo_with_station_presence`;
  - `estimate_bc_fit_with_station_presence`, `calculate_lead_with_station_presence`;
  - `api_client::TrajectoryRequestBuilder::temperature_supplied` and `::pressure_supplied`;
  - `hold_curve::run_sampled_flight_with_station_presence`;
  - `truing::correct_chrono_velocity_fps_with_station_presence`,
    `truing::calculate_true_velocity_local_with_station_presence` and
    `truing::run_multi_observation_truing_core_with_station_presence`;
  - C exports `ballistics_calculate_trajectory_with_station_presence`,
    `ballistics_calculate_zero_angle_with_station_presence` and
    `ballistics_monte_carlo_with_station_presence`, with bits
    `BALLISTICS_STATION_TEMPERATURE_SUPPLIED = 1` and `BALLISTICS_STATION_PRESSURE_SUPPLIED = 2`
    (other bits are refused). `ballistics_reduce_qnh_pressure`'s and the
    `ballistics_density_altitude_*` helpers' results should go through these with the matching
    bit: 1013.0 hPa at 150 m with the pressure bit gives a 600 m zero of 0.006264114 rad,
    against the struct export's 0.006219864 rad.

  The presence-blind APIs, `TrajectorySolver::new`, `calculate_zero_angle_with_conditions`, the
  `run_monte_carlo*` family, `solve_trajectory_for_monte_carlo`, `run_sampled_trajectory` and the
  struct C exports, keep the old rule and say so in their docs.

  **Source-breaking (Rust):**
  - New fields, which break struct literals:
    - `HoldCurveLoad` and `CorridorLoad` gain `station_presence`;
    - `ProfileData` gains `temperature_supplied` and `pressure_supplied`;
    - `api_client::TrajectoryRequest` and `TrueVelocityRequest` gain `temperature_supplied` and
      `pressure_supplied` (`Option<bool>`).
  - Field type changes, which break every read or write of the field, not only literals (for
    example `model.temperature_f + 1.0`): `TruingModelInputsV1`, `WindTruingRequest` and
    `DsfSolveInputs` change `temperature_f` / `pressure_inhg` from `f64` to `StationReading`. Use
    `.value`, or `StationReading::supplied(x)` / `::omitted(x)`.
  - On the JSON wire, `TruingModelInputsV1` and `WindTruingRequest` change only additively: the
    two fields become optional. `DsfSolveInputs` has no wire form.
- **Boundary-layer wind shear measures height from the ground in every kernel.** The shear
  profiles take height above the ground, but the solvers read y as height above the muzzle and
  added an assumed 1.5 m, while `TrajectorySolver` starts the bullet at y = `muzzle_height`,
  measured above the ground. With a real `muzzle_height`, such as the CLI's `--bore-height`
  (default 1.5 m), the bore height was counted twice. `TrajectorySolver`, `fast_integrate` and
  the RK45 kernel behind `fast_integrate_with_segments` and `integrate_trajectory` now share one
  rule: the shot-frame y, plus nothing when `muzzle_height` is set (y = 0 is the ground) or the
  assumed 1.5 m when it is left at 0 (y = 0 is the bore). On inclined fire that takes the ground
  to run along the line of sight, as it does between a shooter and a target both standing on a
  slope, and as every kernel's `ground_threshold` check already does. `TrajectorySolver` and the
  RK45 kernel already measured inclined shear that way; `fast_integrate` (the Monte Carlo path)
  took the world height above the shooter's level, x·sin θ + y·cos θ, which read a bullet
  arriving at an uphill target as hundreds of metres above the ground and a downhill shot as
  below it, and now matches them. `fast_integrate` and `fast_integrate_with_segments` take the
  launch state's y from the level `muzzle_height` is measured from, as the Monte Carlo path
  already builds it. The public `boundary_layer_speed_ratio`, `get_wind_at_position` and
  `WindShearWindSock` keep their height-relative-to-the-muzzle meaning.
  Output moves only with shear on: 108 shear-off CLI runs (three integrators, bore heights
  0/1.5/3 m, level, 15° up and 10° down, 0° to 20° launch) and 72 shear-off `fast_integrate` /
  `fast_integrate_with_segments` runs are byte-identical. In `TrajectorySolver` (the CLI and
  solve-json) and the RK45 kernel, `muzzle_height` 0 (the `BallisticInputs` and solve-json
  default) and flat fire are unchanged; with a bore height set, shots that climb above about
  8.5 m drift up to about 1.3% less, level or inclined (CLI, 10 m/s full-value crosswind, 0.8°
  to 20° launch to 1000, 1500 and 2500 m at 1.5 m and 3 m bore heights; shallow lofts that
  cruise just above the 10 m reference height move the most, at most −1.28% with the
  logarithmic model, a 3 m bore and a 1.2° launch to 1500 m). Plain `fast_integrate` moves the
  same way on level fire. On inclined fire, where it changes ground, it moves the most: to
  1500 m a 15° uphill shot drifts 6% to 30% less, flat fire included, and a lofted 10° downhill
  shot up to 30% more.
- **`wind_shear_model` `"none"` means no shear in `TrajectorySolver`.** With
  `enable_wind_shear` set, the name fell into the unrecognized-name fallback and applied the
  power law, while `fast_integrate` and the RK45 kernel applied nothing; the CLI's
  `--enable-wind-shear --wind-shear-model none` drifted like `power_law`. It is now
  byte-identical to shear off (108 of 108 CLI runs), as in the other kernels. A Rust caller that
  sets `enable_wind_shear` without naming a model leaves it at the default `"none"` and so now
  gets no shear from `TrajectorySolver` either; name the model. The Python and Ruby bindings
  released with this engine resolve an omitted model from the flag instead (`"power_law"` when
  `enable_wind_shear` is set, `"none"` when it is not), so a dict or hash that sets only the
  flag keeps the power law it already flew. The C ABI already names `power_law`, and an
  unrecognized name still falls back to the power law in `TrajectorySolver` (and to no shear in
  the fast kernels), unchanged.
- **A QNH is reduced to station pressure with the altimeter-setting relation.**
  `reduce_qnh_to_station_pressure`, behind every QNH input, scaled the standard pressure ratio
  by the QNH, `QNH·(1 − 0.0065·h/288.15)^5.2559`, and its doc comment called that the ICAO/NOAA
  altimeter-setting reduction. It is not. An altimeter set to QNH reads field elevation on the
  ground, so the station pressure's pressure altitude is the QNH's own plus the station height,
  a relation that is additive in P^0.190263. The two agree only at a QNH of exactly 1013.25 hPa
  or at sea level; elsewhere the ratio form read low for a high QNH at elevation and high for a
  low one. The function now evaluates `QNH·(1 + (L·h/T0)·(P0/QNH)^n)^(1/n)` (n = 0.190263, the
  same geopotential h and clamps), which returns the QNH bit-exactly at sea level and the old
  value bit-exactly at 1013.25 hPa (MBA-1605). Every QNH surface shares the function: the CLI's
  `--pressure-type qnh` and `--zero-pressure-type qnh` on every subcommand (with a profile's
  stored `qnh` mode and a `--location` CSV pressure), solve-json `pressure_reference: "qnh"`,
  the bridge's `solve` and `atmosphere.density_altitude`, the FFI
  `ballistics_reduce_qnh_pressure` and the WASM terminal. The calculator subcommands (and the
  WASM `true-velocity` and `true-wind`) fed an inHg reading to the reduction directly, which
  only the ratio form tolerated; they now reduce it in hPa and scale the reading by the
  station/QNH ratio that gives, so imperial and metric input reach the same air and a sea-level
  QNH comes back exactly as typed. A QNH with no station pressure at the altitude (its pressure
  altitude plus the station height at or past 44,331 m, such as 500 hPa at 40 km) is now
  refused instead of being flown as near-vacuum air. solve-json answers `invalid_value` at
  `$.atmosphere.pressure_pa`. The CLI's solving commands exit with an error, most of them
  "atmosphere.pressure must be finite": `adaptive-card`, `true-velocity` and `compare` put
  their own context in front of it, `true-wind`, `plan-truing` and `hold-corridor` word it as a
  non-finite pressure, and `optimal-zero` says no trajectory could be solved at its fitted
  zero. `lead` instead reports the failure on each row (exit 0), `estimate-bc` reports a failed
  estimate, and `stability`, which runs no solve, refuses it itself.
  Output moves only for a QNH away from 1013.25 hPa at a nonzero altitude. Station pressure is
  860.0681 hPa for 1030 hPa at 1500 m (was 859.5753, +0.49), 688.2405 hPa for Cusco's 1033 hPa
  at 3310 m (+1.07), 628.1893 hPa for La Paz's 1038 hPa at 4061 m (+1.52) and 784.1298 hPa for
  1000 hPa at 2000 m (−0.49). For a .308 (G1 0.505, 792.5 m/s, 100 yd zero) the 1000 yd drop
  grows 7.98 mm (0.030 MOA) at La Paz, 5.97 mm at Cusco and 3.28 mm at 1030 hPa and 1500 m, and
  shrinks 3.00 mm at 1000 hPa and 2000 m. The bridge's 102641 Pa QNH at 1524 m and 300.3722 K
  (81 °F) now reduces to 85445.27 Pa with a `faa_rule` density altitude of 7210.2 ft (was
  85406.08 Pa and 7225.4 ft).
  Absolute pressure (the default), an omitted mode and an omitted pressure are byte-identical:
  all 104 such CLI runs (twelve subcommands, both unit systems) and the solve-json absolute
  envelopes match the engine before the fix, as do a QNH of exactly 1013.25 hPa and any QNH at
  sea level. One case moves slightly: an imperial run that declares `qnh` with no `--pressure`
  reduces the CLI's 29.92 inHg default (1013.21 hPa, not 1013.25) as a reading, now 0.0012 hPa
  lower at 5000 ft. No API, schema or ABI change. The `qnh_reduced_to_station_pressure` notice
  keeps its code, and its message (whose station figure moves anyway) and `trajectory --help`
  for `--pressure-type` now name the altimeter-setting relation instead of "the ICAO
  inverse-barometric formula".
- **`trajectory --auto-zero` solves from a bore at ground level under
  `--ignore-ground-impact`.** The ground plane is height 0 and ends the flight, so a bore height
  of 0 or less stops before its first point. `--ignore-ground-impact` removes the ground for the
  flight, but the `--auto-zero` solve hardcoded a ground at 0 and ignored the flag, so
  `--bore-height 0 --auto-zero 1500 --ignore-ground-impact` exited with "No trajectory points
  calculated". The zero solve now uses the flight's ground: that command solves a
  1.510919806676861° zero for a .308 (175 gr, 2600 fps, G1 0.505), and its metric twin (792 m/s,
  11.34 g, zero at 1372 m) 1.5137119880095622°. Without `--ignore-ground-impact`, a bore height
  of 0 or less is now refused up front ("--bore-height/--muzzle-height must be above 0 (the
  ground plane) ... Pass --ignore-ground-impact to fly from ground level.", naming both
  spellings since either one may have been typed), where it used to surface only as the
  solver's "No trajectory points calculated" ("...generated" under `--use-euler`); solve-json
  already refuses the same input ("ground threshold must be below the resolved muzzle height").
  The WASM terminal's zero already used the flight's ground, and its `--muzzle-height` (alias
  `--bore-height`) gets the same check and message, replacing "Error: No trajectory points
  calculated" and, with `--auto-zero`, a zero failure that suggested a shorter zero distance.
  solve-json, the bridge, the FFI and the bindings are unchanged.
  Every run with a bore above 0 that solved before is byte-identical: 114 native CLI runs (all
  three integrators, imperial and metric, auto-zero and plain, with and without
  `--ignore-ground-impact`, table and `-o json --full`) and 84 WASM terminal runs. One class of
  run changes from an error to a solution: with `--ignore-ground-impact`, a zero too far for the
  zero search's first bracket (0.2 rad, 11.46°) to reach before falling to ground level, which
  failed with "trajectory cannot reach target distance at any angle", now widens the bracket
  and solves, as the WASM terminal already did. For the .308 above, a 4000 yd zero solves at
  11.732877099642561°. Without the flag such zeros still fail as before.
- **PDF dope card headers state the station air the rows were solved in.** The header's `DA:… ft
  Pressure:…/… Temp:…` was computed from the pressure and temperature the card was handed, but
  the rows fly the air the solve resolves from them: ICAO air at the site's altitude for an
  omitted pressure or temperature, and the station pressure of a declared QNH. So a card at 1500
  m with nothing supplied read `DA:0 ft Pressure:29.92/1013 Temp:59` over rows solved in 846 hPa
  and 5.25 °C, and an explicit 845.6 hPa with no temperature read `DA:6088 ft` and `Temp:59`
  over rows that flew 5.25 °C. The header now takes its air from the resolver the solves use
  (`resolve_station_conditions_with_presence` since the station-sentinel fix above), on all
  three printing surfaces: `trajectory -o pdf`, `adaptive-card -o pdf` and the bridge's
  `card.pdf` (so the C ABI and JNI embedders too). A new `pdf_dope_card::HeaderAtmosphere`
  builds the line for each. A field the solve flew as given keeps the figure it always printed
  (MBA-1593). Only DA, Pressure and Temp move, and only where the solve substituted: at 1500 m
  with nothing supplied the header now reads `DA:4919 ft Pressure:24.97/846 Temp:41` on all
  three surfaces, at 5000 ft (imperial) `DA:4998 ft Pressure:24.90/843 Temp:41` (was `DA:1 ft
  Pressure:29.92/1013 Temp:59`), and with 845.6 hPa and no temperature `DA:4919 ft`, `Temp:41`.
  `trajectory --pressure-type qnh` prints the station pressure instead of the QNH: 1030 hPa and
  20 °C at 1500 m went from `DA:38 ft Pressure:30.42/1030 Temp:68` to `DA:6126 ft
  Pressure:25.40/860 Temp:68`, and 30.31 inHg and 50 °F at 5000 ft from `DA:-1043 ft
  Pressure:30.31/1026` to `DA:5143 ft Pressure:25.23/854`. `adaptive-card` already printed a
  reduced QNH but the 15 °C default, so 1013.25 hPa QNH at 1500 m went from `DA:6089 ft Temp:59`
  to `DA:4919 ft Temp:41` (no `--temperature` was typed there). A typed 15 °C / 59 °F or 1013.25
  hPa / 29.92 inHg at altitude is a reading since the station-sentinel fix above, and the rows
  fly it, so the header states it as typed: the reported QNH case (`--temperature 15 --pressure
  1013.25 --pressure-type qnh` at 1500 m) reads `DA:6089 ft Pressure:24.97/846 Temp:59`, the
  ticket's 6088.6 ft. On 34 cards compared before and after (20 CLI, 14 `card.pdf`), every token
  outside the header line is identical, rows included. A `card.pdf` reprint of a saved
  `stored_card` takes its header from the stored request, so one made at altitude without a
  pressure or temperature now prints the corrected header too (for a typed in-band value the
  header follows the stored `engine_version`; see the station-sentinel entry), while its rows
  are the stored ones, unchanged: the 1500 m card above reprints as `DA:4919 ft
  Pressure:24.97/846 Temp:41` where it read `DA:0 ft Pressure:29.92/1013 Temp:59`. Sea level,
  fully stated station air, a QNH at sea level and `--density-altitude` runs print the same
  header text as before: 108 CLI runs (`trajectory` and `adaptive-card`, imperial and metric)
  and 49 `card.pdf` cards. WASM, solve-json, the typed FFI calls and the Python and Ruby
  bindings print no card and are unaffected. `calculate_density_altitude` and its unused
  altitude argument are unchanged.

### Notes
- **The solve-json example request now sends a realistic station reading.** The representative
  request in [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#request) sent `pressure_pa` 101325 Pa
  and `temperature_k` 288.15 K, the sea-level standards, at `altitude_m` 250. The engine flies an
  explicit absolute pressure as the real station reading, so the example described a day of
  unusually high pressure and modelled the placeholder habit that silently stops the altitude
  from mattering. It now sends 98500 Pa and 291.15 K, and the doc says to omit `pressure_pa` and
  `temperature_k` when there is no reading. Bridge and mobile apps send this same document
  through `solve`, so one that copied the old example's placeholders should omit them instead.
  Documentation only; the engine is unchanged.
- **Gravity is an internal per-simulation value.** The integration kernels take uniform
  gravity as an explicit, immutable per-simulation value instead of reading the 9.80665 m/s²
  constant, and the local atmosphere and the Magnus yaw of repose use that same value; zero
  is valid. Every public entry point still selects standard Earth gravity, there is no
  public gravity option, signature or schema change, and Earth output is byte-identical: 114
  CLI and solve-json runs match the 0.48.0 code exactly. The ICAO tables, geopotential
  conversion, Earth rotation and the empirical aerodynamic calibrations remain Earth models.
- **Sight-in (zero-day) conditions over the bridge are documented.** solve-json, which bridge
  and mobile apps send through `solve`, has one atmosphere per request, and the CLI's `--zero-*`
  flags have no counterpart in it, so this recipe is how such an app honours a zero made in
  other air. A new section of
  [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#sight-in-zero-day-conditions) gives the
  two-request recipe: solve the zero in the sight-in air, in still air and level, then fly
  `resolved_request.shot.muzzle_angle_rad` in the shot-day air. Engine output in that section
  shows it reproduces the CLI's zero angle exactly.
  [docs/ANDROID_JNI_BRIDGE.md](docs/ANDROID_JNI_BRIDGE.md) carries the Kotlin version.
  Documentation only; the engine is unchanged.
- **The bridge's `error.details` is documented per command.** `include/ballistics_bridge.h`
  showed only `"details": { ... }`, and the one statement that `solve` nests its solve-json
  error envelope there sat in the BC-ladder section of the Android guide, so a bridge
  integrator could reasonably look for `code` and `path` directly under `details`. The header
  and a new [Reading a failure](docs/ANDROID_JNI_BRIDGE.md#reading-a-failure) section now say
  which commands carry `details` and in what shape. For `solve` and
  `atmosphere.density_altitude` it is the whole envelope
  `{schema_version, status, error: {code, message, path, line, column}}`, with `path` possibly
  JSON `null` and `line`/`column` always `null` over the bridge, under the outer code
  `command_failed` and a fixed message (`solve request rejected`, `solve failed`, or
  `atmosphere.density_altitude request rejected`). The reticle commands, `true.dsf`,
  `true.plan`, `true.dial_plan` and `profile.export_a7p` carry a flat object with a `reason`,
  and every other command carries none. A Kotlin `org.json` unwrap shows why the path is
  tested with `isNull`: `optString` returns `""` for a missing key and, on Android, the string
  `"null"` for a JSON `null`. Documentation only; the engine is unchanged.
- **The Android guide's worked example now builds and loads the JNI glue.** Its Kotlin called
  `System.loadLibrary("ballistics_engine")` and then a `Java_..._nativeCall` C function, which
  cannot live in the prebuilt Rust library, so an app that loaded only the engine, as the
  example did, failed on its first call with `UnsatisfiedLinkError`.
  [docs/ANDROID_JNI_BRIDGE.md](docs/ANDROID_JNI_BRIDGE.md) now builds the C file as its own
  `libballistics_jni.so` in CMake, linked against the engine
  with `-L`/`-l` so its `DT_NEEDED` is the bare `libballistics_engine.so` (MBA-1541) and with
  the 16 KB page alignment the engine gets, and the Kotlin loads `ballistics_jni`, which brings
  the engine in. A `RegisterNatives` from `JNI_OnLoad` variant replaces the mangled name for
  those who prefer it. All of it was built with NDK 29.0 for `arm64-v8a` and `x86_64`, and the
  Kotlin and C were run on a desktop JVM. Documentation only; the engine is unchanged.
- **Deriving holds from solve samples is documented.** Bridge apps receive drop and windage in
  metres and had to guess the sign of each hold, the angle formula and the MOA constant, and
  the bridge has no lead command. A new section of
  [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#deriving-holds-from-samples), linked from the
  Android guide, gives the signs (positive `drop_m` holds up, positive `windage_m` holds
  left), the small-angle `metres / distance * 1000` that `reticle_hold` uses, and which
  constant each output uses for MOA: 3438 per radian for the `card.*` columns, `ballistics
  lead`, the reticle catalog and `true.dial_plan` clicks, and 10800/π for
  `summary.aerodynamic_jump_moa` and `true.fit`/`true.dsf` drops in `"moa"`. It states
  `lead_from_tof` exactly, with its sign convention and its small-angle ratio, and notes the
  intercept-range correction `ballistics lead` adds for a target that is not crossing square.
  A worked example's numbers come from the engine and match `reticle_hold`,
  `card.range_table`'s windage column and `ballistics lead`. Documentation only; the engine is
  unchanged.
- **`scripts/build-mobile-android.sh` leaves only the engine in its output.** cargo-ndk copies
  printpdf's cdylib into each ABI directory beside `libballistics_engine.so`, and the script
  used to list it as output, so an integrator who copied the directory into an app's `jniLibs`
  shipped a `libprintpdf-<hash>.so` that nothing loads. After its `DT_SONAME` checks the script
  now deletes every `.so` that is not `libballistics_engine.so`, and says which. The libraries
  it keeps are unchanged. The script's comments and
  [docs/ANDROID_JNI_BRIDGE.md](docs/ANDROID_JNI_BRIDGE.md#loading-the-library) say so.

## [0.48.0] - 2026-10-20

### Added
- **`projectile.drag_table.name` on solve-json.** An optional label for a caller's drag curve,
  such as `"GA (ChairGun Elite)"`, echoed verbatim at `resolved_request.projectile.drag_table.name`
  and never read by the solver. `drag_model` stays required beside a table and still has no
  effect on drag, so it cannot say which curve flew, and two programs can ship different curves
  under the same name; the label is where to say it. 1 to 64 characters
  (`MAX_DRAG_TABLE_NAME_CHARS_V1`, counted in characters, not bytes), not blank, and one line:
  no control characters and no U+2028/U+2029 separators. Anything else, including an explicit
  `null`, is `invalid_value` at `$.projectile.drag_table.name`, from the decoder and again from
  the service for a Rust caller that skips it. Kept exactly as sent, with no trimming. Omitted from the echo when absent, so every request without it gets a
  byte-identical response. `explain` treats two tables that differ only in name as the same
  drag description. The MCP tool schema lists the field. Engines up to 0.47.1 refuse it as
  `unknown_field`. Requested by Alfredo (@oa4ajp).

  **Source-breaking for Rust callers:** `DragTableV1` gains the public field
  `name: Option<String>`, so a struct literal must add `name: None`.

### Notes
- **Credit for the `.reticle` importer.** The 0.40.0 entry for `import_reticle_document` now
  credits Alfredo (@oa4ajp), who found that the engine could not read `.reticle` reticles and
  worked out the format. The importer itself was written independently, as that entry says.

## [0.47.1] - 2026-10-18

### Fixed
- **Zeroing on a target below the shooter.** The zero search never tried a bore angle below
  horizontal. A target lower than where a level bore lands failed with "Zero angle did not
  converge: residual height error too large", or, when it was within 1 cm of that point, got a
  level bore that missed by up to 1 cm. `ballistics zero --target-distance 500
  --target-height -5` failed, and so did the handbook's 250 yd depression. The search now
  widens its bracket downward to 45 degrees, the mirror of the existing upward widening. This
  is in the shared zero solver, so every surface that zeroes (CLI, solve-json, WASM, FFI and
  the bindings) gains it. Zeros that solved before are byte-identical, except a target within
  1 cm below the level-bore impact, which now gets its exact (slightly downward) angle.
- **`zero` reaches targets more than 100 m down.** The command kept the library's -100 m
  ground stop, which ended every trial short of a deeper target. For a target within 1 m of
  that stop or deeper, its solves (forward and `--from-angle`) now stop 1 m below the target.
  Shallower targets keep the default and are unchanged. Like the upward search, the downward
  one ends at 45 degrees, so a target more than 45 degrees down is still refused.
- **`zero`'s `sight_adjustment_moa` on steep lines of sight.** It subtracted the line-of-sight
  slope times 3437.75 instead of the angle of that slope. At 26.6 degrees that is 125 MOA too
  much: a target 50 yd up at 100 yd reported -121 MOA instead of +3.9. Both the forward and
  `--from-angle` paths now use the arctangent. On gentle slopes the value moves by about
  1e-5 MOA (0.25 yd up at 100 yd: 4.30452 to 4.30455).

## [0.47.0] - 2026-10-17

### Added
- **solve-json v1 flies a BC ladder over a reference drag table.** `solve` refused
  `projectile.bc_segments` beside any `projectile.drag_table` (`conflicting_fields` at
  `$.projectile.bc_segments`). A `kind: "reference"` table is a standard curve that BCs are
  measured against, such as an airgun pellet law, so band BCs measured against it are as
  meaningful as band BCs measured against G7, and the pair is now accepted. The bands fly over
  the table exactly as they fly over a built-in model: at each airspeed the table's Cd is divided
  by the band BC that flies there, with the same band selection, the scalar in an interior gap
  and the same smoothstep blending at every band and gap edge (`velocity_segment_bc`). Sending
  the engine's own G1 or G7 table as a reference curve beside a ladder gives the same samples as
  `"drag_model": "G1"` or `"G7"` with that ladder, under every solver method. The resolved
  request echoes both members verbatim, so `explain`, `error-budget` and `tolerance` keep the
  pair, and their BC slopes are exactly the built-in model's. A `kind: "projectile"` table is the
  projectile's own Cd, with no BC for the bands to change, so a ladder beside it is still
  refused, now with a message that names the kind. Requested by Alfredo (@oa4ajp).

  The band BCs must have been measured against the table's curve. The engine cannot check this,
  and bands quoted against G1 but flown over a pellet law give confident, wrong drops. Every
  request 0.46.0 accepts solves byte-identically, a reference table without a ladder included:
  only a ladder beside a reference table takes the new path. The CLI's `--drag-table` has no kind
  and is unchanged: it is always the projectile's own curve and still ignores `--bc-segment` with
  a warning. The fuzz harness now draws ladders beside reference tables, and keeps a ladder
  beside a projectile table reachable as a refusal. See
  [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#projectiledrag_table-mba-1597).

  0.46.0 still refuses the pair as `conflicting_fields` at `$.projectile.bc_segments`, and
  earlier engines refuse `bc_segments` itself as `unknown_field`, so a producer that must also
  work with older engines must not send it. The contract's versioning section now writes this
  kind of change down as a fourth growth rule: a combination once refused as
  `conflicting_fields` may become accepted when it names new behavior, with every request valid
  before unchanged.

  **Source-breaking for Rust struct literals.** `BallisticInputs::custom_drag_reference` and
  `trajectory_integration::TrajectoryParams::custom_drag_reference` are new public `bool` fields.
  When set, the drag sites divide `custom_drag_table`'s Cd by the resolved BC, as they do a
  built-in model's, instead of by sectional density, and `validate_for_solve` requires a finite
  positive `bc_value`. Rust code that builds either struct with a literal must add
  `custom_drag_reference: false`, the previous behavior; a `BallisticInputs` literal that ends in
  `..Default::default()` already gets it.

## [0.46.0] - 2026-10-16

### Added
- **solve-json v1 takes a BC ladder: `projectile.bc_segments` (MBA-1598).** The engine already
  flies velocity-banded BCs from the CLI's `--bc-segment`, saved profiles and the bridge's
  `card.*` commands, but the bridge's `solve` command had no field for one. The new optional
  member carries 1 to 64 `{velocity_min_mps, velocity_max_mps, ballistic_coefficient}` bands in
  m/s, listed fastest first. Bands may touch or leave gaps but may not overlap, each band BC is
  held to the scalar BC's own bounds, and every error names the exact entry, e.g.
  `$.projectile.bc_segments[1].velocity_max_mps`. Contributed by Alfredo (@oa4ajp) in #89.

  The ladder flies through the engine's existing lookup, exactly as `--bc-segment` does. Bands
  are selected by airspeed, band BCs are referenced to `drag_model`, and every interior band edge
  and gap edge is smoothstep-blended over at most 25 fps (7.62 m/s) either side. Below the
  slowest band, or at or above the top of the fastest, the edge band applies. The scalar
  `ballistic_coefficient` is still required, but flies only in an interior gap between bands,
  and blended into the bands within up to 25 fps either side of a gap edge. A one-band ladder
  flies its band at every speed, so its band BC must match `ballistic_coefficient` to within one
  part in a million (`ONE_BAND_BC_RELATIVE_TOLERANCE_V1`, which forgives `f32` and unit-conversion
  noise); a larger difference is refused as `conflicting_fields` at
  `$.projectile.bc_segments[0].ballistic_coefficient` rather than silently flying the band. The
  docs show how to send a floor-style table, one speed per BC row. A ladder cannot be
  combined with `projectile.drag_table`, which replaces the curve the band BCs are measured
  against, or with `corrections.bc5d_table_path`, which builds its own ladder
  (`conflicting_fields`).

  The resolved request echoes the ladder verbatim, so `explain`, `error-budget` and `tolerance`,
  which re-solve from that echo, keep it. `error-budget` and `tolerance` perturb only the scalar
  BC, though (moving a one-band ladder's band with it), so under a gapless ladder of two or more
  bands they see a BC slope of exactly 0, the same blind spot as a
  `kind: "projectile"` drag table. `explain` swaps the whole ladder with `drag_model` (MBA-1603,
  under Fixed). Omitting the member changes nothing, and the key never appears in a response. The
  MCP `solve` schema lists the new member, and the fuzz harness generates valid and hostile
  ladders. `BcSegmentV1`, `MIN_BC_SEGMENTS_V1`, `MAX_BC_SEGMENTS_V1` and
  `ONE_BAND_BC_RELATIVE_TOLERANCE_V1` are new in
  `ballistics_engine::solve_json`. See
  [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md#projectilebc_segments-mba-1598).

  **Source-breaking for Rust struct literals.** `ProjectileV1` and `ResolvedProjectileV1` gain a
  public `bc_segments: Option<Vec<BcSegmentV1>>` field, so Rust code that builds either struct
  with a literal must add `bc_segments: None`. The JSON wire format is unaffected: requests and
  responses that omit the member decode and encode exactly as before.

### Changed
- **`card.*` refuses BC ladders it could not fly as written (MBA-1600).** `card.come_ups`,
  `card.range_table`, `card.wind` and `card.pdf` (when it solves) now hold `bc_segments` to the
  three rules solve-json's `projectile.bc_segments` already enforces: bands must not overlap, a
  ladder holds at most 64 bands, and each band's `bc` must lie between 0.0001 and 100. Until now
  an overlapping ladder flew whichever containing band was listed first, so the same bands in
  another order gave a different card (0.9 mil apart at 1000 yd for a .308 test load), a band
  nested inside an earlier one was silently ignored, and the edge between overlapping bands was
  never blended. A band BC of 1e6 flew a vacuum card, a band BC of 1e-9 failed as an unexplained
  `zero solve failed`, and a 9000-band ladder took about 100 times as long to solve.

  Card's own conventions are unchanged: `velocity_min`/`velocity_max`/`bc` in the request's
  `velocity_unit`, bands in any order with touching edges and gaps allowed, `[]` and `null` read
  as no ladder, and an explicit ladder still wins over `bc5d_table_path`. A refused ladder is
  `command_failed` with a message naming the band, e.g. `invalid request: bc_segments[0] (2000 to
  3500 fps) overlaps bc_segments[1] (1000 to 2200 fps): bands may touch or leave gaps but must not
  overlap`. The three existing per-band messages (`velocity_min, velocity_max, and bc must be
  finite`, `velocity_min must be < velocity_max` and `bc must be > 0`) keep their wording, but a
  ladder that also breaks a new rule is now reported by that rule: more than 64 bands is reported
  before any band is checked, and a band BC outside 0.0001 to 100 before a fault in a later band.
  This tightens the `card.*` request contract. The iOS and Android apps send no ladder and are
  unaffected, and `card.pdf` reprinting `stored_card` rows does not re-check the ladder, so a card
  saved before this change still prints.

### Fixed
- **The test suite compiles and passes clippy on current nightly Rust again (MBA-1604).**
  `cargo +nightly clippy --all-targets --all-features -- -D warnings` stopped at
  `error[E0282]: type annotations needed` in a `trajectory_integration` unit test. Nightly now
  type-checks with the next-generation trait solver, which no longer lets a second
  `Vector3::norm()` call reuse the `f64` that the first call settled, so the test now names its
  vector `Vector3<f64>`. Behind that error, nightly clippy also began flagging
  `items_after_test_module` in `src/adjustment.rs`, because it no longer skips modules followed
  by derive-generated items. That test module now carries the same `allow` that `src/drag.rs`
  already uses. Only test code changed: library, CLI, bridge, FFI and WASM behavior and output
  are unchanged, and stable Rust was never affected.
- **`fast_integrate_with_segments` flies the caller's BC ladder (MBA-1602).** The RK45 entry
  point behind the Python binding's `fast_integrate` built its derivative inputs with
  `bc_segments_data: None`, so a velocity-keyed ladder sent with `use_bc_segments` on was dropped
  and, with no Mach `bc_segments`, silently replaced by a ladder auto-estimated from diameter,
  mass and BC. The ladder now reaches the kernel through a new
  `TrajectoryParams::bc_segments_data` field, Army-Standard-Metro ladders arrive ICAO-converted
  like the scalar, and this path flies it exactly as `TrajectorySolver`,
  `fast_trajectory::fast_integrate`, `--bc-segment`, `card.*` and solve-json's
  `projectile.bc_segments` already do. An empty ladder now means no ladder everywhere: in
  `derivatives::compute_derivatives` with `use_bc_segments` on, an empty `bc_segments_data` no
  longer routes to the auto-estimator. Beside a non-empty Mach `bc_segments` table it now flies
  that table, and beside an empty one (`Some([])`) it flies the scalar BC, both exactly as `None`
  already did.

  **Numeric change, only for callers who send a ladder.** Results move from the estimated ladder
  (or, beside a Mach `bc_segments` table, from that table) to the caller's. A .308 175 gr, G1
  0.505 at 792.48 m/s with a 0.505/0.496/0.485/0.470 ladder (breaks at 2800/1800/1500 fps) now
  impacts 30.98 mm lower at 1000 m and 1.910 m/s slower. A .177 8.44 gr pellet, G1 0.021 at
  274.32 m/s with a 0.0215/0.0205/0.0195 ladder (breaks at 800 and 600 fps) now impacts 23.89 mm
  higher at 50 m and 23.204 m/s faster, because the estimator's rifle bands had cut its BC to
  0.015 for the whole flight. On this path, inputs without a ladder, or with an empty one, are
  byte-identical: with `use_bc_segments` on and no ladder it still auto-estimates, while
  `TrajectorySolver` and `fast_trajectory::fast_integrate` still fly the scalar BC.

  **Source-breaking for Rust struct literals.** `trajectory_integration::TrajectoryParams` gains
  a public `bc_segments_data: Option<Vec<BCSegmentData>>` field, so Rust code that builds it
  with a literal must add `bc_segments_data: None` (the previous behavior).
- **solve-json no longer returns `internal_error` when a projectile stops moving downrange
  (MBA-1599).** At the documented bottom of the BC range (`ballistic_coefficient` 0.0001, failing
  up to about 0.00025 at the default -100 m `ground_threshold_m` and up to about 0.009 with a very
  low one), and for a `bc_segments` band that low, the bullet sheds its downrange speed and falls
  almost straight down. Its downrange position then stops changing in floating point. The engine
  stored many trajectory points at the same distance, and the checked sampling rejected them as
  `internal_error` ("trajectory distance is not strictly increasing"). The engine now keeps one
  point per downrange distance, the newest, which is the rule it already applied to the final
  point. The solve now completes as an ordinary early termination: `status: ok`,
  `summary.termination` `ground_threshold` (or `time_limit`), and `actual_range_m` where
  downrange motion stopped (7.38 m for the calm-air fixture at BC 0.0001).

  A trajectory that really moves back toward the muzzle before it terminates now returns
  `solve_failed` instead of `internal_error`; explicit `euler` at the default 1 ms step does this
  at BC 0.0001. That is the code the engine already returned when such a reversal lasts to the
  end. `explain`, `tolerance` and `error-budget` stop failing on these requests too.
  [docs/SOLVE_JSON_V1.md](docs/SOLVE_JSON_V1.md) describes both outcomes, and now also says that
  no current solver emits `summary.termination` `velocity_floor`; the value is reserved.

  Nothing that solved before changes: no fields, units or BC limits change, and every previously
  successful response is byte-identical. No request that failed on the 250,000-point limit
  changes either. A step collapsed onto the stall distance still counts against that limit, so a
  stalled request that hit it, such as `rk4` or `euler` at BC 0.0001 with `time_step_s` 0.0001,
  still fails at the same step with the same `solve_failed` response. Engine, CLI and binding
  users: a stalled flight's `points` (CLI `trajectory --full`, the bindings' point lists) no
  longer repeat the stall distance thousands of times. Summary values, sampled tables and range
  cards are unchanged.
- **`explain` attributes a drag-table, BC-ladder or correction-table difference to
  `ProjectileDrag` (MBA-1603).** The group swap carried only the scalar projectile members
  (`drag_model`, `ballistic_coefficient`, mass, diameter, length, twist), so a difference in
  `projectile.drag_table`, `projectile.bc_segments` or `corrections.bc5d_table_path` was never
  swapped. Its whole effect sat in `interaction_remainder`, with `skipped_axes` empty to say why.
  When two requests also differed in `drag_model`, the swap flew one request's band BCs against
  the other's reference curve, so the `ProjectileDrag` row described a projectile neither request
  had. At 600 m, comparing a .308 on a G7 ladder with one on a G1 ladder gave `ProjectileDrag`
  +1.540 m of drop against a total of +0.042 m, with -1.498 m in the remainder. The three members
  now travel with the group as one unit, so that comparison reports +0.042 m and a zero
  remainder. Comparing a request that carries a BC5D table with one of a different caliber no
  longer aborts with `InvalidValue` ("BC5D table caliber does not match the shot"): the swap had
  written the other request's diameter onto a request still holding its own table.

  The report's shape is unchanged. Numbers move from `interaction_remainder` into the
  `projectile_drag` contribution, and only for requests whose drag descriptions differ; every
  other comparison is byte-identical. Inputs that belong to no group (`effects.aerodynamic_jump`,
  `effects.wind_shear_model`, `solver.*`, `shot.ground_threshold_m`) are still not swapped, and a
  difference in one of them still lands in the remainder.
- **A dope card no longer prints a BC its rows did not fly (MBA-1601).** With a BC ladder
  (`card.*`'s `bc_segments`, or the ladder a `bc5d_table_path` builds), the scalar BC flies only
  in interior gaps between bands, and blended into the bands within up to 25 fps either side of a
  gap edge. Under a gapless ladder, which includes every ladder a correction table builds, it
  never flies. `card.pdf` still printed it as the card's `BC:`, and
  `bc_for_solve` was documented as the BC the rows were computed with. The footer now prints the
  ladder's BC range, e.g. `BC:0.420-0.450 (g1 ladder)`, or `(g1 ladder+gap)` when an interior gap
  lets the scalar fly too, in which case the range includes it. A card without a ladder prints
  `BC:0.400 (g1)` exactly as before. A reprint reads the range from the stored card. A card saved
  before this release has no `bc_ladder` and reprints its stored scalar as before; regenerate it
  to print the ladder range.

  `card.range_table`, `card.come_ups` and `card.wind` responses gain an additive `bc_ladder` block
  whenever a ladder fed the solve. It carries `source` (`"bc_segments"` or `"bc5d_table"`),
  `segments` (the bands as flown, `{velocity_min, velocity_max, bc}` in `units.velocity`; a
  request's own bands are echoed in request order, a table's generated ladder is listed fastest
  first) and `interior_gap`, which describes the ladder rather than the flight: a gap the card's
  airspeeds never reach still counts. The key is absent on every card without a ladder, so those
  responses are byte-identical. `bc_for_solve` keeps its value; only its documentation changes.
  A `stored_card` may carry the block back, and one with no segments or a non-positive band BC
  is refused rather than printed.

  **Source-breaking for Rust struct literals.** `pdf_dope_card::DopeCardConfig` gains
  `bc_label: String` (empty prints the scalar as before; see `pdf_dope_card::ladder_bc_label`).
  `CardResponseV1` and `StoredCardResponseV1` gain `bc_ladder`. JSON without a ladder is
  unaffected, and the CLI's PDF cards print as before.

## [0.45.0] - 2026-10-07

### Added
- **solve-json v1 takes a drag curve: `projectile.drag_table` (MBA-1597).** The engine has flown
  user drag decks since MBA-940, but only the CLI's `--drag-table`, the WASM terminal and the array
  FFI could reach them; an app on the JSON bridge could not send one at all. The new optional
  member carries a `kind` and 2 to 4096 `{mach, cd}` points, under the rules `--drag-table`
  applies (Mach finite, at least 0 and strictly ascending; Cd finite and above 0; the end value
  held outside the table), and every error names the exact entry, e.g.
  `$.projectile.drag_table.points[3].mach`.

  `kind` decides what the request's BC means, and has no default because a wrong guess gives
  confident, wrong drops. `"projectile"` is the bullet's own measured Cd, BC unused, exactly
  `--drag-table`. `"reference"` is new to the engine: a standard curve flown with the BC measured
  against it, which is how an airgun app flies a pellet law such as GA2 with GA2 BCs. It is the
  existing custom-deck path with the curve scaled by sectional density over BC, so it needs no
  second retardation formula, and it is exact: sending the bundled G1 or G7 table as a
  `reference` curve reproduces `"drag_model": "G1"`/`"G7"` at the same BC to rounding, and the
  error budget's BC sensitivity with it.

  The resolved request echoes the table verbatim, so `explain`, `error-budget` and `tolerance`,
  which re-solve from that echo, keep it. A table cannot be combined with
  `corrections.bc5d_table_path` (`conflicting_fields`): BC5D corrects a G1/G7 BC, and a table
  replaces the curve. `drag_model` stays required and echoed but has no effect on drag while a
  table is present. Omitting the member changes nothing, and the key never appears in a response.
  The MCP `solve` schema lists the new member, and the fuzz harness generates valid and hostile
  tables. The engine ships no airgun curves: the caller supplies the table.

  **Source-breaking for Rust struct literals.** `ProjectileV1` and `ResolvedProjectileV1` gain a
  public `drag_table: Option<DragTableV1>` field, so Rust code that builds either struct with a
  literal must add `drag_table: None`. The JSON wire format is unaffected: requests and responses
  that omit the member decode and encode exactly as before.

## [0.44.0] - 2026-09-28

### Added
- **`atmosphere.density_altitude` bridge command: density altitude for an app, from the
  engine rather than a copy of it.** Density altitude was reachable only as one field on the
  PDF DOPE card, so an app wanting to show it had to reimplement the formula — and one did,
  then maintained its copy by hand. The new command takes `{"atmosphere": {...}}`, where the
  inner object is exactly solve-json v1's `atmosphere` (SI, humidity as a fraction, optional
  `pressure_reference: "qnh"`), decoded by the solve's own shape validator and resolved by the
  solve's own resolver: an object `solve` rejects is rejected here with the same error
  `details`, and an accepted one gets the same ICAO defaults announced in `assumptions` and the
  same QNH reduction. The air it
  describes is the air a solve with that object flies through; integration tests pin both.

  It reports DENSITY ALTITUDE UNDER TWO NAMES, NEVER ONE. `faa_rule` is NWS pressure altitude
  plus the FAA's 120 ft/°C rule of thumb — humidity-free, the formula the DOPE card header uses,
  and the exact inverse of density-altitude entry. `density_matched` is the ISA altitude whose
  standard density equals this air's actual CIPM-2007 density, humidity included — the textbook
  definition, and what humidity-aware tools report, the National Weather Service's own
  calculator among them. At 15 °C, 1013.25 hPa and 50% RH they read 0 m and 33.1 m. They are
  not "with and without humidity" versions of one figure: in perfectly dry air at 30 °C they
  still differ by 21.7 m (548.6 m against 526.9 m), because the FAA rule is a straight line. So
  neither is labeled "density altitude", and the gap between them must not be shown as a
  humidity correction.

  Also reported: the NWS pressure altitude and the CIPM-2007 air density the solver itself uses
  at the muzzle. Every altitude carries both `m` and `ft`.

  UNLIKE `solve`, it refuses air that cannot exist, because that is what the two likeliest unit
  mistakes produce: a temperature outside 173.15–373.15 K (°C sent as `temperature_k` would
  otherwise come back `ok` with a density of 23 kg/m³, as it still does from `solve`), a
  pressure or density altitude outside −5 km to 11 km (hPa sent as `pressure_pa`), and a
  humidity that would need more vapor pressure than the total pressure. Each is `invalid_value`
  at the path of the field to blame, or at `$.atmosphere` when only the combination is out of
  range. `solve` does not make these checks yet (MBA-1594).

  In every build with the `bridge` feature — mobile and wasm32 included — additive within
  bridge api_version 1, and listed by `meta.capabilities` directly after `solve`. See
  [docs/ATMOSPHERE_DENSITY_ALTITUDE.md](docs/ATMOSPHERE_DENSITY_ALTITUDE.md).

  Library: the service is public as `atmosphere_service` (`decode_density_altitude_request_v1`,
  `density_altitude_v1` and their types), and `atmosphere::nws_pressure_altitude_ft`,
  `atmosphere::faa_rule_density_altitude_ft` and `atmosphere::density_matched_altitude_m` are
  public. The FAA-rule forward formula now lives once, in `atmosphere.rs` beside its inverse;
  the DOPE card's `calculate_density_altitude` delegates to it and is unchanged to the bit.

- **`.a7p` EXPORT, and the name of every field it cannot carry (MBA-1556).** The engine
  could read ArcherBC2 `.a7p` files since MBA-1323 and could not write one; a shooter had
  no way to hand a rifle and a load to somebody in the Archer ecosystem. `profile_export`
  encodes a `ProfileData` into the format, and the bridge exposes it as
  `profile.export_a7p` (feature `profile-export`, default-on, implying `profile-import`).

  Written from the same protobuf wire specification the parser was, with its own encoder
  rather than a mirror of the reader's — so the round-trip test is two independently
  derived implementations checking each other rather than one function undoing itself.
  Nothing is vendored from the upstream a7p package (GPL-3.0 as distributed; this crate
  is MIT OR Apache-2.0).

  THE EXPORT IS LOSSY, AND SAYS SO BY NAME. `.a7p` describes one rifle, one load and one
  device; a saved profile holds a great deal it has no slot for. Every export returns
  `not_carried` beside the bytes: all 31 `ProfileData` fields the format cannot take,
  spelled exactly as the saved-profile JSON spells them, each with a reason and a
  `populated` flag saying whether THIS profile actually lost something there — because a
  caller that only ever hears about populated fields cannot tell "this rifle had no scope
  tracking factor" from "the tracking factor was thrown away". `dropped_fields` is the
  pre-filtered subset that really did lose data, and the one to put in front of a person.
  The fields are `altitude`, `density_altitude`, `pressure_reference`, `bc_reference`,
  `created`, `wind_speed`, `wind_direction`, `shooting_angle`, `use_bc_segments`,
  `dsf_points`, `elevation_cf`, `windage_cf`, `elevation_click`, `windage_click`,
  `zero_poi_up_m`, `zero_poi_right_m`, `sight_offset_lateral_m`, `zero_sets`, `reticle`,
  `clicks_per_revolution`, `zero_stop`, the four turret-travel fields, the two dialed
  turret fields and the four reticle hold bounds.

  `CARRIED_FIELDS` names the other half of the same partition, and a test asserts the two
  together account for every serialized `ProfileData` key. A field added to the struct
  later cannot quietly join the drop set: the test fails until somebody decides which side
  it belongs on.

  Losses INSIDE a carried field are warnings rather than silence — a value that does not
  land on the format's fixed-point grid (sight height is whole millimetres, so a 2-inch
  mount cannot survive), a scalar `bc` that disagrees with the fastest `bc_segments` row,
  an `auto_zero` that disagrees with `zero_distance` when the file has one zero-distance
  slot, and the destination fields left at their format default because a saved profile
  has no equivalent to put there.

  Refused rather than approximated: a drag model `.a7p` cannot name (G2/G5/G6/G8/GI/RA4 —
  writing one out as G1 would hand the recipient different physics under a familiar
  label), a CUSTOM profile with no drag curve, and any measurement that is not finite,
  positive and inside the int32 the format stores it in. Bridge errors carry the `true.*`
  family's structured `reason` in `error.details`.

  The format is NOT extended. Smuggling our fields into unused field numbers would produce
  files Archer's own tools misread and undo the reason the parser was written cleanroom.

  VALIDATED BLACK-BOX against the upstream `a7p` package's own validator (its public API
  in, verdicts out; nothing from it vendored or committed), which turned an assumption
  into three real defects and fixed them:

  - **At least four `switches` entries are mandatory.** A file with fewer is refused
    outright (`'[] is too short'`), confirmed by bisection: 0/1/2/3 refused, 4/5 accepted.
    Canonical proto3 default-omission — right for every other field here — made every file
    this crate wrote unopenable. Exports now carry four switch positions, and they are
    PLACEHOLDERS: a saved profile has no device zoom/range-preset concept, so they are the
    upstream tool's own factory values rather than anything derived from the profile or
    invented as range data, and every export says so in its warnings. A test pins the
    minimum and the reason, because our own parser accepts either and nothing else would
    have caught a "cleanup" back to zero.
  - **`bullet_length`, `zero_distance` and `sight_height` are now required to export.** The
    format enforces a minimum `b_length` and a non-empty `distances` list, so a profile
    missing either produced an invalid file; a missing sight height produced a VALID file
    claiming a 0 mm mount, which no rifle has. All three are refused by name rather than
    filled in: a bullet length drives the recipient's stability model, a zero distance is
    where their rifle will shoot, and each would arrive as a number the recipient cannot
    tell from a measurement — the export's warnings stay with the sender and never travel
    in the file.

    `twist_rate` is the deliberate exception and stays a warning: `r_twist` = 0 may be how
    the format says "twist unknown", in which case refusing would reject profiles the
    ecosystem handles fine. We have the ecosystem's validator, which accepts 0, and not the
    device that interprets it. The asymmetry, and the observation that would settle it, are
    recorded at the conversion site and pinned by a test so the four cases do not get tidied
    into one rule.
  - **Value ranges the ecosystem enforces are now refusals, not silent output.** Sight
    height, twist, muzzle velocity, temperature, pressure, humidity, diameter, weight,
    length and range-card distance each have limits the upstream validator applies; a file
    outside them cannot be opened at all, which is no export rather than a lossy one.

  Exported files across metric, imperial, CUSTOM curve, fully-populated, unknown-twist and
  a plain .308 (G1, right twist, 200 yd zero) are ACCEPTED by the upstream validator and
  read back with the right numbers, unit conversions and proto3-default fields included.

  These limits are the upstream VALIDATOR's, established black-box against it; the
  ArcherBC2 device itself may be stricter, and the module doc says so.

### Fixed
- **The `.a7p` licence note was wrong (MBA-1556).** `profile_import` claimed the upstream
  a7p project is LGPL-3.0. The distributed package's own bundled LICENSE is the GNU General
  Public License v3 — GPL-3.0, which is stricter. Corrected wherever it appeared. The
  substance is unchanged and was never in doubt: nothing from that project is copied here,
  both directions of the format are implemented from the protobuf wire specification, and
  this crate remains MIT OR Apache-2.0.

## [0.43.0] - 2026-09-17

### Added
- **Four generic hash-ladder reticles in the catalog (MBA-1562).** `mil-hash-0.5`,
  `mil-hash-0.2`, `moa-hash-1` and `moa-hash-2`, beside the mil-dot.

  GENERIC GEOMETRY, which is what makes them statable at all. A hash ladder is not
  anybody's design — it is what a reticle looks like when it is just a ruler, and a great
  many scopes carry exactly that under a vendor's name. So these follow from a spacing
  alone: nothing is transcribed from a subtension sheet, no vendor layout is reproduced,
  and each entry's `source` says so in as many words, because a shooter comparing one
  against their own glass needs to know it is a ruler rather than their vendor's design.

  The MOA ladders convert at the engine's LOCKED printed-table 3438 MOA per radian
  (`adjustment.rs`, MBA-724) rather than the exact-angle 3437.7467, so their marks agree
  with the MOA column printed beside them. An MOA ladder is a ladder whose marks fall on
  MOA multiples; the model is milliradians either way.

  Every entry is still a CROSS and not a grid, now tested across the whole catalog rather
  than for the mil-dot alone — a filled two-dimensional grid is patented geometry and
  nothing here may drift into one.

## [0.42.0] - 2026-09-17

### Added
- **A named reticle catalog, reachable from the bridge (MBA-1545).** `reticle.catalog`
  lists the reticles a build can produce by id, and `reticle.describe` / `reticle.hold`
  now take a `catalog` id as a third way to name one, alongside a full `reticle` and a
  `generator`. Exactly one source per request: naming more than one is refused rather
  than resolved by precedence, and an unknown id is refused rather than substituted,
  because a shooter handed a different reticle is being shown holds for glass they are
  not looking through.

  This is the piece that makes a holdover display worth building. A hold against a
  generic mil grid reads "hold 4.2 mil down", which is what a range card already prints;
  the value is "hold on the third dot down", and that needs the marks actually etched in
  the shooter's glass. Nothing public supplies those — the open `.reticle` format ships a
  designer and worked examples rather than commercial designs, and the one open generator
  in this space emits 1-bit bitmaps, which carry no coordinates and cannot drive hold
  math. The real source is manufacturer subtension sheets, transcribed by hand.

  So `reticle_catalog` is a separate module from `reticle`, which keeps that module's
  "no vendor reticle catalog" statement true of the module it was made about, and it
  inherits both of that module's exclusions: no TREMOR-family or Horus geometry, which
  are patented layouts, and no wind-dot calibration. Every entry carries a mandatory
  `source` naming where its geometry came from, and that provenance reaches the wire: a
  mistyped subtension is a hold wrong by a mark that looks entirely normal, with no
  downstream check able to catch it, so what makes it traceable has to travel with it.

  It opens with the mil-dot, which is a public standard rather than a vendor's design —
  dots on 1 mil centres, 0.2 mil subtension. Vendor reticles arrive one change at a time,
  each citing the sheet it was transcribed from.

- **`reticle.holds`, the batch form, for a holdover COLUMN.** A sampled trajectory is a
  hundred-odd rows, and a hold per row done one call at a time is a hundred round trips
  through the FFI with a JSON encode and decode each. Done in the app instead it is the
  nearest-mark search re-implemented on two platforms, which is the second spelling
  `AdjustmentConversion` exists to argue against. So the reticle is resolved and validated
  once and the search runs per row inside the engine, returning holds in request order —
  a table row has to line up with its hold. `mark_scale` is hoisted out of the rows
  because one reticle at one magnification has exactly one.

## [0.41.0] - 2026-09-17

### Added
- **`reticle.*` on the JSON bridge, so an app can reach the reticle stack at all (MBA-1558).**
  `reticle.describe`, `reticle.hold` and `reticle.import` are additive within
  `api_version` 1 and listed by `meta.capabilities`. Before this the bridge named no
  reticle command — the string did not appear in `src/bridge/mod.rs` — and since the
  mobile apps vendor only `ballistics_bridge_call` and its siblings, everything built by
  MBA-1361, MBA-1440 and MBA-1544 was unreachable from iOS and Android however complete
  it was in the crate. CLI and WASM users already had it; this closes the surface gap
  rather than adding capability.

  `reticle.hold` is the one the family exists for: given a firing solution ALREADY
  reduced to angles and the optic's current magnification, it reports which mark to hold
  on, plus that mark's position both as authored and as it subtends at this
  magnification — not the same number on an SFP optic, which is why both are returned.
  It runs no physics; the angles are inputs, so `reticle` keeps its no-physics property.

  `reticle.describe` resolves a reticle supplied inline or built from `mil_grid`, `tree`
  or `bdc_from_drops`, and optionally scales every mark to a magnification. Because every
  generator returns FFP and the library's answer is "set those two fields afterwards" —
  and on a bridge there is no afterwards — `focal_plane` and `reference_magnification`
  may travel with a generator request; beside a full `reticle` they are refused, since
  that description already carries its own. Naming a reticle both ways is refused rather
  than resolved by precedence.

  `reticle.import` reads Ventum JSON and `.reticle` XML, each with its report. Both are
  text and travel inline, so unlike `profile.import_a7p` there is no base64 step; a
  document cap refuses an oversize one before the parse rather than during it. The
  reports carry what each importer dropped, including the two shortfalls the Ventum
  report declares about its own counts.

  Errors follow the `true.dsf` convention: `error.code` stays `command_failed` and a
  stable `reason` — one per `ReticleError` variant — rides in `error.details` with the
  offending numbers beside it.

## [0.40.0] - 2026-09-16

### Added
- **Import `.reticle` XML drawings into the engine's own reticle description (MBA-1544).**
  `import_reticle_document` / `import_reticle_document_with_report` are a cleanroom one-way
  transform from the third-party `.reticle` authoring format into `ReticleDescription`, so a
  reticle drawn in that format can be hold-solved by the existing `hold_point_in_reticle`
  without the CLI, FFI or WASM surfaces learning a second schema. A converter, not new physics:
  every coordinate is carried straight through, unit-normalized to milliradians and
  sign-corrected for the engine's axis convention.

  The hold-versus-decoration split is the format's own rather than a heuristic. A `<bdc>` entry
  is a declared aiming point and becomes a `ReticleMark`; everything under `<elements>` is the
  picture and is dropped, its geometry never read as an angle at all — so a shape this importer
  drops cannot fail an import. That is the mirror image of the Ventum JSON importer, which is an
  aiming-mark format that happens to contain decoration, where this is a picture that happens to
  contain aiming marks.

  Derived from a sample document and the SVG it renders to — the observable file structure and
  the observable output that pins down what its coordinates mean. No third-party implementation
  was consulted and none is vendored; a file format is not itself copyrightable and this crate
  stays MIT OR Apache-2.0. Every fixture is invented content. Credit to Alfredo (@oa4ajp),
  who found the gap and worked out the format.

  **Library-only**, deliberately: it is not wired into the CLI, solve-json, WASM or FFI, so no
  existing surface changes shape. Like the Ventum importer it is fs-free, carries no feature
  gate, and compiles for `wasm32-unknown-unknown`.

- **Card requests are denominated per dimension, with `units` as the preset that fills in the
  rest (MBA-1519).** `CardRequestV1` (bridge `card.come_ups`, `card.range_table`, `card.wind`,
  `card.pdf`) took a single `units: imperial|metric` scalar that drove eleven conversions at
  once. Nobody shoots in one system: a Finnish shooter ranges in metres, dials MIL, and buys
  bullets labelled in grains, and European makers dual-print `g / gr` rather than replacing one
  with the other. Eleven optional per-dimension fields now sit alongside the scalar:

  `distance_unit` (yards/meters), `velocity_unit` (fps/mps), `mass_unit` (grains/grams),
  `diameter_unit` (inches/mm), `sight_height_unit` and `drop_unit` (inches/cm/mm),
  `wind_speed_unit` (mph/mps/kph/knots), `temperature_unit` (fahrenheit/celsius),
  `pressure_unit` (inhg/hpa), `energy_unit` (ftlb/joules) and `altitude_unit` (feet/meters).

  `units` stays, and stays the default for almost everything: an explicit per-dimension field
  wins, an absent one falls back to what the preset implies.

  **Additive on the JSON wire; source-breaking for Rust callers that build the struct
  literally.** Every field is optional, so a JSON request that states none of them produces the
  byte-identical response it always did — the six documents the old imperial and metric shapes
  emit are pinned as goldens captured from the previous build
  (`tests/card_units_per_dimension.rs`), and spelling out every dimension a preset implies
  produces that same document, which is what makes the preset a bulk action rather than a
  second code path. But `CardRequestV1` is a public struct with public fields, so a downstream
  Rust crate that constructs it with a struct literal — rather than deserializing a document,
  which is the intended path and what the bridge and the bindings do — fails to compile against
  this release with `error[E0063]: missing fields`. The remedy is one line per field
  (`altitude_unit: None`, and so on). This is a 0.x minor bump, which Cargo already treats as
  incompatible, so the break is permitted; it is called out here because "additive" is true of
  the wire and not of the Rust API. `#[non_exhaustive]` was considered and rejected: it would
  break the same callers in the same release and, with no `Default` and no builder on the type,
  would leave downstream Rust no way to construct a request at all.

  Four values are reachable for the first time, none of them by any preset: `cm` for the linear
  drop column (a metric card prints 250 cm, not 2500 mm), `kph` and `knots` for wind, and
  `feet` for altitude.

  `altitude_unit` is the one dimension whose fallback is NOT the preset's: `altitude` has been
  metres in both systems since this module was written (it reaches `AtmosphericConditions`
  unconverted, and the PDF header divides by 0.3048 regardless of `units`), so letting the
  imperial preset start filling it with feet would silently turn every stored `altitude: 1000`
  into a card shot at 304.8 m. It defaults to metres on an imperial card too, and a caller that
  wants feet says so.

  Two vocabularies are deliberately narrow. `diameter_unit` takes inches and mm only — a
  calibre is never quoted in centimetres, and a wire vocabulary on a `deny_unknown_fields` paid
  contract is far cheaper to widen later than to narrow. `mass_unit` takes `grains`/`grain` and
  `grams`/`gram` but NOT the one-character tokens `g` and `gr`: a 175-grain load sent as `"g"`
  returns bit-identical dials, drift, velocity and time and moves only the energy column, and
  no plausibility guard can catch it either, because bullets run ~5–800 grains and ~0.3–52
  grams and those ranges overlap. The spelled-out name is the defence.

  `sight_height_unit` is a dimension the original design table did not have. It is here on
  purpose: without it the sight height would have to ride on `drop_unit`, and asking for a drop
  column in centimetres would silently reread a 1.5-inch sight height as 1.5 cm.

  Nothing was added for the dimensions that did not need it. Scope adjustment was already
  per-dimension and was the precedent — `adjustment_unit` and `windage_unit` are separate
  fields with separate click graduations, and SMOA (spelled `smoa` or `iphy`) is already one of
  their values. Clicks are still a graduation rather than a unit, and are still refused without
  one. The linear-at-distance spellings are NOT units and are rejected: `inches@100yd` IS SMOA,
  the same 1/3600 rad and the same printed number, and `cm/100m` is 0.1 mrad, i.e. MIL with a
  factor-of-ten display. Twist rate is a dimension of the design but not of this request.

  The response gains no field: `CardUnitsBlockV1` has always carried seven independent label
  fields. Two of them could not be echoed back, though — `elevation_adjustment` and
  `windage_adjustment` print `MIL`/`MOA`/`SMOA`/`IPHY`/`CLICKS` while `AdjustmentUnit`
  deserialized lowercase only — so those uppercase spellings are now accepted as aliases,
  wherever that enum is deserialized (the card request and truing's `unit`). What it SERIALIZES
  is unchanged. Echoing a card's own units block back into the next request now holds for all
  seven fields rather than five.

  **What the units block still does not say**: it names the unit of the seven OUTPUT columns
  and of nothing else, so the six input-only dimensions (`mass`, `diameter`, `sight_height`,
  `temperature`, `pressure`, `altitude`) cannot be read back off a card. `altitude` is the
  sharp case, since its fallback is metres whatever the preset says: an imperial
  `card.range_table` with `altitude: 5000` and no `altitude_unit` is solved at 5000 metres —
  roughly 1.9 MIL of elevation at 1000 yd away from the same card in feet, on a .308 175 gr —
  and no field of the response distinguishes the two. The behaviour predates this change; being
  able to name the dimension is what is new. No notice channel was added, because any notice
  changes the response bytes of every card, including the stored documents the reprint path
  compares label-for-label; that belongs to a response-schema change rather than to this one.

  No number moved. The same request produces the same physics; only its denomination is now
  separable.
- **A solve-json v1 request that leaves `rifle.twist_rate_m_per_turn` out now says which results
  were computed from the assumed barrel (MBA-1484).** The field is optional, which reads like
  "leave the twist out of it". It is not: `resolve_rifle` substitutes
  `DEFAULT_TWIST_RATE_M_PER_TURN` — 0.3048 m, exactly 1:12 inches — and the solve runs against
  that barrel. Two new warning codes, alongside the `default_applied` assumption that was
  previously the only trace of it:

  - `spin_effect_assumed_twist_rate`, at the enabled flag's path, when `effects.magnus` or
    `effects.enhanced_spin_drift` is on without the field.
  - `stability_factor_assumed_twist_rate`, at `$.rifle.twist_rate_m_per_turn`, on **any** solve
    that omits the field and still reports `summary.stability_factor`. Sg is not opt-in — it is
    a direct function of the twist and is computed on every solve — so this fires on most
    twist-omitting requests, including ones written before the warning existed. It is a new
    entry in `warnings` for those requests; the numbers they get back are unchanged.

  The assumption notice says a default was applied without saying that anything now depends on
  it, and nothing downstream can tell an assumed barrel from a stated one. Measured on a .308
  175 gr at 800 m, `summary.spin_drift_m` is 0.18323686847128232 m with the twist omitted and
  bit-identically 0.18323686847128232 m with 1:12 stated, against 0.31634793704212505 m with a
  stated 1:8 — 73% more drift from the barrel alone, with no numeric residue of the omission for
  a caller to notice. Magnus is smaller in absolute terms on a flat-fire shot (0.19 mm of drop at
  800 m for the assumed 1:12) and no less twist-bound: at a stated 1:6 the same contribution is
  0.75 mm, four times as large. The early return in `TrajectorySolver::apply_spin_drift` for a
  non-positive twist is real but unreachable from this path, because the default is applied long
  before the solver sees the field.

  Sg is the largest of these effects and was the one with no warning at all. With no effect
  enabled, `summary.stability_factor` is 1.6650154161603787 with the twist omitted,
  bit-identically 1.6650154161603787 with 1:12 stated, and 3.7462846863608514 with 1:8 stated —
  2.25x, across the line a shooter reads Sg to decide — while `drop_m` and `windage_m` stay
  bit-identical. Warning on Magnus, whose whole contribution is 0.19 mm of drop at 800 m, while
  staying silent about that is not a line that can be defended, so the breadth of the new code
  was accepted rather than used as a reason to suppress it.

  `effects.aerodynamic_jump` keeps its own `aerodynamic_jump_assumed_geometry` code, which also
  covers `projectile.length_m`. **The three codes are keyed to the consumer, not to the missing
  field, and are not mutually exclusive:** a request enabling both `aerodynamic_jump` and
  `magnus` without a stated twist now returns all three warnings, each naming the same single
  omitted field at its own path. Callers must match on the code they care about rather than
  assume at most one is present.

  Nothing else moves: the default is unchanged, the request is still solved rather than
  rejected, the 1:12 value is still materialized in `resolved_request`, and no trajectory or
  summary number changes — the warnings are the whole fix.

## [0.39.0] - 2026-09-14

### Breaking
- **A solve-json v1 zero with no `shot.target_height_m` now zeroes to the line of sight
  (MBA-1537).** `target_height_m` is a world-vertical height above the local ground datum and
  defaulted to a flat `0` even when the elevation search ran, so the search aimed at the GROUND:
  a caller who supplied `zero_distance_m` and nothing else got a solve sitting a full
  line-of-sight height LOW at the stated zero, which never crossed the line of sight at all. The
  sharpest form of it was that `rifle.sight_height_m` had no effect on the solved elevation
  whatever — 0.00072326660 rad at a 100 yd zero whether the scope sat 0 in or 2.6 in over the
  bore. Omitting the field while the search runs now defaults it to
  `rifle.muzzle_height_m + rifle.sight_height_m`, and the response carries a `default_applied`
  assumption at `$.shot.target_height_m` naming the height it used.

  This is the height the engine's other zero surfaces already used.
  `calculate_zero_angle_with_conditions` solves `ZeroTargetFrame::SightLine` against whatever
  target height its caller hands it; the CLI hands it `bore_height + sight_height`
  (src/main.rs:8263), which is the sum this default now adopts, and the C ABI's
  `ballistics_calculate_zero_angle` passes the sight height (src/ffi.rs:768) from a struct that
  carries no muzzle height. A caller moving between the CLI, the C FFI and the JSON bridge was
  silently changing rifles. They now agree at a level rifle on the ground datum:
  `tests/zero_sight_line_default.rs` drives solve-json, `calculate_zero_angle_with_resolved_conditions`
  and (behind the `ffi` feature) `ballistics_calculate_zero_angle` with the same level rifle at
  the same sea-level station reading, and asserts their angles are equal bit for bit.

  **Who is affected: solves that supply `zero_distance_m` and omit `target_height_m`.** Anyone
  supplying `target_height_m` is unaffected, an explicit `0.0` included — that is still how a
  caller asks for a zero against the ground datum, and it still produces exactly the old
  numbers. Anyone supplying `muzzle_angle_rad` is unaffected: no elevation search runs, so the
  default does not apply and the response is unchanged down to the assumption text, with or
  without a `zero_distance_m` beside it.

  **Magnitude.** The change in solved elevation is
  `+(muzzle_height_m + sight_height_m) / zero_distance_m` radians. `sight_height_m` cannot be
  negative and `muzzle_height_m` defaults to `0`, so for any rifle whose line of sight sits
  above the ground datum the old behaviour shot LOW and this raises the solution. Note
  `sight_height_m` itself defaults to 0.05 m (`DEFAULT_SIGHT_HEIGHT_M`), so the most minimal
  affected request — `zero_distance_m` and no heights at all — shifts by 5.462646e-04 rad,
  MORE than the 1.5 in case quoted below (4.150391e-04). A caller who
  states a muzzle BELOW the datum gets the same expression with its sign, and one who states a
  `muzzle_height_m` that exactly cancels the sight height sees no change at all. Measured on a
  .308 175 gr G7 at 807.72 m/s, RK45, in calm sea-level ICAO air, with `muzzle_height_m` at its
  `0` default: 5.73 MOA at a 25 yd zero and 0.72 MOA at 200 yd for a 1.5 in sight height;
  9.92 MOA at 25 yd and 0.83 MOA at 300 yd for 2.6 in.

  **What moves, measured — and it depends on how the solve TERMINATES.**

  On a solve that runs to `max_range_m`, the elevation change is essentially the whole of it.
  Same rifle at 1000 m in a 10 mph full crosswind, `target_height_m: 0.0` against omitted: drop
  moves 0.415 m, while windage moves 0.087 mm, terminal speed 3.5e-4 m/s, terminal energy
  1.3e-3 J and time of flight 19.0 us — the rest is what a 19 us shorter flight does to columns
  that depend on it. `summary.maximum_height_m` is the exception even here: it is an elevation
  quantity and it moves the most of anything in the response, 0.016924 -> 0.041486 m on that
  fixture.

  On a solve that terminates on `ground_threshold_m`, EVERY terminal column moves, because a
  higher launch angle flies farther before it falls to the threshold and every terminal quantity
  is then evaluated somewhere else. At the default `-100` m threshold with `max_range_m` 3000:
  `actual_range_m` +4.787 m, time of flight +20.70 ms, terminal speed -0.357 m/s, terminal
  energy -0.944 J, terminal windage -66.02 mm. Over flat ground (`-1.5` m): `actual_range_m`
  +20.686 m (+4.77%), time of flight +37.27 ms (+5.78%), terminal speed -10.608 m/s (-1.89%),
  terminal energy -66.763 J (-3.75%), spin drift +10.83%, terminal windage -52.13 mm. The
  divergence is monotone in the threshold and present at every value swept from -0.5 to -100 m.
  That is the ordinary shape of a max-range or danger-space query, not an exotic one, and
  `actual_range_m` moving at all is the thing to re-baseline first.

  A case that used to be an outright failure now solves. `rifle.muzzle_height_m` used to move
  the solved elevation, which it physically should not -- heights above the ground cancel once
  the target tracks the line of sight -- and once the muzzle cleared the bullet's own drop over
  the zero distance (measured: 0.07 m still converges and 0.08 m does not, for the rifle here,
  whose drop over 91.44 m is 0.0661 m) the search stopped converging at
  all and returned "Zero angle did not converge", because the ground datum it was aiming at then
  sat below the muzzle. Such a request now solves, to the line of sight at the muzzle's own
  height, and the solved elevation is invariant to muzzle height as it is on the native zero.

  What this does NOT fix: an inclined zero. The default is a LEVEL line of sight in a
  world-vertical field, so a request pairing `zero_distance_m` with a nonzero
  `shooting_angle_rad` and omitting `target_height_m` still does not zero to its own sight line
  — uphill it fails to converge and downhill it converges on the world height the default names.
  The LIMITATION is unchanged; the NUMBERS are not. Downhill with `target_height_m` omitted the
  solved angle shifts by +1.24 to +1.43 MOA across -30 to -0.5 degrees (at -10 deg,
  0.175267029 -> 0.175677490 rad, moving drop at 300 m by -0.1268 m), so inclined callers are
  inside the affected population above and must re-baseline like everyone else.
  `docs/SOLVE_JSON_V1.md` states the limitation and gives the projection to supply instead.

  Found by Alfredo Mendiola Loyola building an Android POC against the JSON bridge, who
  diagnosed it correctly and worked around it by always sending
  `target_height_m = sight_height_m`. That workaround stays correct: an explicitly supplied
  height still wins.

### Added
- **`reticle import` now says what it could not represent (MBA-1441).** The Ventum importer
  treats `circle` as decoration, and in that format an ARC is a `circle` carrying `start`/`end`
  angles — so a horseshoe, a real and often hold-bearing reticle feature, imported as nothing
  at all and nothing told the caller. A mostly-decorative reticle came back sparse and looked
  correct.

  New `reticle_import::import_ventum_reticle_with_report` returns a `VentumImportReport`
  alongside the description: a per-type tally of every element that produced no hold point
  (`arc`, `circle`, `line`, `rect`, `grid`, unknown types, and text that bound to no mark), and
  each dropped arc resolved into the three points a shooter could index on — its two tips and
  its apex — in the engine's own `right_mil`/`down_mil`. `reticle import` prints that on
  stderr; its stdout stays the shared formatter's output verbatim, so piping `-o json` is
  unaffected.

  Arcs still contribute no marks, deliberately. The format cannot declare whether a horseshoe's
  apex is an aiming point, and a ranging horseshoe is spelled identically to a decorative ring
  segment; inventing three marks per arc would fabricate holds and would silently change what
  `hold_point_in_reticle` answers for every Ventum reticle imported since 0.32.0. The report
  hands a caller who knows their own reticle the exact coordinates instead. An imported
  description is byte-identical to earlier engines.

  Reading an arc's geometry meant giving `circle` typed fields, where before serde ignored
  every one of them, and a typed field REJECTS a present value of the wrong type — which fails
  the whole document, not the one element. A Ventum tool is free to write `"r": "2mil"` or
  `"r": {"v": 2, "unit": "mil"}`, and a reticle whose dots are perfectly good must not be
  refused over a decoration's units. So a `circle`'s keys are read by hand rather than typed,
  and none of the geometry keys one carries — `x`/`cx`, `y`/`cy`, `r`, `start`, `end`,
  `repeat` — refuses a document over how it is written: not for its value's type, not for
  using both of the schema's spellings of a center (`x` beside `cx`, which a derived reader
  calls a duplicate field), and not for being written twice. (The `type` tag is not one of
  them: an element naming its own type twice is refused by serde's tag reader before any
  variant exists.) A value this importer cannot read does not resolve, exactly as an absent
  one does not — but the two are not folded together: the element is still counted, and where
  the difference costs the report something it is declared rather than dropped.

  Among the drawing elements, strict covers what a hold is built from — a `dot`'s or
  `tick`'s `x`/`y`, a `text`'s `x`/`y` and its string, and the `repeat` that stamps copies
  of any of those — and the `type` tag before any of it, since leniency is per-variant and
  an element that does not say what it is has no variant yet. There is no sane fallback for
  a mark whose position cannot be read, and a mark's `repeat` degrading to one copy would
  drop hold points in silence. (The reticle-level fields — `name`, `plane`, `unit`,
  `ref_magnification`, and `spec` itself — stay strict too, exactly as in 0.32.0.) A `circle`'s `repeat` stamps nothing holdable, so it degrades instead of refusing the
  document — and the report declares the cost in a new `circle_repeats_unreadable`, since that
  element's tally is then low by an unknown amount. That boundary is not left to this
  paragraph: `strictness_is_exactly_what_a_hold_is_built_from` states it as code and drives
  every element type the model can produce against every key the importer reads ON AN
  ELEMENT, and pins the `type` tag separately, since a key sweep must choose a variant before
  it can write a key. One of those element keys that starts refusing a document, or stops,
  fails a test.

  Leniency never becomes silence: an arc resolves only from a center, a radius that is a
  positive length, and a sweep, and anything that leaves one of those unavailable — an omitted
  key, a value in a type this importer cannot read, a radius of `0` or less — keeps the element's
  `arc` tag and lands it in `arcs_unresolved` rather than reporting points from a fallback
  nobody wrote. (Earlier in this cycle an unreadable angle quietly retagged the arc as a plain
  ring and reported nothing, while an unreadable radius was reported; they are the same loss and
  are now reported the same way.) `null` is absence, not an unreadable value, so a `circle` with
  `"start": null` beside an unreadable `end` is a ring: it supplied one angle, and one angle is
  no sweep however it is spelled.

  A `circle` can still cost a document, in one way this branch found and pins with a test.
  `circle` instances now go through repeat expansion, and expansion enforces
  `MAX_RETICLE_MARKS` over everything it materializes, so a `circle` consumes mark budget that
  0.32.0 never charged it (it was skipped before expansion began): a document already at the
  cap — or one whose `circle` carries a `repeat.n` in the thousands — is refused with
  `TooManyMarks` where 0.32.0 imported it. That is a cap decision rather than a parsing one, and
  it is still owed a fix. Refusals that land before the element model is consulted at all — the
  JSON *parser* on a numeric literal outside `f64`'s range such as `"r": 1e400` or on JSON
  nested past the recursion limit, serde's tag reader on an element that writes `type` twice —
  are not about the `circle` and are not new: they fall on `line` and `rect` identically, and
  0.32.0 refused them too.

  `repeat`'s `mirror` also stops undercounting centered arcs. It has always skipped a twin that
  would land on top of its original, and for a mark that test is just "is it on the mirror
  line". An arc is also a set of angles, and reflection reworks those, so a centered asymmetric
  arc's twin is a different shape: `start: 290, end: 70` mirrored across `x` has its apex on the
  other side of the same center. That twin is now counted and resolved. A twin is still skipped
  when the reflection can be shown to map the shape onto itself — a `start: 200, end: 340`
  horseshoe centered on the vertical axis, or a ring about a center this importer could read.
  Where it cannot be shown, because the angles or the center were written in a form this
  importer cannot read, nothing is proved and the twin is kept: the document drew two shapes and
  is credited with two. Marks are unaffected: a `dot`, `tick` or `text` on the mirror line is
  still emitted once.

  A twin's angles are reported as degrees clockwise from 3 o'clock, like every other arc's
  (MBA-1536). The reflection itself runs negative — `start: 290, end: 70` across `x` gives
  `(110, -110)`, which `reticle import` printed as `arc 110--110 deg`, a double dash where the
  reader expects a range — so angles this importer COMPUTED are reduced into `[0, 360)` before
  they are reported, and that twin now reads `110-250`. The arc is unchanged: reduction is the
  identity on its sweep, tips and apex, which are sines, cosines and a difference taken modulo
  a revolution, and on the mirror dedupe above, which is a congruence on `start + end`. The
  four-way table of `200/340` and `290/70` across both axes is a test, and it answers the same
  with the reduction and without it. An arc the document drew is still reported with the
  document's own numbers; a Ventum tool may write a bearing outside `[0, 360)` and this is not
  the place that rewrites it.

- **A summary form for the browser terminal's CSV (MBA-1433).** Native's trajectory CSV is two
  documents and selects between them with `--full`: absent, a `metric,value,unit` summary;
  present, the per-point table. The WASM terminal's `--full` sets sampling density instead, so
  it only ever emitted the point table — and every field that lives solely in the summary was
  structurally unreachable from a browser build. That is how `zero_angle_degrees` came to be
  reported missing from the browser: the JSON half was fixed in 0.30.0, the CSV half had
  nowhere to go.

  The summary now has its own spelling, `trajectory -o csv --csv-summary`, rather than
  repointing `--full` at the document shape: a terminal CSV without the new flag is
  byte-identical to earlier builds, which is what existing terminal-CSV parsers depend on. The
  rows are native's — same names, order, precision and unit conversions — with two documented
  exceptions: the terminal emits no `stability_coefficient` and no `spin_drift` row, because it
  derives neither quantity on any of its output formats. `--csv-summary` is rejected with
  `-o table` and `-o json` rather than accepted and ignored.

  Scope, so it is not read as more than it is: this is native's TRAJECTORY CSV summary. The
  ticket also named `max_ordinate` and `primary_crossing`, and those are rows of native's ZERO
  CSV — the terminal's `zero` command has no `-o` at all (it rejects the flag as unknown and
  prints one form, its banner), so both stay unreachable from a browser build and this flag
  does not change that. `zero_angle_degrees`, the field actually reported missing, is a
  trajectory-summary row and is now reachable.

- **`docs/ANDROID_JNI_BRIDGE.md` (MBA-1543).** The bridge's C ABI has a length-explicit entry
  point, `ballistics_bridge_call_n`, and on Android it is the one to use — but that was
  recorded only in a sentence of `include/ballistics_bridge.h` describing it as being for
  "buffers that are not NUL-terminated", which is not the reason an Android integrator needs.

  JNI's string conversions produce MODIFIED UTF-8: `GetStringUTFChars` and `GetStringUTFRegion`
  alike, since the difference between them is buffer ownership, not encoding. The engine
  decodes requests as strict UTF-8 and refuses anything else, so an integrator on the obvious
  `jstring` path ships a defect that hides completely until a user types a character above
  U+FFFF — the two encodings agree over the whole BMP, so accented text and CJK go through
  untouched and an emoji in a profile name does not. `NewStringUTF` is the same trap on the way
  back. The new page states that, shows the Kotlin `toByteArray(Charsets.UTF_8)` /
  `jbyteArray` shape end to end in Kotlin and C, and covers loading and CMake-linking the
  library. `include/ballistics_bridge.h` and `src/bridge/ffi.rs` point at it.

  Two tests now pin what the page argues from, so it cannot quietly go stale:
  `a_request_in_jni_modified_utf8_is_refused` drives a modified-UTF-8 request and a standard
  one through `ballistics_bridge_call_n` and separates them by error code, and
  `modified_utf8_and_utf8_agree_below_the_supplementary_planes` pins the scope of the
  divergence rather than leaving "non-ASCII" to be read as the trigger.

  One correction fell out of writing it: the header said every failure envelope carries
  `engine_version`, and the envelope for a request refused before it reaches the bridge — bytes
  that are not UTF-8, or a NULL pointer — carries `ok`, `api_version` and `error` only. The
  header now says to branch on `ok` and `error.code` rather than on which fields are present.

### Fixed
- **The solve-json reference no longer claims the zero search honours every effect (MBA-1542).**
  `docs/SOLVE_JSON_V1.md` said the search uses the request's resolved projectile, atmosphere,
  wind and effects. Wind and Coriolis it does honour — both measurably move the solved elevation
  at a 1000 m zero, now pinned. `effects.aerodynamic_jump` it does not: `zero_trial_height_at`
  forces `enable_aerodynamic_jump = false` in every trial (MBA-959), deliberately, because a
  rifle is zeroed in calm air and letting a crosswind-driven jump term into the zero would bake
  the wind of the zeroing session into the stored elevation and into every solve made from it.

  The doc now states the carve-out and the reason where the effects claim is made, including
  what it looks like from outside: because the search never sees the jump, the solved elevation
  does not move when it is enabled, so a jump-enabled trajectory sits off its own stated zero AT
  the zero distance by the jump. Measured at 0.46 MOA of that residual on a .308 at a 100 yd
  zero in a 10 mph crosswind, against 0.0001 MOA with the jump off; the offset is reported as
  `summary.aerodynamic_jump_moa`. No behaviour changed — the carve-out was already what the code
  did and is now what the document says. Reported by Alfredo Mendiola Loyola, who documented the
  carve-out correctly from our source while our own schema doc said the opposite.

- **The Android `.so` now carries a `DT_SONAME` (MBA-1541).** `scripts/build-mobile-android.sh`
  produced `libballistics_engine.so` with no soname at all, on both shipped ABIs. Without one,
  a consumer linking the library records whatever path it linked against, so the ordinary CMake
  pattern — `add_library(ballistics_engine SHARED IMPORTED)` with an absolute
  `IMPORTED_LOCATION` — bakes that absolute HOST path into the consumer's own `DT_NEEDED`, and
  the app then fails to `dlopen` it on device. An external integrator hit exactly this and
  worked around it with plain `-L`/`-l`. The build now passes
  `-C link-arg=-Wl,-soname,libballistics_engine.so`, and a check after the build reads the
  dynamic section of what it produced and fails if the soname is missing.

  The soname is set on `cargo rustc`'s trailing arguments rather than in `RUSTFLAGS` beside the
  existing `-Wl,-z,max-page-size=16384`. `RUSTFLAGS` reaches every crate in the graph, and a
  dependency here (printpdf) also declares a `cdylib` that cargo-ndk copies into the same
  `jniLibs` directory — putting the soname there stamps `libballistics_engine.so` onto that
  file too, leaving two different libraries in one directory answering to one name. The
  post-build check fails on that as well. `max-page-size` stays in `RUSTFLAGS`, since Play's
  16 KB requirement is about every `.so` in the APK.

  Nothing about the library's contents, exported symbols or ABI changes. The iOS script is
  unaffected: it packages a static `libballistics_engine.a` into the xcframework, and a static
  archive carries no soname or install name to get wrong.


## [0.38.0] - 2026-09-13

### Breaking
- **`ResolvedEffectsV1` and `SolveSummaryV1` each gained a public field** —
  `aerodynamic_jump: Option<bool>` and `aerodynamic_jump_moa: Option<f64>`. Rust code that
  constructs either struct with a literal no longer compiles until it supplies them; pass
  `None` for the previous behaviour in both cases. This is a source break for direct API
  consumers only. It is NOT a wire break: both fields are `skip_serializing_if` and absent
  unless the effect was requested, so JSON responses to every pre-existing request are
  byte-identical, and a consumer parsing the wire sees no change at all.

### Added
- **`effects.aerodynamic_jump` on the solve-json v1 wire (MBA-959).** The engine has applied
  Litz's crosswind aerodynamic jump since MBA-959 and the native CLI reaches it with
  `--enable-aerodynamic-jump`, but the JSON bridge hard-coded `enable_aerodynamic_jump: false`
  and `EffectsV1` is `deny_unknown_fields` — so an app built on the bridge could not ask for it
  at all: the field was a parse error, not a no-op. Reported by Alfredo Mendiola Loyola against
  an Android app, with the change request that this implements.

  Additive and opt-in. Omitting the field, or sending `false`, leaves responses byte-identical
  to earlier engines; an explicit `false` is echoed in `resolved_request.effects` while an
  omitted field is not, so a round-tripped request says what the original said. Measured on a
  .308 175 gr at 800 m in a 10 mph full-value crosswind, enabling it raises the impact by
  10.79 cm (0.1348 mil / 0.4634 MOA) and moves windage by less than 0.002 cm — the jump is
  vertical, and exactly zero in a headwind.

- **`summary.aerodynamic_jump_moa`.** The jump applied at the muzzle, in MOA, positive up.
  Present only when the effect ran. A launch-angle offset is folded into every drop rather than
  appearing as its own column, so without this a caller cannot tell a jump that applied from
  one that silently came out at zero.

- **`aerodynamic_jump_assumed_geometry` warning.** The jump scales with gyroscopic stability and
  bullet length, so it reads `rifle.twist_rate_m_per_turn` and `projectile.length_m`. Omitting
  either does not disable the correction and does not zero it — the solve proceeds against the
  assumed 1:12 barrel and returns a confident number for a rifle the request never described
  (10.79 cm becomes 9.08 cm on the load above, a 16% error, invisible in the response). The
  warning is raised at `$.effects.aerodynamic_jump` whenever the flag is on and either field
  was defaulted.

- **`effects.aerodynamic_jump` in the MCP `solve` tool schema.** That schema is hand-written with
  `additionalProperties: false`, so an omission there is a rejection rather than a passthrough —
  which is how `wind_shear_model` reached the JSON wire in 0.36.0 and never reached MCP callers.
  Both vocabularies now come from `solve_json::SOLVE_JSON_EFFECT_NAMES_V1`, and a test pins them
  together so the next additive effect cannot diverge.

## [0.37.0] - 2026-09-10

### Breaking
- **`DopeCardConfig` gained a required public field, `truncation_note: String`.** External
  code that constructs that struct literally no longer compiles until it supplies the field;
  pass an empty string for the previous behaviour, which prints no notice and lays the page
  out exactly as before. Callers that build the config through the engine's own card
  services are unaffected. Every other addition in this release is additive: `PdfCardV1`,
  `StoredCardResponseV1` and the adaptive-card JSON gain optional fields, so a consumer
  written against the earlier documents decodes an unchanged one.

### Added
- **The uncertainty truing report carries a pre-fit baseline, so before/after residuals
  can be drawn.** `UncertaintyTruingReportV1` had exactly one residual column, evaluated
  at the fitted MAP: enough to show what the trued load predicts, not enough to show what
  truing changed. It now also carries `baseline` — the entered muzzle velocity and BC,
  their data chi-square, and the same per-observation row (range, reading, sigma,
  predicted drop, residual, standardized residual) evaluated there, in request order. A
  client cannot assemble that column itself without reproducing this module's forward
  model exactly — same zero solve, same interpolation, same opt-in effects — and a
  baseline built any other way is not comparable with the fitted column sitting beside it.

  The cost is one extra trajectory for the whole report: a single `predict_many_in_unit`
  across every observation range, deliberately not the Jacobian path that spends five
  solves computing derivatives nothing here reads, against the up-to-100 iterations the
  fit already runs. The field is additive and optional, so the schema stays at version 1
  and a consumer written against the original document decodes an unchanged report; a
  forward-model failure at the entered parameters drops the column rather than failing an
  otherwise good fit, which today is unreachable because the optimizer starts at those
  same parameters and has already errored.

  The native CLI's `truing-uncertainty-v1` JSON is deliberately not given this column.
  `true-velocity`'s pre-fit muzzle velocity is the fitter's seed — `--mv-prior`'s mean, or
  3000 fps when no prior is declared — not a load the shooter entered, so a "before"
  column there would describe the optimizer rather than the rifle. `true.fit` and library
  callers supply the muzzle velocity themselves, which is what makes the comparison mean
  something.

### Fixed
- **A card row now reports the range it is labelled with, whatever `--start`, `--end` and
  `--step` were.** All four card surfaces (`come-ups`, `range-table`, `wind-card`,
  `compare`) and their bridge equivalents (`card.come_ups`, `card.range_table`,
  `card.wind`) sampled the trajectory on a grid whose spacing WAS the requested `--step`,
  anchored at zero, then filled each row from the sample NEAREST it, accepting anything
  within one and a half whole steps. Any card whose `--start` was not a multiple of its
  `--step` therefore had every row sitting between two samples: `--start 300 --step 200`
  printed the 200-yard numbers against the 300-yard line, and `--step 400` printed the
  400-yard ones — 2334 fps and 1999 fps where the correct answer is 2162 fps, from
  ordinary flags, with nothing on screen indicating a substitution. Extending `--end`
  moved the grid and rewrote rows that had not moved, and a range past the end of a load's
  flight was answered with the last sample, so a card's final rows could be byte-identical
  100 or 200 yards apart.

  Sampling now runs on the engine's own `hold_curve::CARD_SAMPLE_INTERVAL_M` grid (~1
  yard, the same grid `HoldCurve` reads reticle holds off), independent of the rows asked
  for, and `hold_curve::sample_at_range` interpolates between the two samples bracketing
  the requested range — so the row is read AT the range, not near it, and the angular
  conversion divides by the distance the row is labelled with. There is no tolerance left
  to mistune: a range the solved flight does not span is never substituted and never
  fabricated, replacing the borrowed row on `come-ups`/`range-table`/`compare` and the
  `0.0` drift cell on `wind-card`. Cards whose `--start` was already a multiple of
  `--step` are byte-identical to before. Refining the grid costs one extra interpolation
  pass over the solver's existing knots, not another integration: about +0.17 ms on a
  100–1000 yd range table (1.15 ms to 1.32 ms measured in-process).

- **A card whose load does not fly as far as `--end` is truncated with a warning, not
  refused.** Declining to fabricate the unreachable row is right; declining to print the
  reachable ones with it was not. `range-table` defaults `--end` to 1200 yd, which a `.22
  LR`, a `9 mm` and a `.45 ACP` all fall short of, so on those loads a no-flags invocation
  exited 1 with no output at all where nineteen genuine rows were available. All four card
  surfaces now stop at the last row the flight reaches, print it, and say so — on stderr
  for a CLI reader (`card truncated at 800 yd: 2000 yd was requested, but this load's
  solved flight reaches only 872 yd; …`) and as an additive `truncated` block
  (`requested_end`, `last_row`, `reach`, `message`; plus `load` on `compare`) on the JSON
  surfaces and as `CardResponseV1::truncation` on the bridge, because a truncation a caller
  cannot detect is its own silent failure. The surviving rows are byte-identical to the same
  card asked for that end exactly. A card that reaches NO requested row is still an error —
  there is nothing to print.

- **A card with a fractional `--end` below about 7.2 yd no longer fails.** The trajectory
  behind a card was sampled out to `--end × 1.1`, which leaves less than one ~1-yard grid
  cell of headroom past the last row once `--end` drops below ten yards: the last grid point
  landed short of the last requested row, and the row was unreachable through no fault of
  the load. 36 of the 150 fractional ends between 0.1 and 15.0 yd behaved that way, while
  every integer end (an exact multiple of the grid) worked, which is what made it easy to
  miss. `hold_curve::card_sample_max_range_m` now floors the span at one whole grid cell
  past the last row.

- **The reach a card quotes is the load's, not the request's.** The "…reaches only N yd"
  figure was the last SAMPLE distance, and the sampled span is derived from `--end`, so the
  same load's reach moved when only `--end` had — a `.308` at 2600 fps was told it "reaches
  only 7 yd" off a `--end 7.1` card. `hold_curve::run_sampled_flight` now carries the solved
  flight's own terminal distance out with its samples, and that is what every card reports.

- **A truncated card now says so on the paper.** The truncation notice above reached a CLI
  reader on stderr, a JSON caller in the `truncated` block and an app through
  `CardResponseV1::truncation`. The PDF got none of the three: a `.22 LR` asked for a
  100–1200 yd printable card came back `ok` with sixteen rows, one page, and nothing anywhere
  on the document explaining why it stopped at 850 yd — on the one card most likely to be
  carried to a range with no screen beside it. (Before the truncation work above, that same
  request printed a FABRICATED duplicate row rather than stopping short. The PDF has never
  described a card that outruns its load; it has only changed which way it got it wrong.)

  `PdfCardV1` now carries the same `truncation` block the on-screen card does, on both of its
  paths — a fresh solve takes it from the very `card.range_table` rows it printed, a reprint
  takes the one the stored card was saved with — and the bridge's `card.pdf` response reports
  it under the same name. The document states it in its own footer, beside the engine/table
  provenance and on every page, in the wording every card surface shares: `TRUNCATED at 850
  yd: 1200 yd requested, this load reaches only 872 yd`. `StoredCardResponseV1` grew a
  matching `truncation` field; without one a saved truncated card lost its notice on the way
  back in (unknown fields are ignored there by design, so that a card saved by a newer engine
  still prints on an older one) and reprinted silently short. An untruncated card carries no
  block and prints no line, so both its response and its document are byte-identical to
  before, and the footer line is not reserved in the pagination it would otherwise move.

- **`adaptive-card` truncates like the other four card surfaces instead of refusing the whole
  card.** It was not touched by the row-sampling fix above and did not need to be — it reads
  its rows through `HoldCurve`, which already interpolates, so its rows were never taken from
  the wrong range — but it kept all three of the behaviours the other four shed. A `.22 LR
  --end 1200` exited 1 with no rows at all, where `come-ups` on the same load now prints
  eighteen and a notice. Its own `--end × 1.02` sampling headroom left less than one grid
  cell for every `--end` under about 50 yd, a wider version of the fractional-end hole above.
  And the reach in its message was the last grid SAMPLE rather than the flight's own terminal
  distance, so the figure moved with the request.

  It now samples through `hold_curve::card_sample_max_range_m`, ends the card at the furthest
  range its solved flight supplies, and states the truncation the same three ways every other
  surface does: the stderr warning, an additive `truncated` block on `-o json` (the identical
  four fields, so one reader handles all five surfaces), and the footer line on `-o pdf`.
  `HoldCurve` now carries the solved flight's own reach alongside its samples
  (`HoldCurve::reach_m`), so the figure it quotes is a property of the load. An `--anchor`
  past the truncated end is dropped with the rows past it; an anchor outside the domain of a
  card that was NOT truncated is still an error, because there the flight can reach it and
  the request is simply self-contradictory. A card whose flight reaches none of its rows is
  still refused, in the same wording the other four use. The library entry point
  `adaptive_card()` is unchanged and still returns `DomainOutsideCurve` for a domain running
  past the curve it was handed: a caller that hands it an unreachable domain has asked for
  rows there is no ground truth for.

  With this, all five card surfaces sample through one helper and truncate through one
  record. The invariance and truncation tests are asserted against the whole table of five
  rather than against one surface each, so a surface that quietly grows its own sampling
  headroom, its own reach figure or its own refusal fails them.

### Changed
- **A failed online `true-velocity` now names `ballistics login`, not only `--offline`.**
  That endpoint is moving behind authentication, and the hard-failure path's only advice
  was to go offline — which reads as "the service is down" when the actual cause is an
  absent or expired token, and talks a user into abandoning the online path permanently
  over a fixable problem. Both pointers are now printed, the login one hedged ("if the
  service rejected your credentials") because it is unconditional.

  Unconditional rather than shown only on a 401/402 via `ApiError::cli_hint()`, which is
  what that helper exists for, because nothing on this path can produce the error it
  matches on: ureq 3.x's `http_status_as_error` defaults on, so an HTTP 401 returns from
  `send` as `Error::StatusCode` and `map_ureq_error` files it under
  `NetworkError("http status: 401")` rather than reaching the explicit status check that
  would build `ServerError(401, _)`. A conditional hint would have stayed silent on
  exactly the failure it was added for. Runs passing `--offline-fallback` are untouched:
  they fall back and report the underlying error as before.

## [0.36.3] - 2026-09-03

### Changed
- **Dependency maintenance only — no engine behavior changes.** `printpdf` 0.12.5 -> 0.12.6,
  `thiserror` 2.0.19 -> 2.0.20 and `ureq` 3.3.0 -> 3.4.0 in both lockfiles, and CI's
  `cross-platform-actions/action` 1.4.0 -> 1.5.0. The `Cargo.toml` dependency ranges are
  unchanged, so a crate consumer resolving fresh already picked these up; what actually moves
  is the set of crates the published binaries link. `printpdf` is held at 0.12.6 with
  `default-features = false` — that flag is what keeps the BSD targets linking, so the
  fuzz lockfile is pinned to match rather than floated forward.

## [0.36.2] - 2026-08-31

### Added
- **The JSON command bridge is reachable from JavaScript** as `bridgeCall`, one
  request envelope in and one response envelope out. It is the only route from a
  browser or Node to `corrections.bc5d_table_path` and
  `atmosphere.pressure_reference`, and the only one that validates
  `effects.wind_shear_model` against a typed enum instead of silently resolving an
  unrecognised name to the power law. Failures arrive inside the returned JSON;
  it never throws.
- The bridge now rides every `scripts/build-wasm.sh` preset. It is not a terminal
  command and has no help header, so the per-command gating cannot see it — it is
  the module's programmatic surface, and a `slim` consumer wants it as much as a
  `full` one. The build verifier asserts `bridgeCall` reached the JS bindings, so
  losing the feature wiring fails the build rather than shipping a module missing
  its programmatic half.

## [0.36.1] - 2026-08-31

### Fixed
- **The wind-shear flag now does something on the Monte Carlo path.** A C ABI
  caller has only `FFIBallisticInputs.enable_wind_shear` — there is no model name
  on the struct — so an asking caller inherited `BallisticInputs`' default
  `"none"`. The two solvers read that oppositely:
  `TrajectorySolver::get_wind_at_altitude` falls unknown names onto `PowerLaw`,
  so the trajectory path always applied the power law, while `fast_integrate`
  resolves them through `boundary_layer_model_from_name` to
  `WindShearModel::None` and then drops the model entirely. Monte Carlo runs
  `fast_integrate`, so the flag was silently inert there — at every range and
  every angle. `convert_inputs` now names `power_law` when the flag is set, which
  is the profile the trajectory path was already applying, so the two C ABI
  solvers agree and no existing trajectory result moves.

## [0.36.0] - 2026-08-30

### Added
- **Wind shear is reachable from the JSON solve surface.** The engine has modelled
  altitude-dependent wind since MBA-728 and both the CLI (`--enable-wind-shear
  --wind-shear-model`) and the C ABI could switch it on, but `solve_v1` hard-coded
  `enable_wind_shear: false`, so the solve-json path — the mobile embedding surface — had no
  shear at all. Requests may now supply `effects.wind_shear_model`: `"none"`,
  `"logarithmic"`, `"power_law"`, or `"ekman_spiral"` (alias `"ekman"`). Omitting the field is
  byte-identical to every previous response, echo included, and solves exactly as an explicit
  `"none"` does. The applied model is echoed at
  `resolved_request.effects.wind_shear_model` in its canonical spelling whenever the request
  supplies one, following the `atmosphere.pressure_reference` / `wind.wind_reference` echo
  contract, and survives the resolved-request round trip.

  Shear scales the request's wind by a boundary-layer profile keyed off height above the
  muzzle, floored at the operative wind, so ordinary flat-fire solves are unchanged and the
  effect appears on lofted and ELR trajectories that climb clear of the 10 m reference height.
  `atmosphere.altitude_m` is deliberately not an input to the profile — shear is relative to
  the local ground, and altitude reaches the solve as air density, as before.

  Three things fail loudly rather than quietly: an unrecognized model is an `invalid_value` at
  `$.effects.wind_shear_model` listing the accepted spellings, never a fall back to `"none"`;
  `wind.segments` combined with a shear model is a `conflicting_fields` error, matching the CLI
  and WASM front ends, because the solver's segment lookup takes precedence over its shear
  branch; and `"ekman_spiral"`, which this solve path has no near-ground profile for, carries a
  new `wind_shear_model_not_modeled` warning instead of being applied in name only.

## [0.35.1] - 2026-08-30

### Fixed
- **The README's network-free install command installed nothing.** `cargo install
  ballistics-engine --no-default-features` was offered as the local-only option, but the
  `[[bin]]` target is `required-features = ["cli"]` and `cli` is a default feature, so
  dropping defaults skipped the binary entirely. Now `--no-default-features --features cli`,
  which still leaves `online` off.
- **`cargo install ballistics-engine` installs the CLI binary again.** The `exclude` list
  has carried `src/main.rs` since the "exclude broken binaries" cleanup that also dropped
  `src/ffi.rs` (later restored), while the `[[bin]]` target stayed in Cargo.toml.
  `cargo publish` normalizes a target whose file is not in the package away silently: the
  shipped manifest had no `[[bin]]` section at all, so `cargo install ballistics-engine`
  failed with `error: no packages found with binaries or examples`. The `cli` feature is
  default-on precisely so plain `cargo build`/`cargo install` stays unchanged — the
  exclude contradicted it. `src/main.rs` (and the stale, always-empty `src/bin/` entry)
  leave the exclude list, and `packaged-files.txt` is regenerated in the same commit, so
  `prepublish-check.sh` will catch any future re-exclusion as manifest drift.

## [0.35.0] - 2026-08-23

### Added
- **Wind truing now always reports a 95% interval.** `true.wind` and the `true-wind` CLI
  previously reported an uncertainty only when the shooter supplied a measurement `sigma`
  on every observation; without one they returned a bare crosswind number, which is the
  common case. `WindTruingReport` gains a required `uncertainty` field carrying either an
  interval or a structured reason there is not one, mirroring `true.fit`'s
  `Available | Unavailable { code, message }` shape so an absent interval is explained
  rather than silently missing.

  Two independent estimates are computed and **the wider one sets the interval**: the
  measurement sigmas propagated into wind units (as before), and the shot-to-shot scatter
  of the per-observation solved winds, which needs no input from the shooter. Both are
  always reported alongside `basis`, naming which one won. A shooter whose stated sigmas
  are optimistic relative to their own scatter now gets the honest interval instead of the
  flattering one — in a three-shot fit whose per-shot winds span 8.4-9.5 mph, a claimed
  0.1 in measurement sigma yielded `+/- 0.02 mph`, where the observed scatter gives
  `[+7.09, +10.07] mph`.

  The scatter interval uses Student-t on `n-1` degrees of freedom, so a two-shot fit is
  correctly much wider than a ten-shot one; the propagated interval stays normal, since a
  supplied sigma is treated as known rather than estimated. A single observation with no
  sigma reports `single_observation` rather than inventing a spread, and observations that
  agree exactly report `no_usable_estimate` rather than a zero-width interval, because
  zero scatter means too few distinct observations, not a perfectly known wind.

### Changed
- The `true-wind` human-readable output no longer prints the propagated measurement sigma
  as a bare `+/- x.xx`. It sat directly above the new interval and was frequently an order
  of magnitude tighter, inviting the reader to believe the smaller number. The existing
  `mean_sigma_mph` / `effective_crosswind_sigma` JSON fields are unchanged, so this is not
  a wire-contract change.
- Dependencies: `printpdf` 0.12.4 -> 0.12.5, `clap` 4.6.4 -> 4.6.6, `clap_complete`
  4.5.66 -> 4.6.9, `serde_json` 1.0.149 -> 1.0.151, `thiserror` 2.0.18 -> 2.0.19. No
  API or numerical change.
- CI: the BSD release builds move to `cross-platform-actions` 1.4.0, which stops exposing
  AMX to x86-64 guests. Which runner a job landed on could previously decide whether the
  VM booted at all, and VM-boot hangs are now bounded by a wall clock rather than a
  connection-attempt count. The pinned guest versions (FreeBSD 14.0, NetBSD 10.0,
  OpenBSD 7.8) are unchanged. `docker/setup-qemu-action`, which backs only the aarch64
  `--version` gate, moves to v4.

### Fixed
- Corrects the 0.34.0 release notes, which said `true.wind` had "no uncertainty model to
  draw one from". It already propagated supplied measurement sigmas; what it lacked was
  any uncertainty when none were supplied, and an interval. Both are addressed above.

## [0.34.0] - 2026-08-23

### Added
- **JSON bridge commands `true.fit`, `true.wind`, `true.tall_target`, `true.dsf`, `true.plan`,
  `true.dial_plan`** expose the engine's truing methods over the same versioned bridge
  (`bridge_call`) that already serves `solve` and the `card.*`/`profile.*` families:
  `true.fit` performs joint muzzle-velocity+BC truing from observed drops, `true.wind`
  back-solves the effective crosswind that reproduces an observed horizontal miss,
  `true.tall_target` returns a scope's tracking correction factor from a tall-target test,
  `true.dsf` derives a single Mach-keyed drop-scale-factor point from an observed transonic
  drop, `true.plan` recommends which ranges to shoot so a later `true.fit` is actually
  identifiable, and `true.dial_plan` ranks the ways to execute a known angular correction on
  a real optic. All six are unconditional and listed in `meta.capabilities` in every build,
  including wasm32 — none of them touches the filesystem.

  **`true.fit` always returns uncertainty.** It is backed by the same uncertainty solver as
  the CLI's `--uncertainty` truing path, so the MAP muzzle velocity and BC never travel
  without their confidence intervals, covariance, convergence state and warnings —
  `approximation` is a required enum that is either `Available` with intervals for both MV and
  BC, or `Unavailable` with a reason, never simply absent. There is deliberately no bridge
  command that returns a bare truing point estimate: truing from a handful of shots produces a
  confident-looking number that is mostly noise, and making the dishonest response
  unrepresentable in the wire schema is a stronger guarantee than discouraging it in
  documentation.

  **`true.wind` returns a point value with no interval**, and this is a deliberate carve-out
  from the guarantee above, not an oversight: `solve_wind_truing` has no uncertainty model to
  draw one from. It is accepted for now because giving the wind fit an uncertainty model is
  new physics, not plumbing that could piggyback on this bridge work. Apps must not present a
  `true.wind` result with the same confidence as a `true.fit` result — there is no statistical
  basis for doing so today.

  **`true.wind` is also the one command whose wire shape is SI.** `true.fit`,
  `true.tall_target`, `true.dsf`, and the rest of every request (muzzle velocity in fps, mass
  in grains, distances in inches/yards) are imperial throughout, but `true.wind`'s
  `observations` carry `range_m`, `miss_right_m`, and `sigma_m` in meters, with positive
  `miss_right_m` meaning right of the aim point. This is deliberate rather than an
  inconsistency waiting to be fixed: the underlying wind report and solution types are SI
  internally too, so an imperial request wrapper would only fix half the mismatch. Apps must
  convert at the boundary for `true.wind` specifically; the other five commands need no such
  conversion.

  **`true.dsf` derives a point; it does not persist one.** It returns the Mach-keyed DSF value
  and its warnings — writing it into a profile's DSF table is the caller's job. Model inputs
  (muzzle velocity, BC, mass, diameter, zero, atmosphere) travel entirely in the request body;
  there is no profile path and no filesystem access, which is what keeps the whole `true.*`
  family unconditional across every build rather than gated the way `bc5d.info` has to be
  (BC5D tables are loaded from caller-supplied paths, so that command is absent on wasm32).

  A `true.dsf` gotcha worth calling out explicitly: the underlying solve stops at the ground
  plane, which sits roughly 5 ft below the muzzle. A model with a short zero reaches that plane
  well before it slows into the transonic band DSF exists to calibrate — a .308 at 2700 fps
  zeroed at 100 yd hits the ground plane around 516 yd while still near Mach 1.6, so every
  transonic range for that load comes back `out_of_range`. A caller wanting a DSF point needs
  a model whose zero keeps the trajectory above the ground plane out to the transonic band (a
  900 yd zero works for that same bullet). Nothing about this is a bug; it will otherwise bite
  an app author exactly once, confusingly.

  **`true.plan` is arguably the step BEFORE truing, not truing itself.** Given a model, a list
  of candidate ranges the shooter could use, and how many observations they can afford, it
  recommends which stations to actually shoot so the resulting
  muzzle-velocity+BC fit is identifiable in the first place — rather than a shooter guessing
  at ranges and later discovering, after the trip to the range, that their chosen stations
  were too closely spaced (or too few) to separate MV from BC at all. It reports the selected
  stations alongside the candidates it rejected (duplicates, off-facility ranges, ranges the
  forward model never reaches) and the ones it found reachable but did not select, so a caller
  can see why a station was passed over rather than simply vanishing from the response.

  **`true.dial_plan` ranks dial/hold/hybrid ways to execute a known angular correction on a
  real optic** — dial the whole thing in whole clicks, hold it on the reticle, or split it
  (dial what the turret can reach, hold the true-angular remainder) — via the same
  `plan_corrections` engine behind the CLI's `dial-plan` command. The optic arrives INLINE in
  the request body (`optic: OpticProfile`), never loaded from a saved profile: the CLI's
  `--profile` mode reads one from disk, and that filesystem dependency deliberately has no
  bridge equivalent, which is what keeps `true.dial_plan` — and the whole `true.*` family —
  unconditional rather than gated the way `bc5d.info` is. `range_yd` is imperial, matching the
  rest of the family (`plan_corrections` itself takes metres; the conversion happens inside
  `true.dial_plan`), and `elevation_cf`/`windage_cf` default to `1.0`, the neutral
  tracking-correction-factor value, since most callers have no tall-target CF measured yet.

  A caveat worth stating plainly: **`true.plan` models a scalar G1/G7 BC only.** A caller
  whose real profile uses BC segments or a custom drag curve can still submit a single derived
  scalar BC — nothing in the request schema stops them — and the engine has no way to detect
  that the number came from a segmented model. The returned plan is silently computed against
  the scalar approximation and will not reflect where a segmented BC actually needs the most
  resolving power. The CLI rejects such profiles outright before planning; the bridge cannot
  reproduce that guard, because `TruingExperimentPlanRequestV1` has no field capable of
  expressing BC segments or a custom drag curve to reject in the first place.

  `true.dsf` established the `true.*` family's structured-`error.details` convention, now
  shared by `true.plan` and `true.dial_plan`: a machine-readable `reason` travels alongside
  the human-readable `message`, so a wizard can branch on the failure kind instead of parsing
  prose. `true.dsf`'s own reasons are `invalid_input`, `supersonic`, `out_of_range`,
  `degenerate_drop`, and `forward_model`; `true.plan`'s are `invalid_request`,
  `insufficient_reachable_candidates`, and `no_feasible_design`; `true.dial_plan`'s come from
  the optic's own validation (`negative_limit`, `zero_clicks_per_revolution`,
  `state_outside_travel`, `non_positive_tracking_factor`, and two more that `validate` can
  raise but no bridge request can actually reach). `error.code` stays `command_failed` for all
  of them, so existing callers checking only `code` are unaffected.

  No `BRIDGE_API_VERSION` bump was needed: new commands are additive within `api_version` 1,
  and apps feature-detect via `meta.capabilities`, which now lists all six alongside the
  existing `solve`/`card.*`/`profile.*` commands.

## [0.33.4] - 2026-08-20

### Fixed
- **The BC5D path cache could serve a stale table after an in-place replacement.** Entries were
  keyed by `(canonical path, file size, mtime)`. Replace a table in place with same-size content
  inside one filesystem mtime tick and the key was unchanged, so the cached parse was returned
  and the new bytes were never read. Both halves of that are ordinary here rather than exotic: a
  table-set refresh overwrites `bc5d_<caliber>.bin` in place, and a regenerated table with
  identical dimensions has an identical size. Single-byte corruption was missed the same way,
  contradicting the module's documented promise that corrupt files are never cached.

  Entries are now keyed by `(canonical path, file size, CRC32 of the file's bytes)` — by
  CONTENT. Any change invalidates, including same-size replacement and one flipped byte, and
  restoring the original bytes is a cache hit again because identity is the content rather than
  its history. The file is consequently read on every call and only the parse is cached; at the
  once-per-request call sites (bridge cards, bridge `solve`, `solve-json`, `bc5d.info`) that
  read is not measurable against the solve itself. The CRC is taken over the whole file, not the
  checksum field stored inside the table — that field describes only the data section, and a
  corrupted data byte leaves it untouched, which is precisely the case that must invalidate.

  Introduced in 0.33.3 with the BC5D bridge work. It reached a release because mtime granularity
  on macOS and Linux is fine enough to hide it; it surfaced on an OpenBSD aarch64 guest whose
  granularity is coarse enough for two consecutive writes to collide. The pre-existing test only
  caught it where the filesystem happened to cooperate, so it is now joined by one that pins both
  writes to an identical mtime and asserts content still decides — deterministic on every
  platform, and verified to fail against the old key.

### Changed
- `scripts/release/deploy-wasm.sh` takes `ENGINE`/`SITES` from the environment, so a release can
  be cut from whichever checkout is actually at the tag rather than only from one path under
  `$HOME`. The tag gate that guarantees correctness is unchanged.
- The changelog's 0.33.1 section is marked **WITHDRAWN**: that release was removed from the
  crates.io index, and its entries were being credited to a version nobody can install. The
  changes it lists ship unchanged from 0.33.2 onward.
- README and `scripts/build-wasm.sh` now state that a trimmed `.wasm` and its generated JS glue
  are a matched pair. Dropping `wasm-monte-carlo` removes the last user of `rand`, so the slim
  module stops importing `crypto.getRandomValues` and the slim glue stops supplying it; a stale
  `.wasm` against fresh glue then fails to instantiate with a `LinkError`. The reverse pairing
  happens to load, but only because of which imports differ today — it is not a guarantee.

## [0.33.3] - 2026-08-20

### Added
- **`Calculator` can now solve past ground impact** (WASM), via two setters that had no
  builder equivalent despite existing on the `trajectory` command: `setBoreHeight(inches)` and
  `ignoreGroundImpact(bool)`. The solver ends a trajectory where the projectile reaches the
  ground plane, which sits `bore_height` below the muzzle and defaults to 60 in (5 ft); for a
  .308 at 2700 fps zeroed at 100 yd that is ~516 yd. `calculateTrajectory(1000)` therefore
  returned the impact point — correctly labelled by its own `range_yards`, but with no other
  signal, and with no way to ask for more from the builder API. The native CLI has always said
  so out loud ("Bullet struck ground at 516 yd"); `Calculator` had neither the message nor the
  escape hatch. `ignoreGroundImpact(true)` now reaches the requested range, and
  `setBoreHeight` moves the cutoff downrange (300 in -> 917 yd) for callers modelling a real
  firing position rather than removing the physics.

  Both default to the previous behaviour — `bore_height` is `None` (defer to the command's own
  60 in default) and `ignore_ground_impact` is `false` — so nothing is emitted onto the command
  line unless asked for, and existing callers get byte-identical output. Pinned by two tests in
  the always-compiled `minimal_surface_tests`: one that both knobs extend the solve, and one
  that they are inert on a trajectory that never reaches the ground plane.

- **The WASM module's terminal commands are individually removable**, so an app that embeds the
  engine to solve trajectories no longer ships the twelve commands it never calls. Each
  non-trajectory command of the browser terminal (`WasmBallistics.runCommand`) now sits behind
  its own cargo feature — `wasm-zero`, `wasm-lead`, `wasm-monte-carlo`, `wasm-truing`,
  `wasm-estimate-bc`, `wasm-bc-convert`, `wasm-drag-curve`, `wasm-reticle`, `wasm-powder`,
  `wasm-recoil`, `wasm-power-factor` — with `wasm-terminal` turning on the whole set. Each one
  takes its handler, its exclusive helpers, and its help text (including its `Examples:` lines)
  out of the binary with it.

  `trajectory`, `version`, and the entire `Calculator` builder API are NOT gated: `Calculator`
  composes a `trajectory` command line internally, so every setter it exposes (BC, drag model,
  wind and wind segments, spin drift, Coriolis, atmosphere, sight height, zero range) keeps
  working with all eleven features off. `setZeroRange` in particular is unaffected by
  `wasm-zero` — it emits `--auto-zero` on `trajectory`, a different code path from the `zero`
  command.

  Measured on 0.33.2 (`--target web`, default release profile), against 917,924 bytes raw /
  344,592 gzip for the full set: `wasm-monte-carlo` 115 KB raw / 46 KB gzip (it takes the
  `--wez` sweep with it, which is a flag on `monte-carlo` rather than a command of its own),
  `wasm-truing` 92/31, `wasm-bc-convert` 65/22, `wasm-reticle` 55/21, `wasm-lead` 21/7,
  `wasm-powder` 17/6, `wasm-estimate-bc` 17/7, `wasm-zero` 15/4, `wasm-recoil` 12/3,
  `wasm-power-factor` 11/4, `wasm-drag-curve` 7/3. The commands share almost nothing, so the
  rows are close to additive — they sum to 427 KB raw / 153 KB gzip against a measured
  all-removed saving of 434 KB / 153 KB. A trajectory-only module is 483,496 raw / 191,421
  gzip / 154,797 brotli, 44% off the wire.

  Removing a command changes nothing the remaining ones compute. The full-terminal build is
  byte-identical to the ungated build across every command (the only difference is plain
  `monte-carlo`, which is unseeded and already nondeterministic against itself; the seeded
  `--wez` sweep matches byte-for-byte), and `Calculator` output is byte-identical between the
  full and trajectory-only builds across a matrix of drag-model, wind, wind-segment,
  spin-drift, Coriolis, atmosphere and zero configurations. A command compiled out answers
  `Unknown command`, and `help` advertises only what is present.

  These features are deliberately **not** in `default`. Every wasm32 build passes
  `--no-default-features` (the default `pdf`/`online` features don't compile for the target),
  so a default-on gate would be stripped by the one flag every affected build already uses. The
  shipped builds therefore pass `--features wasm-terminal` explicitly, and
  `scripts/build-npm.sh`, `scripts/release/deploy-wasm.sh` and `scripts/release/RELEASE.md`
  were updated accordingly. Note the bare `--` in those invocations: `wasm-pack` forwards only
  post-`--` arguments to cargo, so `--features` placed before it is consumed as an invalid
  `wasm-pack` flag and the build fails rather than silently mis-configuring.

  Splitting the help text into per-command chunks costs the full build ~3 KB raw / ~1 KB
  gzipped (35 `push_str` calls where there was one literal) — the price of the trimming table.

  Not affected, because they were never in the WASM build: `explain`, `error-budget`,
  `tolerance`, `dial-plan` and `adaptive-card` (0.33.x decision-support) are native-CLI-only.
  They have no WASM dispatch entry, and dead-code elimination already keeps them out of the
  module.

  **Build entry point.** All WASM builds now go through `scripts/build-wasm.sh`, which exists
  because the gate has one dangerous failure mode: a build that forgets the feature flag
  compiles, deploys, and passes a version check while answering `Unknown command` to everything
  but `trajectory`. The script closes it from both ends — its DEFAULT preset is `full`, so a
  missing argument yields the complete terminal rather than a stripped one, and every build is
  verified against the command set its preset promised by inspecting the emitted `.wasm`.
  Crucially the expectation for `--preset full` is "all twelve commands" derived from the preset
  itself, not from the computed feature string: deriving it from the feature list would mean
  losing that list also lowers the bar, and the verifier would agree that a stripped module is
  what `full` asked for. `deploy-wasm.sh`, `build-npm.sh`, `RELEASE.md` and CI all route through
  it; the CI step builds and verifies both presets, so a dropped flag fails there rather than on
  ballistics.rs.

  CI now type-checks both ends of the range (`wasm-terminal` and the bare build) plus each of
  the eleven features in isolation — a helper gated one feature too tightly compiles fine in
  the full set and fails only standalone. `wasm_tests.rs`'s 170-test terminal-parity suite
  requires `wasm-terminal` (it drives the whole command surface); a new always-compiled
  `minimal_surface_tests` module covers the ungated surface — the `Calculator` fluent API, each
  physics setter measurably moving the answer, `getFullTrajectory`, and a gated-out command
  reporting itself unknown — so a trimmed build is not shipped untested.
- **Bridge command `card.pdf`**: the engine's printable field dope card, returned as
  `{pdf_base64, byte_length, page_count, row_count, kind, source,
  unprintable_title_chars}` (`byte_length` describes
  the decoded document, not the base64 text). The request is the SAME `CardRequestV1` the
  on-screen card commands take, plus an optional presentation-only `pdf` block (`title`,
  `location`, `powder`, `bullet`, `target_speed` for the Lead column, `font_scale` **or**
  `font_preset`, `bold_data`) — so an app stores one request per saved card and replays it
  against `card.range_table` for the screen and `card.pdf` for the printout. The Range column
  follows the request's own distance unit (yards/metres), unlike `trajectory -o pdf`, whose
  card is always yards; the header/footer block is imperial on all three surfaces. Gated on
  the `pdf` feature and listed in `meta.capabilities` only when compiled in (a pdf-less build
  reports it as an unknown command) — but the `pdf` request block itself is accepted in every
  build, so a stored request still drives the on-screen card on an engine that cannot print
  it.
- **`card.pdf` can PRINT STORED ROWS instead of solving**, via one `card.pdf`-only request
  key: `stored_card: {card: <a stored card.range_table result, verbatim>, engine_version,
  bc5d_table_version}`. With it, nothing is solved, no trajectory runs, and
  `bc5d_table_path` is never opened — so a saved card reprints identically after an engine
  bump, after the correction table at that path is overwritten in place by a table-set
  refresh, and even after that file is deleted (pinned by
  `stored_rows_print_without_a_solve_or_a_correction_table`, which exports successfully
  against a table path that does not exist and shows the same request failing without the
  block). The footer's `BC:` is the stored card's own `bc_for_solve`; `source` in the
  response is `stored_rows` so a caller can verify it got a reprint. Omitting the key (or
  sending `null`) keeps the previous solve-then-print behaviour unchanged.
  The stored response, its `units` block and its rows are read back through mirrors that
  IGNORE fields this build has not heard of — deliberately not `deny_unknown_fields`, unlike
  `CardRequestV1`, where the caller really is the author. What arrives there is the engine's
  own output round-tripped through an app's storage, so strictness bought no validation and
  cost a hard cross-version break: the first field ever added to `CardResponseV1` would have
  made every card saved by the platform that had already bumped its engine pin unexportable
  on the platform that had not, with a serde message listing internal struct fields. The
  stored-side "this is not a range table" guard also now refuses `wind_angles_deg`, which
  the request-side guard already refused.
- **`card.pdf` reports a title its font cannot draw**, in `unprintable_title_chars` (the
  distinct characters, in order of first use; empty when the whole title printed). The card
  is drawn in Liberation Sans, which covers Latin, Latin-1, Cyrillic, Greek and the usual
  punctuation and nothing else — and printpdf emits NOTHING for an unmapped codepoint, so a
  card titled `射撃カード 308` printed a header reading `308`, an Arabic or Thai title
  printed a blank header, and an emoji left a gap, all with `ok: true` and a normal byte
  length. Every caller-supplied header/footer string now prints
  `pdf_dope_card::UNPRINTABLE_SUBSTITUTE` (`?`) where such a character stood, so the gap is
  visible, and `pdf_dope_card::unprintable_chars` is public so a caller can ask before or
  after printing. Not an error: the document and every row are unaffected.
- **Provenance on the paper.** The dope card footer now prints `Engine:<version>` and, for a
  reprint, `Table:<version>` beside the timestamp (`DopeCardConfig::engine_version` /
  `table_version`; the CLI's cards state the build too). An empty string prints nothing
  rather than a placeholder, so a card that used no correction table says nothing about one.
  A reprint states the versions the rows came from, which is what makes a printed card and a
  screen reconcilable afterwards.
- **`card.range_table` / `card.come_ups` / `card.wind` responses gain `bc_for_solve`**: the
  scalar BC the rows were actually computed with (the published BC unless a BC5D table
  applied its muzzle correction). Additive; it is what a saved card stores so a reprint can
  state the BC its numbers used.
- `pdf_dope_card::dope_card_rows_per_page` / `dope_card_page_count` expose the dope card's
  pagination, and `generate_dope_card_pdf` now paginates by them, so a caller reporting a
  page count reads the generator's own arithmetic instead of a copy that could drift.
- **BC5D offline correction on the mobile bridge.** Solve-json v1 gains an optional,
  additive `corrections` block with `bc5d_table_path`: a local path to a caliber-specific
  BC5D correction table (`bc5d_<caliber>.bin`, the exact dual-CRC format the CLI's
  `--bc-table-dir` consumes; mobile apps download tables themselves — the mobile engine
  build has no `online` feature by design). The service CRC-verifies the table, generates
  the same velocity-keyed BC segment ladder as the CLI, folds the muzzle correction into
  the scalar fallback BC, and applies the schedule to BOTH the zero solve and the flight
  (the 0.22.11 auto-zero rule). The block is echoed on `resolved_request` and carried by
  the resolved→request round-trip; segments always regenerate from the published BC, so
  re-solving never compounds the correction. Non-G1/G7 drag models are typed as G1 with a
  new stable `bc5d_drag_model_coerced` warning; on wasm32 the field is a structured
  `invalid_value` (no filesystem), never a silent no-op. Documented in
  `docs/SOLVE_JSON_V1.md`.
- **Card requests learn velocity-keyed BC.** `CardRequestV1` (bridge `card.come_ups`,
  `card.range_table`, `card.wind`) gains optional `bc_segments`
  (`[{velocity_min, velocity_max, bc}]`, velocities in the request's units system like the
  CLI's `--bc-segment`) and `bc5d_table_path` (same semantics as solve's corrections
  block). Explicit `bc_segments` win over the table, exactly like the CLI's precedence;
  the resolved schedule feeds the zero solve and every sampled run on all three card
  surfaces consistently.
- **Bridge command `bc5d.info`**: `{"path": ...}` → header metadata (`valid`, `crc_ok`,
  format version, caliber, generator API version, timestamp, per-axis bin counts, cell
  count, weight/velocity coverage) for a downloaded table, using the exact same
  load-with-verification path the solve/card fields use; corrupt or missing files are a
  clean `command_failed` envelope. Listed in `meta.capabilities` only on builds with
  filesystem access (not wasm32).
- Process-wide BC5D table cache (`bc_table_5d::path_cache`, non-wasm32): tables loaded by
  path are parsed and CRC-verified once, cached behind an `RwLock` keyed by
  (canonical path, file size, mtime) with a small bounded capacity, so repeated card/solve
  calls do not re-parse multi-MB tables; replacing a downloaded file invalidates naturally.
- **Bridge card commands** `card.come_ups`, `card.range_table`, and `card.wind`, backed by
  the new transport-free `card_service` module (`CardRequestV1`/`CardResponseV1`). These
  replicate the CLI card commands row-for-row — same zero solve, sampled trajectory,
  nearest-sample selection, and adjustment/bias/CF/click ordering — and the
  `card_bridge_golden` test suite executes the actual CLI binary against the bridge to
  prove it. Requests are denominated in the declared `units` system (imperial/metric),
  mirroring the CLI flags they wrap.
- The adjustment display layer (`AdjustmentUnit`, `drop_to_adjustment`,
  `adjustment_display`, `windage_adjustment_display`, `adjustment_unit_label`) moved from
  the CLI into the library's `adjustment` module so every surface — CLI, WASM terminal,
  bridge — shares one conversion/bias/CF/quantization boundary. CLI behavior unchanged.
- **Bridge profile commands** `profile.validate`, `profile.normalize`, and (behind the
  `profile-import` feature, and listed in `meta.capabilities` only when compiled in)
  `profile.import_a7p`. `validate` runs exactly the cheap invariants the CLI applies when
  loading/saving a profile (units string, tracking-CF band, turret/optic assembly +
  click-value parse) and returns `{valid, warnings, normalized}`; `normalize` returns the
  document re-serialized by this engine — the supported way for an app to round-trip a
  stored blob through a newer engine; `import_a7p` takes `{a7p_base64, zero_click?,
  strict?}` (decoded payload capped at 1 MiB, strict RFC 4648 decoding) and returns the
  mapped `ProfileData` plus the full import report (`warnings`/`mapped`/`unmapped`/
  `unknown_fields`) — the same mapping, warnings, and `--zero-click`/`--strict` semantics
  as the CLI's `profile import`, byte-for-byte (asserted by `tests/profile_bridge.rs`).
- `ProfileData` (with `ProfileZeroSet`/`ProfileBcSegment`/`ProfileDragPoint`, the
  turret-pair validators, and `optic_profile` assembly) moved verbatim from the CLI binary
  into the new library module `ballistics_engine::profile`, and the `.a7p` →
  `ProfileData` mapping (`map_a7p_to_profile` + `ImportReport`) into
  `ballistics_engine::profile_import`, so the CLI and the bridge share one definition.
  The serde wire shape of `~/.ballistics/profiles/*.json` is unchanged — same field
  names, defaults, null-vs-absent key behavior, and unknown-key tolerance, locked in by a
  round-trip fixture test in `src/profile.rs`. File persistence and profile unit
  conversion stay in the CLI; the new module is fs-free and compiles for wasm32.

### Changed
- **`card.pdf` states which card it prints, and refuses one it would misrepresent.** The
  response carries `kind: "range_table"`, and a request carrying a wind card's
  `wind_speeds`/`wind_angles_deg`, or a `stored_card` whose `kind` is not `range_table`, is
  now refused. Previously a stored `card.wind` request exported `ok=true` with a Wind column
  of `0.0` on every row while the screen showed drift to −0.42 MIL. A stored card whose
  `units` labels disagree with the request's own axes is refused for the same reason: the two
  are not the same card.
- **A card too big to print is refused from its row and page count**, before any document is
  built (`card_service::MAX_PDF_ROWS` = 5000, `MAX_PDF_PAGES` = 60 → `resource_limit`); the
  4 MiB byte cap remains the backstop for a card made huge by its labels. The refusal text
  now states what is true of the card — how many rows, how many pages — instead of advising
  "coarsen step, shorten the range domain", controls a saved card's snapshot does not have.
- The dope card's one-decimal-place rule for MIL/MOA/SMOA/IPHY cells is now documented as the
  contract for every surface that shows these rows (a turret's resolution is 0.1; two
  decimals on screen against one on paper put `2.45` against `2.4`, half a click apart), with
  the rounding vectors pinned — near-ties included, since rounding a double's shortest
  decimal spelling disagrees with rounding its binary value at values like `7.35`.

### Fixed
- **A BC5D table is now refused for a caliber it was not built for.** Nothing bound a
  table's CONTENT to the shot it corrected: the CRC only proves the bytes are intact, the
  CLI picks the file by NAME (`bc5d_<key>.bin`), and the bridge/solve-json/WASM surfaces
  take a caller-supplied path or raw bytes. Because every lookup clamps to the edge bins,
  a foreign table never failed — it returned a full, plausible-looking ladder that
  silently biased every row (the published `bc5d_224.bin` on a 175 gr G1 0.505 .308 at
  2600 fps gives segment BCs 0.4710..0.5114 where the .308 table gives 0.4989..0.5072,
  ~6.7 % off in the low bands; a .308 table on a .243 shot measures -17.9 % on effective
  BC). Every surface that has a shot in hand — bridge cards, bridge `solve`, `solve-json`,
  the CLI's `--bc-table-dir`, and the WASM `loadBc5dTable` path — now compares the table's
  header caliber against the bullet diameter and refuses a mismatch with an error naming
  both values ("table is for 0.224, shot is 0.308"), rather than correcting with foreign
  data or quietly downgrading to an uncorrected solve the caller cannot distinguish from a
  corrected one. Matching rule: equality of the 3-digit BC5D caliber key
  (`round(caliber * 1000)`) — the same key that selects `bc5d_<key>.bin`, so the CLI and
  every path/bytes consumer agree by construction; in practice a half-thousandth bucket
  (a `308` table accepts `[0.3075, 0.3085)`), which also absorbs the `f32` header's
  representation error. A MATCHING table is bit-identical to before (asserted against
  pre-change golden ladders and card/solve rows). The published tables all carry the right
  header caliber today, so this closes a latent identity gap (a rotated manifest, a
  hand-copied `.bin`, a future generator bug) rather than a live mis-serve.
  `bc5d.info` additionally reports `caliber_key`, the exact integer the guard compares, so
  an app can pre-check a downloaded table and show its own message. Library API:
  `Bc5dError` gains a `CaliberMismatch` variant, `Bc5dTable` gains `caliber_key()` and
  `ensure_caliber_matches()`, `bc_table_5d::caliber_to_key` is now public, and
  `path_cache::load_verified_for_caliber` is the guarded loader every shot-bearing
  path consumer uses (plain `load_verified` remains for `bc5d.info`, which describes a
  file rather than judging a shot).

## [0.33.2] - 2026-08-18

### Added
- **JSON command bridge** for embedded (mobile/FFI) consumers: one C entry-point set
  (`ballistics_bridge_call` / `_call_n` / `_free`) dispatching a versioned JSON envelope
  to transport-free library services — commands `meta.capabilities`, `meta.version`, and
  `solve` (delegating verbatim to the solve-json v1 service; the test suite asserts
  byte-identical output through both paths). All failures are in-band error envelopes:
  the calls never return NULL and never panic across the ABI. New default-on feature
  `bridge`; shipped header `include/ballistics_bridge.h`; mobile artifact builds via
  `scripts/build-mobile-ios.sh` / `scripts/build-mobile-android.sh`
  (`--no-default-features --features bridge,ffi,pdf,profile-import`, 16 KiB
  `max-page-size` on Android).

### Fixed
- serde_json now uses the `float_roundtrip` feature crate-wide: the default float parser
  can be one ULP off re-reading its own shortest output, which any JSON hop (bridge,
  solve-json round-trips) would silently inflict on solver inputs.
- Release tooling: `build-mips.sh` no longer trips over old per-version checkouts on the
  cross-build host; `extract-notes.sh` resolves the repo from its own location instead of
  the caller's working directory.

### Removed
- The Applied Ballistics geometry datasets and associated scripts that were inadvertently
  swept into the 0.33.1 release (and its crates.io package, which is yanked). This
  material is not part of the engine and has been withdrawn; `data/validation/` again
  contains only golden-physics case files.

## [0.33.1] - 2026-08-17 — WITHDRAWN

**This release was withdrawn and is no longer available from crates.io.** It was
published with files that should never have been packaged, using `--allow-dirty` to
override the check that would have stopped it. Do not attempt to install it.

Nothing below is lost: every change in this section ships unchanged from **0.33.2**
onward, so 0.33.2 or later is the version to use. `scripts/release/prepublish-check.sh`
was added in response and now gates every publish on a pristine working tree, a HEAD at
the release tag, and a pinned packaged-file manifest.

### Added
- **G1/G7 ballistic-coefficient drag-family conversion** (MBA-1375): the new `bc-convert`
  command converts a published scalar BC at an explicit Mach or velocity using the live
  reference curves (`BC_target = BC_source × Cd_target / Cd_source`). Repeated
  `--bc-segment VMIN:VMAX:BC` inputs convert an existing velocity-banded ladder and report
  fixed one-BC G1 and G7 least-squares fits plus the better-fitting family. Native and browser
  terminal surfaces share the same deterministic library calculation and table/CSV/JSON
  rendering; phase one intentionally accepts only G1 and G7.

### Fixed
- **WEZ variance attribution supports every built-in reference drag model** (MBA-1442):
  solve-json v1 and MCP now accept and advertise the full `G1`/`G2`/`G5`/`G6`/`G7`/`G8`/
  `GI`/`GS`/`RA4` set, restoring the `monte-carlo --wez` dominant-source and variance-share
  columns for the five models that previously reported `n/a`. Attribution remains unavailable
  for custom drag decks, ranges the nominal trajectory cannot reach, and structural sensitivity
  refusals; `p_hit` remains available in those cases. The JSON contract change is additive, but
  Rust consumers with an exhaustive match over the public `DragModelV1` enum must add arms for
  the five new variants.
- Tip-off yaw drag is now additive per McCoy — `CD = CD0 + CD_delta2 * delta^2` — replacing
  the multiplicative `Cd * (1 + delta^2)` form whose implicit quadratic yaw-drag coefficient
  equaled `CD0` itself (~0.3 per rad^2), an order of magnitude below literature values
  (~4-20 per rad^2 for spitzer rifle bullets; 7.62 M80 = 9.6). New `cd_delta2` input
  (default 7.5 per rad^2, documented mid-range constant) controls the coefficient; the term
  is denominator-correct on both the G-model and custom-drag-table paths and is exactly
  inert when `tipoff_yaw` is zero, leaving all baseline trajectories bit-identical.
  Tip-off yaw remains modeled only in the RK4/RK45 generic integrator kernel
  (`derivatives::compute_derivatives`); the `TrajectorySolver` Euler/RK4 paths do not
  consume it (pre-existing scope). (MBA-1227)

## [0.33.0] - 2026-08-05

### Added
- **Decision-support analysis train**: three CLI subcommands built on a shared perturbation
  kernel over solve-json v1 requests:
  - `explain --a A.json --b B.json --ranges R1,R2,...` (MBA-1345) attributes the difference
    between two resolved firing solutions to a symmetric counterfactual swap of each of seven
    input groups (drag, muzzle velocity, zero/sight geometry, atmosphere, wind, shot geometry,
    effects), with any nonlinear interaction between groups reported once per range as an
    explicit interaction remainder rather than distributed across groups.
  - `error-budget --request FILE --ranges R1,... --sigma AXIS=VALUE [--target rect:WxH|circle:D]`
    (MBA-1347) propagates each declared per-input one-sigma uncertainty to impact covariance via
    central differences, ranks the sources by their own share of impact variance (never
    collapsed into an "other" bucket), and, with `--target`, reports the hit probability and
    each source's hit-probability gain if it alone were measured perfectly -- the
    value-of-information a shooter with time to improve exactly one input needs.
  - `tolerance --request FILE --range R --target ... --axis AXIS --domain AXIS=LO:HI`
    (MBA-1350) bisects one input at a time outward from its nominal value until the impact
    leaves the target, reporting a one-variable, no-probability-attached bound (or an explicit
    "no measurable effect" / "unbounded in domain" / "unavailable" when a bound does not apply).

  See [CLI_USAGE.md](CLI_USAGE.md#solution-diff-attribution-explain--mba-1345) for all three,
  worked examples, and each report's own stated limits.

  Underneath the CLI this is a new library layer: a shared input taxonomy of 32 perturbable axes
  (`ballistics_engine::perturbation`) with typed axis access and a central-difference/bisection
  kernel that re-solves the real trajectory through the same `solve_v1` path every other
  consumer of a solve-json v1 request uses; `ballistics_engine::explain`,
  `ballistics_engine::error_budget`, and `ballistics_engine::tolerance` publish versioned
  (`schema_version`) JSON reports on top of it. The kernel depends on a resolved solve-json v1
  request now being round-trippable back into a solvable request
  (`From<&ResolvedSolveRequestV1> for SolveRequestV1`) -- previously the resolved form was
  output-only.
- **Turret/hold decision-support train** (0.33.0 decision-support Plan B): saved profiles can
  now store a shooter's actual turret mechanics and reticle hold extent, and two new CLI
  subcommands turn that model plus a computed correction into ranked, executable plans or a
  compact, error-bounded range card:
  - **Turret-mechanics profile fields** (MBA-1348): `profile save` gains twelve turret/hold
    fields -- elevation/windage click graduation, clicks-per-revolution, zero-stop, elevation/
    windage travel remaining from the current zero, the turret's current dialed state, and the
    reticle's four-direction usable hold extent -- carried forward unchanged on re-save like
    every other optional profile field, with `--clear-turret`/`--clear-click` for intentional
    removal.
  - **`dial-plan --elevation VAL [--windage VAL] --range R (--profile NAME |
    --elevation-click ...)`** (MBA-1348) ranks whole-click dial, reticle-hold, and hybrid
    execution plans for a TRUE angular correction, on top of a new residual-carrying planner
    core, `ballistics_engine::optic::plan_corrections`: each plan reports its exact dial-space/
    true-angular split and its linear miss at range, and is never silently clamped -- an
    optic whose declared travel or hold bounds can't fully execute a plan gets an explicit
    `feasible: false` with the limiting mechanism named instead.
  - **`adaptive-card <load/profile args> --start R1 --end R2 [--anchor R]...
    [--elevation-budget VAL] [--windage-budget VAL] [--max-rows N] [--adjustment mil|moa]
    [-o table|csv|json|pdf]`** (MBA-1351) builds a range card that PROVABLY
    reconstructs the trajectory within a stated elevation/windage error budget: greedy
    worst-point insertion over the solved trajectory's own sample grid, then a separate dense
    pass MEASURES the finished card's true worst-case error and reports it -- together with
    the grid it was verified against -- in a footer (table/csv/pdf) or as report fields
    (`-o json`, `AdaptiveCardReportV1` pretty-printed verbatim). A budget tighter than the
    optic's own half-click quantization floor is honestly reported `budget_met: false`, never
    silently relaxed, and every requested `--anchor` always appears in the card regardless of
    what the measured error says. **Not a claim of fewer rows than a well-chosen fixed step**:
    measured against the most generous uniform-step baseline on a smooth trajectory, adaptive
    placement lost 10, tied 5, and won 5 across five domains and four budgets -- the value here
    is the measured error bound, the always-present anchors, and no step size to guess, never a
    shorter card.

  See [CLI_USAGE.md](CLI_USAGE.md#constrained-dial--hold-planning-dial-plan--mba-1348) for
  both commands, worked examples (including the `come-ups` -> `dial-plan` pairing), and each
  report's own stated limits.

  Underneath the CLI, four modules are new or newly public in the library:
  `ballistics_engine::optic` (the turret/hold profile model and `plan_corrections`),
  `ballistics_engine::hold_curve` (`HoldCurve`, the solved/sampled drop-vs-range curve
  `adaptive-card` and the existing reticle/BDC inverse solvers now share),
  `ballistics_engine::card` (the unified `CardRow` display-row type, see Changed below, plus
  the `adaptive_card` engine), and `ballistics_engine::pdf_dope_card` (the PDF dope card, now
  `CardRow`-based -- also see Changed below for what moved).

  None of the card, optic, or PDF changes in this bullet touch solve-json v1: no field, no
  accepted request shape, and no resolved-request behavior changed by anything here (see the
  Changed entries below for what solve-json v1 *did* gain this release).
- **Confidence-controlled Monte Carlo** (0.33.0 decision-support Plan C, MBA-1352): every
  *sampled* `monte-carlo` hit-probability estimate -- the fixed-count run and the new opt-in
  `--adaptive` mode, not the separate `--wez` sweep -- now states its sample count, method,
  confidence level, and interval:
  - The existing fixed-`n` `monte-carlo --target-distance` run gains an additive Wilson
    interval alongside the unchanged point estimate: a `Hit probability NN% CI: [lo, hi]
    (Wilson, n=N)` line under the existing `Hit Probability:` line, and an additive
    `hit_probability_ci` key (`method`, `confidence_percent`, `low`, `high`, `samples`) next to
    the unchanged `hit_probability` on `-o json`/`-o full`.
  - **`monte-carlo --adaptive [--confidence 90|95|99] [--target-ci-half-width P]
    [--min-samples N] [--max-samples N] [--mc-batch-size N] [--seed S]`** samples in batches
    until an anytime-valid confidence sequence's half-width reaches `--target-ci-half-width`
    (or `--max-samples` is exhausted) instead of a fixed `--num-sims` guess, and reports the
    point estimate, its interval, method, confidence level, stop reason, and three sample
    cardinalities (`attempts` drawn, `samples` that produced an outcome, `arrivals` that
    reached the target plane) as a versioned report, `AdaptiveMcReportV1` (`-o json`/`-o full`
    verbatim, `full` accepted as an alias for `json`), or a plain-text summary block (table
    output). Ignores `--num-sims` and `--wind-direction-std`; incompatible with `--wez`
    (`--adaptive --wez` is a usage error), which is a different report entirely and states no
    interval of its own, per spec. New `--seed` flag (reused by the fixed-count path above too)
    makes any run reproducible. `--confidence`/`--seed` are no-ops under `--wez` (its per-range
    `p_hit` carries no interval and it seeds itself internally) -- each prints a one-line stderr
    note there instead of doing nothing silently, and the sweep still runs and exits
    unchanged.

  See [CLI_USAGE.md](CLI_USAGE.md#confidence-controlled-sampling---adaptive--mba-1352) for the
  full flag table, captured examples, and the reported assumptions (sampling error only, never
  model error; anytime-valid stopping is specifically what makes stopping early on the
  confidence sequence legitimate, unlike repeated peeks at a fixed-`n` Wilson interval).

  Underneath the CLI this is a new public library layer: `ballistics_engine::mc_stats`
  (`Welford` streaming moments, `ConfidenceLevel`, `wilson_interval`, and the anytime-valid
  `BernoulliConfidenceSequence`) and `ballistics_engine::special::{ln_gamma, ln_beta}` (the
  log-gamma/log-beta functions the confidence sequence's mixture martingale is built on), plus
  `run_monte_carlo_adaptive_seeded`, `AdaptiveMcReportV1`, `McConvergence`, `McStopReason`,
  `ConfidenceLevel`, `wilson_interval`, `MC_ADAPTIVE_SCHEMA_VERSION_V1`,
  `MC_ADAPTIVE_METHOD_V1`, and `MC_ADAPTIVE_ASSUMPTIONS_V1` re-exported at the crate root, and
  two new methods on the existing `MonteCarloResults`: `hit_probability_wilson` and
  `position_is_hit`.

### Changed
- **WEZ (`monte-carlo --wez`) attribution now runs on the shared central-difference kernel**
  instead of its own one-sided finite differences. Published share values (`wind_call_share`,
  `mv_sd_share`, `other_share`) move slightly as a result -- about 5e-4 absolute on the
  project's own characterization fixture -- but bucket names and JSON field names are
  unchanged.
- **WEZ attribution now reports `n/a` (`attribution_unavailable: true`) for three
  configurations**: a loaded custom drag table or a drag model outside solve-json v1's
  `G1`/`G6`/`G7`/`G8` set (`G2`, `G5`, `GI`, `GS`, `RA4` -- neither has a solve-json v1
  representation at all), and now also whenever the shared attribution kernel hits a structural
  refusal on one of the shot's error sources for that particular range (an input combination the
  underlying sensitivity solve can't evaluate). `p_hit` is unaffected in all three cases; only
  the per-source variance-share attribution is unavailable.
- **solve-json v1 requests may now supply `shot.zero_distance_m` and `shot.muzzle_angle_rad`
  together**; this previously failed as `conflicting_fields`. The explicit angle now wins for
  elevation, the zero search is skipped, and a `zero_distance_elevation_not_resolved` warning
  notice is emitted -- `zero_distance_m` is still retained on the resolved request and still
  affects the windage-convergence bias, `summary.equivalent_horizontal_range_m`, and downrange
  wind-coverage validation. This is an additive widening of the accepted request shape scoped to
  these two fields only: no request that was previously valid because it did NOT combine
  `zero_distance_m` and `muzzle_angle_rad` changes behavior.
- **`resolved_request` now echoes seven more fields when the request explicitly supplies
  them**: `sight_offset_lateral_m`, `zero_poi_up_m`, `zero_poi_right_m`, `drops_reference`,
  `pressure_reference`, `wind_reference`, and `reticle` (from a `reticle hold` request) each gain
  a resolved counterpart -- needed so a resolved request is a complete, round-trippable
  description of the solve, which the new decision-support kernel above depends on. Every field
  skip-serializes when absent, so a request that never supplies any of the seven keeps a
  byte-identical response; a request that DOES supply one gains a key it did not have before --
  explicitly supplying a value equal to its own behavioral default (e.g. `wind_reference:
  "shooter"`, `sight_offset_lateral_m: 0.0`) is now distinguished from never having supplied the
  field at all, a distinction the response did not previously make.
- **Five hand-rolled bracket/interpolation searches (hold curves, wind-scenario corridors,
  reticle holds, the CLI's regular-interval trajectory sampler, and the inclined-shot
  equivalent-horizontal-range solver) now share one search-and-lerp core.** The regular-interval
  sampler's interpolated values -- `TrajectoryResult::sampled_points`, and therefore
  `come-ups`/range-table/wind-card/compare stdout, `wind_scenarios`' inputs, and the
  Python/Ruby/WASM bindings -- may shift by about 1 ULP, and up to 2 ULP in a pathological
  worst case (the re-association can move the delta term by roughly a ULP on each side): the
  shared core divides to get an interpolation fraction and then multiplies, where this one site
  previously multiplied then divided. Invisible at the display precision every existing fixture
  pins; the other four sites' arithmetic is unchanged.
- **`come-ups`/`range-table`/`wind-card`/`compare`'s four output surfaces share one internal
  row type**, `ballistics_engine::card::CardRow`, replacing four separate function-local
  structs that each said the same handful of things (range, drop, wind, velocity, energy,
  time) a different way. Internal only: **the four surfaces' output is byte-identical; only
  the internal row types were unified** -- pinned by a 12-case golden suite
  (`tests/card_golden_cli.rs`) covering table/CSV/JSON for all four, so binding maintainers do
  not need to re-verify any of their wire formats -- separately from the ULP-scale sampler
  shift noted above, which is invisible at these four surfaces' pinned display precision.
- **The PDF dope card moved from a `ballistics`-binary-private module into the library**,
  `ballistics_engine::pdf_dope_card` (behind the existing `pdf` feature), and rewritten onto
  `CardRow` above: `generate_dope_card_pdf` now takes `&[CardRow]` plus an explicit
  `RangeUnit` (`Yards`/`Meters`) parameter instead of the module's own binary-only
  `DopeCardRow { range_yd: u32, .. }`. The existing call site (`trajectory -o pdf`) is
  unaffected -- its rows are still rounded to whole yards before rendering and its PDF output
  is unchanged -- but the relocated function is now reachable from any library consumer
  (language bindings; `adaptive-card -o pdf` above) that enables the `pdf` feature.
- `pdf` is a default feature, so the relocated PDF dope card now compiles into the library for
  default-feature consumers (Python/Ruby/FFI builds), adding printpdf and ~825 KB of embedded
  fonts to those artifacts; `--no-default-features` builds are unaffected.
- **Fixed-count `monte-carlo` output gains an additive confidence-interval line**: the unseeded
  path is byte-identical to before, and the new `--seed` option's numeric estimates are pinned
  bit-for-bit reproducible for a given seed (see Added above for the new line/key itself). Note
  the two Monte Carlo paths' `std_*` fields are different estimators over different
  populations, not merely different numbers: the legacy fixed-count box/JSON `std_range`/
  `std_impact_velocity` are population standard deviations (divide by `n`) over all trials,
  while `AdaptiveMcReportV1`'s `std_*` fields are sample standard deviations (divide by `n-1`,
  `assumptions[3]`) over arrivals only.

### Fixed
- **`$.atmosphere.pressure_reference` was rejected as `unknown_field`** by
  `decode_solve_request_v1`'s hand-maintained shape validator ever since the field shipped
  (MBA-1397): its allowlist was never updated to match, even though direct `SolveRequestV1`
  construction and `resolve_atmosphere` always handled the field correctly. The whole
  QNH-pressure feature was unreachable through the JSON wire path as a result. Now accepted and
  performs the QNH-to-station-pressure reduction as documented.

## [0.32.0] - 2026-07-31

### Added
- **Import third-party Ventum reticle specs** (MBA-1440). `reticle import <ventum.json>` converts
  a Ventum reticle definition into the engine's `ReticleDescription` and emits the canonical
  schema that `reticle hold --reticle-json` and `profile save --reticle-json` already consume
  (table output previews the marks; `-o json` produces the interchange form). The converted
  description is validated before emit, so a decoration-only spec fails as `NoMarks` rather than
  producing an empty reticle.
- **Online reverse-solver subcommands** for the `ballistics` CLI, behind the default-on
  `online` feature. `login` saves a CLI access token from your ballisticsinsight.com account
  (the `BALLISTICS_API_TOKEN` environment variable overrides the on-disk
  `~/.ballistics/credentials.toml`, which is written `0600`) and `logout` clears it; the saved
  token is attached as a bearer credential when calling the hosted service:
  - `recommend-powder` — powder and charge recommendations for a cartridge, bullet weight, and
    desired muzzle velocity (`--barrel-length`, `--velocity-tolerance` optional).
  - `recommend-twist` — an optimal barrel twist rate from bullet caliber, weight, overall
    length, and nose length.
  - `recommend-col` — a recommended cartridge overall length for a cartridge (and optional
    bullet weight/type).
  - `calibrate-bc` — a bullet's ballistic coefficient estimated from its diameter, length, and
    weight.
  Each targets `https://api.ballistics.7.62x51mm.sh` by default (override with `--api-url`) and
  prints an actionable hint when the service asks the caller to sign in. These subcommands call
  an online service; every local trajectory and analysis subcommand is unchanged and needs no
  token or network access.

## [0.31.0] - 2026-07-29

### Added
- **Robust hold corridors across named segmented-wind scenarios** (MBA-1349). Field users
  usually have several concrete plausible wind calls, not a distribution they believe; a
  nominal trajectory hides that ambiguity and Monte Carlo demands a probability model they
  do not have. New `hold-corridor` subcommand and a new `wind_scenarios` module: give it a
  bounded set of NAMED scenarios (`WindScenarioSetV1`, whose segments are the same
  `SPEED:ANGLE:UNTIL[:VERTICAL]` tokens `--wind-segment` takes) plus the ranges you care
  about, and each scenario is solved ONCE through the existing segmented-wind machinery.
  At every range it reports every scenario's hold, the min/max corridor they span, the
  minimax hold, the worst-case miss from it (naming the scenario responsible), what
  holding the designated `nominal` would have cost instead, and whether one hold keeps
  every scenario on the target.
  **Two documented metrics**, because the shapes genuinely differ: a rectangle
  (`--target rect:WxH`, or no target at all) treats the axes independently, so the minimax
  hold is the per-axis midpoint of the extremes; a circle (`--target circle:D`) minimizes
  the largest Euclidean distance, so the hold is the center of the minimum enclosing
  circle — computed exhaustively over the candidate circles, which is exact and
  deterministic where the usual randomized construction is not. **Boundary contact counts
  as a fit.**
  **The zero is solved once, in calm air, and reused by every scenario** — a rifle has one
  zero, and re-zeroing per scenario would collapse the very corridor this exists to show.
  **Caps are enforced before any solving**: ≤ 8 scenarios and ≤ 64 ranges, alongside
  malformed segments, unknown `nominal` names, duplicate names and ranges, and unsupported
  versions — all structured, typed errors raised before a single trajectory runs.
  **Reordering scenarios cannot change the answer**: they are sorted by name internally
  before anything is solved.
  **No probabilities anywhere** (an explicit non-goal): nothing is weighted, nothing is
  interpolated between scenarios, and the finite set is never folded into a standard
  deviation. A three-scenario corridor is not a confidence interval and the output says
  so; statistical dispersion remains `monte-carlo --wez`'s job. `-o json` emits the
  versioned `RobustHoldReportV1`. Native-only this train, alongside MBA-1362's three
  solvers — the core and its shared formatter are already structured for the WASM
  follow-up.
- **Three reticle/BDC inverse solvers: `mark-to-range`, `bdc-match`, `optimal-zero`**
  (MBA-1362). Read-only solvers over an existing load — no new physics, no feature flag —
  sharing **one** drop-vs-range helper (a single solved, finely sampled angular-drop curve
  with a forward lookup and a monotone bisection inverse), so none of them can disagree
  with each other, or with `reticle hold --range`, about what "the drop at 500 yards" is.
  - **`mark-to-range`** (Nightforce / Nikon Spot On / Swarovski / TRACT) maps each
    subtension to the range where it lands, converting nominal marks to TRUE angular for
    the focal plane and magnification in use first. Marks that do not map to a range are
    **reported** — `not_a_holdover` for a mark at or above center, `beyond_max_range` with
    the deepest hold the load actually reaches — never silently dropped, so the table
    always carries one row per mark. Takes `--mark <MIL>` flags or a whole
    `--reticle-json` description.
  - **`bdc-match`** (Zeiss Rapid-Z) fits the magnification that makes an SFP BDC ladder
    match the load, from `--mark-range MIL:RANGE` pairs. Substituting `u = ref_mag ÷ mag`
    makes the residual linear, so the fit is the closed-form least-squares slope through
    the origin — exact and deterministic, with no starting guess. FFP is rejected with an
    explanation (its subtensions do not depend on magnification, so nothing is solvable)
    rather than returning a meaningless number, and a residual above `--residual-warn`
    (default 0.2 mil) prints a warning that the reticle does not fit this load at ANY
    magnification.
  - **`optimal-zero`** (GeoBallistics HDZ) min-max searches the one zero that minimizes
    the LARGEST hold a whole target list needs (`--target RANGE[:HEIGHT]`, 2 to 16, with
    `--vital` as the default height), then reports each target's hold, the signed miss a
    dead-center hold would produce, and whether every target stays inside its vital zone.
    Golden-section over a bracketed zero range with hard-coded constants, so the answer is
    reproducible bit for bit; targets are sorted internally so entry order cannot change
    it.
  All three are **native CLI only this train** — WASM parity for them is a tracked
  follow-up, matching the precedent that `mpbr`/`come-ups`/`range-table` are CLI-only.
- **Reticle hold points: schema, parametric generators, and a hold-point API**
  (MBA-1361; the Strelok Pro / Nikon Spot On / Hawke ChairGun / AB Quantum class, and the
  biggest UX gap we had against them for shooters who HOLD rather than dial). No reticle
  concept existed anywhere in the stack before this. New `reticle` subcommand with two
  verbs: `reticle generate {mil-grid|tree|bdc}` builds a description, and `reticle hold`
  places a firing solution in one and names the nearest mark. Take the solution directly
  (`--drop-mil` / `--wind-mil`) or let `--range` solve the trajectory for it.
  **FFP/SFP aware, by published optics-manual math:** a first-focal-plane mark subtends
  the same angle at every magnification, while a second-focal-plane mark's TRUE subtension
  is `nominal × reference-mag ÷ magnification` — a 2 mil mark on a reticle calibrated at
  10x covers 4 mil of target at 5x. The hold point is a property of the trajectory, so it
  stays true angular; only the MARKS are rescaled, and the nearest-mark distance is
  measured after that rescaling. An `off_reticle` flag fires when the hold runs outside the
  marks' bounding box grown by 20 % of its span per axis. Non-physical magnifications are
  rejected on both planes, with typed errors throughout.
  **One schema, every surface:** `ReticleDescription` (`serde`, FFP/SFP, reference
  magnification, marks with angular offsets and kinds) is shared by the CLI, an optional
  saved-profile `reticle` field (`profile save --reticle-json` / `--clear-reticle`,
  carried forward by an unrelated re-save like the DSF table), the browser terminal, and a
  new optional solve-json v1 request block (`reticle: {range_m, magnification,
  description}`) whose response adds `reticle_hold` — and only then, so every existing
  response stays byte-identical. `reticle generate -o json` emits exactly what
  `--reticle-json` consumes.
  **FFI is append-only:** a new `FFIReticleHold` struct and
  `ballistics_hold_point_in_reticle(...)`, with no change to any existing `repr(C)` layout,
  so no consumer needs a recompile. `marks_len` is validated against a stated bound before
  a single element is read (the MBA-1407 drag-table lesson applied).
  **Hard IP exclusions, permanent unless licensed:** no Horus/TREMOR-family grid layouts
  (`mil-grid` builds a plain mil-hash CROSS, not a filled 2-D grid), no Time-of-Flight
  wind-dot calibration (wind enters only as an angular deflection the caller already
  solved), and no vendor reticle catalog. The `bdc` generator takes ALREADY-SOLVED drops
  and runs no solve of its own, so a ladder's provenance stays the caller's.
  The browser terminal has the same two verbs through the *same* formatter (identical bytes
  for identical inputs), with two documented differences: `--reticle-json` there takes the
  description as inline JSON text rather than a path (no filesystem), and
  `reticle hold --range` / `--profile` are native-only.
- **Wind-call truing: back-solve the effective crosswind from an observed horizontal
  miss** (MBA-1392; Vortex Ace class, and the only competitor that had it). New
  `true-wind` subcommand on the native CLI and the WASM terminal: give it where your
  groups actually landed left/right of the aim point
  (`--miss RANGE:RIGHT[:SIGMA]`, repeatable) and it reports the constant crosswind that
  reproduces that miss through the real forward trajectory model, plus a wind-call
  correction factor (`solved ÷ called`) when you supply `--called-wind`. Each
  observation is fitted independently by a bracketed root find over
  ±100 mph — deflection is monotone and near-linear in crosswind speed (Didion) — and
  the combined answer is the plain mean, or an inverse-variance weighted mean with its
  own 1σ when every `--miss` carries a sigma (mixing the two is a hard error, not a
  silent blend). A miss no wind in that band can produce is rejected with a diagnostic
  naming the band rather than clamped into a plausible-looking number.
  **A horizontal miss is not purely wind, so the command separates it:** `--twist-rate`
  is REQUIRED and gyroscopic spin drift is always modelled and subtracted (without it a
  1:11" .308's ~3.5 in of right drift at 700 yd would be read as wind); `--latitude` and
  `--shot-direction` are optional but must be supplied TOGETHER, and add Coriolis.
  Whatever the model had no data for stays absorbed in the solved wind and is named in
  the report's "NOT subtracted" line, so a contaminated number is never presented as pure
  wind. Signs, in one documented block: `--miss` positive = impact RIGHT of aim; solved
  wind positive = wind FROM the shooter's LEFT (9 o'clock) pushing impacts right — the
  wind-FROM convention (0 = headwind) established by the 0.19.0 sign fix — and a
  right-hand twist drifts right. `RANGE` follows `--units`; the linear miss and its sigma
  are INCHES in both unit systems (the `--drop-unit in` precedent); wind speeds follow
  `--units` (mph/m·s⁻¹). Because `--miss` is a linear tape measurement and not a dial
  reading, the MBA-1358 scope tracking correction factors do NOT apply and the command
  exposes none. Fully offline (no API path exists), table/JSON/CSV, and native and WASM
  render through ONE shared formatter so the two surfaces cannot drift.
- **Truing forward model extended to wind, spin drift, and Coriolis** (MBA-1392,
  enabling the above). The two duplicated truing solver assemblies now take an optional
  `TruingEnvironment` (wind + `TruingTwist` + `TruingEarthFrame`), and the forward model
  samples the LATERAL axis (`position.z`) alongside drop — the old return value named
  `z` actually held the DOWNRANGE distance, which is now named `downrange_m` so the two
  cannot be confused again. Every effect is opt-in and only enabled when the data that
  makes it meaningful is present; `TruingEnvironment::default()` is the historical calm,
  effects-off model, so `true-velocity` (single-observation, multi-observation joint
  MV+BC, and uncertainty-aware), `plan-truing`, and `dsf` are byte-identical.
- **Earth-fixed compass wind bearings** (MBA-1368; Vortex Wind Bearing Capture /
  Lapua Ballistics class). New `--wind-ref {shooter|compass}` on `trajectory` and
  `monte-carlo` (native CLI and the WASM terminal's trajectory command): `shooter`
  (the default) is today's behavior byte-identically; `compass` treats EVERY wind
  direction the run consumes — `--wind-direction`, a location CSV's WIND_DIR, and
  each `--wind-segment` angle — as an absolute bearing (0 = north), re-referenced
  once at the input boundary as `relative = bearing - shot azimuth` (wind-FROM both
  sides, normalized to [0, 360)) so downstream physics never sees a bearing. Compass
  mode requires `--shot-direction` (hard error naming the flag — never a silent
  treat-as-shooter-relative; `monte-carlo` gains the flag for exactly this) and
  rejects clock positions (shooter-relative by definition). Monte Carlo converts the
  base direction BEFORE any dispersion sampling (the direction sigma disperses
  around the converted value). solve-json v1 gains the optional
  `wind.wind_reference` field (`"shooter"`/`"compass"`; compass requires an explicit
  `shot.shot_azimuth_rad` and folds the conversion into the resolved wind echo, the
  QNH precedent), mirrored in the MCP schema. The WASM params builder gains additive
  `setWindReference(mode)`/`setShotDirection(deg)` methods (no existing signature
  changed). FFI deliberately unchanged: bindings stay shooter-relative numeric
  degrees, documented on `FFIWindConditions`. Regression-pinned: wind FROM north on
  a shot due north is a pure headwind (the 0.19.0 sign convention).
- **Clock-position wind direction entry** (MBA-1367; Kestrel/ATrag/AB-class field
  convention). Every `--wind-direction` flag (trajectory, monte-carlo, come-ups, lead,
  range-table, compare, `profile save`) and both WASM terminal wind-direction args now
  accept marked clock positions alongside plain degrees: `3oc` = 90°, `10h30` = 315°
  (`(H % 12) × 30 + MM × 0.5`, wind-FROM, 12 o'clock = headwind = 0° per the
  post-0.19.0 convention), and — on standalone flags only — the colon form `10:30`.
  Inside `--wind-segment` the ANGLE field takes the colon-free marked forms
  (`10:3oc:400`); `10:30:400` keeps its historical SPEED:ANGLE:DIST meaning. Bare
  numbers remain degrees everywhere, so every existing invocation is unchanged.
  One shared `wind::parse_wind_direction` helper (plus `parse_wind_direction_standalone`
  and `parse_wind_segment_str_detailed`) backs the clap parsers, the segment grammar,
  and the WASM arg loops; malformed clock tokens (hour outside 1-12, minutes outside
  0-59) fail loudly with the rule in the message.

- **Multiple named zeroes and per-load POI offsets in saved profiles** (MBA-1360;
  Lapua Sight-In POI / ATrag zero zones / Strelok multi-zero class). Profiles gain an
  optional `zero_sets` list — each set is a name plus an optional `zero_distance`
  (display units, rescaled by unit conversion like the profile's own zero) and
  optional `poi_up_mil`/`poi_right_mil` per-load DIAL corrections (constant angular
  mils; positive = dial up/right more, so a load impacting high stores a negative
  value). Managed with `profile zero-set add|remove|list`; selected per run with
  `--zero-set NAME` on `trajectory`, `come-ups`, `wind-card`, `range-table`, `dsf`,
  and `plan-truing`. A selected set's zero_distance feeds the auto-zero exactly as
  the profile's zero would (explicit CLI zero flags always win); its dial corrections
  are added to total-correction dial outputs (come-ups, wind-card drift, range-table
  Drop/Wind, the PDF dope card's Drop/Wind) at the shared conversion boundary, BEFORE
  the MBA-1358 tracking-CF division (`dial = (true + bias) / CF`); component holds
  (mover Ring/lead) deliberately stay bias-free. Unknown set names are a hard error
  listing the available sets. Data sources wired in: the `--profile` CSV row's
  previously allowlisted-but-unused `V_OFFSET_MIL`/`H_OFFSET_MIL` columns now form a
  selectable ephemeral set named after the row, and `.a7p` import with `--zero-click`
  additionally records the file's zero click state as a set named `a7p-zero`
  (dial-correction convention; the MBA-1359 engine-field mapping is unchanged).
  Forward-compat follows the documented `bc_segments` pattern: old readers load and
  solve the master zero identically (and reject `--zero-set` loudly as an unknown
  flag); only an old reader's re-save drops the stored sets. Defaults (no `--zero-set`)
  are byte-identical everywhere.
- **Scope tracking correction factors from a tall-target test** (MBA-1358, Litz).
  Per-axis `--elevation-cf`/`--windage-cf` store the published tall-target ratio
  `actual measured travel / dialed travel` (0.95 = under-tracks 5%; strictly between
  0.5 and 1.5; CLI flag over the new validated-on-load `elevation_cf`/`windage_cf`
  saved-profile fields) and DIVIDE every dial-unit output by it exactly once at the
  shared conversion boundary — an under-tracking scope needs more dial. Surfaces:
  come-ups, range-table/compare Drop and Wind columns, wind-card drift, mover lead and
  the Ring column/fields (a dialed quantity; native and WASM, including the WASM `lead`
  command), the PDF dope-card rows, and the zero command's MOA/mrad dial outputs on
  both the native CLI and the WASM terminal's banners — while raw drop/drift inches
  (and degree bore-angle echoes) are never scaled. New `tall-target` subcommand
  computes the CF with no trajectory solve. `true-velocity --elevation-cf` MULTIPLIES
  dialed (mil/moa) observations by the CF before the fit (scope-dial units -> true
  angular), so scope tracking error is not baked into trued MV/BC, and shows dial-unit
  report values back in scope units (÷CF); linear `in` drops never scale. Defaults
  (no flag/fields) are byte-identical. FFI is deliberately excluded (no dial outputs).
- **Equivalent horizontal range (BDC shoot-to) for inclined shots** (MBA-1395). When a
  look angle is set and a zero was solved, `trajectory` prints one summary line —
  `Equivalent horizontal range: X yd (shoot-to for BDC)` — on the native CLI and the
  WASM terminal, and solve-json v1 gains `summary.equivalent_horizontal_range_m`
  (absent when undefined). Definition: the flat-fire range whose ANGULAR elevation
  correction against the same zero matches the inclined solution's (SIG AMR / Leica
  EHR / Gunwerks style; McDonald/Litz angular-match inversion over one extra flat
  re-solve), deliberately not the rifleman's-rule cosine approximation. Omitted for
  flat shots (byte-identical), targets at/inside the zero range, and non-positive
  corrections. New public API `TrajectorySolver::equivalent_horizontal_range`.
- **Drops-reference toggle: LOS vs target plane** (MBA-1403). New
  `--drops-reference {los|target}` on `trajectory` (native CLI and the WASM terminal)
  plus the solve-json v1 request field `shot.drops_reference`. `los` (the default) keeps
  the historical LOS-perpendicular sampled drop byte-identically; `target` reports drop
  as vertical in the target plane — the LOS-perpendicular drop divided by
  `cos(shooting angle)` (JBM's "target plane" reference) — relabels the sampled
  table/CSV drop column (`Drop (target)` / `drop_target_in`), and lets a supplied
  target height slope the sampler's LOS datum. Output-mode toggle only: the solved
  trajectory, drift, and zeroing semantics are unchanged; rejected at shooting angles
  of 90° or beyond; FFI is deliberately not plumbed (raw-kinematics surface). The three
  per-integrator trajectory-sampling blocks in `cli_api.rs` were consolidated into one
  shared helper (byte-identical refactor) so the sampler's LOS datum is chosen in
  exactly one place.
- **Lateral sight offset input for offset-mounted optics** (MBA-1396). New
  `BallisticInputs.sight_offset_lateral_m` (positive = sight RIGHT of bore) models the
  windage half of sight geometry the way `sight_height` models the vertical half: the
  bullet starts that far LEFT of the sight line (`initial_position` lateral term,
  composing with the cant displacement), and a zero solve applies the windage-zero
  convergence (`offset / zero_distance`) so the trajectory crosses the sight line
  laterally at the zero range — not a constant parallel offset. Without a zero solve
  (explicit muzzle angle) only the physical displacement applies. Distinct from and
  additive with MBA-1359's zero POI offset (angular zero state vs physical mount
  geometry). Surfaces: `--sight-offset` (inches imperial / mm metric, the
  `--sight-height` units) on `trajectory`, `mpbr`, `come-ups`, `wind-card`,
  `range-table`, `compare`, and `monte-carlo` (mirroring `--cant`; MC solves no zero, so
  only the physical displacement applies there) plus the WASM terminal's `trajectory`;
  solve-json v1 request field `rifle.sight_offset_lateral_m`; a third appended
  `c_double` on `FFIBallisticInputs`; `compute_wez` gained a trailing
  `sight_offset_lateral_m` parameter (cant precedent); back-compatible
  `sight_offset_lateral_m` saved-profile field (always meters). Omitting every new
  input is byte-identical.
- **Deliberate zero POI offset inputs** (MBA-1359, Kestrel ZH/ZO semantics). New
  `BallisticInputs` fields `zero_poi_vertical_m`/`zero_poi_horizontal_m` record that the
  rifle is deliberately zeroed off — e.g. 0.1 in high / 0.2 in left at the zero range —
  and shift the whole solution by the equivalent angular bias (offset / zero distance),
  applied post-solve to the zero elevation and azimuth (the zero search itself still
  solves perfect convergence). Sign convention: positive = impacts HIGH / impacts RIGHT
  at the zero distance. Surfaces: `--zero-poi-up`/`--zero-poi-right` (inches imperial /
  cm metric) on `trajectory`, `mpbr`, `come-ups`, `wind-card`, `range-table`, and
  `compare` plus the WASM terminal's `trajectory`; solve-json v1 request fields
  `shot.zero_poi_up_m`/`shot.zero_poi_right_m` (SI, additive, no response-shape change);
  two appended `c_double`s on `FFIBallisticInputs` (ABI append-only convention);
  back-compatible `zero_poi_up_m`/`zero_poi_right_m` saved-profile fields (always
  meters); and `.a7p` import can now convert the file's `zero_x`/`zero_y` device click
  counts via the new `profile import --zero-click <e.g. 0.1mil>` flag (the `.a7p` format
  does not store the device's click size, so without the flag the counts remain reported
  as unmapped, unchanged). Omitting every new input is byte-identical to 0.30.x.

### Compatibility
- **Two intentional default-output deltas** (everything else in this release is
  byte-identical without its new flag). (1) The MBA-1367 sentinel fix below changes
  output only for the explicit-`--wind-direction 0`-plus-location-CSV combination.
  (2) `summary.equivalent_horizontal_range_m` and a matching CLI/WASM line (MBA-1395)
  appear on ANY inclined shot (`shooting_angle != 0`) with no opt-in flag, because a
  shoot-to range is meaningful exactly when a look angle is set; flat-fire output is
  unchanged. A consumer that must reject unknown response fields will see this on
  inclined-shot responses.
- **solve-json v1 grows only by addition** (see `docs/SOLVE_JSON_V1.md`): new request
  fields are optional and default to prior behavior; new response fields are omitted when
  their feature is inactive (the one exception is the EHR field above). Removing,
  renaming, re-signing, or re-unitting a field still requires v2.

### Fixed
- **`trajectory --wind-direction 0` no longer loses to a location CSV** (MBA-1367
  sentinel fix). The dispatch treated `wind_direction != 0.0` as "user set", so an
  explicit `--wind-direction 0` (and now `12oc`, which maps to 0°) was silently
  replaced by a `--location` CSV's WIND_DIR column. Explicit flag presence now decides:
  an explicit zero wins over the CSV; omitting the flag still inherits the CSV value
  exactly as before (the only behavioral delta is the explicit-zero-plus-CSV
  combination).

## [0.30.1] - 2026-07-28

### Fixed
- **A supplied `--location`/`--site` (or `--profile`/`--profile-row`) now loads or stops the
  run** (MBA-1425). Three silences existed: `--location` without `--site` was ignored entirely
  (no message at all — the file was never read); an unreadable path warned and continued; a
  missing site row warned and continued. All three produced a clean trajectory computed against
  air or a gun the user never chose. The FILE flags now require their row selectors at the
  parser level (deliberately asymmetric: a standalone `--site`/`--profile-row` keeps its
  pre-existing PDF-labeling job), and both load failures are hard errors naming the path/row.
- **`zero --from-angle` reports real apexes it used to withhold** (MBA-1419 item 3, resolved).
  The max ordinate is now gated on whether the diagnostics trajectory actually TURNED OVER
  inside its envelope, replacing the far-crossing proxy — which was over-conservative (a
  45° G1 launch turns over at ~2040 yd with a genuine ~1432 yd apex the proxy refused to
  print). When the solve is still climbing at its envelope, the table says so, and JSON/CSV
  now OMIT `max_ordinate` instead of emitting the truncation height as if it were an apex.
- **The browser terminal's `zero` now has an atmosphere at all** (MBA-1426 items 3-4). Both of
  its solve branches previously ran against the default atmosphere and REJECTED
  `--temperature`/`--pressure`/`--altitude` as unknown flags, while native zero has carried
  them since 0.29.0. It now accepts the full set including `--pressure-type` and
  `--density-altitude` (with the supersede notice riding the output text, since this surface
  has no stderr), feeding both the target-distance and `--from-angle` solves.
- **Terminal parity sweep** (MBA-1426 items 3-5): `--pressure-type` on the terminal's
  `true-velocity`, `estimate-bc`, and `lead`; `--zero-density-altitude` on the terminal's
  trajectory (naming itself, not `--density-altitude`, in the refusal notice); and the
  from-angle output now names the primary crossing, matching native's `primary_crossing`.

### Added
- **`zero --drag-model`** (MBA-1419). The zero command lacked drag-model selection while every
  sibling — including the browser terminal's own zero — had it, so a G7 BC silently ran
  against the G1 reference table. Default `g1` preserves existing behavior byte-for-byte.

## [0.30.0] - 2026-07-26

The theme of this release is reaching every surface: the numbers the engine
already computes now arrive where consumers actually are — bindings that call
the fast path, scripts that parse the calculator subcommands, saved profiles
that carry their own weather, and above all the browser terminal, which gains
the release's two headline features on the same bytes as native.


### Fixed
- **The browser build now emits `zero_angle_degrees` in JSON** (MBA-1402 parity). 0.29.0 added
  the solved auto-zero angle to native's table, JSON and CSV, but the WASM build shipped it in
  the text banner only — so a consumer parsing the browser JSON could not read back the angle the
  same run had just printed. Reported against a real 0.29.0 WASM build. Present only when
  auto-zero ran, absent (not null) otherwise, matching native. Note the WASM CSV remains
  structurally different from native's (it has no summary-row form at all), which is tracked
  separately rather than bolted on here.
- **Browser-terminal parity gaps from 0.29.0** (MBA-1418). Three places where the hand-written
  WASM layer quietly disagreed with native. The zero-day `--zero-pressure-type` refusal is now
  disclosed in the terminal (it forced `Absolute` silently; native prints a warning, and the
  browser has no stderr, so it rides the table-only notice block its siblings already use). The
  `recoil` CSV header emitted `velocity_m/s` in metric where native emits `velocity_mps` — the
  imperial spelling already agreed, which is why it survived. And `zero --from-angle` is now
  listed in the terminal help and covered by tests, having worked but been undiscoverable.
- **Pinned what `--pressure-type` means for a `--location` CSV pressure** (MBA-1421). No
  behaviour change: a mode typed on the command line already applied to a CSV-supplied pressure,
  which is the defensible reading — unlike a profile-stored mode (which describes the value the
  profile stored alongside it), a typed mode has exactly one pressure in the run to describe.
  That is now covered by tests and stated in CLI_USAGE instead of being an accident of
  implementation. Note the CSV row selector is `--site`, not `--location-name`.
- **Docs and comments that described behaviour the code does not have** (MBA-1420). The QNH
  section of CLI_USAGE said a saved profile's `pressure_reference` "round-trips with the
  profile", which oversold it: the field round-trips through the profile file but is never
  applied to a solve. `--plot`'s help and its code comment both described two panels; it renders
  four (drop, drift, velocity, energy). A `recoil.rs` comment showed arithmetic that does not
  reproduce its own cited figure (752122.5 + 63877.5 is 816000, not 816001, and the shown steps
  give 30.161 ft-lb, not the 30.22 the SAAMI document states) — the pinned test value was always
  correct. The `zero --from-angle` handoff is now documented with its preconditions: a recovered
  range reproduces the original zero only under the same wind, bore height, and zero-day
  atmosphere. And a comment now records which of `atmosphere` and `inputs.pressure` is
  authoritative after the QNH reduction, since the two differ and only one reaches the solve.
- **`--density-altitude` out-of-range errors now name the flag** (MBA-1420). An extreme value
  drove the pressure inverse negative and surfaced as `atmosphere.pressure must be finite`,
  pointing at a field the user never typed; NaN surfaced as a temperature error. The flag now
  carries its own wide bound (-5000 to 120000) and fails naming itself.
- **`zero --from-angle` now says which crossing `zero_range` is** (MBA-1419). A bore angle
  generally crosses the line of sight twice, and the single `zero_range` value is
  far-when-present-else-near — a consumer reading it alone could not tell which of two valid
  answers it received. JSON gains a `primary_crossing` key (`"far"` or `"near"`) and CSV a
  matching row. The diagnostics solve envelope is also floored at the distance the crossing
  search itself covers, so a near-only fallback no longer sizes the follow-up solve off a very
  short near zero. Nothing was silently wrong before this; the rule was documented and both
  crossings already printed.
- **solve-json v1 rejects projectile values that cannot describe a projectile** (MBA-1413).
  `projectile.mass_kg`, `diameter_m`, `length_m` and `ballistic_coefficient` now carry physical
  bounds and return a typed `invalid_value` error with the exact JSONPath. Found by fuzzing,
  which got the engine to accept and solve a bullet weighing 1.1e-66 kg. The visible symptom was
  narrower — at that magnitude the request did not survive a JSON round trip, breaking the
  protocol's stability invariant — but the real defect was accepting the number at all. The
  bounds are enormous (1 mg to 100 kg, 0.1 mm to 1 m), so no real load is affected.
  `rifle.muzzle_velocity_mps` and `shot.max_range_m` are deliberately left unbounded: the MCP
  server documents a split where a structurally valid but unsolvable request returns a tool
  error rather than a protocol error, and bounding those would reclassify it.
- **Input conditioning now reaches every entry point into integration** (MBA-1415). The BC
  reference-standard conversion, the SI-derived imperial fields, and the powder-resolved muzzle
  velocity were applied only in `TrajectorySolver::new`. `fast_integrate` and
  `fast_integrate_with_segments` are public and are called directly by the Python binding, so
  those consumers silently bypassed all three: set a conditioned field, get no error and no
  effect. All three now live in one idempotent `BallisticInputs::normalize_for_solve`, called by
  the constructor and both fast entry points. Latent rather than live — no shipped binding
  exposed the affected field yet — but this is the third instance of the shape (MBA-1296,
  MBA-1356), so it is fixed structurally and pinned by a cross-entry-point parity test.

### Changed
- **printpdf 0.10 → 0.12.4.** PDF dope cards are now self-contained: 0.10 emitted no font
  resources, no `/Encoding` and no `/ToUnicode`, leaving text to whatever the viewer defaulted
  to; 0.12 embeds subset fonts with a ToUnicode map, so a card renders identically everywhere
  and stays searchable and copyable. **The cost is file size** — a sample dope card goes from
  ~6 KB to ~836 KB, which is the embedded font data. `default-features = false` is preserved, so
  the Linux-only `mmapio`/`rust-fontconfig` chain that breaks the BSD targets stays out.

### Added
- **Density altitude reaches the zero surfaces** (MBA-1422): `zero --density-altitude`, and
  `trajectory --zero-density-altitude` for declaring a zero-day density altitude alongside the
  existing `--zero-pressure`/`--zero-pressure-type`. MBA-1366 scoped the flag to `trajectory`
  only, so a shooter carrying conditions as a density altitude could not solve a zero the same
  way they solve a trajectory. Precedence matches the shot-day rule: DA supersedes altitude and
  pressure, an explicit temperature still wins, and the pressure mode is refused with a notice
  because DA leaves it no value of its own to describe.
- **`trajectory --saved-profile` now loads a profile's atmosphere** (MBA-1417). `profile save` has
  always stored temperature, pressure, humidity and altitude — and since 0.29.0 `pressure_reference`
  and `density_altitude` — but the trajectory path loaded none of them, so a profile carried its
  ballistics and silently dropped its conditions. They now load as a set, with per-value precedence
  CLI flag > `--location` CSV > profile > standard. **If you have profiles that stored a
  non-standard atmosphere, runs against them will change** — that is the fix, but re-baseline
  before relying on it. Profiles that never set an atmosphere are byte-identical, pinned by a test.
  The stored pressure mode applies only when the profile's own pressure value is in use, and a
  stored density altitude only when the run supplies no pressure or altitude of its own.
- **`--pressure-type` now works on every subcommand that accepts `--pressure`** (MBA-1416):
  `estimate-bc`, `true-velocity`, `plan-truing`, `mpbr`, `come-ups`, `lead`, `wind-card`,
  `stability`, `range-table` and `compare`. These ten previously accepted a pressure and silently
  treated it as absolute station pressure, so a weather-report barometer value entered at
  elevation was wrong by the ISA reduction on every command except `trajectory` and `zero`. The
  mode reduces against each command's own `--altitude`. Omitting it is exactly `absolute`, so
  existing invocations are byte-identical — pinned by a test per command, alongside one asserting
  the flag actually reaches the physics rather than merely parsing.
- **`ballistics drag-curve`** (MBA-1424) prints a built-in reference drag function as
  `(Mach, Cd)` data in table, CSV, or JSON form, for all nine models (G1/G2/G5/G6/G7/G8/GI/GS/
  RA4). Points come out verbatim from the table — no resampling — so a consumer charts exactly
  what the solver interpolates rather than a re-vendored copy that drifts. Note the tables do not
  share a Mach domain: most run to Mach 5, while GS and RA4 stop at Mach 4. Library callers can
  use `drag::reference_drag_table`. These are the public-domain Aberdeen/BRL functions as
  tabulated in McCoy, plus the British RA 1929 function. Available in the browser terminal too
  (MBA-1426), where native and WASM emit **the same shared formatter's bytes** — the sharing is
  deliberate, so the two surfaces cannot drift the way the recoil CSV header once did.
- **`trajectory --with-drag-coefficient`** (MBA-1423) adds a `drag_coefficient` key to each
  point of `--full` JSON. This is the projectile's *own* Cd — the reference-table value scaled
  by the form factor `SD / BC` — not the G-model curve, which would be identical for every
  bullet sharing a drag model. A segmented BC therefore shows its band steps, and a custom
  drag table passes through unscaled. Covers only the speeds actually flown, and pairs Cd with
  the station speed of sound the document already reports Mach against. Off by default: JSON
  without the flag is byte-identical to 0.29.0. Mirrored in the browser terminal's `-o json`
  (MBA-1427) — the build the requester of this feature actually runs — reading the same
  solver-annotated value rather than re-deriving it.

## [0.29.0] - 2026-07-26

The theme of this release is inputs that mean what the shooter means: several
values you can already type were being silently reinterpreted, and several
flags did nothing without saying so.

### Changed
- **`trajectory --auto-zero` output now includes the solved zero angle**
  (MBA-1402) on the table, JSON, CSV and browser-terminal surfaces. This is a
  deliberate, user-visible change to a pre-existing flag: if you parse
  `--auto-zero` output, expect the new line/key/column.
- `--adjustment-unit` now warns when it cannot affect anything (MBA-1414). On
  `trajectory` it reaches only the mover Ring column (`--target-speed`) and the
  PDF dope card (`-o pdf`); supplying it with neither used to be silent.

### Added
- Declare which reference atmosphere a BC is corrected to (MBA-1365):
  `--bc-reference icao|army-standard-metro`. Many Sierra, Hornady and Barnes
  BCs are Army Standard Metro referenced, which reads about 1.8% too little
  drag if fed in unconverted. ICAO remains the default and is unchanged.
- Enter a sea-level (QNH / weather-report "barometer") pressure and have it
  reduced to station pressure (MBA-1397): `--pressure-type absolute|qnh`, plus
  `--zero-pressure-type` for the zero day. Typing a QNH value at elevation and
  having it treated as station pressure was a classic source of vertical error.
- Carry conditions as a single density altitude (MBA-1366):
  `--density-altitude`, the entry mode Shooter, Nosler, AB Analytics, Ballistic
  AE and TRASOL all support. Implemented by back-solving an ISA-equivalent
  atmosphere, so Mach, lapse rate and segmented-atmosphere behaviour are all
  preserved. It supersedes `--altitude`/`--pressure`; an explicit
  `--temperature` still wins, with the pressure re-solved so the same density
  altitude is reproduced. The `DA`/`DENSITY_ALTITUDE` CSV columns now work.
- Correct a downrange chronograph reading back to true muzzle velocity
  (MBA-1377): `--chrono-distance`. Most chronographs read 10-15 ft out.
- Recover the zero range a stored bore angle implies (MBA-1402):
  `zero --from-angle`. A bore angle generally implies TWO zeros — the same
  relationship that makes a 25 yd and a ~300 yd zero the same angle — so both
  the near and far crossing are reported.
- `recoil` and `power-factor` calculators (MBA-1372), using SAAMI's own recoil
  formulae and published USPSA/IDPA/SASS thresholds.
- Velocity and energy panels on `trajectory --plot` (MBA-1394), alongside drop
  and drift.
- Adjustment units on `wind-card`, `lead`, `range-table` and `compare`, plus
  independent per-axis selection via `--windage-unit` (MBA-1410).

### Fixed
- `--windage-unit moa` with `--adjustment-unit clicks` printed whole clicks
  under an MOA header on `range-table` and `compare` (MBA-1410).
- `come-ups --windage-click-value` was inert and silent; it now warns
  (MBA-1410). The PDF dope card no longer prints clicks with a trailing `.0`.

## [0.28.1] - 2026-07-25

### Fixed
- Inclined zero solves work again (MBA-1412): since 0.25.0, any nonzero
  `shooting_angle` made `calculate_zero_angle_with_conditions` (and every
  surface behind it — bindings, browser terminal, FFI, CLI) fail with "Zero
  angle did not converge". Zeroing now solves a level rifle (`SightLine`
  contract, matching the cant doctrine); solve-json v1's documented
  world-vertical zero contract is unchanged (`WorldVertical`).
- Browser-terminal `lead` honors `--cd-scale` on loaded custom drag decks
  (previously applied the deck but silently ignored the scale) (MBA-1411).
- Browser-terminal BC5D coercion warnings survive the solve error path
  (previously lost on failures).
- `generate-bc-segments` warns (once) when a non-G1/G7 family is coerced to
  G1, matching the other auxiliary lookups.
- BC-fit reporting labels the actual drag family (G2/G5/GI/GS/RA4) instead of
  a `G?` wildcard, and `estimate-bc --drag-model` accepts (and documents) any
  single family.
- The `--cd-scale` pairing error only suggests `--bc-adjustment` on commands
  that have that flag.

### Added
- Truing validity windows (MBA-1405): the truing report prints the
  MV-calibration window (90-100% of the Mach 1.2 crossing distance), warns
  per observation outside it, prints cause-aware notes when no window exists
  (supersonic throughout vs never supersonic), and cross-references
  `plan-truing`; the `dsf` verb prints the DSF window (at or beyond 90% of
  the Mach 0.9 crossing). Browser terminal in byte-parity lockstep; truing
  JSON gains additive `mv_window_start_m`/`mv_window_end_m` (null when
  absent). `TrajectoryResult` gains additive labeled crossing fields
  (`mach_1_2_distance_m`/`mach_1_0_distance_m`/`mach_0_9_distance_m`).
- Browser-terminal DSF parity (MBA-1411): repeatable `--dsf-point MACH:DSF`
  on `trajectory` passes a per-call table (no profile storage in the
  terminal), validated by the engine, applied drop-only with the native note.

### Performance
- Velocity-band BC transition boundaries are computed once per segment table
  instead of per integration step (no numeric change).

## [0.28.0] - 2026-07-24

### Breaking
- `wez::compute_wez` gained a positional `cd_scale` parameter (MBA-1356).
- `TrajectoryParams` gained a required `cd_scale` field — external constructors
  must set it (`1.0` = previous behavior) (MBA-1356).
- `BallisticInputs` gained a public `cd_scale` field, breaking exhaustive
  struct literals (soften with `..Default::default()`) (MBA-1356).

### Added
- Turret adjustment units (MBA-1355): `--adjustment-unit smoa|iphy|clicks` on
  trajectory/come-ups (native + browser terminal), suffixed click graduations
  (`0.25moa`, `0.1mil` — bare numbers are an error), whole-click display
  rounding (ties away from zero), unit-suffixed column headers, new
  `adjustment` library module. Follow-up for remaining commands and per-axis
  units: MBA-1410.
- `.drg` drag-file support (MBA-1409): `--drag-table` on trajectory,
  monte-carlo, and zero accepts QuickTARGET-style `.drg` decks; `(cd, mach)`
  vs `(mach, cd)` column order is auto-detected, with a hard "ambiguous
  columns" error (and CSV workaround hint) when detection cannot decide.
- Real G2, G5, GI, and GS reference drag tables plus the new RA4 model
  (MBA-1386): the native CLI now accepts the full nine-family `--drag-model`
  set; FFI adds additive `bc_type` slot 8 for RA4; six new stderr warnings
  cover the remaining G1/G7-only auxiliary lookups. This retires 0.27.1's
  G1-fallback notes ("real tables remain future work" no longer applies).
- `--cd-scale` whole-curve drag multiplier for custom decks (MBA-1356) on
  trajectory, monte-carlo, and zero (native + browser terminal), with a
  [0.5, 2.0] plausibility warning and a pairing error without `--drag-table`;
  FFI adds additive `_scaled` export variants.
- Mach-keyed DSF truing table (MBA-1357): new `dsf` verb derives drop-scale
  factors from observed drops (staging gates steer supersonic observations to
  muzzle-velocity truing first), stores up to six points per saved profile
  (supersede within 0.05 Mach, `profile save --clear-dsf` to reset), and
  trajectory/come-ups auto-apply the table as a strictly drop-only
  post-processing correction (velocity/energy/time outputs unchanged;
  table-format-only "DSF table active" note). New `truing_dsf` library
  module; profile field is additive (older profiles load unchanged). Browser
  terminal parity is tracked as MBA-1411.

### Changed
- Numeric shift: `-d g2|g5|gi|gs` now solve against the real reference tables
  (previously a G1 approximation) — affects library, browser terminal, and
  FFI consumers using those families (MBA-1386).
- Numeric shift: profile/CSV `drag_model` strings `G6`/`G8`, previously
  warn-coerced to G1 on the native CLI, now run real G6/G8 physics
  (MBA-1386).
- Numeric shift: velocity-band BC transitions are smoothstep-blended at band
  boundaries (margin = min(50 fps, 25% of the narrower adjacent band)), so
  banded-BC trajectories are continuous across band edges; mid-band values
  are unchanged (MBA-1404).
- Come-ups lead column emits a `lead_smoa` JSON key and the Ring header
  carries its unit (`Ring(mil)`) under the default and `--target-speed`
  paths (MBA-1355).

## [0.27.1] - 2026-07-19

### Added
- Truing experiment design (MBA-1346): new native `plan-truing` command and
  `truing_plan` library API choose an exact-size, minimum-separation-compliant set of
  target ranges from an explicit candidate list/grid. The deterministic
  exhaustive/greedy-exchange optimizer reuses batched production-solver Jacobians,
  reports sensitivity, conditioning, singular values, weak-axis uncertainty,
  station information gain, and rejected/unreachable candidates, and returns an
  honest MV-only recommendation when the available facility cannot identify BC.
- Uncertainty-aware MV/BC truing (MBA-1353): opt-in known-1σ observation weighting,
  per-reading sigma overrides, explicit independent MV/BC priors, a constrained
  weighted joint MAP, local-Gaussian covariance/95% parameter intervals/correlation,
  effective degrees of freedom, and propagated model/future-observation drop bands.
  Approximation failures and weak/prior-dominated identification are structured and
  visible; the legacy point-estimate path/schema remains unchanged when uncertainty
  is not requested.

### Fixed
- Restored the MBA-1346/MBA-1353 truing analysis features (plan-truing command,
  uncertainty-aware true-velocity, truing_plan/truing_uncertainty library
  modules) whose implementation had not been committed; recovered and
  validated against their surviving test suites (884-test baseline).
- FFI: `ballistics_calculate_trajectory_with_drag_table` (and the zero-angle
  variant) now reject custom drag tables longer than
  `MAX_FFI_DRAG_TABLE_LEN` (4096 rows) instead of attempting unbounded
  allocations from a caller-supplied length (MBA-1407).
- Truing: the remaining drifted grain-to-kg literals (including the recovered predict_many_in_unit site) now use the canonical
  `constants::GRAINS_TO_KG` (~1.5e-7 relative correction, invisible at output
  precision; completes MBA-1327/MBA-1333) (MBA-1408).
- WASM terminal: `--auto-zero` no longer inherits the shot's Coriolis
  conditions (latitude/azimuth), matching the native CLI's zero solve
  (fix-half of MBA-1384; zero-day opt-in flags remain future work).
- Drag models: requesting a family without a dedicated table now warns
  instead of silently using G1 — native CLI profile/CSV strings other than
  G1/G7 warn on stderr; the browser terminal prints a note for G2/G5/GI/GS
  (fix-half of MBA-1386; real tables remain future work).

## [0.27.0] - 2026-07-18

### Added
- `powder` command (MBA-737): resolve the powder-temperature-adjusted muzzle velocity
  without running a trajectory — linear fps-per-degree model or a measured
  `--powder-temp-curve` (clamped interpolation, overrides linear), `--sweep
  START:END:STEP` velocity ladders, optional muzzle energy via `-m/--mass`, and
  table/json/csv output. Same command in the WASM terminal. The physics is one shared
  implementation (`resolve_powder_adjusted_velocity`, now public with
  `interpolate_powder_temp_curve`): the solver's inline powder resolution was extracted
  to it, so the command prints exactly what the trajectory/lead solvers fly. NOTE:
  `powder` always applies the linear model; `trajectory`/`lead` still gate theirs
  behind `--use-powder-sensitivity` (a curve applies there unconditionally).
- WASM terminal: `trajectory --plot` (MBA-1337) — the native terminal charts (braille
  or ascii, drop + lateral drift vs range) render in the browser terminal;
  `terminal_plot` moved into the library unchanged.
- WASM terminal: full `true-velocity` command (MBA-1343) — single-observation truing
  AND the multi-observation `--observed RANGE:DROP` joint MV+BC calibration, with
  table/json/csv output character-identical to the native CLI (multi-obs JSON floats
  may differ in the last ~3 of 17 significant digits across ISAs). The truing core
  moved to a new `ballistics_engine::truing` module.
- WASM terminal: `monte-carlo --wez` (MBA-1343) — the full Weapon Employment Zone
  sweep (rect/circular targets, wind-call error in quadrature, seeded per-step MC,
  variance attribution) with summary/statistics/full output byte-identical to native.
  The WEZ compute moved to a new `ballistics_engine::wez` module; the per-step seed
  (reproducibility contract) lives in the library.
- Truing quality/robustness (MBA-1337): quality bands now judge a mil-equivalent RMS
  so the verdict no longer changes with `--drop-unit`; identifiability diagnostics
  differentiate in mil space; the MV-only convergence flag is reported instead of a
  hardcoded `true`; exactly-determined fits (observations == fitted parameters) say so
  instead of reading "excellent".
- MCP server hardening (MBA-1337): fractional JSON-RPC ids rejected (integral floats
  like `2.0` still accepted); `engine_info` enforces its advertised
  `additionalProperties: false`; requests before `initialize` are rejected with
  `-32002` (ping exempt).
- `solve-json` v1: named cross-interface conformance fixtures (MBA-1309).
- Docs: units-by-output-surface reference table in CLI_USAGE (native world-frame JSON
  vs table/CSV deflection vs solve-json vs the WASM terminal's `drop_inches`/`drop_cm`
  keys), plus the default-bore-height (60 in vs 1500 mm) and mover-ring unit notes.
- `compare` command (MBA-735): side-by-side multi-load comparison. Repeatable
  `--load "NAME:DRAG:BC:MASS:VELOCITY[:DIAMETER]"` specs (2-8 loads, mixable with
  `--profile`), each load zeroed independently at the shared `--zero-distance`, then run
  through identical wind/atmosphere. Table output shows per-load drop/drift/velocity per
  range; JSON adds energy, time of flight, zero angles, and per-row deltas vs load #1;
  CSV emits one sanitized column group per load. Saved-profile loads carry their
  velocity-BC segments and custom Cd(Mach) drag curves into both the zeroing and the
  trajectory runs (tagged in the table legend and flagged in JSON) — the range-table
  scalar-BC caveat does not apply to `compare`.

### Changed
- WASM terminal: the new `true-velocity` and `monte-carlo` handlers reject bare
  (non-flag) tokens and value-less flags with clear errors, matching native clap —
  previously such input was silently ignored, which in multi-observation truing could
  fit fewer observations than the user supplied (MBA-1343 review).
- Bin-only dependencies (clap, clap_complete, csv, dirs, strsim) moved behind a
  default-on `cli` feature (MBA-1331); the `ballistics` binary declares
  `required-features = ["cli"]`. Plain builds and `cargo install` are unchanged;
  lib-only consumers can drop the five with `default-features = false`. NOTE any
  `--no-default-features` build that needs the BINARY must add `--features cli` or the
  bin target is silently skipped.
- WEZ dominant-source labels are now the snake_case spellings (`wind_call`, `mv_sd`,
  `other`) on every surface (MBA-1337); the summary table and statistics CSV
  previously used display spellings ("wind call", "MV SD", "other/group"). The
  `-o full` JSON contract is unchanged.

### Fixed
- WASM terminal: `--auto-zero` with a nonzero `--shooting-angle` no longer fails
  ("Zero angle did not converge … not bracketed") or bakes the incline into the zero
  (MBA-1344) — the zero solve now runs on a level range like the native CLI, so the
  rifle's zero is independent of the shot's slope and cant.
- The drag-table CSV fallback loader no longer silently loses the first data row of a
  headerless file (a side effect of the old csv-crate headers mode), and tolerates
  quoted fields, stray non-UTF-8 bytes, and bare-CR line endings (MBA-1331).

## [0.26.0] - 2026-07-17

### Changed
- **BREAKING (MBA-1339):** the native CLI `--bore-height` flag now takes **inches** in
  imperial and **millimetres** in metric (previously feet / metres), unifying it with
  `--sight-height` and the WASM CLI's `--muzzle-height`. Defaults are unchanged
  (60 in / 1500 mm = 5 ft / 1.5 m), so any run that does not set `--bore-height` is
  byte-identical — but a run passing e.g. `--bore-height 5` now means 5 inches, not 5 feet.
  Both surfaces now accept both flag names: native `--bore-height` gains a `--muzzle-height`
  alias and the WASM `--muzzle-height` gains a `--bore-height` alias, with identical units
  and defaults on each.
- Removed the unused `rayon` dependency (MBA-1332). No code referenced it; downstream
  builds shed the transitive dependency tree.
- Internal: all 57 duplicated kg-scale grain-conversion literals now reference
  `constants::GRAINS_TO_KG`, enforced by the constants-guard test (MBA-1333). The value
  was exact and internally consistent everywhere, so trajectory output is unchanged.

### Added
- Fallible segmented-wind construction and raw integration APIs (MBA-1338):
  `wind::WindSegmentError` — a typed validation error carrying the caller's segment
  index, the offending field, and the violated rule — plus `WindSock::try_new`,
  `TryFrom<Vec<WindSegment>> for WindSock`, `try_integrate_trajectory`, and
  `try_solve_trajectory_rust`. Checked APIs reject non-finite or negative `speed_kmh`,
  non-finite `angle_deg`, non-finite or non-positive `until_m`, and non-finite
  `vertical_mps` **before** sorting, precomputation, or producing any trajectory points.
  `wind::validate_wind_segments` is now public. The existing infallible signatures are
  unchanged and documented as legacy/unchecked entry points; their error text is
  byte-identical to previous releases.
- WASM tests for `--print-bc-segments` table-gating and `lead -o` invalid-value rejection.

### Fixed
- WASM (MBA-1294): the auto-zero "Rifle zeroed at …" banner is now table-only; `-o json`
  and `-o csv` output stay pure machine payloads. The native "non-finite state" integration
  error now names the likely cause (extreme bore/muzzle height → air density) and points to
  `--altitude`.

## [0.25.2] - 2026-07-16

### Fixed
- Build: `printpdf` is now depended on with `default-features = false`, dropping its
  default `html` feature. That feature was the sole path to `azul-layout` →
  `rust-fontconfig` → `mmapio`, whose `MAP_LOCKED` usage is Linux-only and failed to
  compile on every BSD target (`cannot find value MAP_LOCKED in crate libc`). This had
  broken FreeBSD/OpenBSD/NetBSD binary builds since the printpdf 0.7 → 0.10 bump. The
  `pdf` feature still generates dope-card PDFs via core printpdf + `allsorts-azul` font
  embedding — unchanged output. As a side effect the `azul-*`, `rust-fontconfig`, and
  `mmapio` transitive subtree is removed from **all** targets, slimming build times and
  binary size. No physics, API, or numerical-output change; PDF export is byte-compatible.

## [0.25.1] - 2026-07-16

### Added
- WASM `clearDragTable()`: unload a custom drag table previously installed via
  `loadDragTable()`, reverting every `trajectory`/`zero`/`lead`/`monte-carlo` run to the
  standard G1/G7 + BC drag. The exact inverse of `loadDragTable` — it lets a single engine
  instance compare a G7-BC solve against a measured Cd curve (CDM) without a second instance
  (`load → solve CDM → clear → solve G7`), the same load/clear pattern `clearWindSegments`
  provides for segmented wind. Returns whether a table was loaded; idempotent.

### Fixed
- Build: gate the `criterion` benchmark dependency to non-wasm targets. `criterion` 0.8
  pulls in Rayon, which hard-`compile_error!`s on `wasm32`, which had broken the entire
  `wasm-pack test` harness (every WASM unit and integration test was un-runnable).
  Benchmarks only ever run natively.

## [0.25.0] - 2026-07-15

### Added
- `.a7p` profile import (`profile import file.a7p` — ArcherBC2 format): zero-dependency
  MD5 + proto3 wire reader, full honest mapping report, multi-BC velocity bands into
  profile BC segments, CUSTOM Mach:Cd drag curves end-to-end (profile schema v2, backward
  compatible).
- Mover ring: `trajectory --target-speed` per-point ring column (speed x ToF) in
  table/CSV/JSON (`mover_ring_m`/`mover_ring_mil`), `--adjustment-unit moa` honored;
  target speed bounded [0,300] mph on every surface.
- `lead`: powder-temperature flags (native + WASM); WASM `lead` gains the environmental
  flags (`--temperature`/`--pressure`/`--humidity`/`--altitude`/wind) it never had.
- WASM `loadDragTable(bytes)`: custom Mach:Cd drag curves in the browser, same CSV parser
  as the native CLI, auto-applied to trajectory/zero/lead/monte-carlo.
- Truing v2: `true-velocity --observed RANGE:DROP` (repeatable) — joint MV+BC fit against
  the real forward model with identifiability gating and per-observation residuals.
- WEZ mode: `monte-carlo --wez` — P(hit)-vs-range sweep for WxH targets with
  `--wind-call-error` and per-range variance attribution.
- MCP server: `ballistics mcp` — zero-dependency Model Context Protocol server over stdio
  (tools: solve on the solve-json v1 schema, engine_info).
- solve-json v1: versioned single-solve JSON protocol (library service + `solve-json`
  stdin transport + compatibility lock).
- `trajectory --plot [braille|ascii]`: inline terminal charts of drop and drift.
- Trajectory JSON self-description: top-level `legend` block documenting units and axis
  conventions (x = lateral, z = downrange, yards) — existing keys unchanged.
- Golden physics validation harness (`cargo test --features validation`): versioned
  reference cases (analytic + pinned cross-implementation) with per-source tolerances.
- npm packaging: `scripts/build-npm.sh` produces the publish-ready `ballistics-engine`
  package (resumed from 0.13.4).

### Changed
- Integration divergence guard: `solve()` now returns `Err` for stiff inputs whose
  accepted steps exceed the physical speed budget (previously could return Ok with
  non-physical results, e.g. negative terminal range); result postcondition also rejects
  negative range/time/velocity/energy (MBA-1293).
- Grain<->gram conversions unified on exact SI constants (~1e-7 relative shift in a few
  display paths); a guard test bans drifted literals.
- PDF `--target-speed` now respects `--units metric` (was always mph).

### Fixed
- wasm_tests.rs brace nesting (tests were lexically nested inside one function).
- WEZ baseline solve errors propagate instead of panicking.
- no_std feasibility spike report committed under docs/ (qualified GO).

## [0.22.14] - 2026-07-08

### Added
- `--print-bc-segments` (trajectory command): prints the BC5D-generated
  velocity:BC segment ladder as ready-to-paste `--bc-segment` arguments, in the
  active `--units`. Lets devices that cannot hold the 5D tables (e.g. the WASM
  CLI) run BC5D-equivalent corrections from a transcribed ladder.

### Fixed
- BC5D info line labeled the bullet length "(est)" even when supplied via
  `--bullet-length`/CSV; it now reports the source ("user"/"est") and notes
  that length is not a v2 table lookup axis (axes: drag type, weight, BC,
  muzzle velocity, current velocity).

## [0.22.13] - 2026-07-08

### Fixed

- **CIPM air density ignored humidity.** `calculate_air_density_cipm` formed the water-vapor
  mole fraction by dividing the vapor pressure (hPa) by the total pressure in Pa, making it
  100x too small and returning essentially dry-air density regardless of relative humidity
  (e.g. 15 C / 1013.25 hPa / 50% RH gave ~1.2254 kg/m³ instead of the CIPM-2007 moist value
  ~1.2211 — moist air is lighter than dry air). The vapor pressure is now converted to Pa
  before the division. Added a regression test pinning the result to the reference Python
  implementation (0.1% tolerance) at three temperature/pressure/humidity combinations.

- **Custom drag tables used the wrong retardation denominator.** All three solver paths
  (`derivatives.rs`, `fast_trajectory.rs`, `cli_api.rs`) divided a custom drag table's Cd by
  `bc_value`. A custom curve supplies the projectile's ACTUAL drag coefficient, so the
  physically correct denominator is the SECTIONAL DENSITY in lb/in²
  (`weight_grains / 7000 / diameter_in²`): `Cd_own / SD == Cd_ref / BC`. Trajectories with a
  custom table therefore wrongly scaled with whatever `bc_value` happened to be set. The
  denominator is now the sectional density derived from the bullet's mass/diameter (imperial
  mirror fields, with SI fallback); if both are unavailable it falls back to `bc_value` with a
  one-time warning instead of panicking. New `BallisticInputs::sectional_density_lb_in2` /
  `custom_drag_denominator` helpers; regression test asserts custom-table trajectories are
  invariant to `bc_value` and still differ from the G-model run.

## [0.22.12] - 2026-07-07

### Fixed

- **WASM: `--units metric` (and `-u`) now works.** `run_command` pre-scanned `--units` to
  select the unit system but left the flag in the argument list, and the `trajectory` / `zero`
  handlers' unknown-flag rejection then threw `Unknown flag: --units`. Metric commands were
  therefore unusable from WASM (including metric `--bc-segment`), despite `--help` advertising
  the flag. The handlers now skip `--units`/`-u` (its value is already consumed globally).
  Native CLI was unaffected. WASM-only change.

## [0.22.11] - 2026-07-07

### Added

- **`--bc-segment VMIN:VMAX:BC` — manual velocity-keyed BC segments** (CLI + WASM, repeatable).
  Supply your own velocity-dependent BC ladder directly instead of relying on the auto-estimator
  or a BC5D table: the given BC applies while the bullet's current speed is in `[VMIN, VMAX)`.
  Requested by an external user doing downrange BC work.
  - VMIN/VMAX follow `--units` (fps imperial, m/s metric); converted to fps internally.
  - Keyed to **velocity**, orthogonal to distance-keyed `--wind-segment` — combine both and each
    applies on its own axis. A velocity outside every segment falls back to the base `--bc`.
  - Passing any `--bc-segment` implies `--use-bc-segments` and **overrides** `--bc-table-dir`.
  - WASM: `--bc-segment` accepted by `runCommand`; validation errors thrown as JS exceptions.

### Fixed

- **`--auto-zero` now solves the launch angle with the active velocity-keyed BC** (manual
  `--bc-segment`, `--use-bc-segments`, or a `--bc-table-dir` table) instead of the base `--bc`.
  Previously the native CLI zero-angle solver ignored BC segments, so a segment that changed
  early-flight drag mis-zeroed the shot (it grounded short of the requested zero distance and
  reported wrong drop/range). Now matches the WASM build. (Pre-existing bug, surfaced by
  `--bc-segment`.)
- **`--bc-segment` + `--bc-table-dir` together**: the out-of-segment fallback base BC is no
  longer scaled by the BC5D table's muzzle correction — manual segments are a clean override.

## [0.22.10] - 2026-07-06

### Added

- **BC5D correction tables now usable from WASM (Node/browser).** The 5-dimensional BC
  correction tables (hosted at https://ballistics.tools/downloads/bc5d/) could previously
  only be applied by the native CLI via `--bc-table-dir`, because loading them required
  filesystem access. WASM has no filesystem, so a JS/Node host now fetches the `.bin` and
  hands the raw bytes to the engine:
  - New WASM binding `loadBc5dTable(bytes: Uint8Array)` parses a `bc5d_<caliber>.bin` in
    memory and returns a short summary. `hasBc5dTable()` reports whether one is loaded.
  - Once a table is loaded, any `trajectory` run with `--use-bc-segments` synthesizes
    velocity-dependent BC segments from the table and applies them — the same offline
    parity with the online solver (ClusterBCDegradation + BC segments + weather) that the
    native `--bc-table-dir` path produces. Load a table matching the bullet's caliber.
  - Public library API: `Bc5dTable::from_bytes(&[u8])` (a filesystem-free counterpart to
    `Bc5dTable::load`) and `Bc5dTable::generate_segments(base_bc, drag_type, weight_grains,
    muzzle_velocity_fps)` (the table→`BCSegmentData` synthesis, previously CLI-only).

## [0.22.9] - 2026-07-06

### Fixed / Added

- **`estimate-bc` now fits real dope-card data correctly.** Two defects made it return
  wrong BCs from dope cards (reported by an external user):
  - It hard-coded a fixed ICAO-standard atmosphere with no way to change it, so a card
    measured at a different air density fit to the wrong BC. Added `--temperature`,
    `--pressure`, `--humidity`, `--altitude` (same units as the trajectory command) so the
    fit runs at the conditions the data actually came from.
  - It fit **bore-referenced** (flat-fire) drop, but dope cards are **zeroed** (drop below
    line of sight). A zeroed card has a ~0-drop point at the zero range, which is impossible
    for a flat-fire model and drove the fit to nonsense (a sparse 3-point card pinned both
    G1 and G7 at the sweep ceiling). Added `--zero-range` (+ `--sight-height`): given it,
    drop is fit as drop-below-LOS from a rifle zeroed there — exactly what a dope card
    prints. Omitted, drop stays bore-referenced (unchanged, backward compatible).
  - `estimate-bc` now **warns** when drop data looks zeroed (a point near 0 drop) but
    `--zero-range` wasn't supplied, and **flags a fit as UNRELIABLE** when it runs to the BC
    search limit instead of silently returning a boundary value. G7 fits are capped at a
    physical 0.70 (they were sharing G1's 1.2 ceiling).

  Native CLI (table/json/csv; JSON/CSV gain a `reliable` field) and WASM. Public API:
  `estimate_bc_fit` gains `atmosphere` / `zero_range` / `sight_height` params, and
  `BcEstimate` gains an `at_bound` flag.

## [0.22.8] - 2026-07-06

### Added

- **`estimate-bc` now estimates G1 *and* G7 BCs, and can fit velocity data as well as drop
  data.** Previously the command fit a single G1 BC from a drop curve only. New options:
  - `--drag-model g1|g7|both` (default `both`) — estimate the BC referenced to either
    standard drag model, or both at once. (A bullet's G7 BC is a different number from its G1
    BC — for a boat-tail, roughly half; both are now reported side by side.)
  - `--velocity-data "dist,vel;..."` — fit against a downrange velocity-retention curve
    instead of, or in addition to, drop. A velocity fit doesn't depend on the zero, sight
    height, or launch angle, so it is often the more reliable basis.
  - `--data "dist,drop;..."` on the native CLI too (n-point drop series), alongside the
    existing `--distance1/--drop1/--distance2/--drop2` input (now optional).

  The command prints one row per (drag model × supplied data basis), each with a fit-quality
  RMS. Supplying both a drop series and a velocity series with `--drag-model both` yields all
  four variants (G1/drop, G1/velocity, G7/drop, G7/velocity). Native CLI (table/json/csv) and
  WASM. New public API `estimate_bc_fit` / `BcFitMode` / `BcEstimate`; the existing
  `estimate_bc_from_trajectory` remains as a G1/drop convenience wrapper. Requested by an
  external WASM user.

## [0.22.7] - 2026-07-05

### Changed

- **Dependency updates.** Bumped core dependencies to their current major
  versions. No engine API or physics changes; the native binary, the WASM
  build, and the full test suite are all unchanged and green.
  - `nalgebra` 0.34 → 0.35
  - `rand` 0.9 → 0.10
  - `rand_distr` 0.5 → 0.6
  - `getrandom` 0.3 → 0.4 (the wasm32 `wasm_js` backend)

- **Monte Carlo RNG stream changed (seeded-output note).** `rand` 0.10 revised
  its internal generator, so a given seed now produces a different sequence of
  draws than 0.22.6 and earlier. Monte Carlo *statistical* results — means,
  spreads, confidence intervals — are unchanged, but if you depend on a fixed
  seed reproducing an exact set of simulated shots, those specific values will
  differ from prior versions. This is a one-time shift from the dependency
  update, not a change in the physics.

  (`printpdf` 0.9 was evaluated and deliberately **not** taken: it is a full
  API rewrite that would require rewriting the dope-card PDF layer for no
  user-facing gain, so `printpdf` stays pinned at 0.7.)

## [0.22.6] - 2026-07-05

### Fixed

- **Zero-day atmosphere appeared to have no effect at a short auto-zero.** With
  `--auto-zero 100`, a base command and one adding extreme zero-day atmosphere
  (`--zero-temperature 20 --zero-pressure 20 --zero-humidity 90 --zero-altitude 12000`)
  produced byte-identical output. The atmosphere *was* reaching the zero solve, but the
  zero-angle search converged as soon as the height error at the zero distance was under
  1 mm (~0.037 MOA at 100 yd) — coarser than the small zero-day-density effect there — so
  two very different atmospheres rounded to the same zero angle. Tightened the convergence
  to 0.1 mm (angle tolerance 1e-7 rad), so the effect now resolves even at short zeros. It
  remains physically small (a 100 yd zero is nearly density-independent: ~0.04" at 100 yd,
  ~0.2" at 490 yd for those extreme conditions) but is no longer quantized to zero. This
  also makes the zero angle itself more precise. Reported by an external user.

## [0.22.5] - 2026-07-05

### Added

- **Decoupled powder temperature for the curve, symmetric on shot and zero days.** The
  `--powder-temp-curve` maps *powder* temperature to velocity, but was interpolated at the
  ambient *air* temperature. Powder isn't always at air temperature (warmed in a chamber,
  cooled in a pocket), so velocity and air density now use separate temperatures:
  - `--powder-temp` (now accepts no value / is optional) sets the powder temperature the
    curve is interpolated at on the shot side; it defaults to `--temperature` when omitted.
    (With the linear `--powder-temp-sensitivity` model instead, `--powder-temp` keeps its
    existing "reference temperature" meaning, default 70°F/21°C — the models are mutually
    exclusive.)
  - `--zero-powder-temp` (new) sets the zero-day powder temperature for the curve on the
    `--auto-zero` side, defaulting to `--zero-temperature`. An explicit `--zero-velocity`
    still takes precedence.
  - Air temperature (`--temperature` / `--zero-temperature`) continues to exclusively drive
    air density. Fully backward compatible: with neither flag, the curve is looked up at the
    air temperature exactly as before. Native CLI + WASM; integration tests added.

### Fixed

- **WASM: an explicit `--zero-velocity` was overridden by a shot-day `--powder-temp-curve`
  during the zero solve.** The WASM zero solve cloned the shot inputs (carrying the curve),
  which re-interpolated over the supplied zero velocity. `--zero-velocity` now disables the
  curve for the zero solve, matching the native CLI.

## [0.22.4] - 2026-07-05

### Fixed

- **The WASM command surface now rejects unknown flags instead of silently ignoring
  them.** The hand-rolled WASM argument parser used a catch-all that dropped any
  unrecognized token, so a typo or a flag that isn't wired into the WASM surface looked
  like a successful no-op — making "no error" an unreliable signal that a flag is active.
  Unrecognized `--flags` now return an `Unknown flag: <name>` error, matching the native
  CLI's clap behavior. Applied to all WASM subcommands (trajectory, zero, monte-carlo,
  estimate-bc).

## [0.22.3] - 2026-07-04

### Added

- **MOA support for the PDF dope card (`--adjustment-unit mil|moa`).** The printable
  dope card was MIL-only; its Drop/Wind/Lead columns now render in MIL (default) or MOA,
  with the column sub-headers labeled accordingly. The MIL and MOA paths share one
  converter (`drop_to_adjustment`), and the moving-target lead is computed in the same
  unit. Backward compatible — the default is MIL. (MBA-724)

### Changed

- Unified the dope-card angular conversion on `drop_to_adjustment`, removing the
  now-redundant MIL-only `yards_to_mil` / `calculate_lead_mil` helpers.

## [0.22.2] - 2026-07-04

### Added

- **`--powder-temp-curve`: a measured powder-temperature → muzzle-velocity table.** The
  linear `--powder-temp-sensitivity` model assumes a constant fps/°F, but real powders are
  non-linear (temperature-stable powders flatten; others steepen when hot). This flag takes
  comma-separated `TEMP:VELOCITY` points (e.g. `"40:2620,70:2700,100:2760"`, in °F/fps or
  °C/m·s⁻¹ per `--units`) and interpolates the muzzle velocity at the ambient `--temperature`,
  clamped at the endpoints (no extrapolation beyond measured data). When supplied it
  supersedes the linear sensitivity model. It is data-driven — the shooter enters points they
  actually chronographed — rather than a guessed curve shape, and mirrors the existing
  `bc_segments` interpolation design.
- The curve composes with `--auto-zero`: with `--zero-temperature`, the zero angle is solved
  using the curve's velocity at the zeroing-day temperature (an explicit `--zero-velocity`
  still takes precedence). Wired into both the native CLI and the WASM command surface, with
  integration tests for exact points, interpolation, endpoint clamping, and backward
  compatibility.

## [0.22.1] - 2026-07-04

### Added

- **Zero-day condition overrides for `--auto-zero`.** New optional flags let the zero
  **angle** be solved under the conditions the rifle was actually zeroed in, while the
  trajectory runs under the current shot-day conditions — correctly modeling the point-of-
  impact shift when you sight in on one day/velocity and shoot on another (e.g. a cold vs.
  warm powder temperature drawn from a powder-temp/velocity table):
  - `--zero-velocity` — zero-day muzzle velocity (fps / m·s⁻¹)
  - `--zero-temperature` — zero-day air temperature (°F / °C)
  - `--zero-pressure` — zero-day barometric pressure (inHg / hPa)
  - `--zero-humidity` — zero-day relative humidity (percent)
  - `--zero-altitude` — zero-day altitude (feet / meters)

  Each flag is independently optional; any omitted flag falls back to the corresponding
  shot-day value, so supplying none of them reproduces the previous single-condition
  behavior exactly (verified: zero output diff). Wired into both the native CLI and the
  WASM command surface.

## [0.22.0] - 2026-07-01

A large correctness pass from an adversarial logic/math audit of the whole crate (44
confirmed findings across drag, atmosphere, ground/zero geometry, wind, spin/rotational
physics, Monte Carlo, and cross-surface consistency). This release changes numeric output
for most trajectories — re-validate any downstream reference tables. Highest-impact items
marked ⚠️.

### Fixed

**Drag & atmosphere**
- **⚠️ Ground plane no longer double-counts bore height.** `ground_threshold` was set to
  `-bore_height` while the solver already starts the bullet at a ground-referenced
  `muzzle_height`, so flat-fire shots flew until `2×bore_height` below the muzzle instead
  of 1 — ground-impact range and time-of-flight were overstated (~37%/~45% in a typical
  flat-fire case). Ground is now `y = 0` in all CLI/FFI/WASM/Monte-Carlo call sites.
- **⚠️ Removed a transonic drag-rise double-count.** The G1/G7 table Cd already embeds the
  full McCoy transonic rise; an additional multiplier (up to 2.5×, applied unconditionally
  near Mach 1) was stacking a second rise on top of it, inflating drop and reducing retained
  velocity for any shot touching Mach 0.85–1.2 — and for the entire flight of subsonic loads
  (.22LR, subsonic .300BLK, etc).
- **⚠️ Corrected `CD_TO_RETARD` to the ICAO-referenced value** (`2.08551e-4`, was the Army
  Standard Metro constant `2.049e-4`), matching density normalized to ICAO sea level
  (1.225 kg/m³). Drag was uniformly ~1.75% low for any ICAO-referenced BC.
- **Mach number and air density now use the same resolved atmosphere.** Speed-of-sound was
  computed from the raw input temperature while density used the ICAO-lapse-resolved
  station temperature at `--altitude`, so drag was evaluated at the wrong Mach for
  altitude shots with default atmosphere (a few percent error near transonic).
- **Miller Sg density correction, and the fast/Monte-Carlo Mach lookup, now use the same
  resolved station atmosphere** instead of the raw (often default sea-level) input —
  affects stability classification, spin drift, and Magnus at altitude.
- Moist-air speed-of-sound and CIPM-2007 enhancement/compressibility coefficients corrected
  (were using a specific-humidity coefficient with a mole fraction, and hPa where the CIPM
  constants expect Pa); both errors were small (<1.5%) but real.
- Magnus moment coefficient is now continuous at Mach 1.2 (was a 33% discontinuous jump
  between the transonic and supersonic branches).

**Zeroing & geometry**
- **`zero` subcommand now zeroes to the line of sight**, not the bore line — was ignoring
  `--sight-height` entirely (~1.9 MOA error at typical sight heights).
- **`--auto-zero` now solves with the user's actual drag model and atmosphere**, not a
  hardcoded G1/ISA-sea-level zero — a G7 auto-zero previously struck several inches off
  the intended zero distance.
- **`sight_adjustment_moa` sign fixed** (was subtracting the sight-height correction instead
  of adding it — told users to dial the wrong direction).
- **`point_blank_range` fixed** — was reading the lateral (always-zero) axis with a
  bore-referenced threshold; now downrange, referenced to the line of sight.
- **`true-velocity` drop formula no longer double-counts barrel elevation** and no longer
  flips the sight-height sign (was up to +11% effective-velocity error).
- **`--shooting-angle` (inclined fire) is now applied** — previously accepted by every
  surface (CLI/FFI/WASM) and by the low-level fast/library-binding integration path, but
  read by no solver; gravity is now rotated into the shot-aligned frame everywhere,
  including `fast_integrate_with_segments`.
- Trajectory `bullet_length` now honors `--bullet-length` instead of a hardcoded 4.5-caliber
  estimate, so stability/spin-drift/aerodynamic-jump match the `stability` subcommand for
  the same bullet.

**Monte Carlo**
- **CEP is now the median target-plane radial miss** (was `range_std_dev × 1.1774`, off by
  up to ~100×).
- **Fell-short samples are no longer misclassified as hits** — a downrange shortfall was
  being compared against the target-plane hit radius.
- **Vertical angular dispersion is no longer sampled twice** — muzzle-angle jitter and an
  independent "pointing error" of the same magnitude were both applied, inflating vertical
  spread ~41%.
- **`max_range` is now sized to the target**, so simulations no longer silently truncate at
  the 1000 m integrator default on longer shots.
- **FFI and WASM Monte Carlo now use the same ground/bore convention as the CLI** (previously
  only the CLI had a real ground-impact range; FFI/WASM reported the integrator cap with
  zero standard deviation).
- **FFI Monte Carlo now honors its `atmosphere` argument** instead of discarding it and
  running every sample at ICAO sea level.

**Wind**
- Wind beyond the last `--wind-segment` now correctly goes to zero on the shear-enabled fast
  path (was falling back to the first segment's wind).
- `fast_integrate_with_segments` (the library/binding entry point) now actually steps
  through wind segments by downrange distance instead of applying only the first segment
  for the whole flight.

**Cross-surface consistency (CLI vs FFI vs WASM)**
- `estimate-bc` drop values are now inches on both CLI and WASM (CLI was parsing them as
  yards — a 36× unit mismatch).
- `--twist-rate` is mm/turn in metric mode on WASM, matching the CLI (MBA-970).
- Powder-temperature modeling now matches between the native solver and WASM (WASM
  previously used a hardcoded 70°F/21°C reference and ignored `--temperature` entirely).
- `--powder-temp`'s default no longer gets reinterpreted as 70°C in metric mode.
- WASM now sets `ground_threshold` on `trajectory` (was the -100 m library default, a ~3.5×
  disagreement with the CLI on the same command).
- WASM's Drop column (table/JSON/CSV) is now relative to the line of sight instead of the
  bore line.
- WASM's default wind direction is now 0° (headwind), matching the CLI, instead of 90°
  (full crosswind).
- FFI trajectory samples now report real `mach` and `spin_rate_rps` instead of hardcoded 0.0.
- FFI `ballistics_quick_trajectory` drop is now referenced to the sight line, not the bore.
- Metric-mode `--bc-table`/`--bc-table-dir` lookups now convert to the tables' native
  inches/fps units instead of feeding them mm/m-s.
- `--bc-adjustment` now actually affects the trajectory when a `--bc-table` is also
  supplied (previously affected only the displayed BC).
- Metric-mode PDF dope cards now convert to the card's imperial fields instead of writing
  raw metric values under imperial labels.
- Density-altitude on the PDF dope card no longer applies the 120 ft/°C rule to a Fahrenheit
  delta (was overstating the temperature correction ~1.8×).
- `monte-carlo` help text now documents per-`--units` values instead of claiming SI
  regardless of the active unit system.

**Numerical**
- `fast_integrate`'s `FastSolution::sol()` no longer returns NaN when queried at its own
  reported event time (was pushing a duplicate final (time, state) sample).
- The sampled-trajectory `Apex` flag is no longer placed on the first sample for flat or
  descending shots that never rise above the muzzle.

### Performance
- Speed-of-sound/temperature/pressure are now resolved once per trajectory solve and
  threaded through drag and Magnus calculations, instead of being re-resolved (including a
  vapor-pressure polynomial) on every RK4/RK45 stage.

## [0.21.5] - 2026-06-27

Two monte-carlo correctness fixes (MBA-967, MBA-971).

### Fixed
- **monte-carlo "Mean Range" is now meaningful and target-independent (MBA-967).**
  Simulations used `BallisticInputs::default()` (muzzle_height 0, ground_threshold -100 m)
  so each sim flew to the integrator's range cap instead of a real ground impact — "Mean
  Range" reported the cap (~1000 m), not the trajectory's ground-impact range. And a
  per-sample `max_range < target_distance` skip tied the range statistic to
  `--target-distance`. MC now uses the same bore-height/ground convention as `trajectory`
  (1.5 m) and computes range/velocity over all samples, so Mean Range matches `trajectory`
  for the same physics and no longer changes with the target distance.
- **monte-carlo `hit_probability` unified across the CLI and FFI (MBA-971).** The CLI
  counted ground-impact ranges within 1 m of the target (a range-precision notion that read
  0% for any target short of the impact range) while the FFI used a position notion with a
  redundant clause. Both now use a single `MonteCarloResults::hit_probability(radius)`
  method — the fraction of samples landing within the hit radius of the point of aim at the
  target plane. Samples that fall short are recorded as definite misses, so an unreachable
  target correctly yields ~0% (was a spurious ~100%).

### Added
- **`monte-carlo --target-radius` flag** (default 0.3 m, unit-aware) to define the hit zone
  used by hit probability, instead of a hardcoded radius.

## [0.21.4] - 2026-06-26

Ten CLI/correctness fixes surfaced by an adversarial edge-case sweep (MBA-960..966,
968, 969, 970). Two are behavioral changes existing consumers should note:

### Fixed
- **⚠️ Metric mode no longer runs in a near-vacuum (MBA-960/961).** The CLI atmosphere
  defaults (`29.92` / `59.0`) were imperial literals applied before `--units` was parsed,
  so in metric mode they were read as 29.92 hPa (~24 km) and 59 °C — drag ~30× too low,
  impact velocity ~42% high. `--pressure`/`--temperature` are now resolved and validated
  *after* `--units` (per-unit defaults + ranges). **Metric trajectories without explicit
  atmosphere flags now produce different (correct) output than before.** Also fixes the
  `--pressure` validator (was an hPa range applied to imperial inHg: rejected valid `14`,
  accepted an hPa typo like `1013`).
- **⚠️ JSON output now honors `--units` (MBA-962).** The JSON formatter always emitted raw
  SI regardless of `--units` (table/csv were already correct). It now converts to the
  requested units and adds an explicit `"units"` field. **JSON consumers using `--units
  imperial` previously received metric numbers; they now receive imperial.**
- **`--use-powder-sensitivity` now affects the trajectory (MBA-963).** It was a no-op on
  the CLI solve path (the muzzle-velocity adjustment was computed but never applied); the
  per-degree sensitivity delta was also mis-converted. Now wired into `TrajectorySolver`.
- **`spin_drift` summary is consistent with the applied path (MBA-964).** It reported
  `null` while the path silently applied drift from a default 1:12 twist.
- **`--wind-shear-model` is now honored (MBA-965).** The selector was discarded (everything
  ran as PowerLaw) and invalid values were accepted; models are now distinct and validated.
- **Pitch-damping / precession diagnostics are serialized (MBA-966).** `--enable-pitch-damping`
  / `--enable-precession` computed diagnostics that the CLI never emitted; now in JSON.
- **Default RK45 reaches `--max-range` exactly (MBA-968).** It stopped ~2% short (no
  boundary interpolation), disagreeing with Euler/RK4-fixed; the final state is now
  interpolated to the boundary.
- **Time-cap runs are labeled "no impact" (MBA-969).** An upward shot with
  `--ignore-ground-impact` reported a bogus impact at the hidden 100 s integration cap.
- **`--twist-rate` is mm/turn in metric for `trajectory` (MBA-970).** It was read as inches
  regardless of `--units`, so a metric 1:10 twist gave zero stability; now matches the
  `stability` subcommand.

## [0.21.3] - 2026-06-25

### Fixed
- **Direct-atmosphere mode no longer rejected as degenerate (0.21.2 regression).** The
  0.21.2 degenerate-atmosphere guard rejected the legitimate direct-atmosphere tuple
  `(air_density, speed_of_sound, 0.0, 0.0)` because slots 2 and 3 are `0.0` sentinels and
  the guard treated "pressure ≤ 0" as non-physical. The guard now recognizes direct mode
  (real density < 2.0 kg/m³ and speed of sound > 200 m/s with zero pressure/ratio slots)
  and only rejects genuinely non-physical input. Test: `fast_path_rejects_degenerate_atmosphere`
  now also asserts direct mode succeeds.
- **Transonic Mach transitions are now flagged in sampled output.** The trajectory sampler's
  `transonic_distances` was a `Vec::new()` placeholder (a TODO), so no sampled point ever
  received a `MachTransition` flag regardless of trajectory. The Euler / RK4 / RK45 solvers
  now record the downrange distances where the projectile crosses Mach 1.2 (transonic) and
  Mach 1.0 (subsonic), and `add_trajectory_flags` marks the nearest sample at each crossing.
  Test: `transonic_crossing_flags_a_sampled_point`.
- **MBA-717: fast/MC path no longer hardcodes bullet geometry.** `build_inputs` used fixed
  placeholders (0.308" diameter / 1.24" length / 10" twist) because `TrajectoryParams`
  didn't carry the geometry, so spin-drift / Magnus / stability on that path ignored the
  real bullet. `TrajectoryParams` now carries `bullet_diameter` / `bullet_length` /
  `twist_rate`, plumbed from the inputs. (Behavioral impact is small today — the fast-path
  yaw-of-repose has no angular state, so its Magnus/spin-drift is ~0 — but the data is now
  correct for callers that do use it and for future work on that path.)

### Changed
- **MBA-722: humidity-scale convention documented + centralized.** `BallisticInputs.humidity`
  is a 0–1 fraction while `AtmosphericConditions.humidity` is a 0–100 percent (the scale the
  atmosphere density helpers expect) — an easy 100× footgun. Added a `humidity_percent()`
  helper that does the clamped 0–1 → 0–100 conversion, used it at the Monte-Carlo boundary,
  and cross-documented both fields. No numerical change (existing paths already converted).
- **Documented the dual-mode `atmo_params` tuple.** The atmosphere 4-tuple has two modes
  (standard `(alt, temp_c, pressure_hPa, density_ratio)` vs direct `(density, sound, 0, 0)`)
  and slot 3 is a density RATIO that rides in the `humidity` field — an easy footgun. Added
  doc comments at `TrajectoryParams.atmos_params`, `FastIntegrationParams.atmo_params`, and
  the `atmo_is_physical` guard spelling out both modes. Documentation only.

## [0.21.2] - 2026-06-25

### Changed
- **Coriolis is now independent of the advanced-effects umbrella on the fast/MC path.**
  `fast_integrate_with_segments` previously gated its Earth-rotation ω — and spin-drift /
  Magnus — together on `enable_advanced_effects`, so a caller could not request
  Coriolis-only. The ω is now gated on `enable_coriolis` (+ a latitude), and Magnus on
  `enable_magnus`, matching the RK4 solver. A caller can enable Coriolis with
  `enable_advanced_effects = false`. Tests: `fast_path_coriolis_independent_of_advanced_effects`.

### Fixed
- **Degenerate atmosphere no longer reports success.** A non-physical `atmo_params`
  (pressure ≤ 0 or non-finite — typically a unit mix-up, e.g. inHg passed where hPa is
  expected) yielded zero/NaN air density and silently truncated the fast path to a
  single-point stub trajectory marked `success = true`. The fast entrypoints now validate
  the atmosphere up front and return `success = false` for degenerate input. Test:
  `fast_path_rejects_degenerate_atmosphere`.

## [0.21.1] - 2026-06-24

### Fixed
- **Coriolis shot direction on the fast / Monte-Carlo path.** 0.21.0 fixed the RK4
  solver but missed a third Earth-rotation construction site: `fast_integrate_with_segments`
  (the path the Python binding uses) still built ω from `azimuth_angle` instead of
  `shot_azimuth`, so east and west shots were identical there. Now uses `shot_azimuth`,
  matching the RK4 and `fast_integrate` paths — directional Coriolis (Eötvös) is applied
  consistently across all solver paths. Regression test
  `fast_trajectory::tests::fast_path_coriolis_uses_shot_direction`. (This corrects the
  "fast/MC path is still a no-op" caveat noted in 0.21.0.)

### Changed
- **DOWNSTREAM:** the fast/MC path now changes output for Coriolis shots with a non-North
  bearing (north / unset unchanged). The Python binding accepts a `shot_direction` key
  (degrees, 0=N) to drive it; pass it alongside `latitude` + advanced effects.

## [0.21.0] - 2026-06-24

### Fixed
- **Coriolis now responds to shot direction (Eötvös effect).** `--shot-direction` was
  stored but never reached the trajectory solver, so the Coriolis correction was always
  computed as a due-North shot — east- and west-fired shots produced identical results.
  The solver now carries the firing compass bearing in a dedicated `shot_azimuth` input
  (distinct from `azimuth_angle`, the small aiming offset that rotates the launch
  velocity), and both the RK4 solver and the fast/Monte-Carlo path use it for the
  Earth-rotation vector. An east shot now gets the upward Eötvös term (`+2Ω·cosφ·v_east`,
  shoots higher) and a west shot the downward one (shoots lower); lateral drift is
  unchanged. Regression test `coriolis_direction_tests::eotvos_east_higher_than_west`.

### Changed
- **DOWNSTREAM:** numerical output changes for Coriolis shots with a non-North
  `--shot-direction` (previously those were silently treated as North; North / unset is
  unchanged). FFI `FFIBallisticInputs` gains an appended `shot_azimuth` field (radians,
  0=N) — existing field offsets are preserved, but FFI consumers that construct the full
  struct must add it. WASM `runCommand` now accepts `--shot-direction`. The fast/MC path
  still does not plumb latitude/bearing on its own (`build_inputs` hardwires
  `latitude: None`), so directional Coriolis there remains out of scope for this release.

## [0.20.0] - 2026-06-21

Dependency modernization — a coordinated upgrade of the major dependencies. No new
features, CLI flags, or physics; numerical trajectory output is unchanged. The one
observable difference is in Monte Carlo: under the new RNG the per-run sample
*sequence* differs, but the statistical results (mean, std-dev, CEP, confidence
ellipse) are unchanged.

### Changed
- **`ndarray` 0.15 → 0.17** and **`ndarray-npy` 0.8 → 0.10** (upgraded together; the
  drag-table `.npy` loader is unaffected).
- **`rand` 0.8 → 0.9** and **`rand_distr` 0.4 → 0.5**. Monte Carlo uses an unseeded
  RNG, so this only changes the sample sequence, not the statistical behavior.
- **`ureq` 2.12 → 3.1** (online feature). Migrated to the 3.x API; the public error
  mapping (`ServerError(code, body)`, timeout vs. network) and the unbounded
  BC-table read are preserved.
- **`getrandom` 0.2 → 0.3** with the `wasm_js` backend feature (WASM builds).
- CI: `actions/upload-artifact` 6 → 7, `actions/download-artifact` 7 → 8,
  `cross-platform-actions/action` 0.30 → 0.32.

## [0.19.0] - 2026-06-20

Adds downrange-segmented wind to the CLI and WASM, and **corrects the wind-direction
sign on the `cli_api`/`TrajectorySolver` path** (a breaking output change — see below).

### Added
- **Downrange-segmented wind** — wind can now vary along the trajectory (e.g. a muzzle
  reading plus downrange sensor stations).
  - CLI: repeatable `--wind-segment SPEED:ANGLE:UNTIL_DISTANCE` on the `trajectory`
    command. SPEED and UNTIL_DISTANCE follow `--units` (mph & yards imperial, m/s &
    meters metric); ANGLE is degrees in the wind-FROM convention (same as
    `--wind-direction`). Each segment applies from the previous boundary out to its
    UNTIL_DISTANCE; wind is a step function with **zero wind beyond the last segment**
    (a coverage warning is printed when the segments don't reach `--max-range`).
    Segments **override** scalar `--wind-speed`/`--wind-direction`, and are **not
    compatible with `--enable-wind-shear`** (rejected with an error).
  - WASM: `runCommand` accepts the same repeatable `--wind-segment` flag, and the
    `Calculator` gains `addWindSegment(speedMph, directionDeg, untilYards)` and
    `clearWindSegments()`.
  - API: `TrajectorySolver::set_wind_segments(Vec<WindSegment>)` performs a per-step
    downrange lookup via `WindSock`, preserving all solver physics (Coriolis, spin
    drift, aerodynamic jump, zero-finding, full `TrajectoryResult` output). A solve
    with no segments is numerically identical to before. New public
    `wind::parse_wind_segment_str(&str, imperial)`.

### Fixed
- **CLI `--twist-right` can now select left-hand twist.** It was a presence-only flag
  (always true; `--twist-right false` errored), so left-hand twist — and the
  aerodynamic-jump direction reversal it produces — was unreachable from the CLI. It now
  takes an optional value: `--twist-right` / `--twist-right true` = right-hand (default),
  `--twist-right false` = left-hand (the bare flag still works, so existing usage is
  unaffected).

### Changed (BREAKING)
- **Wind direction sign corrected on the `cli_api`/`TrajectorySolver` path.** The scalar
  wind vector was built with the opposite sign to the standard wind-clock convention
  (and to the engine's own `WindSock`, the Monte-Carlo path, and the Python/Ruby
  bindings): `--wind-direction 0` produced a *tailwind* and `90°` drifted the bullet the
  wrong way. It is now correct: **0° = headwind, 90° = from the right (drifts left),
  180° = tailwind, 270° = from the left** — matching `WindSock`/the bindings.
  **Trajectories computed with a non-zero wind direction will change** (head/tail effect
  and crosswind drift direction flip); no change when wind speed is 0. This affects
  **every consumer of the `TrajectorySolver`/cli_api path**: the CLI `trajectory`,
  `wind-card`, `range-table`, and `come-ups` subcommands; the WASM `runCommand` and
  `Calculator`; the C FFI (`FFIWindConditions.direction`, for iOS/Android callers); and
  any direct `TrajectorySolver` user. The Monte-Carlo path and the Python/Ruby bindings
  already used the correct convention and are unchanged. The aerodynamic-jump crosswind sign
  on this path was aligned to match (right twist + wind-from-right → impact up, drift
  left), bringing `cli_api` into agreement with the fast-integrate path. The wind-shear
  path was already sign-aligned with the scalar path and flips with it.
- The `--wind-direction` help text was corrected (previously the inaccurate
  "0=North, 90=East").

## [0.18.3] - 2026-06-19

Extends aerodynamic jump (MBA-959) to the fast-integrate path. Default-off; no change to existing trajectories.

### Added
- **Aerodynamic jump in `fast_trajectory::fast_integrate`** — the fast fixed-step kernel (used by the `ballistics-engine-py` `fast_integrate` binding and the Monte-Carlo path) now applies aerodynamic jump when `enable_aerodynamic_jump` is set, by perturbing the prebuilt launch velocity vertically. New public `fast_trajectory::aerodynamic_jump_launch_offset_rad(inputs, atmo_params)` returns the Litz vertical offset (radians) from the engine's Miller Sg; crosswind is taken from `wind_speed`/`wind_angle` (BallisticInputs convention: 0 = headwind, +90° = from the right). Previously only the `cli_api::TrajectorySolver` (Euler/RK4/RK45) path applied AJ; the fast path ignored the flag.

## [0.18.2] - 2026-06-19

Adds an opt-in aerodynamic-jump effect (MBA-959). Default-off and additive — no change to existing trajectories.

### Added
- **Aerodynamic jump** (`enable_aerodynamic_jump`, default off): the vertical point-of-impact shift a crosswind imparts to a spin-stabilized bullet, applied as a muzzle launch-angle perturbation in the solver. Uses Bryan Litz's estimator `Y = 0.01·Sg − 0.0024·L + 0.032` (MOA per mph of crosswind), fed by the engine's own Miller stability factor (Sg) and bullet length in calibers. Exposed on `TrajectoryResult.aerodynamic_jump`, via the CLI `--enable-aerodynamic-jump` flag, and as the public `aerodynamic_jump::litz_crosswind_jump_moa()`. The jump is purely vertical; direction follows Litz (right twist: crosswind from the right → impact up). The zero is found on the bare bore, so the jump appears as an additive POI shift rather than being absorbed by the zero. Most accurate near Sg ≈ 1.75 (Litz regression validity).

### Notes
- The legacy heuristic `aerodynamic_jump::calculate_aerodynamic_jump` is retained for backward compatibility but is superseded by the Litz estimator and is no longer used by the solver.

## [0.18.1] - 2026-06-18

Two follow-up fixes after 0.18.0. Neither changes trajectory output.

### Fixed
- **BCCR drag-correction loader** now verifies the stored CRC32 (a standard IEEE/zlib CRC over the data section) instead of reading and discarding it — corrupt-but-in-range files are rejected with `ChecksumMismatch` instead of loading silently. Gated on a non-zero stored checksum so older checksum-less files still load (MBA-953).
- **Precession/nutation angular diagnostics** — corrected four dimensional errors: the precession and nutation frequencies are now rad/s via the standard epicyclic form `φ = (Iₓp/2Iy)[1 ± √(1 − 1/Sg)]` (with the dimensionless Miller stability factor), and the yaw no longer random-walks. Diagnostic-only — these feed only the opt-in `max_yaw_angle` / `max_precession_angle` outputs (`--enable-precession-nutation`); no trajectory change (MBA-941).

## [0.18.0] - 2026-06-18

A cross-solver consistency and physics-correction pass (JIRA MBA-938..958). 17 commits since v0.17.0; build and full test suite (210+) green. Several changes correct real bugs that **shift numerical results** on the Coriolis, transonic/subsonic drag, spin-drift-at-altitude, and WASM-zero paths — see Changed and validate against a reference before deploying downstream.

### Fixed
- **Coriolis deflection direction** — corrected to the physical `-2 Ω×v` with the right lateral ω sign; a Northern-hemisphere shot now drifts right (was left), validated vs py_ballisticcalc. The fast/Monte-Carlo path (used by the Python/Ruby bindings) applied no Coriolis at all and now matches the default solver to ~1%.
- **Transonic drag resolution** — the engine silently used a coarse 21-point G1/G7 fallback (a runtime loader looked for a directory that never exists at runtime); the high-resolution 79/84-point tables are now baked in via `include_str!`. Transonic drop error vs py_ballisticcalc fell from +43" to +3" at 1300 yd.
- **Custom drag tables** (`custom_drag_table`) are now honored by all three solvers (were plumbed onto the inputs but never read — the G-model was always used).
- **Named bullet shapes** (boat/round/flat in `bullet_model`) now drive the transonic shape on every solver (the integrate_trajectory path ignored the name and used a caliber/weight heuristic).
- **`use_form_factor`** is honored consistently across all three solvers (was derivatives-only; no-op by default).
- **WASM standalone zero** targets the line of sight (sight height), not the bore line — it was off by the sight-height angle (~2 MOA at 100 yd / 2" sight).
- **PDF output** is gated behind the `pdf` feature so `--no-default-features` builds the binary.
- **Sampled `--full` CSV** reports drop/drift in inches (Imperial) / meters (Metric), matching the table and API (was yards).
- Removed a dead WASM `--wind-dir-std` setter; documented the wind-direction-spread approximation.

### Changed
> **FLAGGED for downstream:** these correct real bugs but **shift numerical output**. Re-validate dope and any cached/expected outputs.
- **Coriolis** — direction fix plus the previously-absent Monte-Carlo/binding application; affects any Coriolis-enabled trajectory.
- **Transonic/subsonic drag** — the high-resolution G1/G7 tables shift drag below ~Mach 1.3; the low-velocity **Reynolds correction was removed** (it ran on only one of three solvers, py_ballisticcalc does not model it, and the default solver already matches pbc subsonically), shifting subsonic (<200 m/s) shots on the binding path.
- **Spin drift at altitude** — the Miller stability density correction is now the canonical linear `(T/T0)(P0/P)` (was `sqrt`), raising spin drift at altitude (sea level unchanged). The same correction now also feeds the Magnus / yaw-of-repose Sg (off by default).
- **WASM zero** shifts by the sight-height angle (~2 MOA at 100 yd) — now a proper sight-line zero.

### Added
- `transonic_drag::resolve_projectile_shape(...)` — shared bullet-shape resolution (name first, then heuristic) used by all three solvers.
- `TrajectoryParams.ground_threshold` — the integrate_trajectory ground plane is configurable (was hardcoded `-1000.0`; default preserved).

### Performance (output-identical)
- Velocity-BC segments are estimated **once** at solver setup on the integrate_trajectory path (the Python-binding hot path) instead of being rebuilt — allocating a string + a vector — on every derivative evaluation. Byte-identical output.

## [0.17.0] - 2026-06-17

An autonomous adversarial hardening pass plus a follow-up altitude/temperature fix. 82 fixes across 78 commits since v0.16.0; build and full test suite green. Most changes are correctness/robustness fixes that preserve output, but several correct real bugs that **shift numerical results** — see Changed below and validate against a reference before deploying downstream.

### Fixed
- **RK45 time-of-flight desync** — the default solver advanced `time` by the *next* step's dt, corrupting time_of_flight and per-point/sample times.
- **Arden-Buck vapor pressure** — the linear factor sat outside `exp()`, over-estimating saturation pressure (~7x) and corrupting humidity-dependent air density.
- **Gyroscopic spin-drift twist sign** — applied twice (canceling), so left-twist barrels drifted the wrong way (right-twist/default unchanged).
- **API twist-rate unit** — sent in meters where inches/turn was expected (~33x off); now sent verbatim as inches/turn across API/FFI/WASM.
- **Wind-layer extrapolation** — above the top custom layer the profile extrapolated garbage instead of clamping; WindSock cursor no longer skips segments on large query jumps.
- **Transonic drag** applied exactly once everywhere (was double-applied in `derivatives.rs`, missing in `fast_trajectory.rs`, shape-misclassified in `cli_api.rs`); **Reynolds drag** applied once and capped at 5x (was double-applied / uncapped ~16x spike).
- **Euler solver** now uses the shared acceleration kernel — previously ignored the ballistic coefficient (diverging up to ~2.3x) and omitted Magnus/Coriolis.
- **Projectile shape (default solver)** received caliber in meters instead of inches, under-applying transonic drag for G1/G2/G5/G6/G8/GI/GS.
- **Monte Carlo** — fixed long-range truncation and a 100x humidity mis-scale (fraction vs percent); BC-correction table no longer silently zeros the BC when queried with the other drag model.
- **Drag model selection** — G2/G5/GI/GS now explicitly alias to G1 (documented).
- **Output** — corrected dope-card Drop MIL sign, `--full` table downrange/drift column swap, dope-card footer weekday (was off by 4 days), stability min-twist units label, and estimate-bc verification range.
- **WASM** — auto-zero solves to line-of-sight (not bore); wind direction consumed as radians; Monte Carlo honors `--drag-model`; full-trajectory JSON keys fixed; wasm32 target now compiles; help text synced to the parser and dead zero flags dropped.
- **Edge cases / divide-by-zero / NaN guards** — sectional-density and BC zero divisors, aero-jump zero/negative twist and `mass_kg<=0`, moist-air speed of sound at zero pressure, air density at non-positive pressure, zero-angle solver reporting non-convergence as success.
- **Robustness** — BC5D/BCCR table loaders use checked-arithmetic dimension bounds and NaN-safe lookups; FFI stops leaking a `CString` per version call and caps oversized/negative Monte Carlo sim counts; fixed panics on PDF UTF-8 header truncation, `percentile(p>1)` OOB, and Euler zero-relative-velocity.
- **Input validation** — CLI rejects non-finite numeric arguments; `target_distance` must be finite and positive (was `> 0`, letting `+inf` through); only `-inf` maps to the ignore-ground sentinel.

### Changed
> **FLAGGED for downstream:** these correct real bugs but **shift numerical output** — altitude, air-density, gravity, and transonic results all move. Re-validate dope and any cached/expected outputs.
- **Air density unified** across all three integrators — `cli_api` no longer double-counts altitude (`exp(-alt/8000)` atop station pressure) and now applies humidity; Monte Carlo no longer reprojects shooter-altitude density to sea level. Shifts *every* trajectory (~0.32% at sea level, larger at altitude).
- **Altitude now drives both station pressure and temperature** — with a default (15 °C / sea-level) input, `--altitude` derives ICAO station pressure *and* applies the −6.5 °C/km lapse rate; an explicit pressure or temperature stays authoritative. Previously altitude-only ran too warm/thin. Validated against py_ballisticcalc to ~0.04% (0–3000 m).
- **Gravity** is the SI-canonical `9.80665` in the default RK4/RK45 kernel (was `9.81`).
- **Transonic single-application** and **Reynolds once + capped** change near-Mach-1 and Monte Carlo drag.
- **Spin twist sign** and **aero-jump Sg** (kg→grains, was ~1000x off) affect opt-in spin/jump diagnostics; left-twist spin-drift direction changes.
- **Default `bullet_length` 4.0→4.5x caliber** (now unified across library/FFI/WASM) — shifts opt-in spin/Magnus/Miller diagnostics only, not the base trajectory.
- **Zero solver returns `Err` on non-convergence** (was a best-effort `Ok(angle)`) — downstream callers must handle `Err`.
- **WASM default drag model G7→G1** to match the G1-scale default BC.
- **Monte Carlo range/velocity means exclude short-falling draws** when no explicit target is given (keeps CEP measurable and FFI arrays equal-length); pass an explicit target for unbiased per-target stats.

### Added
- `atmosphere::resolve_station_pressure(pressure_hpa, altitude_m) -> Option<f64>` — an explicit station pressure stays authoritative; a default pressure with real altitude derives the ICAO station pressure.
- `atmosphere::resolve_station_temperature(temperature_c, altitude_m) -> Option<f64>` — mirrors the above for temperature (returns `None` at the 15 °C default so the ICAO lapse rate applies).

### Performance (output-identical)
- Build `BallisticInputs` once per integration instead of per derivative eval (eliminates per-step String alloc and Vec/DragTable clones on the Monte Carlo hot path).
- Binary-search the drag Mach axis; precompute WindSock segment vectors; hoist RK45 air-density/wind and per-step pitch-damping/drag-coefficient allocations; skip BC-segment re-sort when already sorted; lowercase the bullet model once.

## [0.13.30] - 2026-01-26

### Added
- **Terms of Service Acceptance** - When using `--online` for the first time, users must accept the Terms of Service from https://ballistics.rs/terms.txt
  - TOS is fetched from the server and displayed in the terminal
  - User must type 'y' or 'yes' to accept
  - Acceptance is stored in `~/.ballistics/tos.json`
  - Subsequent runs skip the prompt unless TOS version changes

### Dependencies
- Added `dirs` crate for cross-platform home directory detection

## [0.13.29] - 2026-01-26

### Added
- **Expanded Test Coverage** - Added 36 new unit tests to modules with lighter coverage:
  - `trajectory_integration`: RK4/RK45 consistency, ground impact detection, target distance, wind handling (+6 tests)
  - `fast_trajectory`: Solution interpolation edge cases, BC segment boundaries, event arrays (+6 tests)
  - `stability_advanced`: Bullet type parameters, atmospheric corrections, dynamic stability (+11 tests)
  - `spin_drift_advanced`: Drift direction, edge cases, transonic correction, yaw of repose (+13 tests)

### Changed
- Total test count increased from 156 to 192 tests

## [0.13.28] - 2026-01-26

### Fixed
- **Wind Direction CSV Override** - Fixed default check comparing against 90.0 instead of 0.0 (the actual CLI default), which prevented location CSV wind direction overrides from working

## [0.13.27] - 2026-01-26

### Fixed
- **Location CSV Overrides** - Fixed bug where `final_humidity` and `final_wind_direction` were set but not used, causing location CSV overrides for humidity and wind direction to be ignored
- **Compiler Warnings** - Eliminated all unused variable warnings in main.rs

### Changed
- Location CSV now properly overrides humidity (`HUMIDITY` column) and wind direction (`WIND_DIR` column)

**Related Tickets:**
- MBA-600: Fix unused variable warnings in ballistics-engine CLI

## [0.13.26] - 2026-01-26

### Added
- **Longitude Parameter** - `--longitude` for weather zone features (degrees, -180 to 180)
- **Shot Direction Parameter** - `--shot-direction` for azimuth (0=North, 90=East)

### Notes
- Negative values require equals format: `--longitude=-115.2`
- These parameters are required when using `--enable-weather-zones` or `--enable-3d-weather`

**Related Tickets:**
- MBA-601: Add weather integration control parameter for --online CLI mode

## [0.13.25] - 2026-01-26

### Added
- **Weather Zone Control** - `--enable-weather-zones` flag for automatic weather zone generation
- **3D Weather Control** - `--enable-3d-weather` flag for altitude-dependent atmospheric corrections
- **Wind Shear Model Selection** - `--wind-shear-model` parameter (none, logarithmic, power_law, ekman_spiral)
- **Weather Zone Interpolation** - `--weather-zone-interpolation` parameter (linear, cubic, step)

### Notes
- All weather parameters are passed through to Flask API when using `--online` mode
- Weather features require latitude, longitude, and shot-direction to be specified

**Related Tickets:**
- MBA-601: Add weather integration control parameter for --online CLI mode

## [0.13.24] - 2026-01-26

### Fixed
- **Online Mode Ground Impact** - Fixed `--ignore-ground-impact` flag not being passed to Flask API when using `--online` mode, causing trajectories to be truncated when bullet dropped below -100m threshold

### Added
- `ground_threshold` field in API client TrajectoryRequest

**Related Tickets:**
- Online solver returning partial results investigation

## [0.13.23] - 2026-01-25

### Added
- **BC Truing** - `--bc-adjustment` parameter for multiplying BC by a correction factor (e.g., 0.85)
- **Velocity Truing** - `--velocity-adjustment` parameter for adding offset to base velocity from chronograph data
- **CSV Profile Import** - `--profile` and `--profile-row` to load gun configurations from CSV files
- **CSV Location Import** - `--location` and `--site` to load shooting location environmental data from CSV files
- CSV parser handles Glenn's format (header with `#` prefix, comma-separated values)

### Changed
- `--velocity` and `--bc` are now optional when using `--profile` (loaded from CSV)
- Integration tests now use main `ballistics` binary instead of `ballistics-cli`

**Related Tickets:**
- MBA-591: CLI: Add --bc-adjustment parameter for BC truing
- MBA-592: CLI: Add --velocity-adjustment parameter
- MBA-593: CLI: Add CSV profile import (--profile)
- MBA-594: CLI: Add location presets (--location)

## [0.5.0] - 2025-01-31

### Added
- **Advanced Spin Drift Module** (`spin_drift_advanced.rs`) - Enhanced gyroscopic drift calculations with velocity-dependent effects (MBA-138)
- **Advanced Stability Module** (`stability_advanced.rs`) - Comprehensive stability analysis including transonic behavior (MBA-139)
- Both modules ported from private ballistics_rust repository as part of strategic reconciliation (MBA-144)

### Fixed
- **Critical Wind Vector Calculation** - Fixed swapped sin/cos in `wind.rs` `calc_vec()` function that caused 90° rotation of wind effects (MBA-146)
- **Wind Shear Bugs** - Multiple critical fixes in `wind_shear.rs` for proper altitude-dependent wind modeling (MBA-145)

### Verified
- **Transonic Drag Parity** - Verified parity with private repository implementation, all public functions available (MBA-140)

### Context
This release represents significant progress in the strategic reconciliation between the private ballistics_rust and public ballistics-engine repositories. The strategy established in MBA-144 v0.30.0 makes ballistics-engine the canonical physics source, with improvements flowing from private → public → wrapped in private.

**Module Reconciliation Progress:**
- 7 modules wrapped in ballistics_rust using ballistics-engine
- 2,164 lines of duplicate code eliminated (25.5% reduction)
- ballistics_rust now depends on ballistics-engine as authoritative source

**Related Tickets:**
- MBA-144: Strategic reconciliation with ballistics-engine as canonical source
- MBA-138: Port spin_drift_advanced.rs
- MBA-139: Port stability_advanced.rs
- MBA-140: Verify transonic_drag.rs parity
- MBA-142: Align Rust dependencies (nalgebra 0.33, rayon 1.10)
- MBA-145: Fix critical wind_shear.rs bugs
- MBA-146: Wind vector calculation bug
- MBA-147: Reynolds.rs missing FlowRegime enum

## [0.4.3] - 2025-01-20

### Fixed
- Fixed metric unit calculations
- Updated WASM to use RK45 integration method

## [0.4.0] - 2025-01-15

### Added
- RK45 integration method as default (improved accuracy)
- Muzzle height and target height parameters for realistic trajectory simulation

### Changed
- Major physics improvements across trajectory calculations

## [0.3.0] - 2024-12-01

### Added
- Initial public release
- Core trajectory physics
- RK4 and Euler integration methods
- Monte Carlo simulation support
- WASM support for web deployment

[0.5.0]: https://github.com/ajokela/ballistics-engine/compare/v0.4.3...v0.5.0
[0.4.3]: https://github.com/ajokela/ballistics-engine/compare/v0.4.0...v0.4.3
[0.4.0]: https://github.com/ajokela/ballistics-engine/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/ajokela/ballistics-engine/releases/tag/v0.3.0
