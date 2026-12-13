//! In-crate byte-identity pins for the 0.50.0 humidity work: the `pub(crate)` entry points
//! `tests/humidity_byte_identity.rs` cannot reach.
//!
//! These are the gravity-aware variants every public entry point calls with Earth gravity,
//! pinned here at the Moon's 1.62 m/s² and at 0 m/s² so a change to how gravity reaches the
//! hydrostatic lapse cannot hide behind the Earth-only public surface, plus the uncapped
//! CIPM vapour mole fraction the density-altitude refusal reads.
//!
//! The rules are those of `tests/humidity_byte_identity.rs`: pins are only ever migrated to
//! renamed APIs, never edited; each group's header says what in 0.50.0 may change it; kernel
//! outputs at RH > 0 are not pinned. Values were generated on 261c1eb (ballistics-engine 0.49.0)
//! on macOS (aarch64) with
//!
//! ```text
//! cargo test --lib humidity_byte_identity_tests::print_current_pin_values -- --ignored --nocapture
//! ```
//!
//! and confirmed identical in Linux (glibc) containers on aarch64 and x86_64.
//!
//! The unified aloft vapour model re-pinned `LOCAL_AIR_HUMID_GRAVITY`, the one
//! group here it may change; its note gives the old -> new shifts. The new bits were confirmed
//! the same way, on macOS (aarch64) and in Linux glibc containers on aarch64 and x86_64.
//!
//! 0.53.0 re-pinned `KERNEL_DIRECT_GRAVITY` and `KERNEL_STANDARD_RH0_GRAVITY` for its exact unit
//! constants: the drag kernels convert m/s to fps with the exact 1 / 0.3048 instead of the
//! rounded 3.280 84 (the drag 3.2e-8 lower), and the RK45 kernel's wind segments convert km/h
//! with the exact 1000 / 3600 instead of 0.277 777 8. With those two factors put back the old pins
//! hold bit for bit, so the new ones are exactly the exact-constant result. 132 of 170 and 264
//! of 340 values moved. The new bits were captured on macOS (aarch64) only; Linux glibc has not
//! been checked yet.
//!
//! # How the pins are checked, and on which platforms
//!
//! No group here can be compared with the released 0.49.0 crate at runtime, as most of
//! `tests/humidity_byte_identity.rs`'s groups are: 0.49.0 kept every one of these entry points
//! `pub(crate)` (`get_local_atmosphere_humid_with_gravity`, `water_vapor_mole_fraction_uncapped`,
//! `compute_derivatives_with_gravity`, `integrate_trajectory_with_gravity`,
//! `fast_integrate_with_gravity`, and its `Gravity` type is private). So every group is held to
//! its literal pins, as that file's `Check::Pinned` groups are:
//!
//! - bit for bit on the platforms the pins were captured and checked on ([`exact_bit_platform`]:
//!   macOS aarch64, and Linux glibc on aarch64 and x86_64), kernel standard mode at RH 0 included (it was
//!   compared to a relative 1e-15 until 0.50.0; the bits never moved);
//! - on any other platform, each float within [`UNVERIFIED_LIBM_ULPS`] of its pin and each count
//!   exactly. A libm may round a `pow` or `exp` a last bit apart: FreeBSD's moved
//!   `VAPOR_MOLE_FRACTION` (three values at -10 °C) and `LOCAL_AIR_HUMID_GRAVITY` by one or two
//!   ulps even on the unchanged 0.49.0 code.

use crate::atmosphere::{
    calculate_atmosphere, get_local_atmosphere_humid_with_gravity,
    water_vapor_mole_fraction_uncapped, KernelAtmosphere, RelativeHumidity,
};
use crate::derivatives::compute_derivatives_with_gravity;
use crate::fast_trajectory::{fast_integrate_with_gravity, FastIntegrationParams};
use crate::gravity::Gravity;
use crate::trajectory_integration::{integrate_trajectory_with_gravity, TrajectoryParams};
use crate::wind::{WindSegment, WindSock};
use crate::{BallisticInputs, DragModel};
use nalgebra::Vector3;

/// One case: a name and its labelled values (each an `f64`'s bits or an exact count).
type Case = (String, Vec<(String, Pinned)>);
type Pins = &'static [(&'static str, &'static [u64])];

#[derive(Clone, Copy)]
enum Pinned {
    F(f64),
    N(u64),
}

impl Pinned {
    fn bits(self) -> u64 {
        match self {
            Pinned::F(value) => value.to_bits(),
            Pinned::N(value) => value,
        }
    }
}

/// Whether this build links a libm the pins were captured or checked on, on an architecture they
/// were checked on: Apple's on macOS aarch64, or glibc on Linux aarch64 and x86_64. The same rule
/// as `tests/humidity_byte_identity.rs`'s `Libm`, where the reasons are given.
fn exact_bit_platform() -> bool {
    cfg!(any(
        all(target_os = "macos", target_arch = "aarch64"),
        all(
            target_os = "linux",
            target_env = "gnu",
            any(target_arch = "aarch64", target_arch = "x86_64")
        )
    ))
}

/// How far, in units in the last place, a float may lie from its pin on any other platform:
/// the largest distance measured in 0.50.0 on FreeBSD 14.3, NetBSD 10.1 and OpenBSD 7.8
/// (amd64), Alpine musl on aarch64 and x86_64, and Windows 11 (x86_64, UCRT). It is the
/// bound `tests/humidity_byte_identity.rs` uses, where the measurement is described.
const UNVERIFIED_LIBM_ULPS: u64 = 2;

/// The distance between two finite `f64`s in units in the last place (0 for equal values, 0.0
/// and -0.0 included).
fn ulps_apart(a: f64, b: f64) -> u64 {
    let line = |x: f64| -> i128 {
        let bits = x.to_bits() as i64;
        i128::from(if bits < 0 { i64::MIN - bits } else { bits })
    };
    (line(a) - line(b)).unsigned_abs() as u64
}

/// Every value must equal its pin bit for bit on an exact-bit platform; elsewhere each float
/// must lie within [`UNVERIFIED_LIBM_ULPS`] of it, and each count must match exactly.
fn check(group: &str, actual: &[Case], expected: Pins) {
    let exact = exact_bit_platform();
    let names: Vec<&str> = actual.iter().map(|(name, _)| name.as_str()).collect();
    let pinned: Vec<&str> = expected.iter().map(|(name, _)| *name).collect();
    assert_eq!(names, pinned, "{group}: the probe's cases no longer match");
    let mut moved = Vec::new();
    for ((name, values), (_, bits)) in actual.iter().zip(expected) {
        assert_eq!(values.len(), bits.len(), "{group}/{name}: quantity count");
        for ((label, value), &want) in values.iter().zip(bits.iter()) {
            let ok = match *value {
                Pinned::F(got) if !exact => {
                    let pin = f64::from_bits(want);
                    if got.is_nan() || pin.is_nan() {
                        got.to_bits() == want
                    } else {
                        ulps_apart(got, pin) <= UNVERIFIED_LIBM_ULPS
                    }
                }
                value => value.bits() == want,
            };
            if !ok {
                moved.push(format!(
                    "  {name} :: {label}: pinned {want:#018x}, now {:#018x}",
                    value.bits()
                ));
            }
        }
    }
    let rule = if exact {
        "bit for bit".to_string()
    } else {
        format!("within {UNVERIFIED_LIBM_ULPS} ulps (a libm the pins were not captured on)")
    };
    assert!(
        moved.is_empty(),
        "{group}: {} pins moved ({rule}):\n{}",
        moved.len(),
        moved.join("\n")
    );
}

fn print(name: &str, cases: &[Case]) {
    println!("#[rustfmt::skip]");
    println!("const {name}: Pins = &[");
    for (case, values) in cases {
        println!("    (");
        println!("        {case:?},");
        println!("        &[");
        let bits: Vec<u64> = values.iter().map(|(_, value)| value.bits()).collect();
        for chunk in bits.chunks(4) {
            let line: Vec<String> = chunk.iter().map(|b| format!("{b:#018x}")).collect();
            println!("            {},", line.join(", "));
        }
        println!("        ],");
        println!("    ),");
    }
    println!("];");
    println!();
}

fn gravities() -> [(&'static str, Gravity); 2] {
    [
        ("g1.62", Gravity::new(1.62).expect("lunar gravity")),
        ("g0", Gravity::new(0.0).expect("zero gravity")),
    ]
}

const BASES: [(f64, f64, f64); 2] = [(0.0, 15.0, 1013.25), (1500.0, 25.0, 830.0)];

/// `get_local_atmosphere_humid_with_gravity` at non-Earth gravity, base ratio from the station's
/// own CIPM density at that RH.
fn local_air(rhs: &[f64]) -> Vec<Case> {
    let mut cases = Vec::new();
    for (gravity_name, gravity) in gravities() {
        for (base_alt, base_t, base_p) in BASES {
            for &rh in rhs {
                let (density, _) = calculate_atmosphere(base_alt, Some(base_t), Some(base_p), rh);
                let ratio = density / 1.225;
                let mut values = Vec::new();
                for offset in [-200.0, 10.0, 500.0, 3000.0, 12_000.0] {
                    let (rho, c) = get_local_atmosphere_humid_with_gravity(
                        base_alt + offset,
                        base_alt,
                        base_t,
                        base_p,
                        ratio,
                        rh,
                        gravity,
                    );
                    values.push((format!("{offset:+}m.density"), Pinned::F(rho)));
                    values.push((format!("{offset:+}m.speed_of_sound"), Pinned::F(c)));
                }
                cases.push((
                    format!("{gravity_name}/{base_alt}m/{base_t}C/{base_p}hPa/rh{rh}"),
                    values,
                ));
            }
        }
    }
    cases
}

fn probe_vapor_mole_fraction() -> Vec<Case> {
    let mut values = Vec::new();
    for (t, p) in [
        (-10.0, 1013.25),
        (15.0, 1013.25),
        (35.0, 850.0),
        (95.0, 500.0),
    ] {
        for rh in [0.0, 37.5, 50.0, 100.0] {
            values.push((
                format!("x_v({t}, {p}, {rh})"),
                Pinned::F(water_vapor_mole_fraction_uncapped(t, p, rh)),
            ));
        }
    }
    vec![("water_vapor_mole_fraction_uncapped".to_string(), values)]
}

const MASS_KG: f64 = 0.01134;
const DIAMETER_M: f64 = 0.00782;
const BC_G7: f64 = 0.243;
const MUZZLE_VELOCITY_MPS: f64 = 823.0;
const ANGLE_RAD: f64 = 0.002;

fn kernel_inputs(base_alt: f64, base_t: f64, base_p: f64) -> BallisticInputs {
    BallisticInputs {
        bc_value: BC_G7,
        bc_type: DragModel::G7,
        bullet_mass: MASS_KG,
        bullet_diameter: DIAMETER_M,
        bullet_length: 0.031,
        muzzle_velocity: MUZZLE_VELOCITY_MPS,
        twist_rate: 10.0,
        muzzle_angle: ANGLE_RAD,
        altitude: base_alt,
        temperature: base_t,
        pressure: base_p,
        wind_speed: 4.0,
        wind_angle: std::f64::consts::FRAC_PI_2,
        ..BallisticInputs::default()
    }
}

fn launch_state() -> [f64; 6] {
    [
        0.0,
        0.0,
        0.0,
        MUZZLE_VELOCITY_MPS * ANGLE_RAD.cos(),
        MUZZLE_VELOCITY_MPS * ANGLE_RAD.sin(),
        0.0,
    ]
}

fn wind_segments() -> Vec<WindSegment> {
    vec![WindSegment::new(14.4, 90.0, 2000.0)]
}

/// The pinned kernel atmospheres were written as legacy tuples; 0.50.0 moved the kernels onto
/// `KernelAtmosphere`, and `from_legacy_params` at 0 % RH is the one-line migration (a dry
/// station keeps its tuple's ratio verbatim; the direct sentinel becomes uniform air).
fn kernel_atmosphere(atmos_params: (f64, f64, f64, f64)) -> KernelAtmosphere {
    KernelAtmosphere::from_legacy_params(atmos_params, RelativeHumidity::DRY)
        .expect("pinned atmospheres are valid")
}

fn trajectory_params(atmos_params: (f64, f64, f64, f64)) -> TrajectoryParams {
    TrajectoryParams {
        mass_kg: MASS_KG,
        bc: BC_G7,
        drag_model: DragModel::G7,
        wind_segments: wind_segments(),
        atmosphere: kernel_atmosphere(atmos_params),
        omega_vector: None,
        enable_spin_drift: false,
        enable_magnus: false,
        enable_coriolis: false,
        target_distance_m: 800.0,
        enable_wind_shear: false,
        wind_shear_model: "none".to_string(),
        shooter_altitude_m: 0.0,
        latitude_deg: None,
        wind_layers: Vec::new(),
        is_twist_right: true,
        shooting_angle: 0.0,
        bullet_diameter: DIAMETER_M,
        bullet_length: 0.031,
        plastic_tip_length: 0.0,
        twist_rate: 10.0,
        custom_drag_table: None,
        cd_scale: 1.0,
        custom_drag_reference: false,
        bc_segments: None,
        use_bc_segments: false,
        bc_segments_data: None,
        ground_threshold: -1000.0,
        atmo_sock: None,
    }
}

fn record_states(values: &mut Vec<(String, Pinned)>, times: &[f64], states: &[[f64; 6]]) {
    let n = times.len();
    values.push(("len".to_string(), Pinned::N(n as u64)));
    for index in [1, n / 4, n / 2, (3 * n) / 4, n - 1] {
        values.push((format!("[{index}].t"), Pinned::F(times[index])));
        for (component, value) in ["x", "y", "z", "vx", "vy", "vz"].iter().zip(states[index]) {
            values.push((format!("[{index}].{component}"), Pinned::F(value)));
        }
    }
}

/// Every gravity-aware kernel once for an atmosphere tuple, at each non-Earth gravity.
fn kernels(
    prefix: &str,
    atmos_params: (f64, f64, f64, f64),
    inputs: &BallisticInputs,
) -> Vec<Case> {
    let mut cases = Vec::new();
    for (gravity_name, gravity) in gravities() {
        let mut values = Vec::new();
        for (label, position) in [
            ("muzzle", Vector3::new(0.0, 0.0, 0.0)),
            ("300m-above", Vector3::new(600.0, 300.0, 0.0)),
        ] {
            let derivative = compute_derivatives_with_gravity(
                position,
                Vector3::new(700.0, 2.0, 0.5),
                inputs,
                Vector3::new(0.0, 0.0, -4.0),
                &kernel_atmosphere(atmos_params),
                BC_G7,
                None,
                0.0,
                None,
                gravity,
            );
            for (component, value) in ["vx", "vy", "vz", "ax", "ay", "az"].iter().zip(derivative) {
                values.push((format!("{label}.{component}"), Pinned::F(value)));
            }
        }
        cases.push((
            format!("{prefix}/{gravity_name}/compute_derivatives_with_gravity"),
            values,
        ));

        let trajectory = integrate_trajectory_with_gravity(
            launch_state(),
            (0.0, 3.0),
            trajectory_params(atmos_params),
            "RK45",
            1e-6,
            0.01,
            gravity,
        );
        let times: Vec<f64> = trajectory.iter().map(|(t, _)| *t).collect();
        let states: Vec<[f64; 6]> = trajectory
            .iter()
            .map(|(_, state)| std::array::from_fn(|component| state[component]))
            .collect();
        let mut values = Vec::new();
        record_states(&mut values, &times, &states);
        cases.push((
            format!("{prefix}/{gravity_name}/integrate_trajectory_with_gravity/RK45"),
            values,
        ));

        let solution = fast_integrate_with_gravity(
            inputs,
            &WindSock::new(wind_segments()),
            FastIntegrationParams {
                horiz: 800.0,
                vert: 0.0,
                initial_state: launch_state(),
                t_span: (0.0, 30.0),
                atmosphere: kernel_atmosphere(atmos_params),
                atmo_sock: None,
            },
            gravity,
        );
        let states: Vec<[f64; 6]> = (0..solution.t.len())
            .map(|i| std::array::from_fn(|component| solution.y[component][i]))
            .collect();
        let mut values = vec![(
            "success".to_string(),
            Pinned::N(u64::from(solution.success)),
        )];
        record_states(&mut values, &solution.t, &states);
        cases.push((
            format!("{prefix}/{gravity_name}/fast_integrate_with_gravity"),
            values,
        ));
    }
    cases
}

fn probe_kernel_direct() -> Vec<Case> {
    kernels(
        "direct(1.1,335)",
        (1.1, 335.0, 0.0, 0.0),
        &kernel_inputs(0.0, 15.0, 1013.25),
    )
}

fn probe_kernel_standard_rh0() -> Vec<Case> {
    let mut cases = Vec::new();
    for (base_alt, base_t, base_p) in BASES {
        let (density, _) = calculate_atmosphere(base_alt, Some(base_t), Some(base_p), 0.0);
        cases.extend(kernels(
            &format!("standard/{base_alt}m/{base_t}C/{base_p}hPa/rh0"),
            (base_alt, base_t, base_p, density / 1.225),
            &kernel_inputs(base_alt, base_t, base_p),
        ));
    }
    cases
}

fn probe_local_air_dry() -> Vec<Case> {
    local_air(&[0.0])
}

fn probe_local_air_humid() -> Vec<Case> {
    local_air(&[37.5, 50.0, 100.0])
}

#[test]
#[ignore = "generator: prints the pinned constants from the current engine"]
fn print_current_pin_values() {
    print("LOCAL_AIR_DRY_GRAVITY", &probe_local_air_dry());
    print("LOCAL_AIR_HUMID_GRAVITY", &probe_local_air_humid());
    print("VAPOR_MOLE_FRACTION", &probe_vapor_mole_fraction());
    print("KERNEL_DIRECT_GRAVITY", &probe_kernel_direct());
    print("KERNEL_STANDARD_RH0_GRAVITY", &probe_kernel_standard_rh0());
}

#[test]
fn local_air_dry_at_non_earth_gravity_is_byte_identical() {
    check(
        "LOCAL_AIR_DRY_GRAVITY",
        &probe_local_air_dry(),
        LOCAL_AIR_DRY_GRAVITY,
    );
}

#[test]
fn local_air_humid_at_non_earth_gravity_is_byte_identical() {
    check(
        "LOCAL_AIR_HUMID_GRAVITY",
        &probe_local_air_humid(),
        LOCAL_AIR_HUMID_GRAVITY,
    );
}

#[test]
fn vapor_mole_fraction_is_byte_identical() {
    check(
        "VAPOR_MOLE_FRACTION",
        &probe_vapor_mole_fraction(),
        VAPOR_MOLE_FRACTION,
    );
}

#[test]
fn kernel_direct_mode_at_non_earth_gravity_is_byte_identical() {
    check(
        "KERNEL_DIRECT_GRAVITY",
        &probe_kernel_direct(),
        KERNEL_DIRECT_GRAVITY,
    );
}

#[test]
fn kernel_standard_mode_at_rh0_and_non_earth_gravity_is_byte_identical() {
    check(
        "KERNEL_STANDARD_RH0_GRAVITY",
        &probe_kernel_standard_rh0(),
        KERNEL_STANDARD_RH0_GRAVITY,
    );
}

// ----- PINNED CONSTANTS (generated; see the module docs) -----------------------------------------

/// `get_local_atmosphere_humid_with_gravity` at 1.62 and 0 m/s², RH 0.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const LOCAL_AIR_DRY_GRAVITY: Pins = &[
    (
        "g1.62/0m/15C/1013.25hPa/rh0",
        &[
            0x3ff398c24c5f27a9, 0x407550f97c7d0dde, 0x3ff39be2780d2f46, 0x4075441783de95ea,
            0x3ff3a33e22100ec4, 0x407525ea95679bf5, 0x3ff3ca45deb5a0b1, 0x40748956c61b0f3a,
            0x3ff3d8eee23ffb31, 0x4072711d212dfca7,
        ],
    ),
    (
        "g1.62/1500m/25C/830hPa/rh0",
        &[
            0x3fef06312a50b35b, 0x4075ae6ed93deaf1, 0x3fef0af8f3959620, 0x4075a1c6117d757d,
            0x3fef1638f5b3e046, 0x407584201ecddd6a, 0x3fef51d0a6f1bac3, 0x4074ea609b63c1f3,
            0x3fee2c125fdf2cb5, 0x40734396676250bd,
        ],
    ),
    (
        "g0/0m/15C/1013.25hPa/rh0",
        &[
            0x3ff38530904bd755, 0x407550f97c7d0dde, 0x3ff39cde36735ce2, 0x4075441783de95ea,
            0x3ff3d4fe5a157d7b, 0x407525ea95679bf5, 0x3ff507e8c978c5df, 0x40748956c61b0f3a,
            0x3ffa1460243f8b92, 0x4072711d212dfca7,
        ],
    ),
    (
        "g0/1500m/25C/830hPa/rh0",
        &[
            0x3feee842a053af88, 0x4075ae6ed93deaf1, 0x3fef0c79ef6e2ca4, 0x4075a1c6117d757d,
            0x3fef62462bf48442, 0x407584201ecddd6a, 0x3ff09b26305c61af, 0x4074ea609b63c1f3,
            0x3ff3934e005d5088, 0x40734396676250bd,
        ],
    ),
];

/// As `LOCAL_AIR_DRY_GRAVITY`, at RH 37.5, 50 and 100.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 90 of 120 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `g1.62/0m/15C/1013.25hPa/rh37.5` +12000m.speed_of_sound: 295.07029682688534 -> 295.3647829860783 (+9.98e-04)
/// - `g1.62/0m/15C/1013.25hPa/rh50` +12000m.speed_of_sound: 295.07052519493107 -> 295.4630462416408 (+1.33e-03)
/// - `g1.62/0m/15C/1013.25hPa/rh100` +12000m.speed_of_sound: 295.0714386636874 -> 295.85546512189603 (+2.66e-03)
/// - `g1.62/1500m/25C/830hPa/rh37.5` +12000m.speed_of_sound: 308.23181071906737 -> 308.9226251975872 (+2.24e-03)
/// - `g1.62/1500m/25C/830hPa/rh50` +12000m.speed_of_sound: 308.2343409820569 -> 309.1547458201768 (+2.99e-03)
/// - `g1.62/1500m/25C/830hPa/rh100` +12000m.speed_of_sound: 308.2444616313066 -> 310.0798426319318 (+5.95e-03)
/// - `g0/0m/15C/1013.25hPa/rh37.5` +12000m.speed_of_sound: 295.0701335029799 -> 295.3647829860783 (+9.99e-04)
/// - `g0/0m/15C/1013.25hPa/rh50` +12000m.speed_of_sound: 295.07030743001155 -> 295.4630462416408 (+1.33e-03)
/// - `g0/0m/15C/1013.25hPa/rh100` +12000m.speed_of_sound: 295.0710031361508 -> 295.85546512189603 (+2.66e-03)
/// - `g0/1500m/25C/830hPa/rh37.5` +12000m.speed_of_sound: 308.2300733449599 -> 308.9226251975872 (+2.25e-03)
/// - `g0/1500m/25C/830hPa/rh50` +12000m.speed_of_sound: 308.2320245158974 -> 309.1547458201768 (+2.99e-03)
/// - `g0/1500m/25C/830hPa/rh100` +12000m.speed_of_sound: 308.23982896017765 -> 310.0798426319318 (+5.97e-03)
#[rustfmt::skip]
const LOCAL_AIR_HUMID_GRAVITY: Pins = &[
    (
        "g1.62/0m/15C/1013.25hPa/rh37.5",
        &[
            0x3ff38cc3cc22bfbf, 0x4075566ef3fa83bd, 0x3ff38feea94a838b, 0x40754989aec9bf48,
            0x3ff39763879643f5, 0x40752b55060f3fc5, 0x3ff3bef1b23fbc67, 0x40748e991dc52527,
            0x3ff3d02681454e9a, 0x407275d626af357f,
        ],
    ),
    (
        "g1.62/0m/15C/1013.25hPa/rh50",
        &[
            0x3ff388c5a001bc86, 0x407558402c591d60, 0x3ff38bf40a709a62, 0x40754b59cdff6554,
            0x3ff3937147fa67ce, 0x40752d2292b33d9c, 0x3ff3bb2c1b3305ae, 0x40749059512b6a46,
            0x3ff3cd3999d541bc, 0x40727768a32d0621,
        ],
    ),
    (
        "g1.62/0m/15C/1013.25hPa/rh100",
        &[
            0x3ff378d38868b1d0, 0x40755f820d3cdb32, 0x3ff37c1017eb7a73, 0x407552974c0fd5aa,
            0x3ff383aeaceb0569, 0x40753455cabd120d, 0x3ff3ac1b60e634a3, 0x407497573a4bf840,
            0x3ff3c188ba4f8910, 0x40727daffc321698,
        ],
    ),
    (
        "g1.62/1500m/25C/830hPa/rh37.5",
        &[
            0x3feedb1acdca4501, 0x4075bb027ddc6474, 0x3feee0078b186721, 0x4075ae525e3a4c80,
            0x3feeeb9e9f7f0900, 0x4075909b38d608ec, 0x3fef29060a8f463c, 0x4074f682861ff1bc,
            0x3fee0d34f7bba4f5, 0x40734ec312a3a1a4,
        ],
    ),
    (
        "g1.62/1500m/25C/830hPa/rh50",
        &[
            0x3feeccc549ead76a, 0x4075bf3090cb53ad, 0x3feed1be3ebd9fe1, 0x4075b27e005e177b,
            0x3feedd721ccf4696, 0x407594c123b39ea0, 0x3fef1b72e35edc72, 0x4074fa8accd3ce53,
            0x3fee02ec4cf5da55, 0x40735279d6c0cda2,
        ],
    ),
    (
        "g1.62/1500m/25C/830hPa/rh100",
        &[
            0x3fee93930f829b77, 0x4075cfd940e49d0e, 0x3fee98bc61b65928, 0x4075c31cf667c74b,
            0x3feea4e2395588ea, 0x4075a54951fc4f79, 0x3feee5425bb1beb8, 0x40750a9cd923a6e1,
            0x3fedd9cede71f4f5, 0x4073614709114f94,
        ],
    ),
    (
        "g0/0m/15C/1013.25hPa/rh37.5",
        &[
            0x3ff37949fd914cde, 0x4075566ef3fa83bd, 0x3ff390e9343182ac, 0x40754989aec9bf48,
            0x3ff3c8e7202f926c, 0x40752b55060f3fc5, 0x3ff4fb167288e05f, 0x40748e991dc52527,
            0x3ffa0479d72d08ad, 0x407275d626af357f,
        ],
    ),
    (
        "g0/0m/15C/1013.25hPa/rh50",
        &[
            0x3ff37553c6b349b6, 0x407558402c591d60, 0x3ff38cee2f128acb, 0x40754b59cdff6554,
            0x3ff3c4e0b6f38904, 0x40752d2292b33d9c, 0x3ff4f6d1bee29982, 0x40749059512b6a46,
            0x3ff9ff2ed2e39b1f, 0x40727768a32d0621,
        ],
    ),
    (
        "g0/0m/15C/1013.25hPa/rh100",
        &[
            0x3ff365816d5cfda6, 0x40755f820d3cdb32, 0x3ff37d08a49d7561, 0x407552974c0fd5aa,
            0x3ff3b4cdaec0b68f, 0x40753455cabd120d, 0x3ff4e5c5f35b4836, 0x407497573a4bf840,
            0x3ff9ea0b73bcbfa7, 0x40727daffc321698,
        ],
    ),
    (
        "g0/1500m/25C/830hPa/rh37.5",
        &[
            0x3feebd7f2a768141, 0x4075bb027ddc6474, 0x3feee1845db76168, 0x4075ae525e3a4c80,
            0x3fef36d9e45d739f, 0x4075909b38d608ec, 0x3ff0842c44aa6505, 0x4074f682861ff1bc,
            0x3ff3783852f6c8ba, 0x40734ec312a3a1a4,
        ],
    ),
    (
        "g0/1500m/25C/830hPa/rh50",
        &[
            0x3feeaf45283e1484, 0x4075bf3090cb53ad, 0x3feed339afeafd11, 0x4075b27e005e177b,
            0x3fef2867b87114f5, 0x407594c123b39ea0, 0x3ff07c8777800b33, 0x4074fa8accd3ce53,
            0x3ff36f359f9efcce, 0x40735279d6c0cda2,
        ],
    ),
    (
        "g0/1500m/25C/830hPa/rh100",
        &[
            0x3fee7680529c3a2a, 0x4075cfd940e49d0e, 0x3fee9a325538553c, 0x4075c31cf667c74b,
            0x3feeeec2c6f5847f, 0x4075a54951fc4f79, 0x3ff05e072c759dff, 0x40750a9cd923a6e1,
            0x3ff34b411d9beb3f, 0x4073614709114f94,
        ],
    ),
];

/// The uncapped CIPM-2007 vapour mole fraction (the density-altitude refusal's predicate).
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const VAPOR_MOLE_FRACTION: Pins = &[
    (
        "water_vapor_mole_fraction_uncapped",
        &[
            0x0000000000000000, 0x3f5170ffe77f3ca4, 0x3f57415534a9a631, 0x3f67415534a9a631,
            0x0000000000000000, 0x3f79f54988d905be, 0x3f814e3105e603d5, 0x3f914e3105e603d5,
            0x0000000000000000, 0x3f9987fb5cd42c90, 0x3fa105523de2c861, 0x3fb105523de2c861,
            0x0000000000000000, 0x3fe47408783481ea, 0x3feb4560a046028e, 0x3ffb4560a046028e,
        ],
    ),
];

/// Kernel direct (uniform) mode at 1.62 and 0 m/s²: `compute_derivatives_with_gravity`,
/// `integrate_trajectory_with_gravity` (RK45) and `fast_integrate_with_gravity`.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const KERNEL_DIRECT_GRAVITY: Pins = &[
    (
        "direct(1.1,335)/g1.62/compute_derivatives_with_gravity",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc076ac6e271bc34d,
            0xc0054085e844aae6, 0xc002a837880b245d, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc076ac6e271bc34d, 0xc0054085e844aae6, 0xc002a837880b245d,
        ],
    ),
    (
        "direct(1.1,335)/g1.62/integrate_trajectory_with_gravity/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037ac2ea7a572d0, 0x3fa7e4d502c1bd16,
            0xbf4ef47664149995, 0x40894d312bb3328c, 0x3ff929c9410ce8b5, 0xbfb09c132e06eaaa,
            0x3fd27ef9db22d0e7, 0x406b7c4bc79674b0, 0x3fd80882cd3b9a5b, 0xbfb65966418132cc,
            0x4085fc2dc20a5b3c, 0x3fef24e0378a0cf8, 0xbfe294fbe23254df, 0x3fe3ced916872b05,
            0x407b1cbcfc5b30c4, 0x3fe2cfa47524dedf, 0xbfd7874271306927, 0x4082abdd91d9241f,
            0x3fd54b02456dec27, 0xbff1897cb10a1082, 0x3fee0c49ba5e3545, 0x40831c3cef622a23,
            0x3fe372d6d5e772ef, 0xbfe914db50255ff2, 0x408021eec6499cd8, 0xbfc8fd3dc658498b,
            0xbff7dad1edb143e7, 0x3ff56170a25b9b6a, 0x4089000000000000, 0x3fda9875d7beddfe,
            0xbff74f9aa7a2c0f9, 0x407b3c90a7cf4d75, 0xbfe83ced8b4b62fc, 0xbffe1c84da16d40c,
        ],
    ),
    (
        "direct(1.1,335)/g1.62/fast_integrate_with_gravity",
        &[
            0x0000000000000001, 0x000000000000053a, 0x3f50624dd2f1a9fc, 0x3fea54181acc86cc,
            0x3f5af27808434b41, 0xbeb2fed8bfd2f945, 0x4089b44295d7a85a, 0x3ffa4b8fca7eecc5,
            0xbf628c33d9d94106, 0x3fd5604189374bc7, 0x406f65aa4b640ae5, 0x3fdab31d146b1537,
            0xbfbd7e673cfd95b2, 0x40857af10887dfb7, 0x3fec1f7817e19263, 0xbfe518300883aee4,
            0x3fe56872b020c49c, 0x407cf523d08ab8bc, 0x3fe345dda4215582, 0xbfdb24f3d40568fd,
            0x40823cd28a90ad7c, 0x3fcf596e445eba76, 0xbff29dd044633b3a, 0x3ff00c49ba5e353f,
            0x408420dd324cdd9a, 0x3fe2f2fc70753f1a, 0xbfec34e493702d4d, 0x407f5ecb24d020be,
            0xbfd2b0fcddc719e6, 0xbff8f7d69f5a274f, 0x3ff5616c6a37ed1a, 0x4089000000000000,
            0x3fda98b8543cfff8, 0xbff74f89c71407b6, 0x407b3c8f46424e51, 0xbfe83cec50e16396,
            0xbffe1c8691fceb99,
        ],
    ),
    (
        "direct(1.1,335)/g0/compute_derivatives_with_gravity",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc076ac6e271bc34d,
            0xbff09586b1d103e1, 0xc002a837880b245d, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc076ac6e271bc34d, 0xbff09586b1d103e1, 0xc002a837880b245d,
        ],
    ),
    (
        "direct(1.1,335)/g0/integrate_trajectory_with_gravity/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037ac2ea7954551, 0x3fa83da288536cca,
            0xbf4ef4766e2516c6, 0x40894d312b7ed96e, 0x3ff9e8a74d4b2d52, 0xbfb09c13362b2d5c,
            0x3fd27ef9db22d0e7, 0x406b7c4bc0c83a35, 0x3fdc252d36e9386c, 0xbfb65966853f1329,
            0x4085fc2db16c403e, 0x3ff68343305acd57, 0xbfe294fc34e6b088, 0x3fe3ced916872b05,
            0x407b1cbce15959e9, 0x3febc35333097fba, 0xbfd78742f79a0f9c, 0x4082abdd5b392ec9,
            0x3ff31e9683fd0c1f, 0xbff1897d38f89c79, 0x3fee0c49ba5e3545, 0x40831c3ccc1dbf58,
            0x3ff391a86a17fc1d, 0xbfe914dbffab1e1b, 0x408021ee77a5c745, 0x3ff0850e35c9a817,
            0xbff7dad2b162910a, 0x3ff56170f2ca4f1d, 0x4089000000000000, 0x3ff9999bd643628c,
            0xbff74f9be95d8fb4, 0x407b3c8fc809e7f4, 0x3febe3e9a3228750, 0xbffe1c85f0831701,
        ],
    ),
    (
        "direct(1.1,335)/g0/fast_integrate_with_gravity",
        &[
            0x0000000000000001, 0x000000000000053a, 0x3f50624dd2f1a9fc, 0x3fea54181acc8171,
            0x3f5af5dd995a3723, 0xbeb2fed8c0084173, 0x4089b44295d798ab, 0x3ffa523200dae386,
            0xbf628c33da275372, 0x3fd5604189374bc7, 0x406f65aa412a08a8, 0x3fe0134a3d300c77,
            0xbfbd7e67a2c8d803, 0x40857af0f30d6c3d, 0x3ff5feec5dc16275, 0xbfe5183073690de5,
            0x3fe56872b020c49c, 0x407cf523afd2b831, 0x3feda7109b3b802f, 0xbfdb24f476dc222c,
            0x40823cd24f11d875, 0x3ff2ace12e1e7f3d, 0xbff29dd0d870934a, 0x3ff00c49ba5e353f,
            0x408420dd09e7b1ab, 0x3ff49c8a085dad87, 0xbfec34e55c7b65e5, 0x407f5eca81e8ab3d,
            0x3ff00fc53f4f364c, 0xbff8f7d76a0ae2ef, 0x3ff5616cbabbc1de, 0x4089000000000000,
            0x3ff9999bd6436299, 0xbff74f8b09235a9f, 0x407b3c8e66828f7d, 0x3febe3e8391efaba,
            0xbffe1c87a8622674,
        ],
    ),
];

/// Kernel standard mode at RH 0 and 1.62 and 0 m/s², the same families, at both station bases.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Compared to a relative 1e-15 until 0.50.0, which made it bits like every other group: no
/// last-ulp movement ever happened.
#[rustfmt::skip]
const KERNEL_STANDARD_RH0_GRAVITY: Pins = &[
    (
        "standard/0m/15C/1013.25hPa/rh0/g1.62/compute_derivatives_with_gravity",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc0796c4afdcdb095,
            0xc00641ef8a2b0a74, 0xc004eb6534517b5c, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc07969316a7f135f, 0xc00640cd515ebf68, 0xc004e8d83485d281,
        ],
    ),
    (
        "standard/0m/15C/1013.25hPa/rh0/g1.62/integrate_trajectory_with_gravity/RK45",
        &[
            0x000000000000002b, 0x3f9db22d0e56041a, 0x4037a624f82a5004, 0x3fa7deb546da835a,
            0xbf515b07556ae0e0, 0x4089404c807ee468, 0x3ff91cc5b6846e56, 0xbfb29d6c979ec626,
            0x3fd27ef9db22d0e7, 0x406b3c2be84a4926, 0x3fd7cd0b26cd49ca, 0xbfb8d7af57bd2500,
            0x40859697bc89bcb1, 0x3fee731a08752cc0, 0xbfe48e91de2d88ed, 0x3fe3ced916872b05,
            0x407aa255a8721284, 0x3fe26b7e2ca0dcbf, 0xbfd9e873fa235454, 0x408205b7aca9b447,
            0x3fd37d50fc73eb28, 0xbff326f0aab9af45, 0x3ff024dd2f1a9fc1, 0x4083b1c13b2428f4,
            0x3fe22b76e3458095, 0xbfef227bab58b3b5, 0x407da8fbf8958caf, 0xbfd4c020b5aa497d,
            0xbffb1892fead42d2, 0x3ff6684e165d51ee, 0x4089000000000000, 0x3fd56d683d4c3de6,
            0xbffb6b1077a99aff, 0x4078c58019ef4478, 0xbfeb42afd48aa852, 0xc00096dac481fb1c,
        ],
    ),
    (
        "standard/0m/15C/1013.25hPa/rh0/g1.62/fast_integrate_with_gravity",
        &[
            0x0000000000000001, 0x000000000000057a, 0x3f50624dd2f1a9fc, 0x3fea53dc3978270d,
            0x3f5af23abc28772f, 0xbeb552e28e678e35, 0x4089b3cdab914cee, 0x3ffa4b1820efd6bf,
            0xbf64d2148b6ea065, 0x3fd6666666666667, 0x407034b180f4b4ee, 0x3fdb42d1ac18f4b5,
            0xbfc1e3bd47e2c050, 0x4084d996545c0b30, 0x3fea4cdb13d11423, 0xbfe83b3c587ea9da,
            0x3fe66e978d4fdf3c, 0x407d871e54e6607a, 0x3fe307c5a715241c, 0xbfe03fca43b480d7,
            0x40814638287601eb, 0x3fc4b63b3c39993e, 0xbff50379d11d6433, 0x3ff0d0e560418937,
            0x40844f9dd1547b25, 0x3fe1b16547b6aa79, 0xbff0b8896c3b75f5, 0x407d122b7b6da624,
            0xbfd8a64a7d2e4666, 0xbffbd438deda8d3a, 0x3ff6684b4528525c, 0x4089000000000000,
            0x3fd56d91d3feaaae, 0xbffb6b0532d59cc3, 0x4078c57efb318cec, 0xbfeb42ae986c55d8,
            0xc00096db76e4cfe6,
        ],
    ),
    (
        "standard/0m/15C/1013.25hPa/rh0/g0/compute_derivatives_with_gravity",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc0796c4afdcdb095,
            0xbff29859f59dc2fd, 0xc004eb6534517b5c, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc0798fa816580815, 0xbff2b237a7046963, 0xc005087e9be4f68f,
        ],
    ),
    (
        "standard/0m/15C/1013.25hPa/rh0/g0/integrate_trajectory_with_gravity/RK45",
        &[
            0x000000000000002b, 0x3f9db22d0e56041a, 0x4037a624f6f8e07b, 0x3fa83773be74bf55,
            0xbf515b07b46cf5ad, 0x4089404c7cabdb1d, 0x3ff9db7365eb85f0, 0xbfb29d6d2fe37c28,
            0x3fd27ef9db22d0e7, 0x406b3c2b7267650d, 0x3fdbe382e5027fcf, 0xbfb8d7b3ed293810,
            0x40859696a32babfd, 0x3ff61b3beda98895, 0xbfe48e975685ac25, 0x3fe3ced916872b05,
            0x407aa253ed36b483, 0x3feb45fa1db497fb, 0xbfd9e87c9811c1ac, 0x408205b429791b99,
            0x3ff274705ed92b39, 0xbff326f968532d5a, 0x3ff024dd2f1a9fc1, 0x4083b1be6fb2939a,
            0x3ff42ac0ac4a670e, 0xbfef2289940e1beb, 0x407da8ef5f6ee807, 0x3fee5f2d05087546,
            0xbffb18a2ab8263f7, 0x3ff6685577bf39a8, 0x4089000000000000, 0x3ff9999bd643628b,
            0xbffb6b2dfd3139e7, 0x4078c56a37400fcd, 0x3fe95d9e15e2a69c, 0xc00096e8620639f8,
        ],
    ),
    (
        "standard/0m/15C/1013.25hPa/rh0/g0/fast_integrate_with_gravity",
        &[
            0x0000000000000001, 0x000000000000057a, 0x3f50624dd2f1a9fc, 0x3fea53dc3977bde3,
            0x3f5af5a04818aee1, 0xbeb552e2927e6bc0, 0x4089b3cdab9018e6, 0x3ffa51ba48354ad3,
            0xbf64d214916bab5c, 0x3fd6666666666667, 0x407034b11d690dd4, 0x3fe0984420b20a8a,
            0xbfc1e3c126bf2417, 0x4084d994d2ab72c5, 0x3ff559b0c9ce24f2, 0xbfe83b43d80b29ee,
            0x3fe66e978d4fdf3c, 0x407d871bf91b45d9, 0x3fee3c89c853ec1d, 0xbfe03fd02238cc32,
            0x4081463405fa6734, 0x3ff1b05795e908da, 0xbff503841b1be39e, 0x3ff0d0e560418937,
            0x40844f9ac0ba8611, 0x3ff4cc66f0b83601, 0xbff0b8910caed2cb, 0x407d121e5aea7890,
            0x3fedc4bd55376903, 0xbffbd449341b6fcc, 0x3ff66852a39fc945, 0x4089000000000000,
            0x3ff9999bd6436287, 0xbffb6b22acb3785d, 0x4078c569175bec6c, 0x3fe95d9cef159bd5,
            0xc00096e9152038c4,
        ],
    ),
    (
        "standard/1500m/25C/830hPa/rh0/g1.62/compute_derivatives_with_gravity",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc07442c8285cd4e7,
            0xc0045ea3e5cd1aaa, 0xc000abfb027e1fd4, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc074408e1843a1af, 0xc0045dd36ae29bae, 0xc000aa25edee821e,
        ],
    ),
    (
        "standard/1500m/25C/830hPa/rh0/g1.62/integrate_trajectory_with_gravity/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037b156bf14763f, 0x3fa7ea0feb72d07f,
            0xbf4bbf368e5bdf38, 0x40895839400bb2c7, 0x3ff934ebb93e6e75, 0xbfadc9b2b60e36dc,
            0x3fd27ef9db22d0e7, 0x406bb450da507966, 0x3fd83c6ff28be64d, 0xbfb42bc967133ca0,
            0x4086561afdd1c695, 0x3fefc2311fc18ce7, 0xbfe0d56cf61664c3, 0x3fe3ced916872b05,
            0x407b8a47c5377624, 0x3fe3291dbd798414, 0xbfd56613a4abc554, 0x4083431dccfb305b,
            0x3fd6f0909dc7f1ac, 0xbff0111adfcd8c00, 0x3fed6872b020c4a1, 0x408332a9ebf68d1f,
            0x3fe42782a6da9443, 0xbfe615e2b360c8ad, 0x4080fe29a9f74e17, 0xbfc20748db3903cb,
            0xbff5b6c936ae18a4, 0x3ff49369eb24cb31, 0x4089000000000000, 0x3fde9292d2938c00,
            0xbff4177fcac78011, 0x407d6959b4e757af, 0xbfe5a0803577db76, 0xbffb67bfd8716c79,
        ],
    ),
    (
        "standard/1500m/25C/830hPa/rh0/g1.62/fast_integrate_with_gravity",
        &[
            0x0000000000000001, 0x0000000000000507, 0x3f50624dd2f1a9fc, 0x3fea544b088db405,
            0x3f5af2ac2a8fb204, 0xbeb103e8ee16df0c, 0x4089b4a60820a603, 0x3ffa4bf592fbf5f2,
            0xbf609d43e8a7020d, 0x3fd48b4395810625, 0x406e8ac902ac8378, 0x3fda335fd12fc00e,
            0xbfb8b13ac3627819, 0x40860150db7e1f98, 0x3feda41d1b567296, 0xbfe27b6abbef1169,
            0x3fe49374bc6a7efa, 0x407c75c1db3e7e99, 0x3fe36b6a6e3f2c51, 0xbfd6f6fd7c489744,
            0x4083108d6f8eb5a7, 0x3fd43a9b2922ae0e, 0xbff08eee6eb4aa0d, 0x3feee147ae147ae1,
            0x4083f8eb12b9de00, 0x3fe3e4f8d5494ffb, 0xbfe81e841b7c0e5c, 0x4080adf3c6de75c8,
            0xbfcb258129ffbe5b, 0xbff67e6302133b73, 0x3ff49365b3c0d304, 0x4089000000000000,
            0x3fde92da4bcae872, 0xbff4176eed379f4d, 0x407d695878399ce0, 0xbfe5a07f4d595d4d,
            0xbffb67c16276e35b,
        ],
    ),
    (
        "standard/1500m/25C/830hPa/rh0/g0/compute_derivatives_with_gravity",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc07442c8285cd4e7,
            0xbfeda38559c3c6ce, 0xc000abfb027e1fd4, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc0745e2955ceb517, 0xbfedcb92c6aab9eb, 0xc000c2828fc00894,
        ],
    ),
    (
        "standard/1500m/25C/830hPa/rh0/g0/integrate_trajectory_with_gravity/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037b156be2733d4, 0x3fa842ea4dfaa06e,
            0xbf4bbf3721f62f02, 0x408958393d123f73, 0x3ff9f3f326ef30df, 0xbfadc9b3a2e91c84,
            0x3fd27ef9db22d0e7, 0x406bb4507adaff6a, 0x3fdc5e8a236c2c7e, 0xbfb42bcd1d4225f7,
            0x4086561a166af8ca, 0x3ff6df581ab32653, 0xbfe0d57175c1664a, 0x3fe3ced916872b05,
            0x407b8a464cf16c14, 0x3fec337da6eb28d2, 0xbfd5661af55b1e08, 0x4083431ab8c9e227,
            0x3ff3b97526947a48, 0xbff011228930ac0e, 0x3fed6872b020c4a1, 0x408332a7f066d12b,
            0x3ff3a89d4dac04c4, 0xbfe615ec91790457, 0x4080fe246fae0556, 0x3ff1668d3b3058a7,
            0xbff5b6d638f451ae, 0x3ff4936ea4edf8f0, 0x4089000000000000, 0x3ff9999bd6436286,
            0xbff41792b1ec370c, 0x407d694738582453, 0x3fee1dfdbcafa149, 0xbffb67d6d8d6fb75,
        ],
    ),
    (
        "standard/1500m/25C/830hPa/rh0/g0/fast_integrate_with_gravity",
        &[
            0x0000000000000001, 0x0000000000000507, 0x3f50624dd2f1a9fc, 0x3fea544b088d62a9,
            0x3f5af611c0079bfc, 0xbeb103e8f140b3a7, 0x4089b4a6081fb7b7, 0x3ffa5297d62b975e,
            0xbf609d43ed48feea, 0x3fd48b4395810625, 0x406e8ac882af77ed, 0x3fdf4671d8fce56a,
            0xbfb8b13fbd5cba06, 0x4086014fc6295c9b, 0x3ff68884cf4435b2, 0xbfe27b702030884f,
            0x3fe49374bc6a7efa, 0x407c75c03c12f91e, 0x3fed249e6f52a908, 0xbfd6f7058e8d9112,
            0x4083108a2f0bda6e, 0x3ff385aded12487c, 0xbff08ef68660c288, 0x3feee147ae147ae1,
            0x4083f8e8d7bb4566, 0x3ff473a05894caac, 0xbfe81e8f3547ddac, 0x4080adee3b59d040,
            0x3ff1146a2d87e19d, 0xbff67e70ce7debb5, 0x3ff4936a6e355ab1, 0x4089000000000000,
            0x3ff9999bd643628c, 0xbff41781d709bdf3, 0x407d6945fbe2cf62, 0x3fee1dfc78a1de06,
            0xbffb67d862964646,
        ],
    ),
];

#[test]
fn ulps_apart_counts_representable_values() {
    assert_eq!(ulps_apart(1.0, 1.0), 0);
    assert_eq!(ulps_apart(0.0, -0.0), 0);
    assert_eq!(ulps_apart(1.0, f64::from_bits(1.0f64.to_bits() + 2)), 2);
    assert_eq!(ulps_apart(-1.0, f64::from_bits((-1.0f64).to_bits() + 3)), 3);
    assert_eq!(ulps_apart(5e-324, -5e-324), 2);
}
