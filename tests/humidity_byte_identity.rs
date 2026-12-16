//! Byte-identity pins for the 0.50.0 humidity work, captured on 0.49.0 before any of it.
//!
//! # Why this file exists
//!
//! 0.50.0 routes every solver family through one air lookup and gives the kernel API a type
//! that cannot describe an atmosphere without its relative humidity. Its promise is that every
//! `TrajectorySolver`-backed surface stays BYTE-IDENTICAL at every valid RH, and so do direct
//! ("uniform") mode on every family, station density and sound speed, the muzzle Miller Sg,
//! Litz spin drift, aerodynamic jump and density altitude. These pins hold 0.50.0 to that
//! promise with `f64::to_bits` equality. A refactor that moves one of them has changed physics,
//! whatever its description says.
//!
//! # Rules
//!
//! - A pin is never edited. It may only be MIGRATED: when an API it calls is renamed or
//!   retyped (for example the kernel atmosphere tuple becoming `KernelAtmosphere`), the call
//!   changes and the pinned constant does not.
//! - Each group's header says what in 0.50.0 may change it. Two words are used:
//!   - `IMMUTABLE`: must pass unchanged through all of 0.50.0, the aloft vapour model included.
//!   - `MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL`: the unified aloft vapour model may re-pin
//!     it, and no other change may. Every such group involves a relative humidity above zero,
//!     at the station or in a zone; at RH 0 the aloft model is bit-identical, so the RH-0 cases
//!     live in separate `IMMUTABLE` groups.
//!   - The aloft vapour model re-pinned every such group that moved (`ZERO_HUMID` did not: its
//!     trial heights kept their signs), and each re-pinned group carries a note with its count
//!     of moved values and, for every moved case, its largest shift, old -> new. No RH-0 value
//!     and no value at the station's own height moved, and every `IMMUTABLE` group passed it
//!     unchanged.
//! - 0.53.0 replaced the rounded unit factors with exact ones (m/s to fps 1 / 0.3048 instead of
//!   3.28084 in the drag kernels and the Miller stability, km/h 1000 / 3600 instead of 0.2777778
//!   in the RK45 kernel's wind, m/s to mph 1 / 0.44704 in the aerodynamic jump, the conventional
//!   inch of mercury). That re-pinned every group it moved, `IMMUTABLE` ones included, each with
//!   a note in the form above. With the old factors put back every old pin held bit for bit, so
//!   no other change rode along. The `IMMUTABLE` groups among them can no longer equal 0.49.0,
//!   so they are held to their literal pins (`REPINNED_BY_EXACT_UNIT_CONSTANTS`).
//! - Kernel outputs at RH > 0 (`compute_derivatives`, `try_integrate_trajectory`,
//!   `try_solve_trajectory_rust`, `fast_integrate*`, the lean Monte Carlo) are deliberately NOT
//!   pinned: they flew the dry speed of sound at any RH until 0.50.0 fixed that.
//! - Kernel STANDARD mode at RH 0 is pinned bit for bit like everything else. It was first
//!   allowed a relative 1e-15 (0.50.0 moved the kernels onto `air_at`, and fast_integrate lost
//!   a `ratio * 1.225 / 1.225` round trip), but the bits held through every change on every
//!   platform measured, so 0.50.0 dropped the tolerance.
//!
//! - 0.53.0 moved the sampler's zero-crossing flag on purpose, to the sample nearest each
//!   crossing of the line of sight (`trajectory_sampling`; it had flagged the first sample past
//!   it, so the sampled table marked a 200 yd zero on its 300 yd row). That re-pinned the
//!   `sampled_points` digest (it covers each sample's flag count) of the 48 cases whose flags
//!   moved, in `TS_FLAT_DRY`, `TS_FLAT_HUMID`, `TS_EFFECTS_DRY` and `TS_EFFECTS_HUMID`, each
//!   listed old -> new above its group. The released 0.49.0's flags are placed by the same rule
//!   in its `shim::sample_flag_counts` before the comparison, so that comparison still holds
//!   every other flag and every sampled value to 0.49.0 bit for bit. Nothing else moved.
//!
//! - 0.54.0 holds Miller's velocity factor at its 1120 ft/s value below that speed (Miller 2005;
//!   Courtney & Miller 2012). Of every pinned quantity only the in-flight Sg of the Magnus yaw of
//!   repose reads a speed that falls below it, so only the sea-level Magnus cases of
//!   `TS_EFFECTS_DRY` and `TS_EFFECTS_HUMID` moved, each listed old -> new above its group. With
//!   the floor removed every pin held bit for bit.
//!
//! In-crate pins for the `pub(crate)` gravity-aware entry points live in
//! `src/humidity_byte_identity_tests.rs` under the same rules.
//!
//! # How each group is checked, and on which platforms
//!
//! A libm may round a `pow`, `exp` or `log` a last bit apart from another, and one such bit can
//! reach a pinned value. Bits captured on one machine are therefore not bits on every machine:
//! the BSDs' libms moved some of these pins even where 0.50.0 computes exactly what 0.49.0 does
//! (FreeBSD's even on the unchanged 0.49.0 code), and musl's moved two of the aloft model's
//! groups. So each group
//! is held in one of two ways (`Check`):
//!
//! - **`Check::Released049`: against the released 0.49.0, on every platform.** A group whose
//!   promise is "0.50.0 equals 0.49.0", and whose computation 0.49.0 exposes publicly, runs
//!   twice: on this crate, and on the released 0.49.0 crate from crates.io (the
//!   `ballistics_engine_049` dev-dependency, `ffi` off so the two C ABIs cannot collide). Both
//!   runs use the same probe source, `humidity_byte_identity/probes.rs`, `include!`d once per
//!   engine. They must agree bit for bit in every value, digests included, on whatever platform
//!   runs the test, so these groups need no table of libm alternates. On an exact-bit platform
//!   (below) they must also match their literal pins bit for bit.
//! - **`Check::Pinned`: against the literal pins only.** These are the groups the aloft vapour
//!   model moved (no engine computes their new values but this one), plus `ZERO_HUMID`, which
//!   it was allowed to move, the IMMUTABLE groups 0.49.0 has no public entry for:
//!   `FFI_TRAJECTORY_DRY` (0.49.0's C ABI cannot be linked beside this crate's), and the
//!   IMMUTABLE groups 0.53.0's exact unit constants moved off 0.49.0. On an exact-bit
//!   platform every value must match its pin bit for bit, or, on glibc, the glibc bits recorded in
//!   `LIBM_ALTERNATES`. On any other platform each float must lie within `UNVERIFIED_LIBM_ULPS` of
//!   its pin, every count, flag and text hash must match exactly, and digests are not compared (a
//!   digest cannot be compared within a tolerance; its trajectory's explicit indices still are).
//!
//! The exact-bit platforms are the ones the literal pins were captured or checked on (`Libm`):
//! macOS aarch64 (Apple's libm, where they were captured) and Linux glibc on aarch64 and x86_64
//! (the CI platform). Every other platform is unverified, macOS x86_64 included: Apple's x86_64
//! libm rounds some values apart from its aarch64 one. The bound there, `UNVERIFIED_LIBM_ULPS`,
//! is 2 ulps: the largest distance any `Check::Pinned` float showed when 0.50.0 ran these
//! pins on FreeBSD 14.3, NetBSD 10.1 and OpenBSD 7.8 (amd64), Alpine Linux musl (aarch64 and
//! x86_64), macOS x86_64 (Rosetta 2) and Windows 11 (x86_64 MSVC, the UCRT's own x64 code). No
//! count, flag or text hash moved on any of them. Its doc has the details.
//!
//! # How the pinned values were generated
//!
//! By running this file's own probes against the engine at 261c1eb (ballistics-engine
//! 0.49.0, the commit the humidity work started from) and pasting the printed constants verbatim:
//!
//! ```text
//! cargo test --test humidity_byte_identity -- --ignored --nocapture print_current_pin_values
//! ```
//!
//! They were captured on macOS (aarch64), and the identical file then passed in Linux glibc
//! containers on aarch64 and x86_64 (the CI platform). The aloft vapour model re-pinned its
//! groups the same way, and so did 0.53.0's exact unit constants; glibc's bits for the five
//! values where it differs from the 0.53.0 pins are in `LIBM_ALTERNATES`.
//!
//! Each value is the IEEE-754 bit pattern of an `f64` (`f64::to_bits`), or an exact count.
//! A `*.is_some` entry is 1 or 0. A `text` entry is the FNV-1a hash of a string such as a
//! termination reason. A `digest` entry is a 64-bit FNV-1a hash over the bit patterns of a
//! whole trajectory, so a pin covers every point and not just the sampled ones.
//!
//! # Why the digests cover time and position only
//!
//! The flight loops call `powf`/`exp` (the hydrostatic lapse, the Litz drift `t^1.83`), and
//! macOS's libm and glibc round a small fraction of those calls to different last bits. Such a
//! one-ulp difference in an acceleration moves the velocity's last bit for a few steps and is
//! then rounded away, so time and position stay bit-identical across the two libms while the
//! per-point speed, energy and Cd do not, at some points of a long flight. The first
//! version of this file digested speed too and failed on Linux for exactly that reason. Speed,
//! energy, Mach and Cd are therefore pinned at explicit indices, every one of which agrees on
//! all three platforms, and the FFI case leaves Litz drift off (a per-point `powf` added to
//! the lateral position); `TS_EFFECTS_*` and `STABILITY_SPIN_JUMP` pin the drift instead.

// =================================================================================================
// Pin machinery
// =================================================================================================

/// One pinned quantity: the bits of an `f64`, an exact integer (a count, a flag, a text hash), or
/// a digest over a whole trajectory.
#[derive(Clone, Copy)]
enum Pin {
    F(f64),
    N(u64),
    /// A digest: compared bit for bit wherever bits are compared, and not at all where floats
    /// are compared within ulps (one ulp anywhere changes every bit of it).
    D(u64),
}

impl Pin {
    fn bits(self) -> u64 {
        match self {
            Pin::F(value) => value.to_bits(),
            Pin::N(value) | Pin::D(value) => value,
        }
    }
}

const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

fn fnv1a(bytes: impl IntoIterator<Item = u8>) -> u64 {
    bytes.into_iter().fold(FNV_OFFSET, |hash, byte| {
        (hash ^ u64::from(byte)).wrapping_mul(FNV_PRIME)
    })
}

/// FNV-1a over the little-endian bit patterns of a sequence of `f64`s.
fn digest_f64s(values: impl IntoIterator<Item = f64>) -> u64 {
    fnv1a(
        values
            .into_iter()
            .flat_map(|value| value.to_bits().to_le_bytes()),
    )
}

/// The pinned quantities of one case, each with a label used in failure messages and in the
/// generator's output.
#[derive(Default)]
struct Pins {
    entries: Vec<(String, Pin)>,
}

impl Pins {
    fn f(&mut self, label: impl Into<String>, value: f64) {
        self.entries.push((label.into(), Pin::F(value)));
    }

    fn n(&mut self, label: impl Into<String>, value: u64) {
        self.entries.push((label.into(), Pin::N(value)));
    }

    /// An optional value as two entries: presence (1/0), then the value (0.0 when absent).
    fn opt(&mut self, label: &str, value: Option<f64>) {
        self.n(format!("{label}.is_some"), u64::from(value.is_some()));
        self.f(label, value.unwrap_or(0.0));
    }

    fn text(&mut self, label: &str, text: &str) {
        self.n(format!("{label} text {text:?}"), fnv1a(text.bytes()));
    }

    fn digest(&mut self, label: &str, values: impl IntoIterator<Item = f64>) {
        self.entries
            .push((format!("{label} digest"), Pin::D(digest_f64s(values))));
    }

    fn bits(&self) -> Vec<u64> {
        self.entries.iter().map(|(_, pin)| pin.bits()).collect()
    }
}

/// A group of named cases, in a fixed order.
type Probe = Vec<(String, Pins)>;
/// The pinned form of a [`Probe`].
type Pinned = &'static [(&'static str, &'static [u64])];

fn describe(pin: Pin) -> String {
    match pin {
        Pin::F(value) => format!("{value:?}"),
        Pin::N(value) | Pin::D(value) => format!("{value}"),
    }
}

fn case_shape_or_panic(group: &str, actual: &Probe, expected: Pinned) {
    let actual_names: Vec<&str> = actual.iter().map(|(name, _)| name.as_str()).collect();
    let expected_names: Vec<&str> = expected.iter().map(|(name, _)| *name).collect();
    assert_eq!(
        actual_names, expected_names,
        "{group}: the probe's cases no longer match the pinned cases"
    );
    for ((name, pins), (_, bits)) in actual.iter().zip(expected) {
        assert_eq!(
            pins.entries.len(),
            bits.len(),
            "{group}/{name}: the probe records {} quantities, the pin holds {}",
            pins.entries.len(),
            bits.len()
        );
    }
}

/// A libm the literal pins are enforced against bit for bit: one they were captured or checked
/// on, on the architectures they were checked on. Each is named by the platform measured, not by
/// a `target_env` alone: a glibc on another architecture, or a `target_env = "gnu"` that is not
/// Linux (MinGW), is unverified and falls under [`UNVERIFIED_LIBM_ULPS`].
#[derive(Clone, Copy, PartialEq, Debug)]
enum Libm {
    /// Apple's libm on macOS aarch64, where the pins were captured. Not macOS x86_64: Apple's
    /// x86_64 libm (measured under Rosetta 2) rounds some values apart from its aarch64 one,
    /// up to 1137 ulps through `density_matched_altitude_m`'s bisection, so it is unverified.
    Apple,
    /// glibc, Linux aarch64 and x86_64 (the CI platform): every value matches except the five
    /// in [`LIBM_ALTERNATES`].
    Glibc,
}

impl Libm {
    /// The exact-bit libm this build links, if it is one.
    fn of_this_build() -> Option<Libm> {
        if cfg!(all(target_os = "macos", target_arch = "aarch64")) {
            Some(Libm::Apple)
        } else if cfg!(all(
            target_os = "linux",
            target_env = "gnu",
            any(target_arch = "aarch64", target_arch = "x86_64")
        )) {
            Some(Libm::Glibc)
        } else {
            None
        }
    }
}

/// The widest distance, in units in the last place, a float of a `Check::Pinned` group may lie
/// from its pin on a platform that is not an exact-bit one ([`Libm`]).
///
/// Measured, not chosen. In 0.50.0 this file's pins (then all compared bit for bit) were run
/// with the 0.50.0 engine on FreeBSD 14.3, NetBSD 10.1 and OpenBSD 7.8 (amd64, rustc 1.93 and
/// 1.90), Alpine Linux musl on aarch64 and x86_64, macOS x86_64 (under Rosetta 2) and Windows 11
/// (x86_64 MSVC with the UCRT linked statically, so its own x64 math code ran, under x86_64
/// emulation on an ARM64 machine). On every one of them the farthest any float of a
/// `Check::Pinned` group landed from its pin was 2 ulps: a Litz spin drift
/// (`summary.spin_drift_m`, a `powf`), lateral and vertical positions late in the RK4 and RK45
/// lob, an impact energy, and densities at +12 km and +25 km. Every count, flag and text hash
/// matched; the other differences were digests. The rewritten file then passed on all of them,
/// and on Windows with the UCRT linked dynamically too. The `Check::Released049` groups' literal
/// pins moved farther on some (11 ulps on the BSDs and 1137 ulps on macOS x86_64, both through
/// `density_matched_altitude_m`'s bisection, which amplifies a last-bit difference), which is
/// why those groups are compared to 0.49.0 there instead; 0.49.0 matched this engine bit for bit
/// on every platform. Following be60e2b, the bound sits far below a physics change: every float
/// the aloft vapour model re-pinned moved by 327 ulps or more, and its only smaller changes were
/// two trajectory point counts, which every platform compares exactly.
const UNVERIFIED_LIBM_ULPS: u64 = 2;

/// The bit patterns another libm gives a few pinned values: `(group, case, label, libm, bits)`.
///
/// 0.53.0's exact unit constants re-pinned these groups from macOS (aarch64). The 0.53.0 pins
/// were then run natively in Linux glibc on aarch64 and on x86_64 (an AVX2 and FMA host, like
/// CI's), with every alternate switched off. Every value matched except these five, which are
/// the same on both: glibc rounds a libm call in the spin-drift and Magnus terms a last bit
/// apart from Apple's, and that ulp moves the lateral position `z` by 1 or 2 ulps (at most
/// 2.8e-17 m). It does so at one point of each RK4 sea-level spin-drift-and-jump flight, and at
/// 233 of the 1741 points of the RK4 Magnus flight at 1500 m and 100 %, three of whose 21
/// samples carry it into their drift. Each value stays pinned bit for bit on every exact-bit
/// platform: an alternate is accepted only on the libm it was measured on, and every other
/// exact-bit platform must match the primary pin. (musl is not an exact-bit platform, so it is
/// held to [`UNVERIFIED_LIBM_ULPS`] instead.)
///
/// The seven glibc alternates 0.50.0 recorded (the RK4 30-degree lob at 50 % and one Monte
/// Carlo range) are gone: glibc gives the primary bits for all seven under 0.53.0's pins.
/// [`every_libm_alternate_names_a_pinned_value_it_differs_from`] keeps the table honest.
const LIBM_ALTERNATES: &[(&str, &str, &str, Libm, u64)] = &[
    (
        "TS_EFFECTS_DRY",
        "spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh0",
        "points (time, x, y, z) digest",
        Libm::Glibc,
        0x6b6f6569d9b6c613,
    ),
    (
        "TS_EFFECTS_HUMID",
        "spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh50",
        "points (time, x, y, z) digest",
        Libm::Glibc,
        0x05f5871c31e29a60,
    ),
    (
        "TS_EFFECTS_HUMID",
        "spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh100",
        "points (time, x, y, z) digest",
        Libm::Glibc,
        0x1531558bcde457c4,
    ),
    (
        "TS_EFFECTS_HUMID",
        "magnus/rk4/1500m-25C-830hPa/rh100",
        "points (time, x, y, z) digest",
        Libm::Glibc,
        0xf940a4fe3adbd276,
    ),
    (
        "TS_EFFECTS_HUMID",
        "magnus/rk4/1500m-25C-830hPa/rh100",
        "sampled_points (distance, drop, drift, time, flag count) digest",
        Libm::Glibc,
        0xbaf27ff4fd7364a4,
    ),
];

/// The alternate bit pattern this build's libm may give `group`/`case`/`label`, if any.
fn libm_alternate(group: &str, case: &str, label: &str) -> Option<u64> {
    let libm = Libm::of_this_build()?;
    LIBM_ALTERNATES
        .iter()
        .find(|&&(g, c, l, alternate_libm, _)| {
            g == group && c == case && l == label && alternate_libm == libm
        })
        .map(|&(_, _, _, _, bits)| bits)
}

/// Every quantity of every case must equal its pin bit for bit (or, on the one libm that rounds
/// it differently, that libm's own recorded bits: [`LIBM_ALTERNATES`]).
fn assert_bits(group: &str, actual: &Probe, expected: Pinned) {
    case_shape_or_panic(group, actual, expected);
    let mut moved = Vec::new();
    let mut total = 0;
    for ((name, pins), (_, bits)) in actual.iter().zip(expected) {
        for ((label, pin), &want) in pins.entries.iter().zip(bits.iter()) {
            total += 1;
            if pin.bits() != want && libm_alternate(group, name, label) != Some(pin.bits()) {
                let pinned = match pin {
                    Pin::F(_) => format!("{:?}", f64::from_bits(want)),
                    Pin::N(_) | Pin::D(_) => format!("{want}"),
                };
                moved.push(format!(
                    "  {name} :: {label}: pinned {want:#018x} ({pinned}), now {:#018x} ({})",
                    pin.bits(),
                    describe(*pin)
                ));
            }
        }
    }
    assert!(
        moved.is_empty(),
        "{group}: {} of {total} byte-identity pins moved:\n{}",
        moved.len(),
        moved.join("\n")
    );
}

/// The distance between two finite `f64`s in units in the last place: how many representable
/// values lie between them (0 for equal values, 0.0 and -0.0 included).
fn ulps_apart(a: f64, b: f64) -> u64 {
    // Map each bit pattern onto a line where adjacent floats are adjacent integers.
    let line = |x: f64| -> i128 {
        let bits = x.to_bits() as i64;
        i128::from(if bits < 0 { i64::MIN - bits } else { bits })
    };
    (line(a) - line(b)).unsigned_abs() as u64
}

/// On a platform whose libm the pins were not captured or checked on: each float within `ulps`
/// of its pin (a NaN pin must stay that NaN), each count, flag and text hash exactly. Digests are
/// skipped: one ulp anywhere in a trajectory changes every bit of its digest, so a digest can
/// only be compared bit for bit.
fn assert_within_ulps(group: &str, actual: &Probe, expected: Pinned, ulps: u64) {
    case_shape_or_panic(group, actual, expected);
    let mut moved = Vec::new();
    let mut total = 0;
    for ((name, pins), (_, bits)) in actual.iter().zip(expected) {
        for ((label, pin), &want) in pins.entries.iter().zip(bits.iter()) {
            total += 1;
            let ok = match *pin {
                Pin::D(_) => true,
                Pin::N(value) => value == want,
                Pin::F(value) => {
                    let pinned = f64::from_bits(want);
                    if pinned.is_nan() || value.is_nan() {
                        value.to_bits() == want
                    } else {
                        ulps_apart(value, pinned) <= ulps
                    }
                }
            };
            if !ok {
                let detail = match *pin {
                    Pin::F(value) => format!(
                        "pinned {:?}, now {value:?} ({} ulps apart, allowed {ulps})",
                        f64::from_bits(want),
                        ulps_apart(value, f64::from_bits(want))
                    ),
                    _ => format!("pinned {want}, now {}", describe(*pin)),
                };
                moved.push(format!("  {name} :: {label}: {detail}"));
            }
        }
    }
    assert!(
        moved.is_empty(),
        "{group}: {} of {total} pins moved beyond {ulps} ulps (counts exactly) on a libm the \
         pins were not captured on:\n{}",
        moved.len(),
        moved.join("\n")
    );
}

/// This crate and the released 0.49.0 crate, asked the same questions on this platform, must
/// give the same answers bit for bit: every case, every label, every value, digests included.
#[cfg(not(target_arch = "wasm32"))]
fn assert_same_as_released(group: &str, current: &Probe, released: &Probe) {
    let names =
        |probe: &Probe| -> Vec<String> { probe.iter().map(|(name, _)| name.clone()).collect() };
    assert_eq!(
        names(current),
        names(released),
        "{group}: this engine's and 0.49.0's probes name different cases"
    );
    let mut moved = Vec::new();
    let mut total = 0;
    for ((name, now), (_, then)) in current.iter().zip(released) {
        let labels = |pins: &Pins| -> Vec<String> {
            pins.entries
                .iter()
                .map(|(label, _)| label.clone())
                .collect()
        };
        assert_eq!(
            labels(now),
            labels(then),
            "{group}/{name}: this engine's and 0.49.0's probes record different quantities"
        );
        for ((label, pin), (_, was)) in now.entries.iter().zip(&then.entries) {
            total += 1;
            if pin.bits() != was.bits() {
                moved.push(format!(
                    "  {name} :: {label}: 0.49.0 {:#018x} ({}), this engine {:#018x} ({})",
                    was.bits(),
                    describe(*was),
                    pin.bits(),
                    describe(*pin)
                ));
            }
        }
    }
    assert!(
        moved.is_empty(),
        "{group}: {} of {total} values differ from the released 0.49.0 engine run beside this \
         one on this platform:\n{}",
        moved.len(),
        moved.join("\n")
    );
}

/// Print a probe as the Rust constant this file pins it with.
fn print_probe(const_name: &str, probe: &Probe) {
    println!("const {const_name}: Pinned = &[");
    for (name, pins) in probe {
        println!("    (");
        println!("        {name:?},");
        println!("        &[");
        for chunk in pins.bits().chunks(4) {
            let line: Vec<String> = chunk.iter().map(|bits| format!("{bits:#018x}")).collect();
            println!("            {},", line.join(", "));
        }
        println!("        ],");
        println!("    ),");
    }
    println!("];");
    println!();
}

/// How a group is held to its pins (see the module docs).
#[derive(Clone, Copy)]
enum Check {
    /// To the released 0.49.0 crate run beside this one, bit for bit on every platform (`None`
    /// on wasm32, where the old crate is not built and these tests do not run), and to the
    /// literal pins bit for bit on an exact-bit platform.
    Released049(Option<fn() -> Probe>),
    /// To the literal pins: bit for bit on an exact-bit platform, within
    /// [`UNVERIFIED_LIBM_ULPS`] (digests skipped) on any other.
    Pinned,
}

// =================================================================================================
// Shared fixture: a .308 175 gr-class load (G7 0.243, 823 m/s, 1:10")
// =================================================================================================

const MASS_KG: f64 = 0.01134;
const DIAMETER_M: f64 = 0.00782;
const LENGTH_M: f64 = 0.031;
const MUZZLE_VELOCITY_MPS: f64 = 823.0;
const BC_G7: f64 = 0.243;
const TWIST_IN: f64 = 10.0;
const FLAT_MUZZLE_ANGLE_RAD: f64 = 0.002;
/// 30 degrees: a high-angle lob that climbs more than a kilometre above the station, so the
/// aloft (lapse) half of the air model carries real weight.
const LOB_MUZZLE_ANGLE_RAD: f64 = std::f64::consts::FRAC_PI_6;
/// 4 m/s from the right, so lateral position is never trivially zero.
const CROSSWIND_MPS: f64 = 4.0;
const CROSSWIND_FROM_RAD: f64 = std::f64::consts::FRAC_PI_2;

#[derive(Clone, Copy)]
enum Method {
    Euler,
    Rk4,
    Rk45,
}

impl Method {
    const ALL: [Method; 3] = [Method::Euler, Method::Rk4, Method::Rk45];

    fn name(self) -> &'static str {
        match self {
            Method::Euler => "euler",
            Method::Rk4 => "rk4",
            Method::Rk45 => "rk45",
        }
    }

    fn flags(self) -> (bool, bool) {
        match self {
            Method::Euler => (false, false),
            Method::Rk4 => (true, false),
            Method::Rk45 => (true, true),
        }
    }
}

/// A station the solver is constructed for.
#[derive(Clone, Copy)]
struct Station {
    name: &'static str,
    altitude_m: f64,
    temperature_c: f64,
    pressure_hpa: f64,
    /// `true`: `TrajectorySolver::new_with_station_presence(.., BOTH)`, the presence-aware
    /// constructor; `false`: the same with `NEITHER`, which is exactly what the presence-blind
    /// `TrajectorySolver::new` calls.
    presence_aware: bool,
}

/// ICAO standard sea level through the presence-blind constructor.
const SEA_LEVEL: Station = Station {
    name: "icao-sea-level",
    altitude_m: 0.0,
    temperature_c: 15.0,
    pressure_hpa: 1013.25,
    presence_aware: false,
};

/// 1500 m with a temperature and pressure far from ICAO's 5.25 C / 845.6 hPa there, through
/// the presence-aware constructor (both supplied, so both fly as given).
const HIGH_STATION: Station = Station {
    name: "1500m-25C-830hPa",
    altitude_m: 1500.0,
    temperature_c: 25.0,
    pressure_hpa: 830.0,
    presence_aware: true,
};

const STATIONS: [Station; 2] = [SEA_LEVEL, HIGH_STATION];

/// Downrange atmosphere zones for a station.
#[derive(Clone, Copy, PartialEq)]
enum Zones {
    None,
    /// Two zones whose RH (20 %, 80 %) differs from each other and from every station RH.
    Humid,
    /// The same two zones, both at RH 0.
    Dry,
}

impl Zones {
    fn name(self) -> &'static str {
        match self {
            Zones::None => "no-zones",
            Zones::Humid => "zones-rh20-rh80",
            Zones::Dry => "zones-rh0-rh0",
        }
    }

    fn segments(self, station: Station) -> Option<Vec<(f64, f64, f64, f64)>> {
        let (near_rh, far_rh) = match self {
            Zones::None => return None,
            Zones::Humid => (20.0, 80.0),
            Zones::Dry => (0.0, 0.0),
        };
        Some(vec![
            (
                station.temperature_c + 2.0,
                station.pressure_hpa - 3.0,
                near_rh,
                400.0,
            ),
            (
                station.temperature_c - 3.0,
                station.pressure_hpa + 2.0,
                far_rh,
                100_000.0,
            ),
        ])
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Shot {
    /// Near-flat fire to 1000 m with sampling on.
    Flat,
    /// The 30-degree lob, until it falls 100 m below the muzzle (the default ground threshold).
    Lob,
}

impl Shot {
    fn name(self) -> &'static str {
        match self {
            Shot::Flat => "flat",
            Shot::Lob => "lob30",
        }
    }
}

// =================================================================================================
// The two engines: this crate, and the released 0.49.0 beside it
// =================================================================================================

/// The probes on this crate, plus the FFI probe, which only this crate can link.
mod current {
    #![allow(dead_code)]
    use super::*;
    use ballistics_engine as engine;

    /// The calls whose signatures 0.50.0 changed, in 0.50.0's form.
    mod shim {
        use super::*;
        use engine::fast_trajectory::FastIntegrationParams;
        use engine::trajectory_integration::TrajectoryParams;
        use engine::{KernelAtmosphere, RelativeHumidity};
        use std::collections::HashMap;

        /// Each sample's flag count, as the probes digest it: this engine's flags as they are.
        pub(super) fn sample_flag_counts(
            samples: &[engine::trajectory_sampling::TrajectorySample],
        ) -> Vec<f64> {
            samples
                .iter()
                .map(|sample| sample.flags.len() as f64)
                .collect()
        }

        /// The pinned kernel atmospheres were written as legacy tuples; 0.50.0 moved the kernels
        /// onto `KernelAtmosphere`, and `from_legacy_params` at 0 % RH is the one-line migration
        /// (a dry station keeps its tuple's ratio verbatim; the direct sentinel becomes uniform
        /// air).
        fn kernel_atmosphere(atmos_params: (f64, f64, f64, f64)) -> KernelAtmosphere {
            KernelAtmosphere::from_legacy_params(atmos_params, RelativeHumidity::DRY)
                .expect("pinned atmospheres are valid")
        }

        pub(super) fn trajectory_params(
            atmos_params: (f64, f64, f64, f64),
            atmo_sock: Option<AtmoSock>,
        ) -> TrajectoryParams {
            TrajectoryParams {
                mass_kg: MASS_KG,
                bc: BC_G7,
                drag_model: DragModel::G7,
                wind_segments: crosswind_segments(),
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
                bullet_length: LENGTH_M,
                plastic_tip_length: 0.0,
                twist_rate: TWIST_IN,
                custom_drag_table: None,
                cd_scale: 1.0,
                custom_drag_reference: false,
                bc_segments: None,
                use_bc_segments: false,
                bc_segments_data: None,
                ground_threshold: -1000.0,
                atmo_sock,
            }
        }

        pub(super) fn fast_params(
            atmos_params: (f64, f64, f64, f64),
            atmo_sock: Option<AtmoSock>,
        ) -> FastIntegrationParams {
            FastIntegrationParams {
                horiz: 800.0,
                vert: 0.0,
                initial_state: launch_state(),
                t_span: (0.0, 30.0),
                atmosphere: kernel_atmosphere(atmos_params),
                atmo_sock,
            }
        }

        pub(super) fn compute_derivatives(
            position: Vector3<f64>,
            velocity: Vector3<f64>,
            inputs: &BallisticInputs,
            wind: Vector3<f64>,
            atmos_params: (f64, f64, f64, f64),
            bc: f64,
            atmo_sock: Option<&AtmoSock>,
        ) -> [f64; 6] {
            engine::derivatives::compute_derivatives(
                position,
                velocity,
                inputs,
                wind,
                &kernel_atmosphere(atmos_params),
                bc,
                None,
                0.0,
                atmo_sock,
            )
        }

        /// The legacy binding entry, RK45 to 3 s (it takes no zones).
        pub(super) fn try_solve_trajectory_rust(
            initial_state: [f64; 6],
            wind_segments: Vec<WindSegment>,
            atmos_params: (f64, f64, f64, f64),
        ) -> Result<Vec<HashMap<String, f64>>, engine::trajectory_integration::KernelInputError>
        {
            engine::trajectory_integration::try_solve_trajectory_rust(
                initial_state,
                (0.0, 3.0),
                MASS_KG,
                BC_G7,
                DragModel::G7,
                wind_segments,
                kernel_atmosphere(atmos_params),
                None,
                false,
                false,
                false,
                "RK45".to_string(),
                1e-6,
                0.01,
                800.0,
            )
        }

        pub(super) fn aerodynamic_jump_launch_offset_rad(
            inputs: &BallisticInputs,
            atmos_params: (f64, f64, f64, f64),
        ) -> f64 {
            engine::fast_trajectory::aerodynamic_jump_launch_offset_rad(
                inputs,
                &kernel_atmosphere(atmos_params),
            )
        }

        /// The inputs at 0 % humidity (0.50.0's field is a percent).
        pub(super) fn dry(inputs: BallisticInputs) -> BallisticInputs {
            BallisticInputs {
                humidity_percent: 0.0,
                ..inputs
            }
        }
    }

    include!("humidity_byte_identity/probes.rs");

    #[cfg(feature = "ffi")]
    fn front_end_ffi(humid: bool) -> Probe {
        use engine::ffi::{
            ballistics_calculate_trajectory, ballistics_free_trajectory_result,
            FFIAtmosphericConditions, FFIBallisticInputs, FFIWindConditions,
        };

        let mut cases = Vec::new();
        let rhs: &[f64] = if humid { &[50.0, 100.0] } else { &[0.0] };
        for station in STATIONS {
            for &rh in rhs {
                let inputs = FFIBallisticInputs {
                    muzzle_velocity: MUZZLE_VELOCITY_MPS,
                    muzzle_angle: FLAT_MUZZLE_ANGLE_RAD,
                    bc_value: BC_G7,
                    bullet_mass: MASS_KG,
                    bullet_diameter: DIAMETER_M,
                    bc_type: 1, // G7
                    sight_height: 0.05,
                    target_distance: 600.0,
                    temperature: station.temperature_c,
                    twist_rate: TWIST_IN,
                    is_twist_right: 1,
                    shooting_angle: 0.0,
                    altitude: station.altitude_m,
                    latitude: f64::NAN,
                    azimuth_angle: 0.0,
                    use_rk4: 1,
                    use_adaptive_rk45: 0,
                    enable_wind_shear: 0,
                    enable_trajectory_sampling: 1,
                    sample_interval: 50.0,
                    enable_pitch_damping: 0,
                    enable_precession_nutation: 0,
                    // Off: Litz drift is a per-point powf, whose last bit differs between libms
                    // (see the module docs). TS_EFFECTS_* and STABILITY_SPIN_JUMP pin it.
                    enable_spin_drift: 0,
                    enable_magnus: 0,
                    enable_coriolis: 0,
                    shot_azimuth: 0.0,
                    cant_angle: 0.0,
                    zero_poi_vertical: 0.0,
                    zero_poi_horizontal: 0.0,
                    sight_offset_lateral: 0.0,
                };
                let wind = FFIWindConditions {
                    speed: CROSSWIND_MPS,
                    direction: CROSSWIND_FROM_RAD,
                    vertical_speed: 0.0,
                };
                let atmosphere = FFIAtmosphericConditions {
                    temperature: station.temperature_c,
                    pressure: station.pressure_hpa,
                    humidity: rh,
                    altitude: station.altitude_m,
                };
                let name = format!("ffi-trajectory/rk4/{}/rh{rh}", station.name);
                let mut pins = Pins::default();
                // SAFETY: every pointer is to a live local, and the result is freed exactly once.
                unsafe {
                    let result =
                        ballistics_calculate_trajectory(&inputs, &wind, &atmosphere, 600.0, 1.0);
                    assert!(!result.is_null(), "{name}: FFI solve returned null");
                    let r = &*result;
                    pins.f("max_range", r.max_range);
                    pins.f("max_height", r.max_height);
                    pins.f("time_of_flight", r.time_of_flight);
                    pins.f("impact_velocity", r.impact_velocity);
                    pins.f("impact_energy", r.impact_energy);
                    pins.f("transonic_mach (NaN when absent)", r.transonic_mach);
                    let points = std::slice::from_raw_parts(r.points, r.point_count as usize);
                    let samples = std::slice::from_raw_parts(
                        r.sampled_points,
                        r.sampled_point_count as usize,
                    );
                    pins.n("point_count", points.len() as u64);
                    let last = points.last().expect("points");
                    pins.f("points[last].time", last.time);
                    pins.f("points[last].position_x", last.position_x);
                    pins.f("points[last].position_y", last.position_y);
                    pins.f("points[last].position_z", last.position_z);
                    pins.f("points[last].velocity_magnitude", last.velocity_magnitude);
                    pins.digest(
                        "points (time, x, y, z)",
                        points.iter().flat_map(|point| {
                            [
                                point.time,
                                point.position_x,
                                point.position_y,
                                point.position_z,
                            ]
                        }),
                    );
                    pins.n("sampled_point_count", samples.len() as u64);
                    pins.digest(
                        "sampled_points (distance, time, drop, windage)",
                        samples.iter().flat_map(|sample| {
                            [
                                sample.distance,
                                sample.time,
                                sample.drop_meters,
                                sample.windage_meters,
                            ]
                        }),
                    );
                    let middle = &samples[samples.len() / 2];
                    pins.f("sampled_points[mid].velocity_mps", middle.velocity_mps);
                    pins.f("sampled_points[mid].mach", middle.mach);
                    ballistics_free_trajectory_result(result);
                }
                cases.push((name, pins));
            }
        }
        cases
    }

    #[cfg(feature = "ffi")]
    pub(super) fn probe_ffi_trajectory_dry() -> Probe {
        front_end_ffi(false)
    }

    #[cfg(feature = "ffi")]
    pub(super) fn probe_ffi_trajectory_humid() -> Probe {
        front_end_ffi(true)
    }
}

/// The same probes on the released 0.49.0 crate. Its kernels still take the legacy atmosphere
/// tuple and its inputs a humidity fraction, so its shim passes them through unchanged: exactly
/// the calls the byte-identity probes made when these pins were generated on 0.49.0.
#[cfg(not(target_arch = "wasm32"))]
mod released_0_49_0 {
    #![allow(dead_code)]
    use super::*;
    use ballistics_engine_049 as engine;

    /// The calls whose signatures 0.50.0 changed, in 0.49.0's form.
    mod shim {
        use super::*;
        use engine::fast_trajectory::FastIntegrationParams;
        use engine::trajectory_integration::TrajectoryParams;
        use std::collections::HashMap;

        /// Each sample's flag count, with the zero-crossing flag placed as 0.53.0 places it: on
        /// the sample NEAREST each crossing of the line of sight (0.49.0 flagged the first
        /// sample past it), by the rule `trajectory_sampling` documents. 0.53.0 moved that flag
        /// on purpose, so the sampled table's Zero row is the zero; this migration is the whole
        /// of that change, so every other flag and every sampled distance, drop, drift and time
        /// is still held to 0.49.0 bit for bit.
        pub(super) fn sample_flag_counts(
            samples: &[engine::trajectory_sampling::TrajectorySample],
        ) -> Vec<f64> {
            use engine::trajectory_sampling::TrajectoryFlag;
            const ON_THE_LINE_M: f64 = 1e-6;
            let mut zero: Vec<bool> = samples
                .iter()
                .map(|sample| sample.drop_m.abs() <= ON_THE_LINE_M)
                .collect();
            for i in 0..samples.len().saturating_sub(1) {
                let (current, next) = (samples[i].drop_m, samples[i + 1].drop_m);
                if (current < -ON_THE_LINE_M && next >= -ON_THE_LINE_M)
                    || (current > ON_THE_LINE_M && next <= ON_THE_LINE_M)
                {
                    let fraction = current / (current - next);
                    zero[if fraction <= 0.5 { i } else { i + 1 }] = true;
                }
            }
            samples
                .iter()
                .zip(zero)
                .map(|(sample, zero)| {
                    let others = sample
                        .flags
                        .iter()
                        .filter(|flag| **flag != TrajectoryFlag::ZeroCrossing)
                        .count();
                    (others + usize::from(zero)) as f64
                })
                .collect()
        }

        pub(super) fn trajectory_params(
            atmos_params: (f64, f64, f64, f64),
            atmo_sock: Option<AtmoSock>,
        ) -> TrajectoryParams {
            TrajectoryParams {
                mass_kg: MASS_KG,
                bc: BC_G7,
                drag_model: DragModel::G7,
                wind_segments: crosswind_segments(),
                atmos_params,
                omega_vector: None,
                enable_spin_drift: false,
                enable_magnus: false,
                enable_coriolis: false,
                target_distance_m: 800.0,
                enable_wind_shear: false,
                wind_shear_model: "none".to_string(),
                shooter_altitude_m: 0.0,
                is_twist_right: true,
                shooting_angle: 0.0,
                bullet_diameter: DIAMETER_M,
                bullet_length: LENGTH_M,
                twist_rate: TWIST_IN,
                custom_drag_table: None,
                cd_scale: 1.0,
                custom_drag_reference: false,
                bc_segments: None,
                use_bc_segments: false,
                bc_segments_data: None,
                ground_threshold: -1000.0,
                atmo_sock,
            }
        }

        pub(super) fn fast_params(
            atmo_params: (f64, f64, f64, f64),
            atmo_sock: Option<AtmoSock>,
        ) -> FastIntegrationParams {
            FastIntegrationParams {
                horiz: 800.0,
                vert: 0.0,
                initial_state: launch_state(),
                t_span: (0.0, 30.0),
                atmo_params,
                atmo_sock,
            }
        }

        pub(super) fn compute_derivatives(
            position: Vector3<f64>,
            velocity: Vector3<f64>,
            inputs: &BallisticInputs,
            wind: Vector3<f64>,
            atmos_params: (f64, f64, f64, f64),
            bc: f64,
            atmo_sock: Option<&AtmoSock>,
        ) -> [f64; 6] {
            engine::derivatives::compute_derivatives(
                position,
                velocity,
                inputs,
                wind,
                atmos_params,
                bc,
                None,
                0.0,
                atmo_sock,
            )
        }

        /// The legacy binding entry, RK45 to 3 s (it takes no zones).
        pub(super) fn try_solve_trajectory_rust(
            initial_state: [f64; 6],
            wind_segments: Vec<WindSegment>,
            atmos_params: (f64, f64, f64, f64),
        ) -> Result<Vec<HashMap<String, f64>>, engine::wind::WindSegmentError> {
            engine::trajectory_integration::try_solve_trajectory_rust(
                initial_state,
                (0.0, 3.0),
                MASS_KG,
                BC_G7,
                DragModel::G7,
                wind_segments,
                atmos_params,
                None,
                false,
                false,
                false,
                "RK45".to_string(),
                1e-6,
                0.01,
                800.0,
            )
        }

        pub(super) fn aerodynamic_jump_launch_offset_rad(
            inputs: &BallisticInputs,
            atmos_params: (f64, f64, f64, f64),
        ) -> f64 {
            engine::fast_trajectory::aerodynamic_jump_launch_offset_rad(inputs, atmos_params)
        }

        /// The inputs at 0 % humidity (0.49.0's field is a fraction).
        pub(super) fn dry(inputs: BallisticInputs) -> BallisticInputs {
            BallisticInputs {
                humidity: 0.0,
                ..inputs
            }
        }
    }

    include!("humidity_byte_identity/probes.rs");
}

/// `Check::Released049` with this group's 0.49.0 probe (none on wasm32, where the 0.49.0 crate is
/// not a dependency and these tests do not run).
#[cfg(not(target_arch = "wasm32"))]
macro_rules! released {
    ($probe:ident) => {
        Check::Released049(Some(released_0_49_0::$probe))
    };
}
#[cfg(target_arch = "wasm32")]
macro_rules! released {
    ($probe:ident) => {
        Check::Released049(None)
    };
}

// =================================================================================================
// The groups, their pins, and the tests
// =================================================================================================

/// One pinned group, as the generator prints it and the tests check it.
struct Group {
    /// The constant the group is pinned in.
    name: &'static str,
    /// The doc comment printed above the constant: what is pinned, and which later step may
    /// change it.
    header: &'static str,
    probe: fn() -> Probe,
    pinned: Pinned,
    check: Check,
    /// The cargo feature the group needs, if any.
    feature: Option<&'static str>,
}

const IMMUTABLE: &str = "IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model \
                         included.";
const ALOFT_MODEL_ONLY: &str = "MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical \
                                through every other change in 0.50.0.";

/// Every pinned group, in file order.
fn groups() -> Vec<Group> {
    let group = |name, header, probe, pinned, check| Group {
        name,
        header,
        probe,
        pinned,
        check,
        feature: None,
    };
    #[allow(unused_mut)]
    let mut groups = vec![
        group(
            "TS_FLAT_DRY",
            "`TrajectorySolver::solve`, flat fire to 1000 m with sampling: Euler, RK4 and RK45 \
             at ICAO sea level (presence-blind) and at 1500 m, 25 C, 830 hPa (presence-aware), \
             without zones and with two dry zones. RH 0 throughout.",
            current::probe_ts_flat_dry,
            TS_FLAT_DRY,
            Check::Pinned,
        ),
        group(
            "TS_FLAT_HUMID",
            "`TrajectorySolver::solve`, flat fire, the same methods and stations: station RH 0 \
             under humid zones (RH 20 then 80), and station RH 50 and 100 with and without \
             those zones.",
            current::probe_ts_flat_humid,
            TS_FLAT_HUMID,
            Check::Pinned,
        ),
        group(
            "TS_LOB_DRY",
            "`TrajectorySolver::solve`, the 30-degree lob to ground impact, Euler, RK4 and RK45 \
             at both stations, RH 0, no zones.",
            current::probe_ts_lob_dry,
            TS_LOB_DRY,
            Check::Pinned,
        ),
        group(
            "TS_LOB_HUMID",
            "`TrajectorySolver::solve`, the 30-degree lob: RH 50 and 100 without zones, and RH 50 \
             under humid zones.",
            current::probe_ts_lob_humid,
            TS_LOB_HUMID,
            Check::Pinned,
        ),
        group(
            "TS_EFFECTS_DRY",
            "`TrajectorySolver::solve` (RK4, flat) with Litz spin drift plus aerodynamic jump, \
             and with Magnus, at both stations, RH 0.",
            current::probe_ts_effects_dry,
            TS_EFFECTS_DRY,
            Check::Pinned,
        ),
        group(
            "TS_EFFECTS_HUMID",
            "As `TS_EFFECTS_DRY`, at RH 50 and 100.",
            current::probe_ts_effects_humid,
            TS_EFFECTS_HUMID,
            Check::Pinned,
        ),
        group(
            "ZERO_DRY",
            "`calculate_zero_angle_with_station_presence` to 300 m (every zero trial flies \
             `calculate_acceleration`), Euler, RK4 and RK45 at both stations, RH 0. The \
             bisection stops at 1e-7 rad, so a zero pin moves only when a trial height changes \
             sign; the flight groups are the sensitive ones.",
            current::probe_zero_dry,
            ZERO_DRY,
            released!(probe_zero_dry),
        ),
        group(
            "ZERO_HUMID",
            "As `ZERO_DRY`, at RH 50 and 100.",
            current::probe_zero_humid,
            ZERO_HUMID,
            Check::Pinned,
        ),
        group(
            "MONTE_CARLO_DEFAULT_HUMIDITY",
            "Seeded `TrajectorySolver` Monte Carlo at the `BallisticInputs` default humidity \
             (50 %): the CLI's seeded entry at ICAO sea level, and the presence-aware entry the \
             FFI Monte Carlo runs on, at 1500 m.",
            current::probe_monte_carlo_default_humidity,
            MONTE_CARLO_DEFAULT_HUMIDITY,
            Check::Pinned,
        ),
        group(
            "STATION_AIR",
            "Station density and sound speed: `calculate_atmosphere` over altitude, T/P override \
             and RH, plus `calculate_air_density_cimp` and `moist_speed_of_sound`. Station air \
             is not part of the aloft model, so this holds through it at every RH.",
            current::probe_station_air,
            STATION_AIR,
            released!(probe_station_air),
        ),
        group(
            "LOCAL_AIR_DRY",
            "`get_local_atmosphere_humid` from 200 m below each station base to 25 km above it, \
             RH 0.",
            current::probe_local_air_dry,
            LOCAL_AIR_DRY,
            released!(probe_local_air_dry),
        ),
        group(
            "LOCAL_AIR_HUMID",
            "As `LOCAL_AIR_DRY`, at RH 37.5, 50 and 100. The legacy wrapper shares `air_at`'s \
             composition, so the aloft model reaches it.",
            current::probe_local_air_humid,
            LOCAL_AIR_HUMID,
            Check::Pinned,
        ),
        group(
            "DENSITY_ALTITUDE",
            "NWS pressure altitude, the FAA-rule and density-matched density altitudes, the \
             density-altitude entry inverse, and the `atmosphere.density_altitude` service.",
            current::probe_density_altitude,
            DENSITY_ALTITUDE,
            released!(probe_density_altitude),
        ),
        group(
            "STABILITY_SPIN_JUMP",
            "Muzzle Miller Sg (the published dry T/P correction, kept deliberately; a humid \
             correction was rejected), Litz spin drift, the fast path's aerodynamic-jump offset, \
             and `TrajectorySolver`'s aerodynamic-jump components, which depend on station T/P \
             only and so are pinned at every RH.",
            current::probe_stability_spin_jump,
            STABILITY_SPIN_JUMP,
            Check::Pinned,
        ),
        group(
            "KERNEL_DIRECT",
            "Kernel direct (uniform) mode, density 1.1 kg/m3 and sound speed 335 m/s: \
             `compute_derivatives`, `try_integrate_trajectory` RK4 and RK45, \
             `try_solve_trajectory_rust`, `fast_integrate` and `fast_integrate_with_segments`. \
             0.50.0 migrates the tuple to the uniform `KernelAtmosphere`; the values do not move.",
            current::probe_kernel_direct,
            KERNEL_DIRECT,
            Check::Pinned,
        ),
        group(
            "KERNEL_STANDARD_RH0",
            "Kernel standard mode at RH 0, station and zones dry, the same families plus the lean \
             Monte Carlo, at both stations.",
            current::probe_kernel_standard_rh0,
            KERNEL_STANDARD_RH0,
            Check::Pinned,
        ),
        group(
            "FRONT_ENDS_DRY",
            "One in-process call through each JSON front end, RH 0: solve-json decoded and run \
             by `solve_v1` (Euler at sea level, RK45 at 1500 m), and `card_service::come_ups_v1` \
             at both stations.",
            current::probe_front_ends_dry,
            FRONT_ENDS_DRY,
            Check::Pinned,
        ),
        group(
            "FRONT_ENDS_HUMID",
            "As `FRONT_ENDS_DRY` with humidity: solve-json at RH 0.5 (RK4, sea level) and 0.9 \
             (RK45, 1500 m), and the come-ups card at 50 and 100 %.",
            current::probe_front_ends_humid,
            FRONT_ENDS_HUMID,
            Check::Pinned,
        ),
    ];
    #[cfg(feature = "bridge")]
    groups.extend([
        Group {
            feature: Some("bridge"),
            ..group(
                "BRIDGE_SOLVE_DRY",
                "The bridge `solve` command (`bridge_call`) on the `FRONT_ENDS_DRY` requests.",
                current::probe_bridge_solve_dry,
                BRIDGE_SOLVE_DRY,
                Check::Pinned,
            )
        },
        Group {
            feature: Some("bridge"),
            ..group(
                "BRIDGE_SOLVE_HUMID",
                "The bridge `solve` command on the `FRONT_ENDS_HUMID` requests.",
                current::probe_bridge_solve_humid,
                BRIDGE_SOLVE_HUMID,
                Check::Pinned,
            )
        },
    ]);
    #[cfg(feature = "ffi")]
    groups.extend([
        Group {
            feature: Some("ffi"),
            ..group(
                "FFI_TRAJECTORY_DRY",
                "The FFI single solve `ballistics_calculate_trajectory` (RK4, sampling and spin \
                 drift on) at both stations, RH 0.",
                current::probe_ffi_trajectory_dry,
                FFI_TRAJECTORY_DRY,
                // 0.49.0's C ABI exports the same #[no_mangle] symbols as this crate's, so the
                // two cannot be linked into one test binary: no runtime oracle.
                Check::Pinned,
            )
        },
        Group {
            feature: Some("ffi"),
            ..group(
                "FFI_TRAJECTORY_HUMID",
                "As `FFI_TRAJECTORY_DRY`, at RH 50 and 100.",
                current::probe_ffi_trajectory_humid,
                FFI_TRAJECTORY_HUMID,
                Check::Pinned,
            )
        },
    ]);
    groups
}

/// Whether a group's constant may change with the aloft vapour model: every group whose cases
/// involve an RH above
/// zero, at the station or in a zone, except the station-air and stability groups.
fn aloft_model_may_change(name: &str) -> bool {
    name.ends_with("_HUMID") || name == "MONTE_CARLO_DEFAULT_HUMIDITY"
}

fn group_named(name: &str) -> Group {
    groups()
        .into_iter()
        .find(|group| group.name == name)
        .unwrap_or_else(|| panic!("no group {name}"))
}

/// Hold one group to its pins the way its [`Check`] says, on this platform.
fn check_group(name: &str) {
    let group = group_named(name);
    let probe = (group.probe)();
    let exact_bit_platform = Libm::of_this_build().is_some();
    match group.check {
        Check::Released049(released) => {
            #[cfg(not(target_arch = "wasm32"))]
            assert_same_as_released(
                name,
                &probe,
                &released.expect("the 0.49.0 probe exists off wasm32")(),
            );
            #[cfg(target_arch = "wasm32")]
            let _ = released;
            if exact_bit_platform {
                assert_bits(name, &probe, group.pinned);
            }
        }
        Check::Pinned => {
            if exact_bit_platform {
                assert_bits(name, &probe, group.pinned);
            } else {
                assert_within_ulps(name, &probe, group.pinned, UNVERIFIED_LIBM_ULPS);
            }
        }
    }
}

/// Wrap a header at 96 columns as `///` lines.
fn print_doc(text: &str) {
    let mut line = String::new();
    for word in text.split_whitespace() {
        if !line.is_empty() && line.len() + 1 + word.len() > 96 {
            println!("/// {line}");
            line.clear();
        }
        if !line.is_empty() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if !line.is_empty() {
        println!("/// {line}");
    }
}

/// Regenerate the constants below from the current engine. Never run to "fix" a failing pin:
/// a moved pin is a physics change to explain, not a constant to refresh.
#[test]
#[ignore = "generator: prints the pinned constants from the current engine"]
fn print_current_pin_values() {
    for group in groups() {
        let probe = (group.probe)();
        print_doc(group.header);
        println!("///");
        print_doc(if aloft_model_may_change(group.name) {
            ALOFT_MODEL_ONLY
        } else {
            IMMUTABLE
        });
        if let Some(feature) = group.feature {
            println!("#[cfg(feature = {feature:?})]");
        }
        // rustfmt would put every 18-character literal on its own line.
        println!("#[rustfmt::skip]");
        print_probe(group.name, &probe);
    }
}

macro_rules! pin_test {
    ($test:ident, $group:ident) => {
        #[test]
        fn $test() {
            check_group(stringify!($group));
        }
    };
}

pin_test!(trajectory_solver_flat_dry_is_byte_identical, TS_FLAT_DRY);
pin_test!(
    trajectory_solver_flat_humid_is_byte_identical,
    TS_FLAT_HUMID
);
pin_test!(trajectory_solver_lob_dry_is_byte_identical, TS_LOB_DRY);
pin_test!(trajectory_solver_lob_humid_is_byte_identical, TS_LOB_HUMID);
pin_test!(
    trajectory_solver_effects_dry_are_byte_identical,
    TS_EFFECTS_DRY
);
pin_test!(
    trajectory_solver_effects_humid_are_byte_identical,
    TS_EFFECTS_HUMID
);
pin_test!(zero_angles_dry_are_byte_identical, ZERO_DRY);
pin_test!(zero_angles_humid_are_byte_identical, ZERO_HUMID);
pin_test!(
    seeded_monte_carlo_at_default_humidity_is_byte_identical,
    MONTE_CARLO_DEFAULT_HUMIDITY
);
pin_test!(station_air_is_byte_identical, STATION_AIR);
pin_test!(local_air_dry_is_byte_identical, LOCAL_AIR_DRY);
pin_test!(local_air_humid_is_byte_identical, LOCAL_AIR_HUMID);
pin_test!(density_altitude_is_byte_identical, DENSITY_ALTITUDE);
pin_test!(
    stability_spin_drift_and_jump_are_byte_identical,
    STABILITY_SPIN_JUMP
);
pin_test!(kernel_direct_mode_is_byte_identical, KERNEL_DIRECT);
pin_test!(
    kernel_standard_mode_at_rh0_is_byte_identical,
    KERNEL_STANDARD_RH0
);
pin_test!(front_ends_dry_are_byte_identical, FRONT_ENDS_DRY);
pin_test!(front_ends_humid_are_byte_identical, FRONT_ENDS_HUMID);
#[cfg(feature = "bridge")]
pin_test!(bridge_solve_dry_is_byte_identical, BRIDGE_SOLVE_DRY);
#[cfg(feature = "bridge")]
pin_test!(bridge_solve_humid_is_byte_identical, BRIDGE_SOLVE_HUMID);
#[cfg(feature = "ffi")]
pin_test!(ffi_trajectory_dry_is_byte_identical, FFI_TRAJECTORY_DRY);
#[cfg(feature = "ffi")]
pin_test!(ffi_trajectory_humid_is_byte_identical, FFI_TRAJECTORY_HUMID);

/// Every group is checked by exactly one test: a group added to `groups()` without a
/// `pin_test!` would be generated and never compared.
#[test]
fn every_group_has_a_test() {
    let source = include_str!("humidity_byte_identity.rs");
    for group in groups() {
        let needle = format!(", {});", group.name);
        let tests = source.matches(&needle).count()
            + source.matches(&format!("    {}\n);", group.name)).count();
        assert_eq!(tests, 1, "{}: {tests} pin_test! entries", group.name);
    }
}

/// The IMMUTABLE groups 0.53.0's exact unit constants moved. 0.49.0 computes them with the
/// rounded factors, so it is no longer their oracle and each is held to its re-pinned literals.
const REPINNED_BY_EXACT_UNIT_CONSTANTS: &[&str] = &[
    "TS_FLAT_DRY",
    "TS_LOB_DRY",
    "TS_EFFECTS_DRY",
    "STABILITY_SPIN_JUMP",
    "KERNEL_DIRECT",
    "KERNEL_STANDARD_RH0",
    "FRONT_ENDS_DRY",
    "BRIDGE_SOLVE_DRY",
];

/// The groups held to 0.49.0 are exactly the ones whose promise is "this engine equals 0.49.0":
/// never a group the aloft vapour model may change (0.49.0 is not its oracle), and every
/// IMMUTABLE group except the one 0.49.0 cannot be linked for (its C ABI) and the ones 0.53.0's
/// exact unit constants moved.
#[test]
fn every_immutable_group_with_a_0_49_0_entry_is_held_to_0_49_0() {
    for group in groups() {
        let held_to_released = matches!(group.check, Check::Released049(_));
        if aloft_model_may_change(group.name) {
            assert!(
                !held_to_released,
                "{}: the aloft model may change it",
                group.name
            );
        } else if REPINNED_BY_EXACT_UNIT_CONSTANTS.contains(&group.name) {
            assert!(
                !held_to_released,
                "{}: 0.53.0's exact unit constants moved it off 0.49.0",
                group.name
            );
        } else if group.name != "FFI_TRAJECTORY_DRY" {
            assert!(
                held_to_released,
                "{}: IMMUTABLE, and 0.49.0 has it",
                group.name
            );
        }
    }
}

/// The released crate really is another engine: where the aloft vapour model moved the physics,
/// it disagrees with
/// this one. (Were the dev-dependency ever resolved to this crate itself, every
/// `Check::Released049` comparison would pass vacuously.)
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn the_released_engine_is_0_49_0_and_not_this_one() {
    let now = current::probe_local_air_humid();
    let then = released_0_49_0::probe_local_air_humid();
    let differing = now
        .iter()
        .zip(&then)
        .flat_map(|((_, a), (_, b))| a.entries.iter().zip(&b.entries))
        .filter(|((_, a), (_, b))| a.bits() != b.bits())
        .count();
    assert!(
        differing > 0,
        "0.49.0's aloft air equals this engine's: the oracle is not 0.49.0"
    );
    // And it agrees exactly with 0.49.0's own pins where those were captured.
    if Libm::of_this_build().is_some() {
        assert_bits(
            "LOCAL_AIR_DRY",
            &released_0_49_0::probe_local_air_dry(),
            LOCAL_AIR_DRY,
        );
    }
}

/// The released 0.49.0 engine is in Cargo.lock as a second `ballistics-engine` package, and the
/// release bump moves only this crate. At the 0.49.0 -> 0.50.0 bump both copies are 0.49.0, so a
/// root `cargo update -p ballistics-engine@0.49.0` (bump.sh's old line, and its fallback without
/// the version) is ambiguous and would stop `scripts/release/bump.sh`; `--workspace` is not.
#[test]
fn the_release_bump_moves_only_this_crate_and_never_the_0_49_0_oracle() {
    // Compiled in, so the test needs no checkout where it runs (a cross-built test binary).
    let lock = include_str!("../Cargo.lock");
    let engines: Vec<&str> = lock
        .split("[[package]]")
        .filter(|package| package.contains("\nname = \"ballistics-engine\"\n"))
        .collect();
    assert_eq!(
        engines.len(),
        2,
        "Cargo.lock: this crate and the 0.49.0 oracle"
    );
    assert_eq!(
        engines
            .iter()
            .filter(|package| package.contains("\nversion = \"0.49.0\"\n")
                && package.contains("\nsource = \"registry+"))
            .count(),
        1,
        "Cargo.lock: the oracle is the released 0.49.0 from crates.io"
    );
    let bump = include_str!("../scripts/release/bump.sh");
    let root_updates: Vec<&str> = bump
        .lines()
        .map(str::trim)
        .filter(|line| line.starts_with("cargo update") && !line.contains("--manifest-path"))
        .collect();
    assert_eq!(
        root_updates,
        ["cargo update --workspace"],
        "scripts/release/bump.sh must move Cargo.lock's own crate with --workspace alone"
    );
}

/// Each `LIBM_ALTERNATES` entry names a value the probe records, in a group held to its own
/// literal pins (one the aloft vapour model may re-pin, or one 0.53.0's exact unit constants
/// re-pinned) rather than to 0.49.0, and
/// differs from that value's primary pin, so no alternate can widen a pin that does not need it
/// or outlive the pin it was recorded for.
#[test]
fn every_libm_alternate_names_a_pinned_value_it_differs_from() {
    for &(group_name, case, label, _, bits) in LIBM_ALTERNATES {
        assert!(
            aloft_model_may_change(group_name)
                || REPINNED_BY_EXACT_UNIT_CONSTANTS.contains(&group_name),
            "{group_name} is IMMUTABLE and held to 0.49.0"
        );
        let group = group_named(group_name);
        let probe = (group.probe)();
        let (case_index, (_, pins)) = probe
            .iter()
            .enumerate()
            .find(|(_, (name, _))| name == case)
            .unwrap_or_else(|| panic!("{group_name}: no case {case}"));
        let label_index = pins
            .entries
            .iter()
            .position(|(entry, _)| entry == label)
            .unwrap_or_else(|| panic!("{group_name}/{case}: no {label}"));
        let (pinned_case, pinned_bits) = group.pinned[case_index];
        assert_eq!(pinned_case, case);
        assert_ne!(
            pinned_bits[label_index], bits,
            "{group_name}/{case} :: {label}: the alternate is the primary pin"
        );
    }
}

/// The ulp measure the unverified-libm comparison uses.
#[test]
fn ulps_apart_counts_representable_values() {
    assert_eq!(ulps_apart(1.0, 1.0), 0);
    assert_eq!(ulps_apart(0.0, -0.0), 0);
    assert_eq!(ulps_apart(1.0, f64::from_bits(1.0f64.to_bits() + 2)), 2);
    assert_eq!(ulps_apart(-1.0, f64::from_bits((-1.0f64).to_bits() + 3)), 3);
    assert_eq!(
        ulps_apart(f64::MIN_POSITIVE, -f64::MIN_POSITIVE),
        2 * f64::MIN_POSITIVE.to_bits()
    );
    assert_eq!(ulps_apart(5e-324, -5e-324), 2);
}

// ----- PINNED CONSTANTS (generated; see the module docs) -----------------------------------------

/// `TrajectorySolver::solve`, flat fire to 1000 m with sampling: Euler, RK4 and RK45 at ICAO sea
/// level (presence-blind) and at 1500 m, 25 C, 830 hPa (presence-aware), without zones and with two
/// dry zones. RH 0 throughout.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 390 of 648 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/no-zones` points[1967].drag_coefficient: 0.22108969080675558 -> 0.22108978788363676 (+4.39e-07)
/// - `flat/euler/icao-sea-level/rh0/zones-rh0-rh0` points[1966].drag_coefficient: 0.2109362367065642 -> 0.21093631586058478 (+3.75e-07)
/// - `flat/euler/1500m-25C-830hPa/rh0/no-zones` impact_energy: 893.7511092909059 -> 893.7512103460712 (+1.13e-07)
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh0-rh0` impact_energy: 889.9471386021055 -> 889.9472397052871 (+1.14e-07)
/// - `flat/rk4/icao-sea-level/rh0/no-zones` points[1966].drag_coefficient: 0.22224859456965668 -> 0.2222486941359458 (+4.48e-07)
/// - `flat/rk4/icao-sea-level/rh0/zones-rh0-rh0` points[1965].drag_coefficient: 0.21187124108513694 -> 0.21187132229987465 (+3.83e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh0/no-zones` impact_energy: 894.5961656724494 -> 894.5962667055046 (+1.13e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh0-rh0` impact_energy: 890.7802462200343 -> 890.7803473004103 (+1.13e-07)
/// - `flat/rk45/icao-sea-level/rh0/no-zones` points[200].drag_coefficient: 0.22226175819455177 -> 0.22226185768428597 (+4.48e-07)
/// - `flat/rk45/icao-sea-level/rh0/zones-rh0-rh0` points[200].drag_coefficient: 0.21187608083445225 -> 0.21187616189630573 (+3.83e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh0/no-zones` impact_energy: 894.5975930248168 -> 894.5976940682576 (+1.13e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh0-rh0` impact_energy: 890.7745458359768 -> 890.774646920076 (+1.13e-07)
///
/// Re-pinned by the 0.53.0 sampler fix, which moved the zero-crossing flag to the sample
/// nearest each crossing of the line of sight (`trajectory_sampling`; 0.49.0 to 0.52.0 flagged
/// the first sample past it). Only the `sampled_points` digest moved, through its per-sample
/// flag count, in 12 of the group's cases; every sampled distance, drop, drift and time is
/// unchanged (the 0.49.0 comparison places 0.49.0's zero flags by the new rule and passes).
/// Digest, pinned before -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/no-zones`: 0x83eba179114eb2cd -> 0x66cd469348928df5
/// - `flat/euler/icao-sea-level/rh0/zones-rh0-rh0`: 0xb9ba68e34787a7ec -> 0x3a2baf00045b2080
/// - `flat/euler/1500m-25C-830hPa/rh0/no-zones`: 0x254c68a6f261b0fb -> 0x6c4b0b529ed4a587
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh0-rh0`: 0xcd265b6e48e03ce5 -> 0x3a55073e9cfe0e5d
/// - `flat/rk4/icao-sea-level/rh0/no-zones`: 0xcf18b8e5b4398abf -> 0x524cad4e358871d3
/// - `flat/rk4/icao-sea-level/rh0/zones-rh0-rh0`: 0xc5c7977ce3cd4073 -> 0xb0753c9e550e576b
/// - `flat/rk4/1500m-25C-830hPa/rh0/no-zones`: 0x719d8bddea2f2b86 -> 0x3c4bb70a82ef225a
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh0-rh0`: 0xfda2bac7b04dbcc0 -> 0x3032a35dfe90a5f0
/// - `flat/rk45/icao-sea-level/rh0/no-zones`: 0x286921b765f8c763 -> 0x4973df2849aa2803
/// - `flat/rk45/icao-sea-level/rh0/zones-rh0-rh0`: 0xa997a95b3938ef17 -> 0xd45bafe7a768f44f
/// - `flat/rk45/1500m-25C-830hPa/rh0/no-zones`: 0xf391851593e3055a -> 0xd7c0572517d298d2
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh0-rh0`: 0x4d2911556051cc32 -> 0xb973d1928507fd46
///
/// Re-pinned again by 0.53.0's exact unit constants, which move the sampled distances, drops,
/// drifts and times the digest hashes as they move the floats above: each digest the sampler
/// fix re-pinned moved again (with the rounded factors put back, the sampler fix's held).
/// Digest, pinned before -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/no-zones`: 0x66cd469348928df5 -> 0xf80f5d186651c4bc
/// - `flat/euler/icao-sea-level/rh0/zones-rh0-rh0`: 0x3a2baf00045b2080 -> 0xe4cdcdd1fa29257c
/// - `flat/euler/1500m-25C-830hPa/rh0/no-zones`: 0x6c4b0b529ed4a587 -> 0xfece63477a0cf48c
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh0-rh0`: 0x3a55073e9cfe0e5d -> 0x8957436b04c9bd47
/// - `flat/rk4/icao-sea-level/rh0/no-zones`: 0x524cad4e358871d3 -> 0xc28b9aa4930ed785
/// - `flat/rk4/icao-sea-level/rh0/zones-rh0-rh0`: 0xb0753c9e550e576b -> 0x4c05e62b03f2b685
/// - `flat/rk4/1500m-25C-830hPa/rh0/no-zones`: 0x3c4bb70a82ef225a -> 0xaca1692295679e13
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh0-rh0`: 0x3032a35dfe90a5f0 -> 0xf7f29cf9fdb74728
/// - `flat/rk45/icao-sea-level/rh0/no-zones`: 0x4973df2849aa2803 -> 0x1e6a8fe9fd26a393
/// - `flat/rk45/icao-sea-level/rh0/zones-rh0-rh0`: 0xd45bafe7a768f44f -> 0x7a75d9e8d5204e64
/// - `flat/rk45/1500m-25C-830hPa/rh0/no-zones`: 0xd7c0572517d298d2 -> 0xd89a6dc7f4747ec9
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh0-rh0`: 0xb973d1928507fd46 -> 0x6e2fd24fe3f03b0f
#[rustfmt::skip]
const TS_FLAT_DRY: Pinned = &[
    (
        "flat/euler/icao-sea-level/rh0/no-zones",
        &[
            0x408f400000000000, 0x3fc06b98d8b95ab6, 0x3fff762969fd1b90, 0x407430ebc15cd3b0,
            0x40827e0cd800fb15, 0x407544b4bbbd89be, 0x0000000000000001, 0x4088244f8caa1c2b,
            0x0000000000000001, 0x408d392da8bc5093, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007b0,
            0x3f50624dd2f1a9fc, 0x3fea51b77335f980, 0x3f5aca4c868d28ff, 0xbec554a6aa570983,
            0x4089b3d07ab07fb0, 0x0000000000000001, 0x3fd30dc66fa3348a, 0x3fdf7ced916872b7,
            0x4075e449aaf9d3af, 0xbfd87bfabfcf12a0, 0xbfd0ff99781fab3a, 0x408346d616fa4bd4,
            0x0000000000000001, 0x3fd594d363f4f4d8, 0x3fef7ced916872b7, 0x40835059de87e9f2,
            0xc0062a3a327e76c1, 0xbfedd40ddca113bd, 0x407e03c588b9bc4b, 0x0000000000000001,
            0x3fd8c1aad6b01e68, 0x3ff79db22d0e551b, 0x4089e8c5d948bf5e, 0xc01b192ac8d032b1,
            0xbffdfd61c1d5133e, 0x4077f80f66aa1def, 0x0000000000000001, 0x3fdbae108725e0db,
            0x3fff762969fd1b90, 0x408f400000000000, 0xc028557d8466bb56, 0xc0080a79e6daef10,
            0x407430ebc15cd3b0, 0x0000000000000001, 0x3fcc4cab90384b44, 0xd96f0395e6425d81,
            0x0000000000000015, 0xf80f5d186651c4bc,
        ],
    ),
    (
        "flat/euler/icao-sea-level/rh0/zones-rh0-rh0",
        &[
            0x408f400000000000, 0x3fc06dd61d551966, 0x3fff73967fda704e, 0x40741ae5d59cb3be,
            0x408255cba8d73c3d, 0x407544b4bbbd89be, 0x0000000000000001, 0x408823ffdd574ed7,
            0x0000000000000001, 0x408d2709ece4ac59, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007af,
            0x3f50624dd2f1a9fc, 0x3fea51c07cb6fd31, 0x3f5aca55c79526cb, 0xbec527ac8860bd89,
            0x4089b3d94df9a332, 0x0000000000000001, 0x3fd30dc35798f7ff, 0x3fdf6c8b4395810d,
            0x4075e0ad9ff180be, 0xbfd84addabd77860, 0xbfd0d007252bef72, 0x4083547e365936fd,
            0x0000000000000001, 0x3fd58dc1c8d9b895, 0x3fef74bc6a7ef9e2, 0x408353288209767a,
            0xc0061ad22ee1386d, 0xbfeda550a4d5e5e6, 0x407e0ab2f568b16a, 0x0000000000000001,
            0x3fd8be6c0de189eb, 0x3ff79999999998b1, 0x4089eb46bfa5ee6b, 0xc01b06f22b8f9278,
            0xbffde6c4992b0875, 0x4077f016a165f96a, 0x0000000000000001, 0x3fdbb12a1b3e95ff,
            0x3fff73967fda704e, 0x408f400000000000, 0xc02845349f253555, 0xc00805541295985a,
            0x40741ae5d59cb3be, 0x0000000000000001, 0x3fcafff6111478d7, 0xc9559e5e1b4a49e9,
            0x0000000000000015, 0xe4cdcdd1fa29257c,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh0/no-zones",
        &[
            0x408f400000000000, 0x3fc0a35008fea029, 0x3ffbfe1413fb1123, 0x4078d0626bffa448,
            0x408bee027a91e657, 0x4075a2608de6e31f, 0x0000000000000001, 0x408da53b8285d31d,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d7,
            0x3f50624dd2f1a9fc, 0x3fea529531f43ee0, 0x3f5acb2f97c624a2, 0xbec1050aea9d1ee1,
            0x4089b4a907128040, 0x0000000000000001, 0x3fd33490ab6fd511, 0x3fdbf7ced9168731,
            0x40743ca53aab6fe9, 0xbfcd4f311bb93b0f, 0xbfc64f1c33305b7d, 0x4084dde4df59ec70,
            0x0000000000000001, 0x3fd50009c4a770d7, 0x3fec000000000006, 0x408270215630bb3e,
            0xc001078761cf9f67, 0xbfe43c45a8eff78f, 0x40814c8995d18cb4, 0x0000000000000001,
            0x3fd708d0136ff788, 0x3ff5020c49ba5d9d, 0x40896314c0e1ae77, 0xc015c44bd34253e2,
            0xbff4db7a0c8543bf, 0x407d1bc11b02dfdd, 0x0000000000000001, 0x3fd973925bc98200,
            0x3ffbfe1413fb1123, 0x408f400000000000, 0xc023ee2cf1f89e70, 0xc0011a4f3ad6d915,
            0x4078d0626bffa448, 0x0000000000000001, 0x3fdb80aa5d447b4b, 0x86e95e10e8b1a0c0,
            0x0000000000000015, 0xfece63477a0cf48c,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh0/zones-rh0-rh0",
        &[
            0x408f400000000000, 0x3fc0a546625a0344, 0x3ffbfa742871d303, 0x4078c2da015ba343,
            0x408bcf93f2691d72, 0x4075a2608de6e31f, 0x0000000000000001, 0x408d950d3d6033f2,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d6,
            0x3f50624dd2f1a9fc, 0x3fea529cd8f043e0, 0x3f5acb376dc6d90a, 0xbec0def53349fa92,
            0x4089b4b080259660, 0x0000000000000001, 0x3fd3348e1766fd2c, 0x3fdbf7ced9168731,
            0x4074412d9456aa4d, 0xbfcd4cb4eff4e16e, 0xbfc621fe401fd185, 0x4084e73773972ba0,
            0x0000000000000001, 0x3fd4fc45d78f53e6, 0x3fec000000000006, 0x408275bac897c0b1,
            0xc00106d6a32f6e4d, 0xbfe420678110c876, 0x40814f9b2c37cf39, 0x0000000000000001,
            0x3fd7068670f5e6e5, 0x3ff4fdf3b645a133, 0x408964b7108a36a8, 0xc015b636c2e95be9,
            0xbff4c706cb2522cf, 0x407d176440a7ae19, 0x0000000000000001, 0x3fd975af09675653,
            0x3ffbfa742871d303, 0x408f400000000000, 0xc023e1b1c6a25aff, 0xc001130f63c45cf0,
            0x4078c2da015ba343, 0x0000000000000001, 0x3fdb8680a8938e21, 0xa3d195efd94c7b3a,
            0x0000000000000015, 0x8957436b04c9bd47,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh0/no-zones",
        &[
            0x408f400000000000, 0x3fc087dde63b855f, 0x3fff7106f336d390, 0x4074332780ca5702,
            0x408282245c76b2fd, 0x407544b4bbbd89be, 0x0000000000000001, 0x40882a05d94d07f9,
            0x0000000000000001, 0x408d3ef25ed8fd53, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007af,
            0x3f50624dd2f1a9fc, 0x3fea53dc397a39c0, 0x3f5ae1107de75dee, 0xbeb552e279c51e12,
            0x4089b3d0ffc60ea5, 0x0000000000000001, 0x3fd30dc640fb686e, 0x3fdf6c8b4395810d,
            0x4075dc6a8697422c, 0xbfd820173f49d59a, 0xbfd0e53d7639f7ec, 0x40834a1a882bee5d,
            0x0000000000000001, 0x3fd59320bac638ee, 0x3fef74bc6a7ef9e2, 0x40834e6614b6829b,
            0xc006122af4a6f770, 0xbfedbd00a98d918b, 0x407e08fcd80adafb, 0x0000000000000001,
            0x3fd8bf39399ede79, 0x3ff79999999998b1, 0x4089e85c118d1b18, 0xc01b079c881c2133,
            0xbffdee06aee3f978, 0x4077fc39823f66c6, 0x0000000000000001, 0x3fdbac6eb0cdb941,
            0x3fff7106f336d390, 0x408f400000000000, 0xc028484222af77b7, 0xc0080034f94e5efb,
            0x4074332780ca5702, 0x0000000000000001, 0x3fcc72a52c724087, 0x4710c0d83cadd5b3,
            0x0000000000000015, 0xc28b9aa4930ed785,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh0/zones-rh0-rh0",
        &[
            0x408f400000000000, 0x3fc08a1ac32a8ea0, 0x3fff6e7a7f1f552d, 0x40741d23b47cf5ff,
            0x408259e296a09ac9, 0x407544b4bbbd89be, 0x0000000000000001, 0x4088266b114e90af,
            0x0000000000000001, 0x408d2cc480b13edd, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ae,
            0x3f50624dd2f1a9fc, 0x3fea53e0bd8a6a80, 0x3f5ae1151b5cf29a, 0xbeb525ef32d68b14,
            0x4089b3d9d10a3360, 0x0000000000000001, 0x3fd30dc329a669b7, 0x3fdf6c8b4395810d,
            0x4075e2a910a83653, 0xbfd81fc2787c9384, 0xbfd0c629a753465d, 0x40835516469f9ef4,
            0x0000000000000001, 0x3fd58d737ec95987, 0x3fef74bc6a7ef9e2, 0x4083550766636426,
            0xc0061044d1d793ec, 0xbfed9c013c26b85f, 0x407e0c26c74941ac, 0x0000000000000001,
            0x3fd8bdbdf7240540, 0x3ff795810624dc47, 0x4089ead6d59e4cec, 0xc01af56d1159c9d0,
            0xbffdd778c9d99ca8, 0x4077f43d14a519ca, 0x0000000000000001, 0x3fdbaf8dfd393123,
            0x3fff6e7a7f1f552d, 0x408f400000000000, 0xc028380f70002b92, 0xc007fb1c111f6214,
            0x40741d23b47cf5ff, 0x0000000000000001, 0x3fcb1e99781e7e8e, 0x2bd2d26fe7e354b1,
            0x0000000000000015, 0x4c05e62b03f2b685,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh0/no-zones",
        &[
            0x408f400000000000, 0x3fc0bf5b66f7d9ba, 0x3ffbfacd5c6cc84f, 0x4078d3630b62d228,
            0x408bf4c5277a7eb0, 0x4075a2608de6e31f, 0x0000000000000001, 0x408da79f3b1ac16b,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d6,
            0x3f50624dd2f1a9fc, 0x3fea544b088f4e8e, 0x3f5ae181bc259f9b, 0xbeb103e8de208036,
            0x4089b4a95c7007a7, 0x0000000000000001, 0x3fd334908dfc14b7, 0x3fdbf7ced9168731,
            0x40743e151f4b6933, 0xbfcd037fbd98d660, 0xbfc640ce3f9fa61d, 0x4084de4a064c2190,
            0x0000000000000001, 0x3fd4ffe0d05f8354, 0x3fec000000000006, 0x40827184eb3e3a2a,
            0xc000fe2fe837edbb, 0xbfe4355bf449f940, 0x40814d176a7637c8, 0x0000000000000001,
            0x3fd7086632eb4f8b, 0x3ff4fdf3b645a133, 0x4089615a1ca8a00c, 0xc015b42b7c4e48ac,
            0xbff4cf653dcb1466, 0x407d1fcde90de584, 0x0000000000000001, 0x3fd9719bdcb903b0,
            0x3ffbfacd5c6cc84f, 0x408f400000000000, 0xc023e4e3967d62a7, 0xc00113c1cbba4799,
            0x4078d3630b62d228, 0x0000000000000001, 0x3fdb7f5c324d6ddc, 0xcfb156477388d061,
            0x0000000000000015, 0xaca1692295679e13,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh0/zones-rh0-rh0",
        &[
            0x408f400000000000, 0x3fc0c14cf4083185, 0x3ffbf735871379e7, 0x4078c5d16120ed92,
            0x408bd63e26b9b646, 0x4075a2608de6e31f, 0x0000000000000001, 0x408d9aba65a520ac,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d5,
            0x3f50624dd2f1a9fc, 0x3fea544edb8e7915, 0x3f5ae185a4a66a40, 0xbeb0ddd815626d2a,
            0x4089b4b0d40f50b7, 0x0000000000000001, 0x3fd3348dfa7389b9, 0x3fdbf7ced9168731,
            0x4074429a56deff20, 0xbfcd010ece2cdbab, 0xbfc613cf7c76c107, 0x4084e79b2fe4e807,
            0x0000000000000001, 0x3fd4fc1da8f59da6, 0x3febf7ced9168731, 0x408272abb97978c9,
            0xc000f12b235c85a3, 0xbfe40edc1f0f09a7, 0x408151f65c336897, 0x0000000000000001,
            0x3fd704c607b69a47, 0x3ff4f9db22d0e4c9, 0x408962f6cbae346f, 0xc015a61d83505b84,
            0xbff4bafffd630653, 0x407d1b6c7e0d5cdc, 0x0000000000000001, 0x3fd973bb57ac8840,
            0x3ffbf735871379e7, 0x408f400000000000, 0xc023d8789c5df837, 0xc0010c922107aabc,
            0x4078c5d16120ed92, 0x0000000000000001, 0x3fdb853accbbd434, 0xd93847e3115c7b4f,
            0x0000000000000015, 0xf7f29cf9fdb74728,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh0/no-zones",
        &[
            0x408f400000000000, 0x3fc087134b42d883, 0x3fff71091328a2f1, 0x4074332decf362aa,
            0x408282302170c552, 0x407544b4bbbd89be, 0x0000000000000001, 0x408843ae44bb70e9,
            0x0000000000000001, 0x408d41517c0414be, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c9,
            0x3f50624dd2f1a9fc, 0x3fea53dc397a390e, 0x3f5ae1107de75d91, 0xbeb552e279cc00ae,
            0x4089b3d0ffc60ea5, 0x0000000000000001, 0x3fd30dc640fb686e, 0x3fde33269df97ab0,
            0x40751e8689022361, 0xbfd49717a18227e4, 0xbfcf617a152623b4, 0x40837d83fc5ee152,
            0x0000000000000001, 0x3fd578ecf73d69f9, 0x3fef19934efcbd5c, 0x40832381a2f9bc14,
            0xc0057ce1f0e1ce9d, 0xbfed25d510d35a77, 0x407e326565cc88a2, 0x0000000000000001,
            0x3fd8abe1a874ef39, 0x3ff78cc9a77e5eb0, 0x4089dec0c4bb13db, 0xc01ae8ed40e4bf90,
            0xbffdd2aec6502b3e, 0x4078047f873e66d7, 0x0000000000000001, 0x3fdba929fd1165a7,
            0x3fff71091328a2f1, 0x408f400000000000, 0xc02848501f06aefa, 0xc00800393931f9e0,
            0x4074332decf362aa, 0x0000000000000001, 0x3fcc731398f37bc4, 0x2710430c00a3a509,
            0x0000000000000015, 0x1e6a8fe9fd26a393,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh0/zones-rh0-rh0",
        &[
            0x408f400000000000, 0x3fc08959ca53428e, 0x3fff6e825b399ab0, 0x40741d26a479f96a,
            0x408259e7f2cd417c, 0x407544b4bbbd89be, 0x0000000000000001, 0x40882941673e23cb,
            0x0000000000000001, 0x408d44d854803c68, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c9,
            0x3f50624dd2f1a9fc, 0x3fea53e0bd8a69dc, 0x3f5ae1151b5cf25b, 0xbeb525ef32dce1d6,
            0x4089b3d9d10a3360, 0x0000000000000001, 0x3fd30dc329a669b7, 0x3fde33269df97ab0,
            0x4075245abdbf4260, 0xbfd49655bf867177, 0xbfcf2774e449162f, 0x4083883ebfec1163,
            0x0000000000000001, 0x3fd573905bc664f0, 0x3fef19934efcbd5c, 0x40832a1ca3af1e45,
            0xc0057b2682f1075b, 0xbfed04f512f1b3d3, 0x407e35f4a1620946, 0x0000000000000001,
            0x3fd8aa393df978f0, 0x3ff78cc9a77e5eb0, 0x4089e44d6410fedf, 0xc01ae098c193f296,
            0xbffdc4df9c29ea83, 0x4077f9e52cf529d7, 0x0000000000000001, 0x3fdbad58af73894c,
            0x3fff6e825b399ab0, 0x408f400000000000, 0xc0283824045a17c4, 0xc007fb2bc953e961,
            0x40741d26a479f96a, 0x0000000000000001, 0x3fcb1ec21112c4eb, 0x5f4c6c2abf92789c,
            0x0000000000000015, 0x7a75d9e8d5204e64,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh0/no-zones",
        &[
            0x408f400000000000, 0x3fc0bf48a0a9ebbc, 0x3ffbfad149f47a9a, 0x4078d36457a97d1c,
            0x408bf4c813d3e170, 0x4075a2608de6e31f, 0x0000000000000001, 0x408dc50b0b596c4c,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b3,
            0x3f50624dd2f1a9fc, 0x3fea544b088f4e4d, 0x3f5ae181bc259f91, 0xbeb103e8de23016f,
            0x4089b4a95c7007a7, 0x0000000000000001, 0x3fd334908dfc14b7, 0x3fda5c1c6088d6d8,
            0x40733013307aae1a, 0xbfc5322c4e5d3cc2, 0xbfc3e2d7a69d893e, 0x40851b4225e5fa29,
            0x0000000000000001, 0x3fd4e779e7757ca3, 0x3feb947496aad1d6, 0x4082373897b00a79,
            0xc0005d6aa3bd33a2, 0xbfe3a9538aba07ec, 0x408164fa0f1b764d, 0x0000000000000001,
            0x3fd6f6c8203b12df, 0x3ff4fd6d7e889c20, 0x408960dffa0cf0c1, 0xc015b2fd0fe75b65,
            0xbff4ce7c4c99e1ee, 0x407d202ad6d2b21f, 0x0000000000000001, 0x3fd9716ecbc0a617,
            0x3ffbfad149f47a9a, 0x408f400000000000, 0xc023e4f14e00e19b, 0xc00113c9a6c9a93f,
            0x4078d36457a97d1c, 0x0000000000000001, 0x3fdb7f5ba1a2bd97, 0x5311791828cfe37b,
            0x0000000000000015, 0xd89a6dc7f4747ec9,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh0/zones-rh0-rh0",
        &[
            0x408f400000000000, 0x3fc0c13e173df93a, 0x3ffbf73e8b13fed5, 0x4078c5cc2f4b4a62,
            0x408bd6327a159d63, 0x4075a2608de6e31f, 0x0000000000000001, 0x408da7906f80fef3,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b3,
            0x3f50624dd2f1a9fc, 0x3fea544edb8e78d8, 0x3f5ae185a4a66a42, 0xbeb0ddd81564ba62,
            0x4089b4b0d40f50b7, 0x0000000000000001, 0x3fd3348dfa7389b9, 0x3fda5c1c6088d6d8,
            0x40733422f869ee61, 0xbfc52f26bb1e546d, 0xbfc3ba69d45bd73a, 0x40852431c82ca280,
            0x0000000000000001, 0x3fd4e3efe209c696, 0x3feb947496aad1d6, 0x40823cc26124e441,
            0xc0005cd830d071c1, 0xbfe38dc35312b40d, 0x40816842cea3e5f1, 0x0000000000000001,
            0x3fd6f463c641e321, 0x3ff4fd6d7e889c20, 0x40896633ad69af12, 0xc015ae23cb718f84,
            0xbff4c13ac84054b6, 0x407d18e8a5abb92d, 0x0000000000000001, 0x3fd974f3150a7bca,
            0x3ffbf73e8b13fed5, 0x408f400000000000, 0xc023d88d80605856, 0xc0010ca42908b1b0,
            0x4078c5cc2f4b4a62, 0x0000000000000001, 0x3fdb853d0835c8f7, 0x1bb0d2738ec1e4c2,
            0x0000000000000015, 0x6e2fd24fe3f03b0f,
        ],
    ),
];

/// `TrajectorySolver::solve`, flat fire, the same methods and stations: station RH 0 under humid
/// zones (RH 20 then 80), and station RH 50 and 100 with and without those zones.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 925 of 1620 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/zones-rh20-rh80` points[1964].drag_coefficient: 0.21625498159624057 -> 0.21625065852669897 (-2.00e-05)
/// - `flat/euler/icao-sea-level/rh50/no-zones` points[1964].drag_coefficient: 0.22335507451629613 -> 0.22335131439114955 (-1.68e-05)
/// - `flat/euler/icao-sea-level/rh50/zones-rh20-rh80` points[1964].drag_coefficient: 0.21316524983232532 -> 0.21316121741649008 (-1.89e-05)
/// - `flat/euler/icao-sea-level/rh100/no-zones` points[1961].drag_coefficient: 0.2257665106154504 -> 0.2257587849895006 (-3.42e-05)
/// - `flat/euler/icao-sea-level/rh100/zones-rh20-rh80` points[1964].drag_coefficient: 0.2102937767718652 -> 0.2102900132956857 (-1.79e-05)
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh20-rh80` impact_energy: 898.7868653722531 -> 898.793490741712 (+7.37e-06)
/// - `flat/euler/1500m-25C-830hPa/rh50/no-zones` impact_energy: 902.8418441050804 -> 902.8467451689961 (+5.43e-06)
/// - `flat/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 898.7868653722531 -> 898.793490741712 (+7.37e-06)
/// - `flat/euler/1500m-25C-830hPa/rh100/no-zones` impact_energy: 912.0087179015902 -> 912.0184825693569 (+1.07e-05)
/// - `flat/euler/1500m-25C-830hPa/rh100/zones-rh20-rh80` impact_energy: 898.7868653722531 -> 898.793490741712 (+7.37e-06)
/// - `flat/rk4/icao-sea-level/rh0/zones-rh20-rh80` points[1963].drag_coefficient: 0.217314962807575 -> 0.21731058558099348 (-2.01e-05)
/// - `flat/rk4/icao-sea-level/rh50/no-zones` points[1963].drag_coefficient: 0.22457758794752264 -> 0.22457375325337803 (-1.71e-05)
/// - `flat/rk4/icao-sea-level/rh50/zones-rh20-rh80` points[1963].drag_coefficient: 0.21415394908923926 -> 0.21414986626609883 (-1.91e-05)
/// - `flat/rk4/icao-sea-level/rh100/no-zones` points[1960].drag_coefficient: 0.22706225120487242 -> 0.22705440142370198 (-3.46e-05)
/// - `flat/rk4/icao-sea-level/rh100/zones-rh20-rh80` points[1963].drag_coefficient: 0.211216467020616 -> 0.21121265703273817 (-1.80e-05)
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh20-rh80` impact_energy: 899.6211801264712 -> 899.6277959956163 (+7.35e-06)
/// - `flat/rk4/1500m-25C-830hPa/rh50/no-zones` impact_energy: 903.684569602166 -> 903.6894628571841 (+5.41e-06)
/// - `flat/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 899.6211801264712 -> 899.6277959956163 (+7.35e-06)
/// - `flat/rk4/1500m-25C-830hPa/rh100/no-zones` impact_energy: 912.8490094509566 -> 912.8587585221065 (+1.07e-05)
/// - `flat/rk4/1500m-25C-830hPa/rh100/zones-rh20-rh80` impact_energy: 899.6211801264712 -> 899.6277959956163 (+7.35e-06)
/// - `flat/rk45/icao-sea-level/rh0/zones-rh20-rh80` points[200].drag_coefficient: 0.21731082853108347 -> 0.2173064482450904 (-2.02e-05)
/// - `flat/rk45/icao-sea-level/rh50/no-zones` points[200].drag_coefficient: 0.22457914193212117 -> 0.22457530522455865 (-1.71e-05)
/// - `flat/rk45/icao-sea-level/rh50/zones-rh20-rh80` points[200].drag_coefficient: 0.21415009287585954 -> 0.21414600719892168 (-1.91e-05)
/// - `flat/rk45/icao-sea-level/rh100/no-zones` points[199].drag_coefficient: 0.22707757431859077 -> 0.2270697331623272 (-3.45e-05)
/// - `flat/rk45/icao-sea-level/rh100/zones-rh20-rh80` points[200].drag_coefficient: 0.2112128684993169 -> 0.21120905584658373 (-1.81e-05)
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh20-rh80` impact_energy: 899.6170526085074 -> 899.6236682738398 (+7.35e-06)
/// - `flat/rk45/1500m-25C-830hPa/rh50/no-zones` impact_energy: 903.6857804389596 -> 903.6906733452946 (+5.41e-06)
/// - `flat/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 899.6170526085074 -> 899.6236682738398 (+7.35e-06)
/// - `flat/rk45/1500m-25C-830hPa/rh100/no-zones` impact_energy: 912.8500651048803 -> 912.8598149896424 (+1.07e-05)
/// - `flat/rk45/1500m-25C-830hPa/rh100/zones-rh20-rh80` impact_energy: 899.6170526085074 -> 899.6236682738398 (+7.35e-06)
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 975 of 1620 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/zones-rh20-rh80` points[1964].drag_coefficient: 0.21625065852669897 -> 0.21625074836068167 (+4.15e-07)
/// - `flat/euler/icao-sea-level/rh50/no-zones` points[1964].drag_coefficient: 0.22335131439114955 -> 0.22335141675662634 (+4.58e-07)
/// - `flat/euler/icao-sea-level/rh50/zones-rh20-rh80` points[1964].drag_coefficient: 0.21316121741649008 -> 0.21316130121065602 (+3.93e-07)
/// - `flat/euler/icao-sea-level/rh100/no-zones` points[1961].drag_coefficient: 0.2257587849895006 -> 0.22575889399876162 (+4.83e-07)
/// - `flat/euler/icao-sea-level/rh100/zones-rh20-rh80` points[1964].drag_coefficient: 0.2102900132956857 -> 0.2102900915012733 (+3.72e-07)
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh20-rh80` impact_energy: 898.793490741712 -> 898.7935920110065 (+1.13e-07)
/// - `flat/euler/1500m-25C-830hPa/rh50/no-zones` impact_energy: 902.8467451689961 -> 902.8468464324394 (+1.12e-07)
/// - `flat/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 898.793490741712 -> 898.7935920110065 (+1.13e-07)
/// - `flat/euler/1500m-25C-830hPa/rh100/no-zones` impact_energy: 912.0184825693569 -> 912.0185840420521 (+1.11e-07)
/// - `flat/euler/1500m-25C-830hPa/rh100/zones-rh20-rh80` impact_energy: 898.793490741712 -> 898.7935920110065 (+1.13e-07)
/// - `flat/rk4/icao-sea-level/rh0/zones-rh20-rh80` points[1963].drag_coefficient: 0.21731058558099348 -> 0.21731067778295762 (+4.24e-07)
/// - `flat/rk4/icao-sea-level/rh50/no-zones` points[1963].drag_coefficient: 0.22457375325337803 -> 0.22457385896905474 (+4.71e-07)
/// - `flat/rk4/icao-sea-level/rh50/zones-rh20-rh80` points[1963].drag_coefficient: 0.21414986626609883 -> 0.21414995226674638 (+4.02e-07)
/// - `flat/rk4/icao-sea-level/rh100/no-zones` points[1960].drag_coefficient: 0.22705440142370198 -> 0.2270545137047878 (+4.95e-07)
/// - `flat/rk4/icao-sea-level/rh100/zones-rh20-rh80` points[1963].drag_coefficient: 0.21121265703273817 -> 0.21121273728639903 (+3.80e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh20-rh80` impact_energy: 899.6277959956163 -> 899.6278972416934 (+1.13e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh50/no-zones` impact_energy: 903.6894628571841 -> 903.6895640977459 (+1.12e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 899.6277959956163 -> 899.6278972416934 (+1.13e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh100/no-zones` impact_energy: 912.8587585221065 -> 912.8588599712291 (+1.11e-07)
/// - `flat/rk4/1500m-25C-830hPa/rh100/zones-rh20-rh80` impact_energy: 899.6277959956163 -> 899.6278972416934 (+1.13e-07)
/// - `flat/rk45/icao-sea-level/rh0/zones-rh20-rh80` points[200].drag_coefficient: 0.2173064482450904 -> 0.21730654006100353 (+4.23e-07)
/// - `flat/rk45/icao-sea-level/rh50/no-zones` points[200].drag_coefficient: 0.22457530522455865 -> 0.22457541054164473 (+4.69e-07)
/// - `flat/rk45/icao-sea-level/rh50/zones-rh20-rh80` points[200].drag_coefficient: 0.21414600719892168 -> 0.2141460928394866 (+4.00e-07)
/// - `flat/rk45/icao-sea-level/rh100/no-zones` points[199].drag_coefficient: 0.2270697331623272 -> 0.22706984580198092 (+4.96e-07)
/// - `flat/rk45/icao-sea-level/rh100/zones-rh20-rh80` points[200].drag_coefficient: 0.21120905584658373 -> 0.2112091357642613 (+3.78e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh20-rh80` impact_energy: 899.6236682738398 -> 899.6237695041185 (+1.13e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh50/no-zones` impact_energy: 903.6906733452946 -> 903.690774570207 (+1.12e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 899.6236682738398 -> 899.6237695041185 (+1.13e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh100/no-zones` impact_energy: 912.8598149896424 -> 912.8599164555641 (+1.11e-07)
/// - `flat/rk45/1500m-25C-830hPa/rh100/zones-rh20-rh80` impact_energy: 899.6236682738398 -> 899.6237695041185 (+1.13e-07)
///
/// Re-pinned by the 0.53.0 sampler fix, which moved the zero-crossing flag to the sample
/// nearest each crossing of the line of sight (`trajectory_sampling`; 0.49.0 to 0.52.0 flagged
/// the first sample past it). Only the `sampled_points` digest moved, through its per-sample
/// flag count, in 30 of the group's cases; every sampled distance, drop, drift and time is
/// unchanged. Digest, pinned before -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/zones-rh20-rh80`: 0x6b27d4b4a197a35a -> 0x7079838234dd5ec6
/// - `flat/euler/icao-sea-level/rh50/no-zones`: 0x36d8182c7d344e2f -> 0xdd85819f2d23425b
/// - `flat/euler/icao-sea-level/rh50/zones-rh20-rh80`: 0x6b27d4b4a197a35a -> 0x7079838234dd5ec6
/// - `flat/euler/icao-sea-level/rh100/no-zones`: 0x318ae756e1616dc7 -> 0x07d73d90159a1e03
/// - `flat/euler/icao-sea-level/rh100/zones-rh20-rh80`: 0x6b27d4b4a197a35a -> 0x7079838234dd5ec6
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh20-rh80`: 0xef8105e6b8e9a2df -> 0x8c8c0efb42e6c2a7
/// - `flat/euler/1500m-25C-830hPa/rh50/no-zones`: 0xddc6a919748a9d07 -> 0x34191ca81575f243
/// - `flat/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80`: 0xef8105e6b8e9a2df -> 0x8c8c0efb42e6c2a7
/// - `flat/euler/1500m-25C-830hPa/rh100/no-zones`: 0xc31fe96a37d15305 -> 0xcb0395e41ab7f395
/// - `flat/euler/1500m-25C-830hPa/rh100/zones-rh20-rh80`: 0xef8105e6b8e9a2df -> 0x8c8c0efb42e6c2a7
/// - `flat/rk4/icao-sea-level/rh0/zones-rh20-rh80`: 0x2a32fcc0f491b817 -> 0x20dcef1c1d6949c3
/// - `flat/rk4/icao-sea-level/rh50/no-zones`: 0xb189af175b696b30 -> 0xed4065e37e8c24e0
/// - `flat/rk4/icao-sea-level/rh50/zones-rh20-rh80`: 0x2a32fcc0f491b817 -> 0x20dcef1c1d6949c3
/// - `flat/rk4/icao-sea-level/rh100/no-zones`: 0x6186f69bfb179d86 -> 0x44c4ca9b866ee186
/// - `flat/rk4/icao-sea-level/rh100/zones-rh20-rh80`: 0x2a32fcc0f491b817 -> 0x20dcef1c1d6949c3
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh20-rh80`: 0x19fb630b6f496002 -> 0xc8ce7a882304929e
/// - `flat/rk4/1500m-25C-830hPa/rh50/no-zones`: 0x9317f593ab2a2458 -> 0x8d08824001fc1eb8
/// - `flat/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80`: 0x19fb630b6f496002 -> 0xc8ce7a882304929e
/// - `flat/rk4/1500m-25C-830hPa/rh100/no-zones`: 0x85544df478312dc8 -> 0x6f0956f9ff44eef8
/// - `flat/rk4/1500m-25C-830hPa/rh100/zones-rh20-rh80`: 0x19fb630b6f496002 -> 0xc8ce7a882304929e
/// - `flat/rk45/icao-sea-level/rh0/zones-rh20-rh80`: 0x7e334f66ed409f2e -> 0xbee2554496724056
/// - `flat/rk45/icao-sea-level/rh50/no-zones`: 0xc8abf4335c4c3468 -> 0x4be55b7955fed9ec
/// - `flat/rk45/icao-sea-level/rh50/zones-rh20-rh80`: 0x67ae91e9d0fb7ec2 -> 0xddf130e9af5567ca
/// - `flat/rk45/icao-sea-level/rh100/no-zones`: 0xe97af33d26e1013a -> 0xf9969f132a5d86de
/// - `flat/rk45/icao-sea-level/rh100/zones-rh20-rh80`: 0x67ae91e9d0fb7ec2 -> 0xddf130e9af5567ca
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh20-rh80`: 0x2d8559414f02b2a0 -> 0x20ef8d72c7e0bad8
/// - `flat/rk45/1500m-25C-830hPa/rh50/no-zones`: 0x6773f99007fa4b86 -> 0x3e9502a73dc60306
/// - `flat/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80`: 0x2d8559414f02b2a0 -> 0x20ef8d72c7e0bad8
/// - `flat/rk45/1500m-25C-830hPa/rh100/no-zones`: 0xcdccca1fe7eb995b -> 0x7d2a2073243fbc8b
/// - `flat/rk45/1500m-25C-830hPa/rh100/zones-rh20-rh80`: 0x2d8559414f02b2a0 -> 0x20ef8d72c7e0bad8
///
/// Re-pinned again by 0.53.0's exact unit constants, which move the sampled distances, drops,
/// drifts and times the digest hashes as they move the floats above: each digest the sampler
/// fix re-pinned moved again (with the rounded factors put back, the sampler fix's held).
/// Digest, pinned before -> pinned now:
/// - `flat/euler/icao-sea-level/rh0/zones-rh20-rh80`: 0x7079838234dd5ec6 -> 0xd9d4141b474cc930
/// - `flat/euler/icao-sea-level/rh50/no-zones`: 0xdd85819f2d23425b -> 0x6d10402ab7eb6f69
/// - `flat/euler/icao-sea-level/rh50/zones-rh20-rh80`: 0x7079838234dd5ec6 -> 0xd9d4141b474cc930
/// - `flat/euler/icao-sea-level/rh100/no-zones`: 0x07d73d90159a1e03 -> 0xb9236d8f3b448901
/// - `flat/euler/icao-sea-level/rh100/zones-rh20-rh80`: 0x7079838234dd5ec6 -> 0xd9d4141b474cc930
/// - `flat/euler/1500m-25C-830hPa/rh0/zones-rh20-rh80`: 0x8c8c0efb42e6c2a7 -> 0x4c8cbdfbf6fe5d0f
/// - `flat/euler/1500m-25C-830hPa/rh50/no-zones`: 0x34191ca81575f243 -> 0xbe7c25c87395fbc7
/// - `flat/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80`: 0x8c8c0efb42e6c2a7 -> 0x4c8cbdfbf6fe5d0f
/// - `flat/euler/1500m-25C-830hPa/rh100/no-zones`: 0xcb0395e41ab7f395 -> 0x0c345f30f3d9b197
/// - `flat/euler/1500m-25C-830hPa/rh100/zones-rh20-rh80`: 0x8c8c0efb42e6c2a7 -> 0x4c8cbdfbf6fe5d0f
/// - `flat/rk4/icao-sea-level/rh0/zones-rh20-rh80`: 0x20dcef1c1d6949c3 -> 0x165e66f71bf098ea
/// - `flat/rk4/icao-sea-level/rh50/no-zones`: 0xed4065e37e8c24e0 -> 0xcc99f204f7a2a458
/// - `flat/rk4/icao-sea-level/rh50/zones-rh20-rh80`: 0x20dcef1c1d6949c3 -> 0x165e66f71bf098ea
/// - `flat/rk4/icao-sea-level/rh100/no-zones`: 0x44c4ca9b866ee186 -> 0xc566fad345029d1d
/// - `flat/rk4/icao-sea-level/rh100/zones-rh20-rh80`: 0x20dcef1c1d6949c3 -> 0x165e66f71bf098ea
/// - `flat/rk4/1500m-25C-830hPa/rh0/zones-rh20-rh80`: 0xc8ce7a882304929e -> 0x0ba27a094343653d
/// - `flat/rk4/1500m-25C-830hPa/rh50/no-zones`: 0x8d08824001fc1eb8 -> 0x4b317f6494b305a2
/// - `flat/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80`: 0xc8ce7a882304929e -> 0x0ba27a094343653d
/// - `flat/rk4/1500m-25C-830hPa/rh100/no-zones`: 0x6f0956f9ff44eef8 -> 0xaea7e8ab18d13fcb
/// - `flat/rk4/1500m-25C-830hPa/rh100/zones-rh20-rh80`: 0xc8ce7a882304929e -> 0x0ba27a094343653d
/// - `flat/rk45/icao-sea-level/rh0/zones-rh20-rh80`: 0xbee2554496724056 -> 0xdd46058316bc5261
/// - `flat/rk45/icao-sea-level/rh50/no-zones`: 0x4be55b7955fed9ec -> 0x3eb7bbeb602c3732
/// - `flat/rk45/icao-sea-level/rh50/zones-rh20-rh80`: 0xddf130e9af5567ca -> 0xe52f15fc6b001b79
/// - `flat/rk45/icao-sea-level/rh100/no-zones`: 0xf9969f132a5d86de -> 0x72577128cb53628d
/// - `flat/rk45/icao-sea-level/rh100/zones-rh20-rh80`: 0xddf130e9af5567ca -> 0xe52f15fc6b001b79
/// - `flat/rk45/1500m-25C-830hPa/rh0/zones-rh20-rh80`: 0x20ef8d72c7e0bad8 -> 0x036dc82dd9598b99
/// - `flat/rk45/1500m-25C-830hPa/rh50/no-zones`: 0x3e9502a73dc60306 -> 0x1f8c407e5f2252a2
/// - `flat/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80`: 0x20ef8d72c7e0bad8 -> 0x036dc82dd9598b99
/// - `flat/rk45/1500m-25C-830hPa/rh100/no-zones`: 0x7d2a2073243fbc8b -> 0xaedfa172ae425257
/// - `flat/rk45/1500m-25C-830hPa/rh100/zones-rh20-rh80`: 0x20ef8d72c7e0bad8 -> 0x036dc82dd9598b99
#[rustfmt::skip]
const TS_FLAT_HUMID: Pinned = &[
    (
        "flat/euler/icao-sea-level/rh0/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc06e266a0523fb, 0x3fff69980dc4e5df, 0x40742705b6f9f874,
            0x40826bef981103a0, 0x407544b4bbbd89be, 0x0000000000000001, 0x408830faa966620f,
            0x0000000000000001, 0x408d39ec7cc6ad65, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ad,
            0x3f50624dd2f1a9fc, 0x3fea51c1c0708225, 0x3f5aca571313bf9e, 0xbec5216161325895,
            0x4089b3da8a1cf829, 0x0000000000000001, 0x3fd30dc2e8c4ca4a, 0x3fdf6c8b4395810d,
            0x4075e18ed56be740, 0xbfd84ad18a355670, 0xbfd0cba64c35fb24, 0x4083560a248e545e,
            0x0000000000000001, 0x3fd58cf603283d7b, 0x3fef6c8b4395810d, 0x40835108c6bb67b5,
            0xc0060ec47487ecf6, 0xbfed8f1e2598e701, 0x407e15d48813f0e2, 0x0000000000000001,
            0x3fd8b936b3883500, 0x3ff7916872b01fdd, 0x4089e8fe98acb4a6, 0xc01af68c93400615,
            0xbffdcbada180e500, 0x4077ff00d6019f8f, 0x0000000000000001, 0x3fdbab56a9af6399,
            0x3fff69980dc4e5df, 0x408f400000000000, 0xc028394a8d499b97, 0xc007f1572e6a83a0,
            0x40742705b6f9f874, 0x0000000000000001, 0x3fcbae1ac1f8ea67, 0x759e3217579e66b3,
            0x0000000000000015, 0xd9d4141b474cc930,
        ],
    ),
    (
        "flat/euler/icao-sea-level/rh50/no-zones",
        &[
            0x408f400000000000, 0x3fc06c4a2c6226c8, 0x3fff69ff1ba014d4, 0x40743c21ac20ce2f,
            0x4082929b79d4b4c4, 0x40754bf73b88949e, 0x0000000000000001, 0x40882c3eb9779634,
            0x0000000000000001, 0x408d42b5d04a90a4, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ad,
            0x3f50624dd2f1a9fc, 0x3fea51ba3e52d5f1, 0x3f5aca4f62d3ec82, 0xbec546bf9a96e2ec,
            0x4089b3d3350b09ce, 0x0000000000000001, 0x3fd310d7d817cf43, 0x3fdf6c8b4395810d,
            0x4075dc5bc7d27b56, 0xbfd84b1ea5cfd083, 0xbfd0e586d8f64468, 0x40834ce911dd3442,
            0x0000000000000001, 0x3fd59516af354ce5, 0x3fef6c8b4395810d, 0x40834ba7e48b12e9,
            0xc00610a3dfdb56a1, 0xbfeda9e2ca8d0829, 0x407e1463a0e10c98, 0x0000000000000001,
            0x3fd8beaf9e62e06a, 0x3ff7916872b01fdd, 0x4089e4eb9339c70c, 0xc01afe4a1de6efb8,
            0xbffdd5d126485140, 0x407809d553431a00, 0x0000000000000001, 0x3fdbaa4c20f02107,
            0x3fff69ff1ba014d4, 0x408f400000000000, 0xc028450c7cdc65e6, 0xc007f2254a20e17e,
            0x40743c21ac20ce2f, 0x0000000000000001, 0x3fcc96c77b3e13b6, 0x535d76fe4b7a0a50,
            0x0000000000000015, 0x6d10402ab7eb6f69,
        ],
    ),
    (
        "flat/euler/icao-sea-level/rh50/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc06e266a0523fb, 0x3fff69980dc4e5df, 0x40742705b6f9f874,
            0x40826bef981103a0, 0x40754bf73b88949e, 0x0000000000000001, 0x4088272dda10630a,
            0x0000000000000001, 0x408d2f0972b6067b, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ad,
            0x3f50624dd2f1a9fc, 0x3fea51c1c0708225, 0x3f5aca571313bf9e, 0xbec5216161325895,
            0x4089b3da8a1cf829, 0x0000000000000001, 0x3fd310d546cc99f8, 0x3fdf6c8b4395810d,
            0x4075e18ed56be740, 0xbfd84ad18a355670, 0xbfd0cba64c35fb24, 0x4083560a248e545e,
            0x0000000000000001, 0x3fd5905c144d3bc4, 0x3fef6c8b4395810d, 0x40835108c6bb67b5,
            0xc0060ec47487ecf6, 0xbfed8f1e2598e701, 0x407e15d48813f0e2, 0x0000000000000001,
            0x3fd8be031cd8a492, 0x3ff7916872b01fdd, 0x4089e8fe98acb4a6, 0xc01af68c93400615,
            0xbffdcbada180e500, 0x4077ff00d6019f8f, 0x0000000000000001, 0x3fdbae8c316fe262,
            0x3fff69980dc4e5df, 0x408f400000000000, 0xc028394a8d499b97, 0xc007f1572e6a83a0,
            0x40742705b6f9f874, 0x0000000000000001, 0x3fcb48de98bc7d44, 0x759e3217579e66b3,
            0x0000000000000015, 0xd9d4141b474cc930,
        ],
    ),
    (
        "flat/euler/icao-sea-level/rh100/no-zones",
        &[
            0x408f400000000000, 0x3fc06cfb6cde9305, 0x3fff5ddd21b864ec, 0x4074476256a4639b,
            0x4082a74948cd899c, 0x40755334ef1fc968, 0x0000000000000001, 0x408830eb12da921c,
            0x0000000000000001, 0x408d4c41f97e147b, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007aa,
            0x3f50624dd2f1a9fc, 0x3fea51bd0926cfe9, 0x3f5aca523ed00db7, 0xbec538d9f594855d,
            0x4089b3d5ef1e66ba, 0x0000000000000001, 0x3fd313e577edaf81, 0x3fdf5c28f5c28f63,
            0x4075d468fdb6fc4b, 0xbfd81a610f316422, 0xbfd0cb8c9f9befd4, 0x408352fab0fc7325,
            0x0000000000000001, 0x3fd595584608fc21, 0x3fef645a1cac0838, 0x40834acacd6a36f1,
            0xc00604908c600a6b, 0xbfed8d6a887200b3, 0x407e214ec4b06c96, 0x0000000000000001,
            0x3fd8bd6de6b15097, 0x3ff789374bc6a709, 0x4089e41d2ede37de, 0xc01aed3e6ac545e8,
            0xbffdb70e23e4f652, 0x407818fd16ec4ede, 0x0000000000000001, 0x3fdba787af51d9d8,
            0x3fff5ddd21b864ec, 0x408f400000000000, 0xc02834aec89c6746, 0xc007d9e15651819b,
            0x4074476256a4639b, 0x0000000000000001, 0x3fcce5aadd40be71, 0xac9d15c119ffeaaa,
            0x0000000000000015, 0xb9236d8f3b448901,
        ],
    ),
    (
        "flat/euler/icao-sea-level/rh100/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc06e266a0523fb, 0x3fff69980dc4e5df, 0x40742705b6f9f874,
            0x40826bef981103a0, 0x40755334ef1fc968, 0x0000000000000001, 0x40881d5da64c35b9,
            0x0000000000000001, 0x408d26dc6ac6d773, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ad,
            0x3f50624dd2f1a9fc, 0x3fea51c1c0708225, 0x3f5aca571313bf9e, 0xbec5216161325895,
            0x4089b3da8a1cf829, 0x0000000000000001, 0x3fd313e3db5c6d31, 0x3fdf6c8b4395810d,
            0x4075e18ed56be740, 0xbfd84ad18a355670, 0xbfd0cba64c35fb24, 0x4083560a248e545e,
            0x0000000000000001, 0x3fd593c1e1c750f5, 0x3fef6c8b4395810d, 0x40835108c6bb67b5,
            0xc0060ec47487ecf6, 0xbfed8f1e2598e701, 0x407e15d48813f0e2, 0x0000000000000001,
            0x3fd8c2caba0463d9, 0x3ff7916872b01fdd, 0x4089e8fe98acb4a6, 0xc01af68c93400615,
            0xbffdcbada180e500, 0x4077ff00d6019f8f, 0x0000000000000001, 0x3fdbb1b4d7363302,
            0x3fff69980dc4e5df, 0x408f400000000000, 0xc028394a8d499b97, 0xc007f1572e6a83a0,
            0x40742705b6f9f874, 0x0000000000000001, 0x3fcaeac924d5dd50, 0x759e3217579e66b3,
            0x0000000000000015, 0xd9d4141b474cc930,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh0/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0a5dc4bbad9ff, 0x3ffbebc5aca3e2f8, 0x4078e2475c825fec,
            0x408c165946c4ad1e, 0x4075a2608de6e31f, 0x0000000000000001, 0x408dc03257a98e96,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d3,
            0x3f50624dd2f1a9fc, 0x3fea529f215ce7c6, 0x3f5acb39c43a654a, 0xbec0d3989098afa4,
            0x4089b4b2badff8ca, 0x0000000000000001, 0x3fd3348d527e92e9, 0x3fdbe76c8b439587,
            0x407437d3de8eae1a, 0xbfccf8af764887ae, 0xbfc5fbfe717baa64, 0x4084ec6700df6243,
            0x0000000000000001, 0x3fd4fa2f96fcad75, 0x3febef9db22d0e5c, 0x40826f9b2782a6a0,
            0xc000efee97391038, 0xbfe3fd58425aaf71, 0x40815a5f5170090c, 0x0000000000000001,
            0x3fd6fe8ddec4fa75, 0x3ff4f5c28f5c285f, 0x408963d75f5f0921, 0xc015a853b86fcaf6,
            0xbff4a86ed5af2524, 0x407d315ad89ed415, 0x0000000000000001, 0x3fd969137384e208,
            0x3ffbebc5aca3e2f8, 0x408f400000000000, 0xc023d2197f38e665, 0xc000f5b26c287cde,
            0x4078e2475c825fec, 0x0000000000000001, 0x3fdb78d4dacac217, 0x472920a03adb5ffa,
            0x0000000000000015, 0x4c8cbdfbf6fe5d0f,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh50/no-zones",
        &[
            0x408f400000000000, 0x3fc0a49e7b9f665b, 0x3ffbebdc3cc04cc6, 0x4078f0a06213bfa0,
            0x408c36c6576c207e, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408db555498e780e,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d3,
            0x3f50624dd2f1a9fc, 0x3fea529a4a6909da, 0x3f5acb34cf89f88e, 0xbec0ebaebcc5cc55,
            0x4089b4ae00f5346f, 0x0000000000000001, 0x3fd33b66fe982038, 0x3fdbe76c8b439587,
            0x407434f96f77eb7a, 0xbfccfa4903d6cb7c, 0xbfc61865123dc379, 0x4084e685f87c8589,
            0x0000000000000001, 0x3fd5031265daf008, 0x3febef9db22d0e5c, 0x40826c3e5a151d07,
            0xc000f0acede4ba0a, 0xbfe40e1468457b9a, 0x408159690b8bcf58, 0x0000000000000001,
            0x3fd7092eca553116, 0x3ff4f5c28f5c285f, 0x408961428fa3e6a1, 0xc015ac5918f92c75,
            0xbff4aedb3d20ad99, 0x407d398d09764128, 0x0000000000000001, 0x3fd9700af7e0f576,
            0x3ffbebdc3cc04cc6, 0x408f400000000000, 0xc023d80a6cd4fe87, 0xc000f5df8c61508b,
            0x4078f0a06213bfa0, 0x0000000000000001, 0x3fdb7af9dbc49c74, 0xa7c4ca0841c4a7dc,
            0x0000000000000015, 0xbe7c25c87395fbc7,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0a5dc4bbad9ff, 0x3ffbebc5aca3e2f8, 0x4078e2475c825fec,
            0x408c165946c4ad1e, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408da24470781216,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d3,
            0x3f50624dd2f1a9fc, 0x3fea529f215ce7c6, 0x3f5acb39c43a654a, 0xbec0d3989098afa4,
            0x4089b4b2badff8ca, 0x0000000000000001, 0x3fd33b655d044b4c, 0x3fdbe76c8b439587,
            0x407437d3de8eae1a, 0xbfccf8af764887ae, 0xbfc5fbfe717baa64, 0x4084ec6700df6243,
            0x0000000000000001, 0x3fd500b125ccb5dd, 0x3febef9db22d0e5c, 0x40826f9b2782a6a0,
            0xc000efee97391038, 0xbfe3fd58425aaf71, 0x40815a5f5170090c, 0x0000000000000001,
            0x3fd7087770e70236, 0x3ff4f5c28f5c285f, 0x408963d75f5f0921, 0xc015a853b86fcaf6,
            0xbff4a86ed5af2524, 0x407d315ad89ed415, 0x0000000000000001, 0x3fd974012588ffa3,
            0x3ffbebc5aca3e2f8, 0x408f400000000000, 0xc023d2197f38e665, 0xc000f5b26c287cde,
            0x4078e2475c825fec, 0x0000000000000001, 0x3fdb81387f2acb17, 0x472920a03adb5ffa,
            0x0000000000000015, 0x4c8cbdfbf6fe5d0f,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh100/no-zones",
        &[
            0x408f400000000000, 0x3fc0a5ed3abf62da, 0x3ffbd9b960941849, 0x407910f9690ecb9e,
            0x408c80260f63e6bb, 0x4075c3b860e9c586, 0x0000000000000001, 0x408dc581362efdaa,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006ce,
            0x3f50624dd2f1a9fc, 0x3fea529f63767b33, 0x3f5acb3a07ea1ccc, 0xbec0d24f97345fa4,
            0x4089b4b2fb6cfb2c, 0x0000000000000001, 0x3fd34230642ccc06, 0x3fdbd70a3d70a3dd,
            0x40742d475e712093, 0xbfcca59fb351e302, 0xbfc5e1ec616efaac, 0x4084ef25d0b44c6c,
            0x0000000000000001, 0x3fd50610d8761718, 0x3febdf3b645a1cb2, 0x40826853331f8707,
            0xc000d9da6211b4bb, 0xbfe3e00bcd9d0e00, 0x4081664d3ffa6ec0, 0x0000000000000001,
            0x3fd7097aa07057c5, 0x3ff4e560418936b7, 0x40895ba3747d09d7, 0xc0158b33ad5622f7,
            0xbff47b4f2eecd37a, 0x407d5a478068e5f4, 0x0000000000000001, 0x3fd96b0bc54b14e4,
            0x3ffbd9b960941849, 0x408f400000000000, 0xc023c20a51898944, 0xc000d199d408e776,
            0x407910f9690ecb9e, 0x0000000000000001, 0x3fdb752ae860ff6c, 0x164716e98118ca54,
            0x0000000000000015, 0x0c345f30f3d9b197,
        ],
    ),
    (
        "flat/euler/1500m-25C-830hPa/rh100/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0a5dc4bbad9ff, 0x3ffbebc5aca3e2f8, 0x4078e2475c825fec,
            0x408c165946c4ad1e, 0x4075c3b860e9c586, 0x0000000000000001, 0x408d8794e607d3a9,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d3,
            0x3f50624dd2f1a9fc, 0x3fea529f215ce7c6, 0x3f5acb39c43a654a, 0xbec0d3989098afa4,
            0x4089b4b2badff8ca, 0x0000000000000001, 0x3fd342307a828fc1, 0x3fdbe76c8b439587,
            0x407437d3de8eae1a, 0xbfccf8af764887ae, 0xbfc5fbfe717baa64, 0x4084ec6700df6243,
            0x0000000000000001, 0x3fd5072ebb9585d3, 0x3febef9db22d0e5c, 0x40826f9b2782a6a0,
            0xc000efee97391038, 0xbfe3fd58425aaf71, 0x40815a5f5170090c, 0x0000000000000001,
            0x3fd71265edb52324, 0x3ff4f5c28f5c285f, 0x408963d75f5f0921, 0xc015a853b86fcaf6,
            0xbff4a86ed5af2524, 0x407d315ad89ed415, 0x0000000000000001, 0x3fd97ebd59aaa9b1,
            0x3ffbebc5aca3e2f8, 0x408f400000000000, 0xc023d2197f38e665, 0xc000f5b26c287cde,
            0x4078e2475c825fec, 0x0000000000000001, 0x3fdb895c9874ec2c, 0x472920a03adb5ffa,
            0x0000000000000015, 0x4c8cbdfbf6fe5d0f,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh0/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc08a6b0195ba97, 0x3fff648043a2037b, 0x407429466e8267fa,
            0x4082700e31ce7dbe, 0x407544b4bbbd89be, 0x0000000000000001, 0x40883366abbc0772,
            0x0000000000000001, 0x408d3fa84b72811d, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ac,
            0x3f50624dd2f1a9fc, 0x3fea53e15f4df8e1, 0x3f5ae115c0ae38a8, 0xbeb51fa506875622,
            0x4089b3db0ce39e53, 0x0000000000000001, 0x3fd30dc2baec2571, 0x3fdf6c8b4395810d,
            0x4075e389b5eb2b27, 0xbfd81fb74c2e1aec, 0xbfd0c1cb9c1e933f, 0x408356a1f0b6e8e8,
            0x0000000000000001, 0x3fd58ca7f2ba0735, 0x3fef6c8b4395810d, 0x408352e6e9476136,
            0xc0060439fd57d28e, 0xbfed85d281769638, 0x407e174917b791ff, 0x0000000000000001,
            0x3fd8b88884671475, 0x3ff7916872b01fdd, 0x4089eb9e20c429a3, 0xc01aeed51cd62349,
            0xbffdc5268cd2c2e1, 0x4078007dd76e2041, 0x0000000000000001, 0x3fdbaac04430c619,
            0x3fff648043a2037b, 0x408f400000000000, 0xc0282c2f7feab2ce, 0xc007e7279a24bea4,
            0x407429466e8267fa, 0x0000000000000001, 0x3fcbd0d617131f6f, 0x9dab2925cd0972c6,
            0x0000000000000015, 0x165e66f71bf098ea,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh50/no-zones",
        &[
            0x408f400000000000, 0x3fc0888f1a308323, 0x3fff64e2911e68a4, 0x40743e60e6d5c31d,
            0x408296bba89c3839, 0x40754bf73b88949e, 0x0000000000000001, 0x40882eb00e722d81,
            0x0000000000000001, 0x408d487a5aa163f5, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ac,
            0x3f50624dd2f1a9fc, 0x3fea53dd9ed47a02, 0x3f5ae111eb1b4541, 0xbeb544fd7167fad8,
            0x4089b3d3b9878bd2, 0x0000000000000001, 0x3fd310d7a9b34169, 0x3fdf6c8b4395810d,
            0x4075de59ff9a2f4f, 0xbfd81ffeb73e9415, 0xbfd0db9b883149da, 0x40834d82723e30fc,
            0x0000000000000001, 0x3fd594c6f946a90c, 0x3fef6c8b4395810d, 0x40834d8a06f5b95d,
            0xc0060619968e5fd8, 0xbfeda0833eb1e31c, 0x407e15e50d89d79f, 0x0000000000000001,
            0x3fd8bdfb6343ca40, 0x3ff7916872b01fdd, 0x4089e790dca3cc96, 0xc01af69218d210e7,
            0xbffdcf3bbf4ba03f, 0x40780b5a8f692d6b, 0x0000000000000001, 0x3fdba9b22cdeccf6,
            0x3fff64e2911e68a4, 0x408f400000000000, 0xc02837e075efdcfe, 0xc007e7ec351d88d8,
            0x40743e60e6d5c31d, 0x0000000000000001, 0x3fccbed611e7806a, 0x65d85a7f15b7d5bf,
            0x0000000000000015, 0xcc99f204f7a2a458,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh50/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc08a6b0195ba97, 0x3fff648043a2037b, 0x407429466e8267fa,
            0x4082700e31ce7dbe, 0x40754bf73b88949e, 0x0000000000000001, 0x40882998b871e6cf,
            0x0000000000000001, 0x408d34c50dd357d9, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ac,
            0x3f50624dd2f1a9fc, 0x3fea53e15f4df8e1, 0x3f5ae115c0ae38a8, 0xbeb51fa506875622,
            0x4089b3db0ce39e53, 0x0000000000000001, 0x3fd310d519016377, 0x3fdf6c8b4395810d,
            0x4075e389b5eb2b27, 0xbfd81fb74c2e1aec, 0xbfd0c1cb9c1e933f, 0x408356a1f0b6e8e8,
            0x0000000000000001, 0x3fd5900dbd0aedb0, 0x3fef6c8b4395810d, 0x408352e6e9476136,
            0xc0060439fd57d28e, 0xbfed85d281769638, 0x407e174917b791ff, 0x0000000000000001,
            0x3fd8bd54edce0884, 0x3ff7916872b01fdd, 0x4089eb9e20c429a3, 0xc01aeed51cd62349,
            0xbffdc5268cd2c2e1, 0x4078007dd76e2041, 0x0000000000000001, 0x3fdbadf78f108bf0,
            0x3fff648043a2037b, 0x408f400000000000, 0xc0282c2f7feab2ce, 0xc007e7279a24bea4,
            0x407429466e8267fa, 0x0000000000000001, 0x3fcb694400b67b44, 0x9dab2925cd0972c6,
            0x0000000000000015, 0x165e66f71bf098ea,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh100/no-zones",
        &[
            0x408f400000000000, 0x3fc089403afda191, 0x3fff58c6818bf772, 0x407449a54ffbf882,
            0x4082ab72a7293a00, 0x40755334ef1fc968, 0x0000000000000001, 0x408836a14cb35b54,
            0x0000000000000001, 0x408d52065809d862, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007a9,
            0x3f50624dd2f1a9fc, 0x3fea53df0408b622, 0x3f5ae11358285315, 0xbeb53719e3732401,
            0x4089b3d672fd412e, 0x0000000000000001, 0x3fd313e549c862d1, 0x3fdf5c28f5c28f63,
            0x4075d664fab3a741, 0xbfd7ef5948634a82, 0xbfd0c1ac67a2273e, 0x408353935320661e,
            0x0000000000000001, 0x3fd59509060ef326, 0x3fef5c28f5c28f63, 0x408348cfcd264c42,
            0xc005ec919410160e, 0xbfed76813aff1af1, 0x407e268434a498ec, 0x0000000000000001,
            0x3fd8baff8ea45867, 0x3ff7851eb851ea9f, 0x4089e3aaa3e7fb1b, 0xc01adbbb8757e0a3,
            0xbffda7c8df245f38, 0x40781d27f5a67552, 0x0000000000000001, 0x3fdba5dde9d4fd31,
            0x3fff58c6818bf772, 0x408f400000000000, 0xc0282792085a5d74, 0xc007cfb415f8a6a1,
            0x407449a54ffbf882, 0x0000000000000001, 0x3fcd101f4f62b83c, 0x7785a289e1dbdc9c,
            0x0000000000000015, 0xc566fad345029d1d,
        ],
    ),
    (
        "flat/rk4/icao-sea-level/rh100/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc08a6b0195ba97, 0x3fff648043a2037b, 0x407429466e8267fa,
            0x4082700e31ce7dbe, 0x40755334ef1fc968, 0x0000000000000001, 0x4088230d8910aa1a,
            0x0000000000000001, 0x408d29dd9ed0e466, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ac,
            0x3f50624dd2f1a9fc, 0x3fea53e15f4df8e1, 0x3f5ae115c0ae38a8, 0xbeb51fa506875622,
            0x4089b3db0ce39e53, 0x0000000000000001, 0x3fd313e3ad993353, 0x3fdf6c8b4395810d,
            0x4075e389b5eb2b27, 0xbfd81fb74c2e1aec, 0xbfd0c1cb9c1e933f, 0x408356a1f0b6e8e8,
            0x0000000000000001, 0x3fd5937340c8ea83, 0x3fef6c8b4395810d, 0x408352e6e9476136,
            0xc0060439fd57d28e, 0xbfed85d281769638, 0x407e174917b791ff, 0x0000000000000001,
            0x3fd8c21c8ac85372, 0x3ff7916872b01fdd, 0x4089eb9e20c429a3, 0xc01aeed51cd62349,
            0xbffdc5268cd2c2e1, 0x4078007dd76e2041, 0x0000000000000001, 0x3fdbb121f919434e,
            0x3fff648043a2037b, 0x408f400000000000, 0xc0282c2f7feab2ce, 0xc007e7279a24bea4,
            0x407429466e8267fa, 0x0000000000000001, 0x3fcb0904db926589, 0x9dab2925cd0972c6,
            0x0000000000000015, 0x165e66f71bf098ea,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh0/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0c1e16ee532d5, 0x3ffbe88d50873f79, 0x4078e53c13b08061,
            0x408c1d05eefd3293, 0x4075a2608de6e31f, 0x0000000000000001, 0x408dc28fb600c1f4,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d2,
            0x3f50624dd2f1a9fc, 0x3fea544fff9dbc96, 0x3f5ae186cf2025f6, 0xbeb0d27cf7741357,
            0x4089b4b30e573353, 0x0000000000000001, 0x3fd3348d35b2a238, 0x3fdbe76c8b439587,
            0x4074393ee248e291, 0xbfccad387e42222d, 0xbfc5ede10d40d3d3, 0x4084ecca2c8fff48,
            0x0000000000000001, 0x3fd4fa07baf153da, 0x3febef9db22d0e5c, 0x408270f99106b087,
            0xc000e69ce60a9df9, 0xbfe3f68848d92234, 0x40815ae66d5e0dee, 0x0000000000000001,
            0x3fd6fe2a615178a7, 0x3ff4f1a9fbe76bf5, 0x4089621283ef8a74, 0xc015983d7e4f0c1f,
            0xbff49c7372d052af, 0x407d356281cb08b0, 0x0000000000000001, 0x3fd9671c2b163646,
            0x3ffbe88d50873f79, 0x408f400000000000, 0xc023c8ebcad9709a, 0xc000ef41b3ef35cf,
            0x4078e53c13b08061, 0x0000000000000001, 0x3fdb7786e0435672, 0x5b7e04fe66726871,
            0x0000000000000015, 0x0ba27a094343653d,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh50/no-zones",
        &[
            0x408f400000000000, 0x3fc0c0a6a7b898e2, 0x3ffbe89f61ed3fd4, 0x4078f39b02961bd5,
            0x408c3d843a2e8284, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408db7b6688924e7,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d2,
            0x3f50624dd2f1a9fc, 0x3fea544d947618c3, 0x3f5ae184565e89e0, 0xbeb0ea8ff07e1961,
            0x4089b4ae555d9c85, 0x0000000000000001, 0x3fd33b66e1766c6e, 0x3fdbe76c8b439587,
            0x407436666d535f29, 0xbfccaecaf177b426, 0xbfc60a3400126b14, 0x4084e6ea09f479db,
            0x0000000000000001, 0x3fd502e9d1df2759, 0x3febef9db22d0e5c, 0x40826d9f49aac775,
            0xc000e75b643b365b, 0xbfe40737df5478a1, 0x408159f5a5197af2, 0x0000000000000001,
            0x3fd708c61732bfce, 0x3ff4f1a9fbe76bf5, 0x40895f808adc78fe, 0xc0159c3f974b713b,
            0xbff4a2d8ca00108d, 0x407d3d97dc41ccaf, 0x0000000000000001, 0x3fd96e15e8448564,
            0x3ffbe89f61ed3fd4, 0x408f400000000000, 0xc023ced38d0b98ee, 0xc000ef65d6bb3696,
            0x4078f39b02961bd5, 0x0000000000000001, 0x3fdb79ab42f02e9e, 0xc7d6a7f8007b3463,
            0x0000000000000015, 0x4b317f6494b305a2,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0c1e16ee532d5, 0x3ffbe88d50873f79, 0x4078e53c13b08061,
            0x408c1d05eefd3293, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408da7f3e78cd44d,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d2,
            0x3f50624dd2f1a9fc, 0x3fea544fff9dbc96, 0x3f5ae186cf2025f6, 0xbeb0d27cf7741357,
            0x4089b4b30e573353, 0x0000000000000001, 0x3fd33b654035dc38, 0x3fdbe76c8b439587,
            0x4074393ee248e291, 0xbfccad387e42222d, 0xbfc5ede10d40d3d3, 0x4084ecca2c8fff48,
            0x0000000000000001, 0x3fd50089142dc6f0, 0x3febef9db22d0e5c, 0x408270f99106b087,
            0xc000e69ce60a9df9, 0xbfe3f68848d92234, 0x40815ae66d5e0dee, 0x0000000000000001,
            0x3fd70812ef69ca3c, 0x3ff4f1a9fbe76bf5, 0x4089621283ef8a74, 0xc015983d7e4f0c1f,
            0xbff49c7372d052af, 0x407d356281cb08b0, 0x0000000000000001, 0x3fd9720ec5cafbe8,
            0x3ffbe88d50873f79, 0x408f400000000000, 0xc023c8ebcad9709a, 0xc000ef41b3ef35cf,
            0x4078e53c13b08061, 0x0000000000000001, 0x3fdb7ff0e720edcc, 0x5b7e04fe66726871,
            0x0000000000000015, 0x0ba27a094343653d,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh100/no-zones",
        &[
            0x408f400000000000, 0x3fc0c1f2346da5a8, 0x3ffbd68637ca2dbc, 0x407913edff2a05ae,
            0x408c86def1fa022e, 0x4075c3b860e9c586, 0x0000000000000001, 0x408dc7dfb8a77bb1,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006cd,
            0x3f50624dd2f1a9fc, 0x3fea545020a4bf3a, 0x3f5ae186f0e0e5ca, 0xbeb0d134379246c5,
            0x4089b4b34ed333a9, 0x0000000000000001, 0x3fd3423047517ac3, 0x3fdbd70a3d70a3dd,
            0x40742eb1774f8474, 0xbfcc5a54ea3b3ce8, 0xbfc5d3d81ef36adf, 0x4084ef88cd75eee1,
            0x0000000000000001, 0x3fd505e8a00bdd15, 0x3febd70a3d70a3dd, 0x4082653ce3d1cb07,
            0xc000c443822f7c8b, 0xbfe3cea481b317f7, 0x408168a76f1c177e, 0x0000000000000001,
            0x3fd707bbc913c1df, 0x3ff4e147ae147a4d, 0x408959d95947235a, 0xc0157b23f94f590b,
            0xbff46f60dbfcd180, 0x407d5e50a9eb4436, 0x0000000000000001, 0x3fd969176f6b7b8d,
            0x3ffbd68637ca2dbc, 0x408f400000000000, 0xc023b8e57a0e5ba2, 0xc000cb3382751267,
            0x407913edff2a05ae, 0x0000000000000001, 0x3fdb73de1640e1d8, 0x7e6c67a35549c074,
            0x0000000000000015, 0xaea7e8ab18d13fcb,
        ],
    ),
    (
        "flat/rk4/1500m-25C-830hPa/rh100/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0c1e16ee532d5, 0x3ffbe88d50873f79, 0x4078e53c13b08061,
            0x408c1d05eefd3293, 0x4075c3b860e9c586, 0x0000000000000001, 0x408d89ed0a305ae8,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d2,
            0x3f50624dd2f1a9fc, 0x3fea544fff9dbc96, 0x3f5ae186cf2025f6, 0xbeb0d27cf7741357,
            0x4089b4b30e573353, 0x0000000000000001, 0x3fd342305da15b56, 0x3fdbe76c8b439587,
            0x4074393ee248e291, 0xbfccad387e42222d, 0xbfc5ede10d40d3d3, 0x4084ecca2c8fff48,
            0x0000000000000001, 0x3fd507065b9cf2e6, 0x3febef9db22d0e5c, 0x408270f99106b087,
            0xc000e69ce60a9df9, 0xbfe3f68848d92234, 0x40815ae66d5e0dee, 0x0000000000000001,
            0x3fd7120053b95026, 0x3ff4f1a9fbe76bf5, 0x4089621283ef8a74, 0xc015983d7e4f0c1f,
            0xbff49c7372d052af, 0x407d356281cb08b0, 0x0000000000000001, 0x3fd97ccf2914f201,
            0x3ffbe88d50873f79, 0x408f400000000000, 0xc023c8ebcad9709a, 0xc000ef41b3ef35cf,
            0x4078e53c13b08061, 0x0000000000000001, 0x3fdb881bf53ca182, 0x5b7e04fe66726871,
            0x0000000000000015, 0x0ba27a094343653d,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh0/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc089ab62608e4d, 0x3fff6485a9918945, 0x407429443488a673,
            0x4082700a1f4e890f, 0x407544b4bbbd89be, 0x0000000000000001, 0x40884d0e6eaa6483,
            0x0000000000000001, 0x408d4a2b4c29ba45, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c9,
            0x3f50624dd2f1a9fc, 0x3fea53e15f4df841, 0x3f5ae115c0ae3871, 0xbeb51fa5068d9735,
            0x4089b3db0ce39e51, 0x0000000000000001, 0x3fd30dc2baec2572, 0x3fde33269df97ab0,
            0x4075252c6c64ec3f, 0xbfd4963b3225d1db, 0xbfcf1f4dbf39a013, 0x408389c14b042504,
            0x0000000000000001, 0x3fd572cfd893a993, 0x3fef19934efcbd5c, 0x40832bcb8980cc94,
            0xc0057c83a68b315c, 0xbfecfc9487649f18, 0x407e3d47247f70b8, 0x0000000000000001,
            0x3fd8a6d0c55aef4d, 0x3ff78cc9a77e5eb0, 0x4089e8247dac0c4d, 0xc01ae3c8acc4272b,
            0xbffdbb5133ffd661, 0x4078037b55f2fc20, 0x0000000000000001, 0x3fdba9913eb0c4ec,
            0x3fff6485a9918945, 0x408f400000000000, 0xc0282c37dbecb32f, 0xc007e7326603c694,
            0x407429443488a673, 0x0000000000000001, 0x3fcbd0b361626c1a, 0xcb4bfe656c9b5ca4,
            0x0000000000000015, 0xdd46058316bc5261,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh50/no-zones",
        &[
            0x408f400000000000, 0x3fc087c77a119791, 0x3fff64e2ce613af2, 0x40743e619f1a4f25,
            0x408296bcfb04e140, 0x40754bf73b88949e, 0x0000000000000001, 0x40884862546159e3,
            0x0000000000000001, 0x408d4821181e5969, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c9,
            0x3f50624dd2f1a9fc, 0x3fea53dd9ed47957, 0x3f5ae111eb1b44ee, 0xbeb544fd716eaab4,
            0x4089b3d3b9878bd2, 0x0000000000000001, 0x3fd310d7a9b34169, 0x3fde33269df97ab0,
            0x407520550841db3a, 0xbfd496dd27453745, 0xbfcf4f7e7518d07d, 0x408380d7dfcefea7,
            0x0000000000000001, 0x3fd57a977beea4d6, 0x3fef19934efcbd5c, 0x408326720104cd21,
            0xc0057e3f4b1d1cd3, 0xbfed1734973f5275, 0x407e3b91675858a6, 0x0000000000000001,
            0x3fd8ac68e92c2b03, 0x3ff78cc9a77e5eb0, 0x4089e418335f7ce0, 0xc01aeb8197164321,
            0xbffdc563f8c92055, 0x40780e56d66eb849, 0x0000000000000001, 0x3fdba88307ae4dd2,
            0x3fff64e2ce613af2, 0x408f400000000000, 0xc02837e201a622e9, 0xc007e7ecafa329e6,
            0x40743e619f1a4f25, 0x0000000000000001, 0x3fccbee315e18dbb, 0xc0468b8217893996,
            0x0000000000000015, 0x3eb7bbeb602c3732,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh50/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc089ab62608e4d, 0x3fff6485a9918945, 0x407429443488a673,
            0x4082700a1f4e890f, 0x40754bf73b88949e, 0x0000000000000001, 0x40882c7062e3d00d,
            0x0000000000000001, 0x408d4a2b4c29ba45, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c9,
            0x3f50624dd2f1a9fc, 0x3fea53e15f4df841, 0x3f5ae115c0ae3871, 0xbeb51fa5068d9735,
            0x4089b3db0ce39e51, 0x0000000000000001, 0x3fd310d519016377, 0x3fde33269df97ab0,
            0x4075252c6c64ec3f, 0xbfd4963b3225d1db, 0xbfcf1f4dbf39a013, 0x408389c14b042504,
            0x0000000000000001, 0x3fd57622337d2762, 0x3fef19934efcbd5c, 0x40832bcb8980cc94,
            0xc0057c83a68b315c, 0xbfecfc9487649f18, 0x407e3d47247f70b8, 0x0000000000000001,
            0x3fd8ab9d3f66e56c, 0x3ff78cc9a77e5eb0, 0x4089e8247dac0c4d, 0xc01ae3c8acc4272b,
            0xbffdbb5133ffd661, 0x4078037b55f2fc20, 0x0000000000000001, 0x3fdbaccc11fd4fee,
            0x3fff6485a9918945, 0x408f400000000000, 0xc0282c37dbecb32f, 0xc007e7326603c694,
            0x407429443488a673, 0x0000000000000001, 0x3fcb6923a0a7e83c, 0xcb4bfe656c9b5ca4,
            0x0000000000000015, 0xe52f15fc6b001b79,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh100/no-zones",
        &[
            0x408f400000000000, 0x3fc0887b95984a60, 0x3fff58c8767298a0, 0x407449ac1362481a,
            0x4082ab7f19ce9ee6, 0x40755334ef1fc968, 0x0000000000000001, 0x40884d17408174f7,
            0x0000000000000001, 0x408d6a2fb07b09db, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c8,
            0x3f50624dd2f1a9fc, 0x3fea53df0408b57b, 0x3f5ae113582852d0, 0xbeb53719e379a27d,
            0x4089b3d672fd412e, 0x0000000000000001, 0x3fd313e549c862d1, 0x3fde33269df97ab0,
            0x407522237a47c663, 0xbfd496a296518739, 0xbfcf3d8358b138ba, 0x4083842bdc97f9c2,
            0x0000000000000001, 0x3fd57c3f73ec0c37, 0x3fef19934efcbd5c, 0x40832962a710a0c6,
            0xc0057f9cc3912d47, 0xbfed0892b750d9d1, 0x407e44bfc9413145, 0x0000000000000001,
            0x3fd8aceb8dd1861e, 0x3ff78cc9a77e5eb0, 0x4089e970c0fae314, 0xc01aee1686d37e88,
            0xbffdb81661283d39, 0x4078183252ec68e7, 0x0000000000000001, 0x3fdba7d85c07a64c,
            0x3fff58c8767298a0, 0x408f400000000000, 0xc028279e9a6e3a4e, 0xc007cfb7ffc5e54a,
            0x407449ac1362481a, 0x0000000000000001, 0x3fcd109fecd04a6a, 0x2a3ab4088710459e,
            0x0000000000000015, 0x72577128cb53628d,
        ],
    ),
    (
        "flat/rk45/icao-sea-level/rh100/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc089ab62608e4d, 0x3fff6485a9918945, 0x407429443488a673,
            0x4082700a1f4e890f, 0x40755334ef1fc968, 0x0000000000000001, 0x40882c7062e3d00d,
            0x0000000000000001, 0x408d2ef576d1a61e, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000c9,
            0x3f50624dd2f1a9fc, 0x3fea53e15f4df841, 0x3f5ae115c0ae3871, 0xbeb51fa5068d9735,
            0x4089b3db0ce39e51, 0x0000000000000001, 0x3fd313e3ad993354, 0x3fde33269df97ab0,
            0x4075252c6c64ec3f, 0xbfd4963b3225d1db, 0xbfcf1f4dbf39a013, 0x408389c14b042504,
            0x0000000000000001, 0x3fd57973410de5c6, 0x3fef19934efcbd5c, 0x40832bcb8980cc94,
            0xc0057c83a68b315c, 0xbfecfc9487649f18, 0x407e3d47247f70b8, 0x0000000000000001,
            0x3fd8b064e580b69b, 0x3ff78cc9a77e5eb0, 0x4089e8247dac0c4d, 0xc01ae3c8acc4272b,
            0xbffdbb5133ffd661, 0x4078037b55f2fc20, 0x0000000000000001, 0x3fdbaffa06c1882f,
            0x3fff6485a9918945, 0x408f400000000000, 0xc0282c37dbecb32f, 0xc007e7326603c694,
            0x407429443488a673, 0x0000000000000001, 0x3fcb08e6a55ca99e, 0xcb4bfe656c9b5ca4,
            0x0000000000000015, 0xe52f15fc6b001b79,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh0/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0c1d3bd2ec79a, 0x3ffbe893f57a97e1, 0x4078e538557b6a06,
            0x408c1cfd7adda373, 0x4075a2608de6e31f, 0x0000000000000001, 0x408dd2b8147817ae,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b3,
            0x3f50624dd2f1a9fc, 0x3fea544fff9dbc5c, 0x3f5ae186cf2025fc, 0xbeb0d27cf7764e97,
            0x4089b4b30e573353, 0x0000000000000001, 0x3fd3348d35b2a238, 0x3fda5c1c6088d6d8,
            0x4073355a4d2705ca, 0xbfc52e415b7b2852, 0xbfc3ae4ee35f07cb, 0x408526e07cbe8bf0,
            0x0000000000000001, 0x3fd4e2e0f0cb908c, 0x3feb947496aad1d6, 0x40823f6bb57324b2,
            0xc0005e7f0093d3d3, 0xbfe380846685d4e1, 0x40816f4393a091eb, 0x0000000000000001,
            0x3fd6ef4fe05e364d, 0x3ff4fd6d7e889c20, 0x40896ccb753eed6e, 0xc015b2b3da931b58,
            0xbff4b0d2cdfb5d2b, 0x407d2d2db0cfb38e, 0x0000000000000001, 0x3fd96b1c53845261,
            0x3ffbe893f57a97e1, 0x408f400000000000, 0xc023c8fb668846c9, 0xc000ef4efdd5e3c1,
            0x4078e538557b6a06, 0x0000000000000001, 0x3fdb77888760352c, 0xbd223970eb5e4ac4,
            0x0000000000000015, 0x036dc82dd9598b99,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh50/no-zones",
        &[
            0x408f400000000000, 0x3fc0c0967c4a0391, 0x3ffbe8a2b5b15bad, 0x4078f39c1af380e3,
            0x408c3d86b4d15f95, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408dd1e66d2b479c,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b3,
            0x3f50624dd2f1a9fc, 0x3fea544d94761888, 0x3f5ae184565e89e0, 0xbeb0ea8ff0807081,
            0x4089b4ae555d9c85, 0x0000000000000001, 0x3fd33b66e1766c6e, 0x3fda5c1c6088d6d8,
            0x407332c90316a3a5, 0xbfc5302ce3c578a1, 0xbfc3c7dd7216e8f5, 0x4085213b7700820d,
            0x0000000000000001, 0x3fd4eb942de9ff46, 0x3feb947496aad1d6, 0x40823c1530d287c4,
            0xc0005f27d098be41, 0xbfe3912145900df7, 0x40816e2a895458d2, 0x0000000000000001,
            0x3fd6f9e19d7dc04c, 0x3ff4fd6d7e889c20, 0x40896a3e570b12db, 0xc015b6c0958e7caa,
            0xbff4b72c105439ab, 0x407d35740e833439, 0x0000000000000001, 0x3fd972064a3c1d93,
            0x3ffbe8a2b5b15bad, 0x408f400000000000, 0xc023cedf36733a22, 0xc000ef6c7e436b5f,
            0x4078f39c1af380e3, 0x0000000000000001, 0x3fdb79aac7c33b50, 0xa6bb0a4db8beeab1,
            0x0000000000000015, 0x1f8c407e5f2252a2,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0c1d3bd2ec79a, 0x3ffbe893f57a97e1, 0x4078e538557b6a06,
            0x408c1cfd7adda373, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408db1813ada80b9,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b3,
            0x3f50624dd2f1a9fc, 0x3fea544fff9dbc5c, 0x3f5ae186cf2025fc, 0xbeb0d27cf7764e97,
            0x4089b4b30e573353, 0x0000000000000001, 0x3fd33b654035dc38, 0x3fda5c1c6088d6d8,
            0x4073355a4d2705ca, 0xbfc52e415b7b2852, 0xbfc3ae4ee35f07cb, 0x408526e07cbe8bf0,
            0x0000000000000001, 0x3fd4e95682128d62, 0x3feb947496aad1d6, 0x40823f6bb57324b2,
            0xc0005e7f0093d3d3, 0xbfe380846685d4e1, 0x40816f4393a091eb, 0x0000000000000001,
            0x3fd6f9148e8827c4, 0x3ff4fd6d7e889c20, 0x40896ccb753eed6e, 0xc015b2b3da931b58,
            0xbff4b0d2cdfb5d2b, 0x407d2d2db0cfb38e, 0x0000000000000001, 0x3fd97605116c0833,
            0x3ffbe893f57a97e1, 0x408f400000000000, 0xc023c8fb668846c9, 0xc000ef4efdd5e3c1,
            0x4078e538557b6a06, 0x0000000000000001, 0x3fdb7ff28687932f, 0xbd223970eb5e4ac4,
            0x0000000000000015, 0x036dc82dd9598b99,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh100/no-zones",
        &[
            0x408f400000000000, 0x3fc0c1e4a4c4da54, 0x3ffbd6891f020b59, 0x407913eef2a17d0a,
            0x408c86e11be0ef85, 0x4075c3b860e9c586, 0x0000000000000001, 0x408ddeceafad3760,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b2,
            0x3f50624dd2f1a9fc, 0x3fea545020a4bf02, 0x3f5ae186f0e0e5d6, 0xbeb0d13437947652,
            0x4089b4b34ed333a9, 0x0000000000000001, 0x3fd3423047517ac3, 0x3fda5c1c6088d6d8,
            0x4073358002f73ffe, 0xbfc52e2c86b611d4, 0xbfc3acd786c94635, 0x40852737feae986c,
            0x0000000000000001, 0x3fd4ef9e68580402, 0x3feb947496aad1d6, 0x408240f4ddde69c5,
            0xc00060e5ed595c23, 0xbfe378dfaf05baa0, 0x4081776346ebb072, 0x0000000000000001,
            0x3fd6fce4b79bc72f, 0x3ff4d477bbf93ff7, 0x40894e15ed313d88, 0xc0155e63c6b083a2,
            0xbff45966e2bb6970, 0x407d6733883a756e, 0x0000000000000001, 0x3fd964c6f0052e6f,
            0x3ffbd6891f020b59, 0x408f400000000000, 0xc023b8efad39fea7, 0xc000cb3950e4cabb,
            0x407913eef2a17d0a, 0x0000000000000001, 0x3fdb73ddab1a355c, 0xec5ed846a6ec57c5,
            0x0000000000000015, 0xaedfa172ae425257,
        ],
    ),
    (
        "flat/rk45/1500m-25C-830hPa/rh100/zones-rh20-rh80",
        &[
            0x408f400000000000, 0x3fc0c1d3bd2ec79a, 0x3ffbe893f57a97e1, 0x4078e538557b6a06,
            0x408c1cfd7adda373, 0x4075c3b860e9c586, 0x0000000000000001, 0x408d902b9bbab79e,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000000b3,
            0x3f50624dd2f1a9fc, 0x3fea544fff9dbc5c, 0x3f5ae186cf2025fc, 0xbeb0d27cf7764e97,
            0x4089b4b30e573353, 0x0000000000000001, 0x3fd342305da15b56, 0x3fda5c1c6088d6d8,
            0x4073355a4d2705ca, 0xbfc52e415b7b2852, 0xbfc3ae4ee35f07cb, 0x408526e07cbe8bf0,
            0x0000000000000001, 0x3fd4efc117ce6297, 0x3feb947496aad1d6, 0x40823f6bb57324b2,
            0xc0005e7f0093d3d3, 0xbfe380846685d4e1, 0x40816f4393a091eb, 0x0000000000000001,
            0x3fd702d9f37eba27, 0x3ff4fd6d7e889c20, 0x40896ccb753eed6e, 0xc015b2b3da931b58,
            0xbff4b0d2cdfb5d2b, 0x407d2d2db0cfb38e, 0x0000000000000001, 0x3fd980bd0f503a91,
            0x3ffbe893f57a97e1, 0x408f400000000000, 0xc023c8fb668846c9, 0xc000ef4efdd5e3c1,
            0x4078e538557b6a06, 0x0000000000000001, 0x3fdb881d8bd7ebe3, 0xbd223970eb5e4ac4,
            0x0000000000000015, 0x036dc82dd9598b99,
        ],
    ),
];

/// `TrajectorySolver::solve`, the 30-degree lob to ground impact, Euler, RK4 and RK45 at both
/// stations, RH 0, no zones.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 204 of 318 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `lob30/euler/icao-sea-level/rh0/no-zones` points[22398].y: 675.9291035372233 -> 675.9291645640127 (+9.03e-08)
/// - `lob30/euler/1500m-25C-830hPa/rh0/no-zones` points[23917].y: 791.9140405698636 -> 791.9141088841109 (+8.63e-08)
/// - `lob30/rk4/icao-sea-level/rh0/no-zones` points[22403].y: 676.1910224580304 -> 676.1910834811027 (+9.02e-08)
/// - `lob30/rk4/1500m-25C-830hPa/rh0/no-zones` points[23921].y: 792.2254165912054 -> 792.225484900798 (+8.62e-08)
/// - `lob30/rk45/icao-sea-level/rh0/no-zones` points[2243].y: 676.284406617126 -> 676.2844676394216 (+9.02e-08)
/// - `lob30/rk45/1500m-25C-830hPa/rh0/no-zones` points[2395].y: 792.1484553094195 -> 792.1485236196295 (+8.62e-08)
#[rustfmt::skip]
const TS_LOB_DRY: Pinned = &[
    (
        "lob30/euler/icao-sea-level/rh0/no-zones",
        &[
            0x40b2543ae6453800, 0x40919f5eaa29f300, 0x403ddcfaca2a97f9, 0x406190ebfea56d86,
            0x405bfe479d7e01d3, 0x407544b4bbbd89be, 0x0000000000000001, 0x40851224a1a4f8d0,
            0x0000000000000001, 0x408993e2a9835ce3, 0x0000000000000001, 0x408e211398075c64,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x00000000000074a9,
            0x3f50624dd2f1a9fc, 0x3fe6cb0ba008d83e, 0x3fda5191c4872dc9, 0xbec554a6aa570983,
            0x4089b3c67a35d8c8, 0x0000000000000001, 0x3fd30dc9f1445b2b, 0x401ddd2f1a9fc21b,
            0x40a0665197c42ba5, 0x408f98761198e315, 0xc032154c53867c33, 0x4067c1de9a7bbb78,
            0x0000000000000001, 0x3fc09339306d071c, 0x402ddd2f1a9fb83a, 0x40a94ce7fba72298,
            0x40910df7e401aaea, 0xc044c6d2b16d9db8, 0x40607222c810a9b7, 0x0000000000000001,
            0x3fc093e8d9b2557e, 0x403665e353f7d3ad, 0x40afd4e687e642fd, 0x40851f6eedd4b84b,
            0xc050ae6f95c8d810, 0x405fcaafab29f4b6, 0x0000000000000001, 0x3fc09503b184dd08,
            0x403ddcfaca2a97f9, 0x40b2543ae6453800, 0xc059000000000000, 0xc05747a27d3c1d72,
            0x406190ebfea56d86, 0x0000000000000001, 0x3fc092c75f2094ab, 0x8736b3af6ff840e8,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/euler/1500m-25C-830hPa/rh0/no-zones",
        &[
            0x40b58a3af45ef398, 0x40943b24afca0d54, 0x403fe358e4d1eccd, 0x40636d140d25269c,
            0x40611e1d345014ac, 0x4075a2608de6e31f, 0x0000000000000001, 0x4089e418e357209b,
            0x0000000000000001, 0x408f981acde9c346, 0x0000000000000001, 0x4092a428b03c6c37,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007c92,
            0x3f50624dd2f1a9fc, 0x3fe6cbcba99319e4, 0x3fda526f836283b3, 0xbec1050aea9d1ee1,
            0x4089b49f0697d968, 0x0000000000000001, 0x3fd334941ed65fed, 0x401fe353f7cedd79,
            0x40a2b59c42908a6e, 0x4091ff6a7f19ba96, 0xc03272af38818813, 0x4069f73aa9645921,
            0x0000000000000001, 0x3fc096b12ec452ac, 0x402fe3d70a3d692b, 0x40ad3c0d73cc7553,
            0x4093a92db4302b40, 0xc04563bc013f6e10, 0x40625e0a02bdd881, 0x0000000000000001,
            0x3fc092ad083f3c22, 0x4037eac083127576, 0x40b29028839d24fe, 0x4088bf50185191ea,
            0xc0513fe1d80c888a, 0x4061a9cdc9dc947c, 0x0000000000000001, 0x3fc092e03b5ec573,
            0x403fe358e4d1eccd, 0x40b58a3af45ef398, 0xc059000000000000, 0xc05826c2118d97b5,
            0x40636d140d25269c, 0x0000000000000001, 0x3fc0931592dc20de, 0x1c4b1ad9ccccc016,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/icao-sea-level/rh0/no-zones",
        &[
            0x40b255a4233e1395, 0x4091a159b4acb372, 0x403dde9695801742, 0x40619141d5f8071f,
            0x405bff5937b4bf50, 0x407544b4bbbd89be, 0x0000000000000001, 0x40851722bec62078,
            0x0000000000000001, 0x4089968c2f4449b6, 0x0000000000000001, 0x408e2643f13890ea,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x00000000000074af,
            0x3f50624dd2f1a9fc, 0x3fe6cce6e2c33f63, 0x3fda53cb1f2f55db, 0xbeb552cdaede369a,
            0x4089b3c70639e171, 0x0000000000000001, 0x3fd30dc9c02e7b48, 0x401dde353f7cf136,
            0x40a067da25e6c03e, 0x408f9bfe713eec8f, 0xc032153879dcd1bc, 0x4067c2576a05a922,
            0x0000000000000001, 0x3fc093397563cddc, 0x402ddeb851eb7ee1, 0x40a94f303947e2c8,
            0x40910fdbb8fe42f0, 0xc044c78a1011c83c, 0x4060723777781a71, 0x0000000000000001,
            0x3fc093e8b4126cbe, 0x4036672b020c4e90, 0x40afd79c96436346, 0x4085218756c6b123,
            0xc050af3a9ecd3e5c, 0x405fcb397355c501, 0x0000000000000001, 0x3fc0950321be1567,
            0x403dde9695801742, 0x40b255a4233e1395, 0xc059000000000000, 0xc05748bc88e4781e,
            0x40619141d5f8071f, 0x0000000000000001, 0x3fc092c73c9cc736, 0xf1e45e558f0b480b,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/1500m-25C-830hPa/rh0/no-zones",
        &[
            0x40b58ba579cc1ea0, 0x40943d12b35e8a3e, 0x403fe4d19d7503a0, 0x40636d672ec46fa6,
            0x40611eafb6e08d9e, 0x4075a2608de6e31f, 0x0000000000000001, 0x4089e62dc03bae1e,
            0x0000000000000001, 0x408f9d2b440b7589, 0x0000000000000001, 0x4092a6c153f13f27,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007c97,
            0x3f50624dd2f1a9fc, 0x3fe6cd46d903ea26, 0x3fda5439ed9feac3, 0xbeb103d8cafe8366,
            0x4089b49f61567867, 0x0000000000000001, 0x3fd33493ff87793b, 0x401fe45a1cac0c94,
            0x40a2b71c7f562ec0, 0x409201228ce27663, 0xc03272a1587bae88, 0x4069f7a3569fdf1e,
            0x0000000000000001, 0x3fc096b287cd6e67, 0x402fe4dd2f1a9845, 0x40ad3e12601cda0c,
            0x4093ab1bcac9d9ae, 0xc04564087b47ef0b, 0x40625e368613509f, 0x0000000000000001,
            0x3fc092ad078560c4, 0x4037ebc6a7efa492, 0x40b2917146321239, 0x4088c1cdcb07155b,
            0xc0514071e794c591, 0x4061aa096a6f9b69, 0x0000000000000001, 0x3fc092e01a807d5b,
            0x403fe4d19d7503a0, 0x40b58ba579cc1ea0, 0xc059000000000000, 0xc05827b8948a51a8,
            0x40636d672ec46fa6, 0x0000000000000001, 0x3fc09315d467e0cc, 0xfd156770c3e19316,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/icao-sea-level/rh0/no-zones",
        &[
            0x40b255a4202985d0, 0x4091a159ac34654f, 0x403dde9690ce71b7, 0x40619141d3560dbc,
            0x405bff592f50804c, 0x407544b4bbbd89be, 0x0000000000000001, 0x40851c7d71e9df89,
            0x0000000000000001, 0x40899b091d2c5d8e, 0x0000000000000001, 0x408e33075642b0be,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000baf,
            0x3f50624dd2f1a9fc, 0x3fe6cce6e2c33ecc, 0x3fda53cb1f2f552d, 0xbeb552cdaee4f9bf,
            0x4089b3c70639e171, 0x0000000000000001, 0x3fd30dc9c02e7b48, 0x401dc47a17f4120b,
            0x40a05ea91513a7b2, 0x408f917c01193230, 0xc0320217a8da3815, 0x4067cd5f08ccd884,
            0x0000000000000001, 0x3fc0934024fb7544, 0x402dd7ff9b5631a2, 0x40a94bcd03c0f376,
            0x40911134ed0049cf, 0xc044c208d4f1fbac, 0x4060739befa1e87f, 0x0000000000000001,
            0x3fc093e62cd01fee, 0x403666e115592e5f, 0x40afd764de6ad822, 0x4085224696f840b0,
            0xc050aefab3bb0534, 0x405fcb217b5fb883, 0x0000000000000001, 0x3fc095033ac12aef,
            0x403dde9690ce71b7, 0x40b255a4202985d0, 0xc059000000000000, 0xc05748bc854e1a9c,
            0x40619141d3560dbc, 0x0000000000000001, 0x3fc092c73c9dd5db, 0xa5718465152d63d1,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/1500m-25C-830hPa/rh0/no-zones",
        &[
            0x40b58ba57623cd95, 0x40943d12af15ad36, 0x403fe4d198b41b13, 0x40636d672c98b017,
            0x40611eafb30d1327, 0x4075a2608de6e31f, 0x0000000000000001, 0x4089eba3ab9ae50a,
            0x0000000000000001, 0x408fa6a42c349115, 0x0000000000000001, 0x4092ab0eaefc4284,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000c7a,
            0x3f50624dd2f1a9fc, 0x3fe6cd46d903e9f0, 0x3fda5439ed9fea85, 0xbeb103d8cb00f406,
            0x4089b49f61567867, 0x0000000000000001, 0x3fd33493ff87793b, 0x401fceb78897e909,
            0x40a2aeabe576aa60, 0x4091fc45803c89d5, 0xc032630ed8dd3297, 0x406a00743a673dfd,
            0x0000000000000001, 0x3fc096cfd4c4c9ce, 0x402fe23d0bfa08a0, 0x40ad3c96aa453624,
            0x4093aba3ad77ff0f, 0xc04561f0ba55d5ad, 0x40625ec429e50c27, 0x0000000000000001,
            0x3fc092ad055d1ddc, 0x4037ebffcdab1a27, 0x40b29189e60fc414, 0x4088c1302d26c7f0,
            0xc05140a2351ace32, 0x4061aa11f71c3603, 0x0000000000000001, 0x3fc092e015cae4ad,
            0x403fe4d198b41b13, 0x40b58ba57623cd95, 0xc059000000000000, 0xc05827b89119c674,
            0x40636d672c98b017, 0x0000000000000001, 0x3fc09315d4662a58, 0x1d9438e463c51dba,
            0xffffffffffffffff,
        ],
    ),
];

/// `TrajectorySolver::solve`, the 30-degree lob: RH 50 and 100 without zones, and RH 50 under humid
/// zones.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 589 of 954 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `lob30/euler/icao-sea-level/rh50/no-zones` mach_0_9_distance_m: 965.3861958282084 -> 965.6329488435597 (+2.56e-04)
/// - `lob30/euler/icao-sea-level/rh100/no-zones` points[22446].speed: 127.5594013596002 -> 127.52526950945204 (-2.68e-04)
/// - `lob30/euler/icao-sea-level/rh50/zones-rh20-rh80` mach_0_9_distance_m: 957.0403448161148 -> 957.288978457813 (+2.60e-04)
/// - `lob30/euler/1500m-25C-830hPa/rh50/no-zones` mach_1_2_distance_m: 830.2790841155103 -> 829.8635264947768 (-5.01e-04)
/// - `lob30/euler/1500m-25C-830hPa/rh100/no-zones` impact_energy: 138.74260738670813 -> 138.6534135669379 (-6.43e-04)
/// - `lob30/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80` impact_energy: 136.72679730916047 -> 136.6695828704991 (-4.18e-04)
/// - `lob30/rk4/icao-sea-level/rh50/no-zones` mach_1_0_distance_m: 820.1693390213044 -> 819.8409845907621 (-4.00e-04)
/// - `lob30/rk4/icao-sea-level/rh100/no-zones` mach_1_2_distance_m: 676.2747456535427 -> 675.8844782945004 (-5.77e-04)
/// - `lob30/rk4/icao-sea-level/rh50/zones-rh20-rh80` points[14911].speed: 131.037273180594 -> 131.01333338506552 (-1.83e-04)
/// - `lob30/rk4/1500m-25C-830hPa/rh50/no-zones` impact_energy: 137.85552498537697 -> 137.81154304391646 (-3.19e-04)
/// - `lob30/rk4/1500m-25C-830hPa/rh100/no-zones` mach_1_0_distance_m: 1017.9663353405539 -> 1017.1698100019853 (-7.82e-04)
/// - `lob30/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80` mach_1_2_distance_m: 829.7986799955099 -> 829.3842364257149 (-4.99e-04)
/// - `lob30/rk45/icao-sea-level/rh50/no-zones` points[1497].speed: 131.82263824903768 -> 131.80415102367417 (-1.40e-04)
/// - `lob30/rk45/icao-sea-level/rh100/no-zones` points[1499].speed: 132.03292171636494 -> 131.99578090414283 (-2.81e-04)
/// - `lob30/rk45/icao-sea-level/rh50/zones-rh20-rh80` points[1493].speed: 131.06719266451245 -> 131.04325583766737 (-1.83e-04)
/// - `lob30/rk45/1500m-25C-830hPa/rh50/no-zones` mach_0_9_distance_m: 1197.4854956343006 -> 1200.1874036118031 (+2.26e-03)
/// - `lob30/rk45/1500m-25C-830hPa/rh100/no-zones` mach_1_2_distance_m: 835.9277836191676 -> 832.1649155434807 (-4.50e-03)
/// - `lob30/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80` mach_1_0_distance_m: 1014.7578097506399 -> 1011.5831210537965 (-3.13e-03)
///
/// glibc rounds a few of these a last bit apart; its bits are in `LIBM_ALTERNATES`.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 615 of 954 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `lob30/euler/icao-sea-level/rh50/no-zones` points[22422].y: 677.6343352637169 -> 677.6343963939814 (+9.02e-08)
/// - `lob30/euler/icao-sea-level/rh100/no-zones` points[22446].y: 679.3436343974561 -> 679.3436956312239 (+9.01e-08)
/// - `lob30/euler/icao-sea-level/rh50/zones-rh20-rh80` points[22362].y: 673.2651673881611 -> 673.2652281905164 (+9.03e-08)
/// - `lob30/euler/1500m-25C-830hPa/rh50/no-zones` points[23974].y: 796.2734935823285 -> 796.2735621386433 (+8.61e-08)
/// - `lob30/euler/1500m-25C-830hPa/rh100/no-zones` points[24033].y: 800.4925631691098 -> 800.4926319705407 (+8.59e-08)
/// - `lob30/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80` points[23915].y: 791.7337332561796 -> 791.7338014956331 (+8.62e-08)
/// - `lob30/rk4/icao-sea-level/rh50/no-zones` points[22427].y: 677.8957810721661 -> 677.8958421986507 (+9.02e-08)
/// - `lob30/rk4/icao-sea-level/rh100/no-zones` points[22452].y: 679.5216570024315 -> 679.5217182335219 (+9.01e-08)
/// - `lob30/rk4/icao-sea-level/rh50/zones-rh20-rh80` points[22366].y: 673.6048899048882 -> 673.6049507023124 (+9.03e-08)
/// - `lob30/rk4/1500m-25C-830hPa/rh50/no-zones` points[23979].y: 796.4954335465004 -> 796.4955020994333 (+8.61e-08)
/// - `lob30/rk4/1500m-25C-830hPa/rh100/no-zones` points[24036].y: 800.8905326023691 -> 800.8906013979164 (+8.59e-08)
/// - `lob30/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80` points[23919].y: 792.0431617141652 -> 792.0432299489145 (+8.62e-08)
/// - `lob30/rk45/icao-sea-level/rh50/no-zones` points[2245].y: 678.3206480628096 -> 678.3207091846111 (+9.01e-08)
/// - `lob30/rk45/icao-sea-level/rh100/no-zones` points[2248].y: 679.5322815858378 -> 679.532342816065 (+9.01e-08)
/// - `lob30/rk45/icao-sea-level/rh50/zones-rh20-rh80` points[2239].y: 673.9372382201507 -> 673.9372990140479 (+9.02e-08)
/// - `lob30/rk45/1500m-25C-830hPa/rh50/no-zones` points[2400].y: 797.1256719821511 -> 797.1257405258773 (+8.60e-08)
/// - `lob30/rk45/1500m-25C-830hPa/rh100/no-zones` points[2406].y: 801.256304866021 -> 801.2563736563661 (+8.59e-08)
/// - `lob30/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80` points[2394].y: 792.7153730192788 -> 792.7154412411443 (+8.61e-08)
#[rustfmt::skip]
const TS_LOB_HUMID: Pinned = &[
    (
        "lob30/euler/icao-sea-level/rh50/no-zones",
        &[
            0x40b25fc51850131c, 0x4091a9388ede9f07, 0x403de541c18fa85c, 0x40619720cbad4d1a,
            0x405c1212ecda8134, 0x40754bf73b88949e, 0x0000000000000001, 0x408518fa130599e5,
            0x0000000000000001, 0x40899c11dec14735, 0x0000000000000001, 0x408e2d10533485b2,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x00000000000074c9,
            0x3f50624dd2f1a9fc, 0x3fe6cb0e0b577235, 0x3fda51948fa467f4, 0xbec546bf9a96e2ec,
            0x4089b3c9349062e6, 0x0000000000000001, 0x3fd310db58b299a2, 0x401de56041893af3,
            0x40a06f27ca1d2638, 0x408fa900ce3e3eea, 0xc03217246aa4ddfd, 0x4067cb00a7777485,
            0x0000000000000001, 0x3fc09339c643e99a, 0x402de5604189310a, 0x40a95bb95a2c69cf,
            0x409117cd02980acc, 0xc044c9b159dd0249, 0x406078af2390073e, 0x0000000000000001,
            0x3fc093e72781a141, 0x40366c083126ee55, 0x40afe85056c97ff0, 0x40852d133e6aa6ce,
            0xc050b117ed3b9a04, 0x405fd624e31f7fb9, 0x0000000000000001, 0x3fc095030fd43810,
            0x403de541c18fa85c, 0x40b25fc51850131c, 0xc059000000000000, 0xc0574bc45fc66dbb,
            0x40619720cbad4d1a, 0x0000000000000001, 0x3fc092c749819dc5, 0xf13c153903eec079,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/euler/icao-sea-level/rh100/no-zones",
        &[
            0x40b26b553a7a085b, 0x4091b316b3dedac8, 0x403ded89c0dd132f, 0x40619d580b8016d3,
            0x405c25ed0c879e97, 0x40755334ef1fc968, 0x0000000000000001, 0x40851cf3ec503fcf,
            0x0000000000000001, 0x4089a444761732e7, 0x0000000000000001, 0x408e36e406b55595,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x00000000000074e9,
            0x3f50624dd2f1a9fc, 0x3fe6cb107666ed6f, 0x3fda51975a78bf9e, 0xbec538d9f594855d,
            0x4089b3cbeea3bfd2, 0x0000000000000001, 0x3fd313e8f7ec71f6, 0x401ded916872b3cb,
            0x40a078013b88a5a5, 0x408fb991e132ec38, 0xc03218fa2cc1d82c, 0x4067d4244a83d5d2,
            0x0000000000000001, 0x3fc0933a616030b3, 0x402ded916872a9da, 0x40a96a90d8e228e3,
            0x409121a698dea8b9, 0xc044cc8dcf0a25a1, 0x40607f3db6f2dd3c, 0x0000000000000001,
            0x3fc093e56cb83714, 0x4036722d0e5608fd, 0x40affbc2eead621c, 0x40853abfe37ebf14,
            0xc050b3beb0c9024e, 0x405fe19e115e8e1b, 0x0000000000000001, 0x3fc0950262f7f492,
            0x403ded89c0dd132f, 0x40b26b553a7a085b, 0xc059000000000000, 0xc0574fe5283aa7a2,
            0x40619d580b8016d3, 0x0000000000000001, 0x3fc092c731695d05, 0x2e00ebfd3423c66a,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/euler/icao-sea-level/rh50/zones-rh20-rh80",
        &[
            0x40b23e54566f6de4, 0x409192c905658ae0, 0x403dd070b9fb1928, 0x406182836eba8268,
            0x405bd06e49bf81a4, 0x40754bf73b88949e, 0x0000000000000001, 0x40851c2fd2af26ef,
            0x0000000000000001, 0x4089926a962decb3, 0x0000000000000001, 0x408dea4fdf973396,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007478,
            0x3f50624dd2f1a9fc, 0x3fe6cb148bf23508, 0x3fda519c11c31018, 0xbec5216161325895,
            0x4089b3d089a25141, 0x0000000000000001, 0x3fd310d8c767139c, 0x401dd0e560418cd7,
            0x40a05b9b59bd8201, 0x408f87aa631d1487, 0xc03210b480e0eaa8, 0x4067aad7a524f70c,
            0x0000000000000001, 0x3fc0932a741d7d31, 0x402dd0e560418302, 0x40a93520c14f79e9,
            0x40910079d8bdb8e2, 0xc044c3135cbd7de7, 0x40606059295697a7, 0x0000000000000001,
            0x3fc0941475f986c1, 0x40365cac08312bb1, 0x40afb2564f4fb818, 0x40850a1f2ff521f6,
            0xc050ab6d54d85509, 0x405fae63940cefde, 0x0000000000000001, 0x3fc0952c5b3114c4,
            0x403dd070b9fb1928, 0x40b23e54566f6de4, 0xc059000000000000, 0xc05742f62db7b124,
            0x406182836eba8268, 0x0000000000000001, 0x3fc092d036892e2a, 0x0c46a140bec3029c,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/euler/1500m-25C-830hPa/rh50/no-zones",
        &[
            0x40b5a866f59710ce, 0x40945406452bbdd6, 0x403ff707f80705e3, 0x40637c8908a8db01,
            0x4061396591a43ae8, 0x4075b318f42cf8e0, 0x0000000000000001, 0x4089eee88892b690,
            0x0000000000000001, 0x408faf5ece1ecd7c, 0x0000000000000001, 0x4092b4450b982dec,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007cde,
            0x3f50624dd2f1a9fc, 0x3fe6cbd01344e3b8, 0x3fda52749bd7f9a7, 0xbec0ebaebcc5cc55,
            0x4089b4a4007a8d98, 0x0000000000000001, 0x3fd33b6a724bab84, 0x401ff6c8b4395c7a,
            0x40a2cbce4e3ab3d5, 0x4092140e41306870, 0xc03276323a3431f8, 0x406a0d55be8146a4,
            0x0000000000000001, 0x3fc096b7e3b47459, 0x402ff74bc6a7e819, 0x40ad61f97430c244,
            0x4093c210adb60a49, 0xc0456991d796a888, 0x40626e61fc3db4c0, 0x0000000000000001,
            0x3fc092ad00e7e30d, 0x4037f958106254c5, 0x40b2a94ba3ab7c35, 0x4088e2304158b72d,
            0xc05145720ab08e70, 0x4061b82ddcb22e39, 0x0000000000000001, 0x3fc092dfd5a4f795,
            0x403ff707f80705e3, 0x40b5a866f59710ce, 0xc059000000000000, 0xc0582f9ada3c0e3a,
            0x40637c8908a8db01, 0x0000000000000001, 0x3fc09315ec15e55b, 0x0f8d8bbe28731254,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/euler/1500m-25C-830hPa/rh100/no-zones",
        &[
            0x40b5c6c177717acc, 0x40946d09a7ca3896, 0x40400561bc7a6fcb, 0x40638c13010fb291,
            0x406154e8d36f6fdd, 0x4075c3b860e9c586, 0x0000000000000001, 0x4089fcb29189817e,
            0x0000000000000001, 0x408fc6c29cf9622b, 0x0000000000000001, 0x4092c47645881216,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007d2c,
            0x3f50624dd2f1a9fc, 0x3fe6cbd47d7ae07b, 0x3fda5279b4e61610, 0xbec0d24f97345fa4,
            0x4089b4a8faf25456, 0x0000000000000001, 0x3fd34233da1fa9fe, 0x402005a1cac08545,
            0x40a2e27f3d300684, 0x40922905bc33b60f, 0xc0327a603a359237, 0x406a2317a105f5e4,
            0x0000000000000001, 0x3fc096bdd14521b0, 0x403005a1cac07f55, 0x40ad885d19ab85b8,
            0x4093dafd72164133, 0xc0456fbfc7129494, 0x40627eb2778f9902, 0x0000000000000001,
            0x3fc092acfd02dae3, 0x40380872b020cba2, 0x40b2c2c856d166cb, 0x408903f0e907d37e,
            0xc0514b65236c4627, 0x4061c6b2756b14ce, 0x0000000000000001, 0x3fc092df51f95678,
            0x40400561bc7a6fcb, 0x40b5c6c177717acc, 0xc059000000000000, 0xc058386f5cc1e600,
            0x40638c13010fb291, 0x0000000000000001, 0x3fc09316670dc416, 0x30abf93e0aa5985d,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/euler/1500m-25C-830hPa/rh50/zones-rh20-rh80",
        &[
            0x40b585104628fba2, 0x40943c54d521f835, 0x403fe2a8c8243cca, 0x406368258215305c,
            0x4061156d48b43330, 0x4075b318f42cf8e0, 0x0000000000000001, 0x4089e90241a64f34,
            0x0000000000000001, 0x408f9951f50ec23f, 0x0000000000000001, 0x40928ac9a670d44c,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007c8f,
            0x3f50624dd2f1a9fc, 0x3fe6cbd4443c553e, 0x3fda527972cc79f8, 0xbec0d3989098afa4,
            0x4089b4a8ba6551f3, 0x0000000000000001, 0x3fd33b68d0b6e4ff, 0x401fe24dd2f1ae5e,
            0x40a2b70755769e3c, 0x4092023ca7e97288, 0xc03270a442b701a0, 0x4069ef46cf107df2,
            0x0000000000000001, 0x3fc0965773356741, 0x402fe2d0e5603a11, 0x40ad3944ab9aba42,
            0x4093a9b32485378a, 0xc04563b5e058d0d0, 0x406256c1944c792e, 0x0000000000000001,
            0x3fc092ae114c1a7a, 0x4037ea3d70a3dde8, 0x40b28cde4d945963, 0x4088bdded3518c00,
            0xc051408d46852f27, 0x4061a4512ee42a77, 0x0000000000000001, 0x3fc092eb4be9e1e1,
            0x403fe2a8c8243cca, 0x40b585104628fba2, 0xc059000000000000, 0xc05827ed08b642e8,
            0x406368258215305c, 0x0000000000000001, 0x3fc093067dc10c54, 0x8a2103f2b1f3d2fa,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/icao-sea-level/rh50/no-zones",
        &[
            0x40b2612e5676806f, 0x4091ab337a70b057, 0x403de6dd1273427a, 0x406197768fe065c1,
            0x405c1324aab1389b, 0x40754bf73b88949e, 0x0000000000000001, 0x40851b1ab9778b4c,
            0x0000000000000001, 0x40899eba5fe2ff3f, 0x0000000000000001, 0x408e3240734087b7,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x00000000000074cf,
            0x3f50624dd2f1a9fc, 0x3fe6cce8183a967b, 0x3fda53cc8485d7a0, 0xbeb544e8c65c4584,
            0x4089b3c9bff17762, 0x0000000000000001, 0x3fd310db27e41f2f, 0x401de66666666a0e,
            0x40a070b044aa1848, 0x408fac88eca75d34, 0xc03217109f0cc5f3, 0x4067cb79395e4eae,
            0x0000000000000001, 0x3fc0933a0bc17822, 0x402de6e978d4f7b1, 0x40a95e01b8567b81,
            0x409119b0acacba0f, 0xc044ca68acd17821, 0x406078c3ae6fc4a9, 0x0000000000000001,
            0x3fc093e70245fc6b, 0x40366d4fdf3b6938, 0x40afeb06a5fb6317, 0x40852f2aaf508ca7,
            0xc050b1e2ea9b6832, 0x405fd6ae8b31b498, 0x0000000000000001, 0x3fc09502805d664c,
            0x403de6dd1273427a, 0x40b2612e5676806f, 0xc059000000000000, 0xc0574cddf090923d,
            0x406197768fe065c1, 0x0000000000000001, 0x3fc092c7271f5f63, 0x8a3270a960dd105f,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/icao-sea-level/rh100/no-zones",
        &[
            0x40b26cbe7977f82b, 0x4091b511802fd07d, 0x403def2497228e6f, 0x40619dadbc816bb1,
            0x405c26feedbef24e, 0x40755334ef1fc968, 0x0000000000000001, 0x40851f1370026252,
            0x0000000000000001, 0x4089a6ebf2212b52, 0x0000000000000001, 0x408e3e41ff9a24dd,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x00000000000074f0,
            0x3f50624dd2f1a9fc, 0x3fe6cce94d9102b8, 0x3fda53cde9b656f8, 0xbeb5370558320f90,
            0x4089b3cc795d4a74, 0x0000000000000001, 0x3fd313e8c761135b, 0x401def9db22d1201,
            0x40a079e77c0bdf9f, 0x408fbd84d5013a29, 0xc03219a9293596ff, 0x4067d42c775caa05,
            0x0000000000000001, 0x3fc0933a661f6944, 0x402def9db22d080e, 0x40a96d1b98140de0,
            0x4091236fba5a3cf8, 0xc044cdb05ce83432, 0x40607f36f619ba6a, 0x0000000000000001,
            0x3fc093e578ead823, 0x403673b645a1cfa7, 0x40affeab0fdde9fd, 0x40853c2c7a9bf5a1,
            0xc050b4c244e644be, 0x405fe23cccabe52b, 0x0000000000000001, 0x3fc09501bdbf4162,
            0x403def2497228e6f, 0x40b26cbe7977f82b, 0xc059000000000000, 0xc05750fe3e194566,
            0x40619dadbc816bb1, 0x0000000000000001, 0x3fc092c70f2a3446, 0xcf2dfa24d3b59008,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/icao-sea-level/rh50/zones-rh20-rh80",
        &[
            0x40b23fba2b1a4917, 0x409194bfc05d2c1a, 0x403dd20a1aa59818, 0x406182d884ed9359,
            0x405bd17c9df4ad83, 0x40754bf73b88949e, 0x0000000000000001, 0x40851e4bca83881f,
            0x0000000000000001, 0x40899772d499ba6f, 0x0000000000000001, 0x408def76b8825d18,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x000000000000747e,
            0x3f50624dd2f1a9fc, 0x3fe6cceb58016d5d, 0x3fda53d044f7dce0, 0xbeb51f9097577c1f,
            0x4089b3d1133a8099, 0x0000000000000001, 0x3fd310d897389b4e, 0x401dd1eb851ebbf2,
            0x40a05d2115e16745, 0x408f8b2bdcb70f60, 0xc03210a2addd6984, 0x4067ab4e95864550,
            0x0000000000000001, 0x3fc0932aa13aa3a4, 0x402dd26e978d49a9, 0x40a93764ec885c7a,
            0x409102590057afb0, 0xc044c3cc31ca5d29, 0x4060606d44497f8d, 0x0000000000000001,
            0x3fc094144fa0ae5b, 0x40365db22d0e5acd, 0x40afb4d641b86b32, 0x40850cd6f064d0fe,
            0xc050ac008c4dbade, 0x405faed8008b1013, 0x0000000000000001, 0x3fc0952be2c83f36,
            0x403dd20a1aa59818, 0x40b23fba2b1a4917, 0xc059000000000000, 0xc057440f08050b1b,
            0x406182d884ed9359, 0x0000000000000001, 0x3fc092d00f0d1d6f, 0x34ee39843e360b58,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/1500m-25C-830hPa/rh50/no-zones",
        &[
            0x40b5a9d17218a196, 0x409455f3f50005d5, 0x403ff87fae08b362, 0x40637cdbfd18ca40,
            0x406139f838e4be95, 0x4075b318f42cf8e0, 0x0000000000000001, 0x4089f3e8124200aa,
            0x0000000000000001, 0x408fb46ecf44b0d8, 0x0000000000000001, 0x4092b6dd688a8b4f,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007ce4,
            0x3f50624dd2f1a9fc, 0x3fe6cd490d8f87ad, 0x3fda543c7980167b, 0xbeb0ea80155f5c70,
            0x4089b4a45a329a67, 0x0000000000000001, 0x3fd33b6a5354a4ff, 0x401ff8d4fdf3bab0,
            0x40a2cdb4e68d6af1, 0x40921601000d412b, 0xc03276e0f793ac7a, 0x406a0d533b68c30c,
            0x0000000000000001, 0x3fc096b7db6c1fc3, 0x402ff8d4fdf3aec0, 0x40ad6448b88128c3,
            0x4093c3e3cf85d671, 0xc0456a46b02e7f9b, 0x40626e72905b7084, 0x0000000000000001,
            0x3fc092ad00bd16ba, 0x4037fa9fbe76cfa8, 0x40b2aab0f39cf703, 0x4088e3f6c9ce0153,
            0xc05146396213cfb8, 0x4061b873213408c4, 0x0000000000000001, 0x3fc092dfafba8e5d,
            0x403ff87fae08b362, 0x40b5a9d17218a196, 0xc059000000000000, 0xc05830905dcb9790,
            0x40637cdbfd18ca40, 0x0000000000000001, 0x3fc093162d67581e, 0xa45e7a29b631ef7a,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/1500m-25C-830hPa/rh100/no-zones",
        &[
            0x40b5c82be9c224c9, 0x40946ef7026b42ba, 0x4040061d15d503f9, 0x40638c65c83d3d57,
            0x4061557b9f5d1dce, 0x4075c3b860e9c586, 0x0000000000000001, 0x4089fec294ee1e35,
            0x0000000000000001, 0x408fc95bd1323823, 0x0000000000000001, 0x4092c70e5b8347fe,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007d31,
            0x3f50624dd2f1a9fc, 0x3fe6cd4b425965d5, 0x3fda543f05a8241b, 0xbeb0d124943d5bb9,
            0x4089b4a95396cf85, 0x0000000000000001, 0x3fd34233bb73d002, 0x40200624dd2f1cd2,
            0x40a2e3ff1c9c2cf9, 0x40922abd2bdc1b1c, 0xc0327a529d3e9e7f, 0x406a237f3d080205,
            0x0000000000000001, 0x3fc096bf27140f3f, 0x40300624dd2f16e3, 0x40ad8a621a6123fc,
            0x4093dceaacb493da, 0xc045700c39c7bccd, 0x40627ede6bb507d7, 0x0000000000000001,
            0x3fc092acfcdbf048, 0x403809374bc6aef7, 0x40b2c3f50a21458f, 0x4089071ff3a02e95,
            0xc0514bbdbdcf6b40, 0x4061c6e413e0703e, 0x0000000000000001, 0x3fc092df3706bf27,
            0x4040061d15d503f9, 0x40b5c82be9c224c9, 0xc059000000000000, 0xc0583963e0adf939,
            0x40638c65c83d3d57, 0x0000000000000001, 0x3fc09316a82fc10d, 0xca7fff14bb75f7fd,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk4/1500m-25C-830hPa/rh50/zones-rh20-rh80",
        &[
            0x40b586796b1eed9d, 0x40943e4140431b19, 0x403fe4209066287c, 0x406368784a3f95bd,
            0x406115ff08915892, 0x4075b318f42cf8e0, 0x0000000000000001, 0x4089eb12f280d45f,
            0x0000000000000001, 0x408f9e5f5638e4cb, 0x0000000000000001, 0x40928d5ffa22f75a,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000007c95,
            0x3f50624dd2f1a9fc, 0x3fe6cd4b25c15e3f, 0x3fda543ee4a3c418, 0xbeb0d26d3a63fef0,
            0x4089b4a913226e20, 0x0000000000000001, 0x3fd33b68b2168263, 0x401fe45a1cac0c94,
            0x40a2b8eca31b31f5, 0x4092042e247498c7, 0xc0327153eda242aa, 0x4069ef44199b05a1,
            0x0000000000000001, 0x3fc096576ac20700, 0x402fe45a1cac00b8, 0x40ad3b921f9963f9,
            0x4093ab84f0d7cf49, 0xc045646b5fb6974d, 0x406256d2371cd9f4, 0x0000000000000001,
            0x3fc092ae0ff84580, 0x4037eb4395810d04, 0x40b28e26285a4838, 0x4088c05888f1865d,
            0xc051411da9501c25, 0x4061a48cbd0deda5, 0x0000000000000001, 0x3fc092eb27d21c34,
            0x403fe4209066287c, 0x40b586796b1eed9d, 0xc059000000000000, 0xc05828e319eadfbe,
            0x406368784a3f95bd, 0x0000000000000001, 0x3fc09306b9f4bd7e, 0x0888f85d2d594340,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/icao-sea-level/rh50/no-zones",
        &[
            0x40b2612e57a85d07, 0x4091ab336e240451, 0x403de6dd139f7559, 0x4061977690134290,
            0x405c1324ab5390ce, 0x40754bf73b88949e, 0x0000000000000001, 0x40852077640ef63b,
            0x0000000000000001, 0x4089a0d25e337019, 0x0000000000000001, 0x408e3aae10f6146d,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000bb2,
            0x3f50624dd2f1a9fc, 0x3fe6cce8183a95ea, 0x3fda53cc8485d6fa, 0xbeb544e8c662d51b,
            0x4089b3c9bff17760, 0x0000000000000001, 0x3fd310db27e41f30, 0x401dceb78897e915,
            0x40a06837670940c0, 0x408fa2d90843afcf, 0xc0320577c59143be, 0x4067d59fd3137aff,
            0x0000000000000001, 0x3fc093403a0240c7, 0x402de23d0bfa08ac, 0x40a95ba5d29e93a3,
            0x40911aa0e5175358, 0xc044c69528086bf2, 0x406079bba52407f0, 0x0000000000000001,
            0x3fc093e541675db4, 0x40366bffcdab19e5, 0x40afea08e2889977, 0x40853290cffa1b74,
            0xc050b0c06bc20afa, 0x405fd641c3ed05e3, 0x0000000000000001, 0x3fc09502f1bbb3e9,
            0x403de6dd139f7559, 0x40b2612e57a85d07, 0xc059000000000000, 0xc0574cddf14ef63b,
            0x4061977690134290, 0x0000000000000001, 0x3fc092c7271f4b07, 0x8e792cb752b94eb6,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/icao-sea-level/rh100/no-zones",
        &[
            0x40b26cbe775989ba, 0x4091b5118080b959, 0x403def24936f4b65, 0x40619dadba20c312,
            0x405c26fee62587cf, 0x40755334ef1fc968, 0x0000000000000001, 0x4085247212b33aca,
            0x0000000000000001, 0x4089be9e69190449, 0x0000000000000001, 0x408e4256a3396e64,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000bb6,
            0x3f50624dd2f1a9fc, 0x3fe6cce94d91022a, 0x3fda53cde9b65656, 0xbeb5370558386cf5,
            0x4089b3cc795d4a74, 0x0000000000000001, 0x3fd313e8c761135b, 0x401dd8f4f93bc01f,
            0x40a071c97f496532, 0x408fb43d01c791ca, 0xc03208d52c244a20, 0x4067dde23d290f1d,
            0x0000000000000001, 0x3fc09340537b2d1d, 0x402dec7a7c9ddfb6, 0x40a96b858f6e79dd,
            0x4091241127a90179, 0xc044cb1efdf557eb, 0x40607fdd7a23a9f5, 0x0000000000000001,
            0x3fc093e44c621e13, 0x403673ade225fb2e, 0x40affea4b90cc701, 0x40853c423cf34a14,
            0xc050b4bb04db12fb, 0x405fe23a1615b781, 0x0000000000000001, 0x3fc09501c09243af,
            0x403def24936f4b65, 0x40b26cbe775989ba, 0xc059000000000000, 0xc05750fe3b28e3be,
            0x40619dadba20c312, 0x0000000000000001, 0x3fc092c70f2b2737, 0x1e3c7db34cbeac8a,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/icao-sea-level/rh50/zones-rh20-rh80",
        &[
            0x40b23fb524a091e2, 0x409194b87dd69615, 0x403dd204c8e82a6f, 0x406182d75643be92,
            0x405bd178dc5437b9, 0x40754bf73b88949e, 0x0000000000000001, 0x4085267da5079958,
            0x0000000000000001, 0x4089a57cbe4d21fc, 0x0000000000000001, 0x408dfa03651ad34c,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000baa,
            0x3f50624dd2f1a9fc, 0x3fe6cceb58016cd5, 0x3fda53d044f7dc42, 0xbeb51f90975d9ba1,
            0x4089b3d1133a8098, 0x0000000000000001, 0x3fd310d897389b4e, 0x401dba3ca7503b01,
            0x40a054aeb9c9fdc7, 0x408f817f88f05ab3, 0xc031ff0527ef4791, 0x4067b571bcfc00d2,
            0x0000000000000001, 0x3fc0932ecddbb377, 0x402dcdc22ab25a98, 0x40a93506d90100a7,
            0x40910342143849a3, 0xc044bff9755bb614, 0x40606162643938b7, 0x0000000000000001,
            0x3fc094127c8ac0d6, 0x40365ca3a4b55753, 0x40afb404d2c1b6d5, 0x40850f7f96a01f45,
            0xc050ab17a09bcdd7, 0x405fae7f4829081a, 0x0000000000000001, 0x3fc0952c3e8a8689,
            0x403dd204c8e82a6f, 0x40b23fb524a091e2, 0xc059000000000000, 0xc057440b845a76d6,
            0x406182d75643be92, 0x0000000000000001, 0x3fc092d00f996a1c, 0x709d87237d08d33e,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/1500m-25C-830hPa/rh50/no-zones",
        &[
            0x40b5a9d17162aa49, 0x409455f3f6657404, 0x403ff87fac71b429, 0x40637cdbfc068c65,
            0x406139f836ffe7c1, 0x4075b318f42cf8e0, 0x0000000000000001, 0x4089f67530f7598e,
            0x0000000000000001, 0x408fb692baf57ea0, 0x0000000000000001, 0x4092c0bfede46840,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000c81,
            0x3f50624dd2f1a9fc, 0x3fe6cd490d8f8779, 0x3fda543c79801640, 0xbeb0ea801561a22f,
            0x4089b4a45a329a67, 0x0000000000000001, 0x3fd33b6a5354a4ff, 0x401fe33269df971d,
            0x40a2c53d4cc9741e, 0x4092111f9b81af05, 0xc03267537f2c7970, 0x406a1623d2aa84db,
            0x0000000000000001, 0x3fc096d5262e46f3, 0x402ff19934efcb2f, 0x40ad602eb9a65452,
            0x4093c559c7ef9528, 0xc045648409c01a5a, 0x40626ff9edaaaa20, 0x0000000000000001,
            0x3fc092acfdb64d2a, 0x4037f8cc9a77e6f6, 0x40b2a9e6d98e12d2, 0x4088e901843fb366,
            0xc05144aed53e8277, 0x4061b82d83337c75, 0x0000000000000001, 0x3fc092dfd5d5fd9c,
            0x403ff87fac71b429, 0x40b5a9d17162aa49, 0xc059000000000000, 0xc05830905c76033e,
            0x40637cdbfc068c65, 0x0000000000000001, 0x3fc093162d66800d, 0xaa643ad467da95ac,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/1500m-25C-830hPa/rh100/no-zones",
        &[
            0x40b5c82be4b5d3a8, 0x40946ef6fe2b2c06, 0x4040061d127236fa, 0x40638c65c50dcf77,
            0x4061557b99b701cf, 0x4075c3b860e9c586, 0x0000000000000001, 0x408a0151c738a4fe,
            0x0000000000000001, 0x408fdf2e0699179c, 0x0000000000000001, 0x4092cb6253996dc6,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000c89,
            0x3f50624dd2f1a9fc, 0x3fe6cd4b425965a6, 0x3fda543f05a823e5, 0xbeb0d124943f7947,
            0x4089b4a95396cf85, 0x0000000000000001, 0x3fd34233bb73d002, 0x401ff7ad4b274531,
            0x40a2dbe75b894cd1, 0x409226129da62717, 0xc0326b866fa29307, 0x406a2be4d7a5dea0,
            0x0000000000000001, 0x3fc096db1221b841, 0x4030030a0b1bbca2, 0x40ad86d989911577,
            0x4093de2bd3d90d9b, 0xc0456b1b7c020c46, 0x4062802ef8125d0a, 0x0000000000000001,
            0x3fc092acfc6dc0eb, 0x40380828c36da988, 0x40b2c37f8b4038bb, 0x40890a0d0da1ad30,
            0xc0514ad96920e63c, 0x4061c6bbdf85b983, 0x0000000000000001, 0x3fc092df4cdbe078,
            0x4040061d127236fa, 0x40b5c82be4b5d3a8, 0xc059000000000000, 0xc0583963dbb89a93,
            0x40638c65c50dcf77, 0x0000000000000001, 0x3fc09316a82d3f0e, 0x786094a72f0b1219,
            0xffffffffffffffff,
        ],
    ),
    (
        "lob30/rk45/1500m-25C-830hPa/rh50/zones-rh20-rh80",
        &[
            0x40b586761fcb18a2, 0x40943e3c8ff420a1, 0x403fe41d6b526a57, 0x406368778c20c96c,
            0x406115fdb9d29f7f, 0x4075b318f42cf8e0, 0x0000000000000001, 0x4089f7acf619b592,
            0x0000000000000001, 0x408f9caa4729936f, 0x0000000000000001, 0x4092910d760be1dd,
            0x0000000000000000, 0x0000000000000000, 0xe585c7f5c416fe29, 0x0000000000000c79,
            0x3f50624dd2f1a9fc, 0x3fe6cd4b25c15e0e, 0x3fda543ee4a3c3df, 0xbeb0d26d3a66289e,
            0x4089b4a913226e20, 0x0000000000000001, 0x3fd33b68b2168263, 0x401fce26155a82f4,
            0x40a2b042eeeb8768, 0x4091ff2e98cd7b93, 0xc0326158ffec1a67, 0x4069f84ef88d67a7,
            0x0000000000000001, 0x3fc09673de1fbdd7, 0x402fdcd59a096a10, 0x40ad3750d9d7dba4,
            0x4093ad055e3417a2, 0xc0455e6e1b28d3d0, 0x4062586685d994be, 0x0000000000000001,
            0x3fc092adf0b059c0, 0x4037e94c14b2cadf, 0x40b28d4b841ddd30, 0x4088c5b93941e765,
            0xc0513f74b07e1379, 0x4061a440f6607283, 0x0000000000000001, 0x3fc092eb55c04839,
            0x403fe41d6b526a57, 0x40b586761fcb18a2, 0xc059000000000000, 0xc05828e123bebf11,
            0x406368778c20c96c, 0x0000000000000001, 0x3fc09306b96a635c, 0xbc52561c0d99aaac,
            0xffffffffffffffff,
        ],
    ),
];

/// `TrajectorySolver::solve` (RK4, flat) with Litz spin drift plus aerodynamic jump, and with
/// Magnus, at both stations, RH 0.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 130 of 216 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh0` points[1966].drag_coefficient: 0.22225050233610674 -> 0.2222506019086109 (+4.48e-07)
/// - `magnus/rk4/icao-sea-level/rh0` points[1966].drag_coefficient: 0.2222486239564831 -> 0.2222487235227856 (+4.48e-07)
/// - `spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh0` impact_energy: 894.6000823609869 -> 894.6001833938147 (+1.13e-07)
/// - `magnus/rk4/1500m-25C-830hPa/rh0` impact_energy: 894.5961718356936 -> 894.5962728687384 (+1.13e-07)
///
/// Re-pinned by the 0.53.0 sampler fix, which moved the zero-crossing flag to the sample
/// nearest each crossing of the line of sight (`trajectory_sampling`; 0.49.0 to 0.52.0 flagged
/// the first sample past it). Only the `sampled_points` digest moved, through its per-sample
/// flag count, in 2 of the group's cases; every sampled distance, drop, drift and time is
/// unchanged (the 0.49.0 comparison places 0.49.0's zero flags by the new rule and passes).
/// Digest, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh0`: 0xaa762a73a693ef92 -> 0x29cc27772030ac52
/// - `magnus/rk4/1500m-25C-830hPa/rh0`: 0xae15ca3192a5ecd4 -> 0x3fa30ba1c3b43c38
///
/// Re-pinned again by 0.53.0's exact unit constants, which move the sampled distances, drops,
/// drifts and times the digest hashes as they move the floats above: each digest the sampler
/// fix re-pinned moved again (with the rounded factors put back, the sampler fix's held).
/// Digest, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh0`: 0x29cc27772030ac52 -> 0xc0add3acd03d9a3a
/// - `magnus/rk4/1500m-25C-830hPa/rh0`: 0x3fa30ba1c3b43c38 -> 0x1c1e84443716e972
///
/// Re-pinned by 0.54.0's subsonic Miller velocity factor, which holds `(V / 2800 ft/s)^(1/3)` at
/// its 1120 ft/s value below that speed (Miller 2005; Courtney & Miller 2012). The in-flight Sg of
/// the Magnus yaw of repose reads the local speed, and only the sea-level Magnus case slows below
/// 1120 ft/s (it lands at 323 m/s), so only its subsonic tail moved. With the floor removed every
/// old pin held bit for bit. 11 of 216 values moved. Captured on macOS (aarch64); not yet checked
/// on Linux glibc. The largest float shift of the moved case, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh0` points[1966].y: -12.14172418814951 -> -12.141724375822431 (-1.88e-07)
///
/// Digest, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh0` points: 0x6580564d417ec246 -> 0xc5a72aedc9836b01
/// - `magnus/rk4/icao-sea-level/rh0` sampled_points: 0xc0add3acd03d9a3a -> 0x25f9d16c2c642613
#[rustfmt::skip]
const TS_EFFECTS_DRY: Pinned = &[
    (
        "spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh0",
        &[
            0x408f400000000000, 0x3fc29531b5e470b5, 0x3fff71017546c058, 0x407433286f19e656,
            0x40828226112cc9d9, 0x407544b4bbbd89be, 0x0000000000000001, 0x40882a07457fd5cb,
            0x0000000000000001, 0x408d3ef5354bf4fd, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007af,
            0x3f50624dd2f1a9fc, 0x3fea53dbc7e0c6af, 0x3f5c8f65ba398730, 0xbeadbec70ca2caec,
            0x4089b3d0ff225ca8, 0x0000000000000001, 0x3fd30dc64134cb73, 0x3fdf6c8b4395810d,
            0x4075dc6a798c468c, 0xbfd55571038baca7, 0xbfcda719a63838f4, 0x40834a1a4f1ce361,
            0x0000000000000001, 0x3fd59320d8633e72, 0x3fef74bc6a7ef9e2, 0x40834e66a9984859,
            0xc00574635d4ae642, 0xbfea0d9e49c0ed46, 0x407e08fd5ef8a3ef, 0x0000000000000001,
            0x3fd8bf38fa6d0321, 0x3ff79999999998b1, 0x4089e85de91e44db, 0xc01a9dc0c411ece0,
            0xbffa0eca7d9a95f5, 0x4077fc3add353730, 0x0000000000000001, 0x3fdbac6e2874f501,
            0x3fff71017546c058, 0x408f400000000000, 0xc0280862f7741a27, 0xc004ba5e1b8a1bd8,
            0x407433286f19e656, 0x0000000000000001, 0x3fcc72b52d5b5dc4, 0x76a6c79e368f7476,
            0x0000000000000015, 0x75447eb9342d82f5,
        ],
    ),
    (
        "magnus/rk4/icao-sea-level/rh0",
        &[
            0x408f400000000000, 0x3fc087c6d2d85ec0, 0x3fff7106fcb347ee, 0x4074332784770de8,
            0x40828224633295a6, 0x407544b4bbbd89be, 0x0000000000000001, 0x40882a05d824fe95,
            0x0000000000000001, 0x408d3ef25b2b1d3b, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007af,
            0x3f50624dd2f1a9fc, 0x3fea53dc397a4132, 0x3f5ae11060bfa4eb, 0xbeb552e2797af961,
            0x4089b3d0ffc60eb1, 0x0000000000000001, 0x3fd30dc640fb6869, 0x3fdf6c8b4395810d,
            0x4075dc6a868f3ffc, 0xbfd82087ee0ff7bc, 0xbfd0e53d7661d392, 0x40834a1a8846650c,
            0x0000000000000001, 0x3fd59320bab87ce5, 0x3fef74bc6a7ef9e2, 0x40834e66145cfa58,
            0xc00612679c5c67a2, 0xbfedbd00ab4b29b6, 0x407e08fcd8df78d3, 0x0000000000000001,
            0x3fd8bf39393b49ec, 0x3ff79999999998b1, 0x4089e85c0fd60789, 0xc01b07e720642873,
            0xbffdee06b3289938, 0x4077fc3984ba7874, 0x0000000000000001, 0x3fdbac6eafd4287a,
            0x3fff7106fcb347ee, 0x408f400000000000, 0xc028489018ee681e, 0xc00800350c474793,
            0x4074332784770de8, 0x0000000000000001, 0x3fcc72a56b9e391b, 0xc5a72aedc9836b01,
            0x0000000000000015, 0x25f9d16c2c642613,
        ],
    ),
    (
        "spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh0",
        &[
            0x408f400000000000, 0x3fc32443077d3507, 0x3ffbfac99de296f9, 0x4078d3669b26e973,
            0x408bf4cd2cf3804b, 0x4075a2608de6e31f, 0x0000000000000001, 0x408da7a1a1f7200f,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d6,
            0x3f50624dd2f1a9fc, 0x3fea544a868a90d3, 0x3f5ccbf777b4f43c, 0xbea2d255a666d58c,
            0x4089b4a95bb55c84, 0x0000000000000001, 0x3fd334908e3c7be5, 0x3fdbf7ced9168731,
            0x40743e14f3ad0bea, 0xbfc71f3206025f83, 0xbfc24fd2f3581d80, 0x4084de499522ad29,
            0x0000000000000001, 0x3fd4ffe0fe2f4530, 0x3fec000000000006, 0x408271853e921129,
            0xc00052686b667eeb, 0xbfe0b2a6218a4255, 0x40814d174c0fd776, 0x0000000000000001,
            0x3fd70866499b1abf, 0x3ff4fdf3b645a133, 0x4089615b72f29712, 0xc0153dfae95d2213,
            0xbff12057ebc30b17, 0x407d1fcea8200f72, 0x0000000000000001, 0x3fd9719b801109ee,
            0x3ffbfac99de296f9, 0x408f400000000000, 0xc0239c1c5d18b360, 0xbffbebf9798c5218,
            0x4078d3669b26e973, 0x0000000000000001, 0x3fdb7f5aa555c337, 0x38e64e5b41719282,
            0x0000000000000015, 0x9a90e260ba0094de,
        ],
    ),
    (
        "magnus/rk4/1500m-25C-830hPa/rh0",
        &[
            0x408f400000000000, 0x3fc0bf443af52ce1, 0x3ffbfacd60024fee, 0x4078d3630cd21d57,
            0x408bf4c52ab5b5ca, 0x4075a2608de6e31f, 0x0000000000000001, 0x408da79f3904d79d,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d6,
            0x3f50624dd2f1a9fc, 0x3fea544b088f55f6, 0x3f5ae1819f27837f, 0xbeb103e8ddd6c556,
            0x4089b4a95c7007b3, 0x0000000000000001, 0x3fd334908dfc14b3, 0x3fdbf7ced9168731,
            0x40743e151f489beb, 0xbfcd042e50080078, 0xbfc640ce3fbb8973, 0x4084de4a06631a11,
            0x0000000000000001, 0x3fd4ffe0d05636b8, 0x3fec000000000006, 0x40827184eb0df54c,
            0xc000fe5dadeb4088, 0xbfe4355bf53a3484, 0x40814d176ac8a4dc, 0x0000000000000001,
            0x3fd7086632adcc57, 0x3ff4fdf3b645a133, 0x4089615a1bbc37cc, 0xc015b461d005d3ed,
            0xbff4cf6540175eb6, 0x407d1fcdea9e2362, 0x0000000000000001, 0x3fd9719bdbf6eccf,
            0x3ffbfacd60024fee, 0x408f400000000000, 0xc023e516f7c0a32e, 0xc00113c1d2e556d8,
            0x4078d3630cd21d57, 0x0000000000000001, 0x3fdb7f5c31ad8449, 0x21995b118c1442cd,
            0x0000000000000015, 0x1c1e84443716e972,
        ],
    ),
];

/// As `TS_EFFECTS_DRY`, at RH 50 and 100.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 260 of 432 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh50` points[1963].drag_coefficient: 0.22457961110519453 -> 0.22457579017393242 (-1.70e-05)
/// - `magnus/rk4/icao-sea-level/rh50` points[1963].drag_coefficient: 0.22457761861610434 -> 0.22457378373250123 (-1.71e-05)
/// - `spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh100` points[1960].drag_coefficient: 0.2270644023671422 -> 0.2270565787292812 (-3.45e-05)
/// - `magnus/rk4/icao-sea-level/rh100` points[1960].drag_coefficient: 0.2270622832017817 -> 0.22705443303405887 (-3.46e-05)
/// - `spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh50` impact_energy: 903.6885164129332 -> 903.6932692212704 (+5.26e-06)
/// - `magnus/rk4/1500m-25C-830hPa/rh50` impact_energy: 903.6845756762455 -> 903.6894691302815 (+5.42e-06)
/// - `spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh100` impact_energy: 912.8529856128719 -> 912.862453914296 (+1.04e-05)
/// - `magnus/rk4/1500m-25C-830hPa/rh100` impact_energy: 912.8490154369877 -> 912.8587649036949 (+1.07e-05)
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 260 of 432 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh50` points[1963].drag_coefficient: 0.22457579017393242 -> 0.22457589589736493 (+4.71e-07)
/// - `magnus/rk4/icao-sea-level/rh50` points[1963].drag_coefficient: 0.22457378373250123 -> 0.22457388944820744 (+4.71e-07)
/// - `spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh100` points[1960].drag_coefficient: 0.2270565787292812 -> 0.22705669101824807 (+4.95e-07)
/// - `magnus/rk4/icao-sea-level/rh100` points[1960].drag_coefficient: 0.22705443303405887 -> 0.22705454531516006 (+4.95e-07)
/// - `spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh50` impact_energy: 903.6932692212704 -> 903.6933704616011 (+1.12e-07)
/// - `magnus/rk4/1500m-25C-830hPa/rh50` impact_energy: 903.6894691302815 -> 903.6895703708285 (+1.12e-07)
/// - `spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh100` impact_energy: 912.862453914296 -> 912.8625553631964 (+1.11e-07)
/// - `magnus/rk4/1500m-25C-830hPa/rh100` impact_energy: 912.8587649036949 -> 912.8588663528141 (+1.11e-07)
///
/// Re-pinned by the 0.53.0 sampler fix, which moved the zero-crossing flag to the sample
/// nearest each crossing of the line of sight (`trajectory_sampling`; 0.49.0 to 0.52.0 flagged
/// the first sample past it). Only the `sampled_points` digest moved, through its per-sample
/// flag count, in 4 of the group's cases; every sampled distance, drop, drift and time is
/// unchanged. Digest, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh50`: 0xab44e538aa017ab8 -> 0xc9ad69e8087a4a74
/// - `magnus/rk4/icao-sea-level/rh100`: 0x774a224ff08633c5 -> 0x833490d9bd996ff1
/// - `magnus/rk4/1500m-25C-830hPa/rh50`: 0x14523b9061886c8b -> 0xae60b5a4035634a7
/// - `magnus/rk4/1500m-25C-830hPa/rh100`: 0x4a98230d824aa06c -> 0x70cf96e05973e5d8
///
/// Re-pinned again by 0.53.0's exact unit constants, which move the sampled distances, drops,
/// drifts and times the digest hashes as they move the floats above: each digest the sampler
/// fix re-pinned moved again (with the rounded factors put back, the sampler fix's held).
/// Digest, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh50`: 0xc9ad69e8087a4a74 -> 0xc5b1538c757c2dcb
/// - `magnus/rk4/icao-sea-level/rh100`: 0x833490d9bd996ff1 -> 0xbbf26da33d74c4b6
/// - `magnus/rk4/1500m-25C-830hPa/rh50`: 0xae60b5a4035634a7 -> 0xc0163caf865a4089
/// - `magnus/rk4/1500m-25C-830hPa/rh100`: 0x70cf96e05973e5d8 -> 0xc8ed7d08b91c0357
///
/// Re-pinned by 0.54.0's subsonic Miller velocity factor, as `TS_EFFECTS_DRY` is: only the
/// sea-level Magnus cases slow below 1120 ft/s, so only their subsonic tails moved. With the floor
/// removed every old pin held bit for bit. 21 of 432 values moved. Captured on macOS (aarch64); not
/// yet checked on Linux glibc. The largest float shift of each moved case, pinned before -> pinned
/// now:
/// - `magnus/rk4/icao-sea-level/rh50` points[1963].y: -12.10972541573428 -> -12.109725581322987 (-1.66e-07)
/// - `magnus/rk4/icao-sea-level/rh100` points[1960].y: -12.077873517009763 -> -12.07787366231473 (-1.45e-07)
///
/// Digest, pinned before -> pinned now:
/// - `magnus/rk4/icao-sea-level/rh50` points: 0xf23023b45f53cee2 -> 0x83b8642448689e3d
/// - `magnus/rk4/icao-sea-level/rh50` sampled_points: 0xc5b1538c757c2dcb -> 0xcb94c8238fa70f66
/// - `magnus/rk4/icao-sea-level/rh100` points: 0xd655b343b57eb431 -> 0x6c1971d3eac7dc87
/// - `magnus/rk4/icao-sea-level/rh100` sampled_points: 0xbbf26da33d74c4b6 -> 0x97b5ee310566d5c8
#[rustfmt::skip]
const TS_EFFECTS_HUMID: Pinned = &[
    (
        "spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh50",
        &[
            0x408f400000000000, 0x3fc296032c0cf229, 0x3fff64dd1ebf144a, 0x40743e61d8be446c,
            0x408296bd64e04b21, 0x40754bf73b88949e, 0x0000000000000001, 0x40882eb178bf512e,
            0x0000000000000001, 0x408d487d2efc8420, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ac,
            0x3f50624dd2f1a9fc, 0x3fea53dd2d3b00b9, 0x3f5c8f673e3e79d0, 0xbeada2fcfbec9a10,
            0x4089b3d3b8e3d933, 0x0000000000000001, 0x3fd310d7a9ec93dd, 0x3fdf6c8b4395810d,
            0x4075de59f21d6e45, 0xbfd5551935c49d9d, 0xbfcd93d5ce403306, 0x40834d823811c54c,
            0x0000000000000001, 0x3fd594c71780884a, 0x3fef6c8b4395810d, 0x40834d8a9a4c54dc,
            0xc00568590378c282, 0xbfe9f2e24d785afc, 0x407e15e58f39ea83, 0x0000000000000001,
            0x3fd8bdfb26a0665d, 0x3ff7916872b01fdd, 0x4089e792b05a3003, 0xc01a8cb98e0cdfa8,
            0xbff9f274e2230d35, 0x40780b5be3fbc5fc, 0x0000000000000001, 0x3fdba9b1a6091719,
            0x3fff64dd1ebf144a, 0x408f400000000000, 0xc027f8015c22a2d6, 0xc004a46521ed08bf,
            0x40743e61d8be446c, 0x0000000000000001, 0x3fccbee7282caec0, 0x6bb9c9d60754babd,
            0x0000000000000015, 0xb8a15aed26d2123b,
        ],
    ),
    (
        "magnus/rk4/icao-sea-level/rh50",
        &[
            0x408f400000000000, 0x3fc08878098ca22b, 0x3fff64e29a7a4ca9, 0x40743e60ea75470b,
            0x408296bbaf439b48, 0x40754bf73b88949e, 0x0000000000000001, 0x40882eb00d4b1a21,
            0x0000000000000001, 0x408d487a56f48da6, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007ac,
            0x3f50624dd2f1a9fc, 0x3fea53dd9ed48174, 0x3f5ae111cdf6d11c, 0xbeb544fd711dde75,
            0x4089b3d3b9878bdd, 0x0000000000000001, 0x3fd310d7a9b34165, 0x3fdf6c8b4395810d,
            0x4075de59ff92379a, 0xbfd8206f55b893b1, 0xbfd0db9b8858f15b, 0x40834d827258bb6a,
            0x0000000000000001, 0x3fd594c6f938dec6, 0x3fef6c8b4395810d, 0x40834d8a069cd890,
            0xc00606560fe0341b, 0xbfeda083406c3a20, 0x407e15e50e5e83f2, 0x0000000000000001,
            0x3fd8bdfb62e059aa, 0x3ff7916872b01fdd, 0x4089e790daf086d3, 0xc01af6dc60697ece,
            0xbffdcf3bc386c90f, 0x40780b5a91e1cd26, 0x0000000000000001, 0x3fdba9b22be4577b,
            0x3fff64e29a7a4ca9, 0x408f400000000000, 0xc028382df38ea236, 0xc007e7ec47d55119,
            0x40743e60ea75470b, 0x0000000000000001, 0x3fccbed6536ac8ab, 0x83b8642448689e3d,
            0x0000000000000015, 0xcb94c8238fa70f66,
        ],
    ),
    (
        "spin-drift+aerodynamic-jump/rk4/icao-sea-level/rh100",
        &[
            0x408f400000000000, 0x3fc296d48c29ee8d, 0x3fff58c11ab31726, 0x407449a645e441d4,
            0x4082ab746bc0d6cd, 0x40755334ef1fc968, 0x0000000000000001, 0x408836a2b5d26498,
            0x0000000000000001, 0x408d52092a4b16d3, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007a9,
            0x3f50624dd2f1a9fc, 0x3fea53de926f369e, 0x3f5c8f68c21a258e, 0xbead8735e006ffdc,
            0x4089b3d672598dee, 0x0000000000000001, 0x3fd313e54a01ab81, 0x3fdf5c28f5c28f63,
            0x4075d664ec81d02d, 0xbfd52577e5145f83, 0xbfcd63e9823b2b68, 0x4083539317aaf17a,
            0x0000000000000001, 0x3fd5950924ec5b61, 0x3fef5c28f5c28f63, 0x408348d05e75b0d5,
            0xc0054ef7a09b6434, 0xbfe9cc61fe4a9fef, 0x407e2684b08ef566, 0x0000000000000001,
            0x3fd8baff54d3d421, 0x3ff7851eb851ea9f, 0x4089e3ac72fbda7a, 0xc01a71f2e5318671,
            0xbff9ceb0a934f876, 0x40781d29438ea8eb, 0x0000000000000001, 0x3fdba5dd643c1c6b,
            0x3fff58c11ab31726, 0x408f400000000000, 0xc027e7b2ffd9113b, 0xc0048e7a7aa8dfd6,
            0x407449a645e441d4, 0x0000000000000001, 0x3fcd1031932173ff, 0x98eba36081e29899,
            0x0000000000000015, 0xc9e627206723992d,
        ],
    ),
    (
        "magnus/rk4/icao-sea-level/rh100",
        &[
            0x408f400000000000, 0x3fc089292d159b48, 0x3fff58c68ac7c092, 0x407449a5538eabe2,
            0x4082ab72adbcbb46, 0x40755334ef1fc968, 0x0000000000000001, 0x408836a14b8c6144,
            0x0000000000000001, 0x408d5206545e0d2d, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000007a9,
            0x3f50624dd2f1a9fc, 0x3fea53df0408bd94, 0x3f5ae1133b071f6f, 0xbeb53719e3290fe5,
            0x4089b3d672fd413a, 0x0000000000000001, 0x3fd313e549c862cc, 0x3fdf5c28f5c28f63,
            0x4075d664faabd170, 0xbfd7efc95dc4ef05, 0xbfd0c1ac67c925f1, 0x40835393533aeb28,
            0x0000000000000001, 0x3fd5950906012efc, 0x3fef5c28f5c28f63, 0x408348cfccce6d03,
            0xc005eccdbd372dbe, 0xbfed76813cb46fdd, 0x407e26843578d1aa, 0x0000000000000001,
            0x3fd8baff8e41548c, 0x3ff7851eb851ea9f, 0x4089e3aaa239a51b, 0xc01adc0560dc0275,
            0xbffda7c8e3533f13, 0x40781d27f81b5405, 0x0000000000000001, 0x3fdba5dde8d9608a,
            0x3fff58c68ac7c092, 0x408f400000000000, 0xc02827df0e81b918, 0xc007cfb4287038dd,
            0x407449a5538eabe2, 0x0000000000000001, 0x3fcd101f9352b651, 0x6c1971d3eac7dc87,
            0x0000000000000015, 0x97b5ee310566d5c8,
        ],
    ),
    (
        "spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh50",
        &[
            0x408f400000000000, 0x3fc325d6506449e8, 0x3ffbe89bb85caf42, 0x4078f39e74335ae3,
            0x408c3d8c05d004b7, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408db7b8c95b52f7,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d2,
            0x3f50624dd2f1a9fc, 0x3fea544d12714e0d, 0x3f5ccbfa415d721b, 0xbea29fa3cb2a3714,
            0x4089b4ae54a2f01a, 0x0000000000000001, 0x3fd33b66e1b6d9a2, 0x3fdbe76c8b439587,
            0x4074366640d46423, 0xbfc6ccb9a5e06d44, 0xbfc21d715ef59be5, 0x4084e6e99690ddba,
            0x0000000000000001, 0x3fd502ea00a8152b, 0x3febef9db22d0e5c, 0x40826d9f9a37d09e,
            0xc0003bb830385afe, 0xbfe0884386d23901, 0x408159f580d6f1f2, 0x0000000000000001,
            0x3fd708c632310c81, 0x3ff4f1a9fbe76bf5, 0x40895f81da3a818d, 0xc01526179aa5ce0c,
            0xbff0f7bcc634b96e, 0x407d3d988a1d955e, 0x0000000000000001, 0x3fd96e1594090bb0,
            0x3ffbe89bb85caf42, 0x408f400000000000, 0xc023860c693e45b6, 0xbffbaaa8ed540827,
            0x4078f39e74335ae3, 0x0000000000000001, 0x3fdb79a9bf9b9c9a, 0xd3ef1259e675b82d,
            0x0000000000000015, 0x59db2ae8d042f8aa,
        ],
    ),
    (
        "magnus/rk4/1500m-25C-830hPa/rh50",
        &[
            0x408f400000000000, 0x3fc0c08f81cc542e, 0x3ffbe89f656ed793, 0x4078f39b040a102a,
            0x408c3d843d7877fe, 0x4075b318f42cf8e0, 0x0000000000000001, 0x408db7b66675c2b2,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006d2,
            0x3f50624dd2f1a9fc, 0x3fea544d9476202a, 0x3f5ae1843967b152, 0xbeb0ea8ff03470f8,
            0x4089b4ae555d9c8f, 0x0000000000000001, 0x3fd33b66e1766c6b, 0x3fdbe76c8b439587,
            0x407436666d50ab84, 0xbfccaf788023c98b, 0xbfc60a34002d4fc5, 0x4084e6ea0a0b76a0,
            0x0000000000000001, 0x3fd502e9d1d5d55c, 0x3febef9db22d0e5c, 0x40826d9f497b4ec7,
            0xc000e788e094db8f, 0xbfe40737e040bb90, 0x408159f5a56c147f, 0x0000000000000001,
            0x3fd708c616f54231, 0x3ff4f1a9fbe76bf5, 0x40895f8089f3c6dc, 0xc0159c758c17c3d5,
            0xbff4a2d8cc431e80, 0x407d3d97ddd1c583, 0x0000000000000001, 0x3fd96e15e782bd57,
            0x3ffbe89f656ed793, 0x408f400000000000, 0xc023cf0683bb1ff6, 0xc000ef65ddbe6617,
            0x4078f39b040a102a, 0x0000000000000001, 0x3fdb79ab424cc48f, 0xff78e7a9d8a3bfa9,
            0x0000000000000015, 0xc0163caf865a4089,
        ],
    ),
    (
        "spin-drift+aerodynamic-jump/rk4/1500m-25C-830hPa/rh100",
        &[
            0x408f400000000000, 0x3fc32769fb5ba017, 0x3ffbd682a338283a, 0x407913f152c41e59,
            0x408c86e6836d1f58, 0x4075c3b860e9c586, 0x0000000000000001, 0x408dc7e21369693a,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006cd,
            0x3f50624dd2f1a9fc, 0x3fea544f9e9fe785, 0x3f5ccbfd0b549c3d, 0xbea26cec595ab8ae,
            0x4089b4b34e1885fa, 0x0000000000000001, 0x3fd342304792124f, 0x3fdbd70a3d70a3dd,
            0x40742eb149f32a15, 0xbfc67a81dd8e0f4d, 0xbfc1eb4c1ac05dd2, 0x4084ef8857dde3b5,
            0x0000000000000001, 0x3fd505e8cfd20501, 0x3febd70a3d70a3dd, 0x4082653d3137ef79,
            0xc00018ee61e5e553, 0xbfe0554eef068cca, 0x408168a744c1fc85, 0x0000000000000001,
            0x3fd707bbe87691a7, 0x3ff4e147ae147a4d, 0x408959daa106fe7f, 0xc015051648201069,
            0xbff0c983962d8831, 0x407d5e5146087175, 0x0000000000000001, 0x3fd9691723c4daa6,
            0x3ffbd682a338283a, 0x408f400000000000, 0xc023701e6c9e36b5, 0xbffb699f3054590f,
            0x407913f152c41e59, 0x0000000000000001, 0x3fdb73dc9f75409b, 0xab9613665ae15550,
            0x0000000000000015, 0x359dbe215a52d855,
        ],
    ),
    (
        "magnus/rk4/1500m-25C-830hPa/rh100",
        &[
            0x408f400000000000, 0x3fc0c1db148696cb, 0x3ffbd6863b37f9a4, 0x407913ee00a28144,
            0x408c86def55287c5, 0x4075c3b860e9c586, 0x0000000000000001, 0x408dc7dfb696a0dd,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0xd34b230aaf8a1446, 0x00000000000006cd,
            0x3f50624dd2f1a9fc, 0x3fea545020a4c69e, 0x3f5ae186d3f13ae4, 0xbeb0d1343748b09d,
            0x4089b4b34ed333b5, 0x0000000000000001, 0x3fd3423047517ac0, 0x3fdbd70a3d70a3dd,
            0x40742eb1774ce9f7, 0xbfcc5b0176ac3d56, 0xbfc5d3d81f0d54f3, 0x4084ef88cd8cef69,
            0x0000000000000001, 0x3fd505e8a00284ca, 0x3febd70a3d70a3dd, 0x4082653ce3a3538a,
            0xc000c47099d04053, 0xbfe3cea4829a5b02, 0x408168a76f6eabef, 0x0000000000000001,
            0x3fd707bbc8d68f3b, 0x3ff4e147ae147a4d, 0x408959d95862c6ef, 0xc0157b59791cf440,
            0xbff46f60de351614, 0x407d5e50ab7a3c2b, 0x0000000000000001, 0x3fd969176eaa25c3,
            0x3ffbd6863b37f9a4, 0x408f400000000000, 0xc023b9180780d4d2, 0xc000cb338950aa33,
            0x407913ee00a28144, 0x0000000000000001, 0x3fdb73de159b30a9, 0x6079b459f1f6d4cc,
            0x0000000000000015, 0xc8ed7d08b91c0357,
        ],
    ),
];

/// `calculate_zero_angle_with_station_presence` to 300 m (every zero trial flies
/// `calculate_acceleration`), Euler, RK4 and RK45 at both stations, RH 0. The bisection stops at
/// 1e-7 rad, so a zero pin moves only when a trial height changes sign; the flight groups are the
/// sensitive ones.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const ZERO_DRY: Pinned = &[
    (
        "zero-300m/euler/icao-sea-level/rh0",
        &[
            0x3f666cccccccccce,
        ],
    ),
    (
        "zero-300m/euler/1500m-25C-830hPa/rh0",
        &[
            0x3f65b1999999999a,
        ],
    ),
    (
        "zero-300m/rk4/icao-sea-level/rh0",
        &[
            0x3f665b3333333334,
        ],
    ),
    (
        "zero-300m/rk4/1500m-25C-830hPa/rh0",
        &[
            0x3f65a0cccccccccd,
        ],
    ),
    (
        "zero-300m/rk45/icao-sea-level/rh0",
        &[
            0x3f665b3333333334,
        ],
    ),
    (
        "zero-300m/rk45/1500m-25C-830hPa/rh0",
        &[
            0x3f65a1999999999a,
        ],
    ),
];

/// As `ZERO_DRY`, at RH 50 and 100.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
#[rustfmt::skip]
const ZERO_HUMID: Pinned = &[
    (
        "zero-300m/euler/icao-sea-level/rh50",
        &[
            0x3f666b3333333334,
        ],
    ),
    (
        "zero-300m/euler/icao-sea-level/rh100",
        &[
            0x3f66680000000000,
        ],
    ),
    (
        "zero-300m/euler/1500m-25C-830hPa/rh50",
        &[
            0x3f65acccccccccce,
        ],
    ),
    (
        "zero-300m/euler/1500m-25C-830hPa/rh100",
        &[
            0x3f65a9999999999a,
        ],
    ),
    (
        "zero-300m/rk4/icao-sea-level/rh50",
        &[
            0x3f6658cccccccccd,
        ],
    ),
    (
        "zero-300m/rk4/icao-sea-level/rh100",
        &[
            0x3f66566666666667,
        ],
    ),
    (
        "zero-300m/rk4/1500m-25C-830hPa/rh50",
        &[
            0x3f659ccccccccccd,
        ],
    ),
    (
        "zero-300m/rk4/1500m-25C-830hPa/rh100",
        &[
            0x3f65980000000000,
        ],
    ),
    (
        "zero-300m/rk45/icao-sea-level/rh50",
        &[
            0x3f6658cccccccccd,
        ],
    ),
    (
        "zero-300m/rk45/icao-sea-level/rh100",
        &[
            0x3f66566666666667,
        ],
    ),
    (
        "zero-300m/rk45/1500m-25C-830hPa/rh50",
        &[
            0x3f659ccccccccccd,
        ],
    ),
    (
        "zero-300m/rk45/1500m-25C-830hPa/rh100",
        &[
            0x3f6598cccccccccd,
        ],
    ),
];

/// Seeded `TrajectorySolver` Monte Carlo at the `BallisticInputs` default humidity (50 %): the
/// CLI's seeded entry at ICAO sea level, and the presence-aware entry the FFI Monte Carlo runs on,
/// at 1500 m.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 14 of 18 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `seeded/icao-sea-level/default-rh` impact_positions[0].z: 0.11563447090134216 -> 0.11563411086056596 (-3.11e-06)
/// - `seeded/1500m-25C-830hPa/default-rh` impact_velocities[0]: 563.6048728741576 -> 563.6045855884292 (-5.10e-07)
///
/// glibc rounds a few of these a last bit apart; its bits are in `LIBM_ALTERNATES`.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 14 of 18 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `seeded/icao-sea-level/default-rh` impact_positions[0].z: 0.11563411086056596 -> 0.11563412697180264 (+1.39e-07)
/// - `seeded/1500m-25C-830hPa/default-rh` impact_velocities[0]: 563.6045855884292 -> 563.6045981935429 (+2.24e-08)
#[rustfmt::skip]
const MONTE_CARLO_DEFAULT_HUMIDITY: Pinned = &[
    (
        "seeded/icao-sea-level/default-rh",
        &[
            0x0000000000000028, 0x408283ebd5501335, 0x407de78bac78c2e8, 0x3fe9a387d2320a8b,
            0x3fbd9a32b9a53930, 0x3fb999999999999a, 0x41c8754832bbbc12, 0x220a29e126634a5b,
            0xd12f92d588e5cde9,
        ],
    ),
    (
        "seeded/1500m-25C-830hPa/default-rh",
        &[
            0x0000000000000028, 0x40811edd41433576, 0x40819cd63793e3e6, 0x3fc6881da30f7762,
            0xbfe465006435ea2a, 0x3fb999999999999a, 0x35d8d6851e4d15b3, 0xeee9724fc609fb42,
            0x6e32b1f0d532483d,
        ],
    ),
];

/// Station density and sound speed: `calculate_atmosphere` over altitude, T/P override and RH, plus
/// `calculate_air_density_cimp` and `moist_speed_of_sound`. Station air is not part of the aloft
/// model, so this holds through the aloft vapour model at every RH.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const STATION_AIR: Pinned = &[
    (
        "calculate_atmosphere/0m/None/None",
        &[
            0x3ff39bbc4502831a, 0x407544b4bbbd89be, 0x3ff38fc7f384bdc2, 0x40754a270eebb447,
            0x3ff38bcd293e575b, 0x40754bf73b88949e, 0x3ff37be889cadc0f, 0x40755334ef1fc968,
        ],
    ),
    (
        "calculate_atmosphere/0m/Some(-10.0)/Some(1013.25)",
        &[
            0x3ff57a5c3875328d, 0x40745327d13f55d3, 0x3ff578294d9eb953, 0x40745407d21d0c74,
            0x3ff5776db99ec930, 0x4074545278ea08e8, 0x3ff5747fb79a126c, 0x4074557cff5a700d,
        ],
    ),
    (
        "calculate_atmosphere/0m/Some(15.0)/Some(1013.25)",
        &[
            0x3ff39bbc4502831a, 0x407544b4bbbd89be, 0x3ff38fc7f384bdc2, 0x40754a270eebb447,
            0x3ff38bcd293e575b, 0x40754bf73b88949e, 0x3ff37be889cadc0f, 0x40755334ef1fc968,
        ],
    ),
    (
        "calculate_atmosphere/0m/Some(35.0)/Some(1013.25)",
        &[
            0x3ff255141827cfe6, 0x4075fe7d7dfedebf, 0x3ff23030bf3f1d97, 0x4076110c17cdd4b6,
            0x3ff223edc141c06e, 0x40761734e3b44084, 0x3ff1f30ccbb9f7f0, 0x40762fb6ae909fdf,
        ],
    ),
    (
        "calculate_atmosphere/0m/Some(25.0)/Some(830.0)",
        &[
            0x3fef0abe88bf329d, 0x4075a2608de6e31f, 0x3feedfcb5c869ad7, 0x4075aeed3440992e,
            0x3feed1817ad31cde, 0x4075b318f42cf8e0, 0x3fee987d4e8b1180, 0x4075c3b860e9c586,
        ],
    ),
    (
        "calculate_atmosphere/0m/Some(35.0)/Some(850.0)",
        &[
            0x3feec19ef85a5434, 0x4075fe7d7dfedebf, 0x3fee77d514c3cab2, 0x4076149623784ade,
            0x3fee5f4de33de950, 0x40761bea233a66c6, 0x3fedfd860ea25751, 0x4076390ae07a80f6,
        ],
    ),
    (
        "calculate_atmosphere/0m/Some(30.0)/None",
        &[
            0x3ff2a2ad8bd46b61, 0x4075d09fa46719c8, 0x3ff28663394efd16, 0x4075de84bfbb5ab1,
            0x3ff27cfad6bd3993, 0x4075e322a44ca630, 0x3ff257757348568f, 0x4075f5874a8c8459,
        ],
    ),
    (
        "calculate_atmosphere/0m/None/Some(900.0)",
        &[
            0x3ff16a7b662c3c1d, 0x407544b4bbbd89be, 0x3ff15e869133bbb5, 0x40754ad5c392d181,
            0x3ff15a8b99f8f012, 0x40754ce00376620b, 0x3ff14aa63fb9b08a, 0x407555053851103a,
        ],
    ),
    (
        "calculate_atmosphere/1500m/None/None",
        &[
            0x3ff0eff2f5ec5434, 0x4074e7d205c76b24, 0x3ff0e9817076b595, 0x4074eb28c958b4cc,
            0x3ff0e75c08c70bc0, 0x4074ec457a661d16, 0x3ff0dec895243a4a, 0x4074f0b7191433f8,
        ],
    ),
    (
        "calculate_atmosphere/1500m/Some(-10.0)/Some(1013.25)",
        &[
            0x3ff57a5c3875328d, 0x40745327d13f55d3, 0x3ff578294d9eb953, 0x40745407d21d0c74,
            0x3ff5776db99ec930, 0x4074545278ea08e8, 0x3ff5747fb79a126c, 0x4074557cff5a700d,
        ],
    ),
    (
        "calculate_atmosphere/1500m/Some(15.0)/Some(1013.25)",
        &[
            0x3ff39bbc4502831a, 0x407544b4bbbd89be, 0x3ff38fc7f384bdc2, 0x40754a270eebb447,
            0x3ff38bcd293e575b, 0x40754bf73b88949e, 0x3ff37be889cadc0f, 0x40755334ef1fc968,
        ],
    ),
    (
        "calculate_atmosphere/1500m/Some(35.0)/Some(1013.25)",
        &[
            0x3ff255141827cfe6, 0x4075fe7d7dfedebf, 0x3ff23030bf3f1d97, 0x4076110c17cdd4b6,
            0x3ff223edc141c06e, 0x40761734e3b44084, 0x3ff1f30ccbb9f7f0, 0x40762fb6ae909fdf,
        ],
    ),
    (
        "calculate_atmosphere/1500m/Some(25.0)/Some(830.0)",
        &[
            0x3fef0abe88bf329d, 0x4075a2608de6e31f, 0x3feedfcb5c869ad7, 0x4075aeed3440992e,
            0x3feed1817ad31cde, 0x4075b318f42cf8e0, 0x3fee987d4e8b1180, 0x4075c3b860e9c586,
        ],
    ),
    (
        "calculate_atmosphere/1500m/Some(35.0)/Some(850.0)",
        &[
            0x3feec19ef85a5434, 0x4075fe7d7dfedebf, 0x3fee77d514c3cab2, 0x4076149623784ade,
            0x3fee5f4de33de950, 0x40761bea233a66c6, 0x3fedfd860ea25751, 0x4076390ae07a80f6,
        ],
    ),
    (
        "calculate_atmosphere/1500m/Some(30.0)/None",
        &[
            0x3fef1a498232812d, 0x4075d09fa46719c8, 0x3feee1b219c0575b, 0x4075e141bd3752da,
            0x3feecee05390637a, 0x4075e6c7a5a34716, 0x3fee83d0f06c2510, 0x4075fcc43438e639,
        ],
    ),
    (
        "calculate_atmosphere/1500m/None/Some(900.0)",
        &[
            0x3ff2070a10e82ba0, 0x4074e7d205c76b24, 0x3ff20098b3165965, 0x4074eaf548a3c6b0,
            0x3ff1fe7358c59f82, 0x4074ec00d5a97108, 0x3ff1f5e01b8a4767, 0x4074f02e067f8272,
        ],
    ),
    (
        "calculate_atmosphere/3000m/None/None",
        &[
            0x3fed1c125d30c882, 0x40748956c61b0f3a, 0x3fed157a3b22af8e, 0x40748b4a84573010,
            0x3fed1347c698902c, 0x40748bf1049f34ca, 0x3fed0a7f3b0dc53f, 0x40748e8a9f87b8c1,
        ],
    ),
    (
        "calculate_atmosphere/3000m/Some(-10.0)/Some(1013.25)",
        &[
            0x3ff57a5c3875328d, 0x40745327d13f55d3, 0x3ff578294d9eb953, 0x40745407d21d0c74,
            0x3ff5776db99ec930, 0x4074545278ea08e8, 0x3ff5747fb79a126c, 0x4074557cff5a700d,
        ],
    ),
    (
        "calculate_atmosphere/3000m/Some(15.0)/Some(1013.25)",
        &[
            0x3ff39bbc4502831a, 0x407544b4bbbd89be, 0x3ff38fc7f384bdc2, 0x40754a270eebb447,
            0x3ff38bcd293e575b, 0x40754bf73b88949e, 0x3ff37be889cadc0f, 0x40755334ef1fc968,
        ],
    ),
    (
        "calculate_atmosphere/3000m/Some(35.0)/Some(1013.25)",
        &[
            0x3ff255141827cfe6, 0x4075fe7d7dfedebf, 0x3ff23030bf3f1d97, 0x4076110c17cdd4b6,
            0x3ff223edc141c06e, 0x40761734e3b44084, 0x3ff1f30ccbb9f7f0, 0x40762fb6ae909fdf,
        ],
    ),
    (
        "calculate_atmosphere/3000m/Some(25.0)/Some(830.0)",
        &[
            0x3fef0abe88bf329d, 0x4075a2608de6e31f, 0x3feedfcb5c869ad7, 0x4075aeed3440992e,
            0x3feed1817ad31cde, 0x4075b318f42cf8e0, 0x3fee987d4e8b1180, 0x4075c3b860e9c586,
        ],
    ),
    (
        "calculate_atmosphere/3000m/Some(35.0)/Some(850.0)",
        &[
            0x3feec19ef85a5434, 0x4075fe7d7dfedebf, 0x3fee77d514c3cab2, 0x4076149623784ade,
            0x3fee5f4de33de950, 0x40761bea233a66c6, 0x3fedfd860ea25751, 0x4076390ae07a80f6,
        ],
    ),
    (
        "calculate_atmosphere/3000m/Some(30.0)/None",
        &[
            0x3fe9ca7b897e158e, 0x4075d09fa46719c8, 0x3fe991e1bfcb16cb, 0x4075e4a927cf34c5,
            0x3fe97f0f19278dfc, 0x4075eb4f132fa734, 0x3fe933fb905ffd9f, 0x407605bf88cac107,
        ],
    ),
    (
        "calculate_atmosphere/3000m/None/Some(900.0)",
        &[
            0x3ff2aef16e3a2dcb, 0x40748956c61b0f3a, 0x3ff2aba5b2756a38, 0x40748adc68b32d38,
            0x3ff2aa8c94c30344, 0x40748b5e3d1fea94, 0x3ff2a628c22235fb, 0x40748d6550abfd61,
        ],
    ),
    (
        "primitives/-10C/1013.25hPa",
        &[
            0x3ff57a5c3875328d, 0x40745327d13f55d3, 0x3ff578294d9eb953, 0x40745407d21d0c74,
            0x3ff5776db99ec930, 0x4074545278ea08e8, 0x3ff5747fb79a126c, 0x4074557cff5a700d,
        ],
    ),
    (
        "primitives/15C/1013.25hPa",
        &[
            0x3ff39bbc4502831a, 0x407544b4bbbd89be, 0x3ff38fc7f384bdc2, 0x40754a270eebb447,
            0x3ff38bcd293e575b, 0x40754bf73b88949e, 0x3ff37be889cadc0f, 0x40755334ef1fc968,
        ],
    ),
    (
        "primitives/35C/850hPa",
        &[
            0x3feec19ef85a5434, 0x4075fe7d7dfedebf, 0x3fee77d514c3cab2, 0x4076149623784ade,
            0x3fee5f4de33de950, 0x40761bea233a66c6, 0x3fedfd860ea25751, 0x4076390ae07a80f6,
        ],
    ),
];

/// `get_local_atmosphere_humid` from 200 m below each station base to 25 km above it, RH 0.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const LOCAL_AIR_DRY: Pinned = &[
    (
        "get_local_atmosphere_humid/0m/15C/1013.25hPa/rh0",
        &[
            0x3ff001be42c894d1, 0x3ff3fcd49940ab38, 0x407550f97c7d0dde, 0x3ff39bbc4502831a,
            0x407544b4bbbd89be, 0x3ff396eb09fbdf67, 0x4075441783de95ea, 0x3ff2af2fb3680ee8,
            0x407525ea95679bf5, 0x3fed1bc8a1e25138, 0x40748956c61b0f3a, 0x3fd3f8f95cba1384,
            0x4072711d212dfca7, 0x3fa4881ddf6be4e0, 0x4072a639fe0c27ee,
        ],
    ),
    (
        "get_local_atmosphere_humid/0m/35C/1013.25hPa/rh0",
        &[
            0x3fedee2b418f5ddf, 0x3ff2a9ec477cbd1f, 0x40760a5ad58891ee, 0x3ff255141827cfe6,
            0x4075fe7d7dfedebf, 0x3ff250ddec1b5b6a, 0x4075fde5764a36fd, 0x3ff18607936558ca,
            0x4075e0b8d42c9e64, 0x3febc38c5057fb06, 0x40754983bdf6a58b, 0x3fd4b40bd3b64cf0,
            0x40734637ee5a76ed, 0x3fa94bb28b2eb94f, 0x4073790fadafc534,
        ],
    ),
    (
        "get_local_atmosphere_humid/1500m/25C/830hPa/rh0",
        &[
            0x3fe957235ff4e566, 0x3fef9f315c288890, 0x4075ae6ed93deaf1, 0x3fef0abe88bf329e,
            0x4075a2608de6e31f, 0x3fef03608df8e1b1, 0x4075a1c6117d757d, 0x3feda0c4a0631172,
            0x407584201ecddd6a, 0x3fe7489f5cbf0513, 0x4074ea609b63c1f3, 0x3fd02d73554d0683,
            0x40734396676250bd, 0x3fa3b8b984c9e59e, 0x407385cb8d148e12,
        ],
    ),
];

/// As `LOCAL_AIR_DRY`, at RH 37.5, 50 and 100. The legacy wrapper shares `air_at`'s composition, so
/// the aloft model reaches it.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 108 of 135 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `get_local_atmosphere_humid/0m/15C/1013.25hPa/rh37.5` +25000m.density: 0.04000548848073421 -> 0.04036000743432573 (+8.86e-03)
/// - `get_local_atmosphere_humid/0m/15C/1013.25hPa/rh50` +25000m.density: 0.0399736963957377 -> 0.04044670891224762 (+1.18e-02)
/// - `get_local_atmosphere_humid/0m/15C/1013.25hPa/rh100` +25000m.density: 0.03984673206914066 -> 0.04079533176434715 (+2.38e-02)
/// - `get_local_atmosphere_humid/0m/35C/1013.25hPa/rh37.5` +25000m.density: 0.049017317155805644 -> 0.050348589699717734 (+2.72e-02)
/// - `get_local_atmosphere_humid/0m/35C/1013.25hPa/rh50` +25000m.density: 0.048888234150328815 -> 0.05066655557263168 (+3.64e-02)
/// - `get_local_atmosphere_humid/0m/35C/1013.25hPa/rh100` +25000m.density: 0.048373670783280254 -> 0.051956884918299584 (+7.41e-02)
/// - `get_local_atmosphere_humid/1500m/25C/830hPa/rh37.5` +25000m.density: 0.038310529792086746 -> 0.03903155870695048 (+1.88e-02)
/// - `get_local_atmosphere_humid/1500m/25C/830hPa/rh50` +25000m.density: 0.038241271431307705 -> 0.03920390299817347 (+2.52e-02)
/// - `get_local_atmosphere_humid/1500m/25C/830hPa/rh100` +25000m.density: 0.037964907373655 -> 0.03990031371536156 (+5.10e-02)
#[rustfmt::skip]
const LOCAL_AIR_HUMID: Pinned = &[
    (
        "get_local_atmosphere_humid/0m/15C/1013.25hPa/rh37.5",
        &[
            0x3fefeff8156b0190, 0x3ff3f05b03835ee2, 0x4075566ef3fa83bd, 0x3ff38fc7f384bdc2,
            0x40754a270eebb447, 0x3ff38afd4bc61414, 0x40754989aec9bf48, 0x3ff2a47a13589311,
            0x40752b55060f3fc5, 0x3fed1098bcca2451, 0x40748e991dc52527, 0x3fd4010a19e63065,
            0x407275d626af357f, 0x3fa4aa111ffe557a, 0x4072ab009d8c5c79,
        ],
    ),
    (
        "get_local_atmosphere_humid/0m/15C/1013.25hPa/rh50",
        &[
            0x3fefe978c0b95f99, 0x3ff3ec33e800b968, 0x407558402c591d60, 0x3ff38bcd293e575b,
            0x40754bf73b88949e, 0x3ff38704b1486637, 0x40754b59cdff6554, 0x3ff2a0e9466d6194,
            0x40752d2292b33d9c, 0x3fed0cde9bece491, 0x40749059512b6a46, 0x3fd403bac25e8ff7,
            0x40727768a32d0621, 0x3fa4b56e5804932a, 0x4072ac97a1347924,
        ],
    ),
    (
        "get_local_atmosphere_humid/0m/15C/1013.25hPa/rh100",
        &[
            0x3fefcf861a6fc551, 0x3ff3db9e895f7ac8, 0x40755f820d3cdb32, 0x3ff37be889cadc0e,
            0x40755334ef1fc968, 0x3ff37728ca71559a, 0x407552974c0fd5aa, 0x3ff292ab688962f0,
            0x40753455cabd120d, 0x3fecfdf8901cfd84, 0x407497573a4bf840, 0x3fd40e7f69cb7981,
            0x40727daffc321698, 0x3fa4e3202f83c233, 0x4072b2f10f67ac52,
        ],
    ),
    (
        "get_local_atmosphere_humid/0m/35C/1013.25hPa/rh37.5",
        &[
            0x3fedb1f18bd4c298, 0x3ff28389cc89a762, 0x40761cf372081682, 0x3ff23030bf3f1d97,
            0x4076110c17cdd4b6, 0x3ff22c0d7eeac451, 0x407610738fd38a3e, 0x3ff164bb3c9ecdaa,
            0x4075f32e5037b4b7, 0x3feb9eddbe5ea7f5, 0x40755b79a6138291, 0x3fd4ca5d8a812fb4,
            0x4073567b116fa677, 0x3fa9c74a5451ecd9, 0x4073897db6843eec,
        ],
    ),
    (
        "get_local_atmosphere_humid/0m/35C/1013.25hPa/rh50",
        &[
            0x3fed9deca93c544a, 0x3ff276c802419ef7, 0x4076231f9086fa7d, 0x3ff223edc141c06d,
            0x40761734e3b44084, 0x3ff21fd0c418a888, 0x4076169c3126a6d5, 0x3ff159a87a618044,
            0x4075f94ec5fb287d, 0x3feb92a294e29913, 0x4075616fc383638e, 0x3fd4d1ca94385b21,
            0x40735be0e05f685d, 0x3fa9f0f77e5eef52, 0x40738ef1c2762ee3,
        ],
    ),
    (
        "get_local_atmosphere_humid/0m/35C/1013.25hPa/rh100",
        &[
            0x3fed4e1f5710466d, 0x3ff243f0625a6ebc, 0x40763bae93c1a68f, 0x3ff1f30ccbb9f7f0,
            0x40762fb6ae909fdf, 0x3ff1ef08a2b1cb1e, 0x40762f1d529c9cdc, 0x3ff12d7e061864c1,
            0x407611af657e1005, 0x3feb61afd7e8ddf9, 0x40757927e74bc623, 0x3fd4ef6b4bbc52da,
            0x4073715ad8864aa0, 0x3faa9a17c30d6138, 0x4073a4a461740e3a,
        ],
    ),
    (
        "get_local_atmosphere_humid/1500m/25C/830hPa/rh37.5",
        &[
            0x3fe93413b93edc70, 0x3fef7270d36c9751, 0x4075bb027ddc6474, 0x3feedfcb5c869ad7,
            0x4075aeed3440992e, 0x3feed88427f88bb7, 0x4075ae525e3a4c80, 0x3fed7a228607d0b3,
            0x4075909b38d608ec, 0x3fe733dbc9c36f59, 0x4074f682861ff1bc, 0x3fd03a8326719097,
            0x40734ec312a3a1a4, 0x3fa3fbf1c85106fa, 0x4073911ea0099e7f,
        ],
    ),
    (
        "get_local_atmosphere_humid/1500m/25C/830hPa/rh50",
        &[
            0x3fe92869b2a1e351, 0x3fef638dea4a13ee, 0x4075bf3090cb53ad, 0x3feed1817ad31cdd,
            0x4075b318f42cf8e0, 0x3feeca41d436de51, 0x4075b27e005e177b, 0x3fed6d4741d1e1e2,
            0x407594c123b39ea0, 0x3fe72cef8073e42a, 0x4074fa8accd3ce53, 0x3fd03edce92d5ff9,
            0x40735279d6c0cda2, 0x3fa41288b2816364, 0x407394e227cbbf31,
        ],
    ),
    (
        "get_local_atmosphere_humid/1500m/25C/830hPa/rh100",
        &[
            0x3fe8f9de745ca092, 0x3fef282964ed2244, 0x4075cfd940e49d0e, 0x3fee987d4e8b1180,
            0x4075c3b860e9c586, 0x3fee915bb0ad0649, 0x4075c31cf667c74b, 0x3fed39f4e317a3af,
            0x4075a54951fc4f79, 0x3fe7113be06cbd91, 0x40750a9cd923a6e1, 0x3fd0503f48c1597f,
            0x4073614709114f94, 0x3fa46dd05d03e687, 0x4073a3e23906c284,
        ],
    ),
];

/// NWS pressure altitude, the FAA-rule and density-matched density altitudes, the density-altitude
/// entry inverse, and the `atmosphere.density_altitude` service.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[rustfmt::skip]
const DENSITY_ALTITUDE: Pinned = &[
    (
        "nws+faa_rule",
        &[
            0x40c34b31491ee685, 0x40c206b86858f15a, 0x40c7e2b86858f15a, 0x40cc92b86858f15a,
            0x40b526b9369782b4, 0x40aceedaf8d55920, 0x40ba2f6d7c6aac90, 0x40c1c7b6be355648,
            0x40a9538c7d7d8c7f, 0x408faa889a7c0dc0, 0x40af5aa2269f0370, 0x40b90d51134f81b8,
            0x0000000000000000, 0xc0a7700000000000, 0x0000000000000000, 0x40a2c00000000000,
            0xc08ee69fff9eb3cf, 0xc0b0802b51dc7694, 0xc09320ad4771da4f, 0x40925f52b88e25b2,
        ],
    ),
    (
        "density_matched",
        &[
            0x0000000000000000, 0x4038d4354b1ba398, 0x40408d64a6af37c4, 0x40508d18421d1bfb,
            0x4080775c583b7191, 0x408260c130bbfe1c, 0x408303fe7d390079, 0x408591860b8a29b5,
            0x40a2829345b4bba8, 0x40a2ed5fa618853c, 0x40a31100757b4010, 0x40a39fa9dc2ee9dc,
        ],
    ),
    (
        "resolve_atmosphere_for_density_altitude",
        &[
            0xc07f400000000000, 0x403240e558eab901, 0x4090cb342f4c10b1, 0xc08a785954c82b03,
            0x403e000000000000, 0x40917d1a7ead66d4, 0x0000000000000000, 0x402e000000000000,
            0x408faa0000000000, 0xc07bb2a9905605cc, 0x403e000000000000, 0x4090ae9fa2909cb6,
            0x4097700000000000, 0x4014f53fd4ff53fe, 0x408a6bf72e919069, 0x408803b8ddac7574,
            0x403e000000000000, 0x408ce1eafaa5cbd2, 0x40a7700000000000, 0xc012158056015804,
            0x4085e7cb77736cee, 0x409ef06341c1f6e7, 0x403e000000000000, 0x4088e6b33ebef6bd,
        ],
    ),
    (
        "service/icao-sea-level/rh0.5",
        &[
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x40408d64a6af37c4, 0x405b271ab20539e2, 0x3ff38bcd293e575b,
        ],
    ),
    (
        "service/1500m/rh0",
        &[
            0x4099c9a1813a27c0, 0x40b526b9369782b4, 0x40a2d1edf499808b, 0x40bedf6d7c6aac90,
            0x40a2829345b4bba8, 0x40be5d40dfde913b, 0x3fef0abe88bf329d,
        ],
    ),
    (
        "service/1500m/rh0.9",
        &[
            0x4099c9a1813a27c0, 0x40b526b9369782b4, 0x40a2d1edf499808b, 0x40bedf6d7c6aac90,
            0x40a3831c99adb95a, 0x40c0010a5b1bedb2, 0x3feea3e00d26d766,
        ],
    ),
];

/// Muzzle Miller Sg (the published dry T/P correction, kept deliberately; a humid correction was
/// rejected), Litz spin drift, the fast path's aerodynamic-jump offset, and `TrajectorySolver`'s
/// aerodynamic-jump components, which depend on station T/P only and so are pinned at every RH.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 31 of 55 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `miller-sg+litz` compute_stability_coefficient(35, 1013.25): 2.719082082764343 -> 2.7190820537608014 (-1.07e-08)
/// - `fast-path-aerodynamic-jump` aerodynamic_jump_launch_offset_rad standard(1500, 25, 830, 0.79): 0.00014211987670562605 -> 0.00014211987581396078 (-6.27e-09)
/// - `trajectory-solver-jump/icao-sea-level/rh0` vertical_jump_moa: 0.4287041525172157 -> 0.4287041500904883 (-5.66e-09)
/// - `trajectory-solver-jump/icao-sea-level/rh50` vertical_jump_moa: 0.4287041525172157 -> 0.4287041500904883 (-5.66e-09)
/// - `trajectory-solver-jump/icao-sea-level/rh100` vertical_jump_moa: 0.4287041525172157 -> 0.4287041500904883 (-5.66e-09)
/// - `trajectory-solver-jump/1500m-25C-830hPa/rh0` jump_angle_rad: 0.00014211987670562605 -> 0.00014211987581396078 (-6.27e-09)
/// - `trajectory-solver-jump/1500m-25C-830hPa/rh50` jump_angle_rad: 0.00014211987670562605 -> 0.00014211987581396078 (-6.27e-09)
/// - `trajectory-solver-jump/1500m-25C-830hPa/rh100` jump_angle_rad: 0.00014211987670562605 -> 0.00014211987581396078 (-6.27e-09)
#[rustfmt::skip]
const STABILITY_SPIN_JUMP: Pinned = &[
    (
        "miller-sg+litz",
        &[
            0x40045740e3177afb, 0x40045740e3177afb, 0x3fa11cb104d26d3f, 0x3fbe6b7dba142b6e,
            0x3fdb09dabfac0b79, 0x4005c0ae17805862, 0x4005c0ae17805862, 0x3fa1eb41ec1a953c,
            0x3fbfdab355ba1ab9, 0x3fdc503ef2045b92, 0x4009b189f7926aec, 0x4009b189f7926aec,
            0x3fa42bd9afaa94bf, 0x3fc1edd9bf81e188, 0x3fdfdf4f68845eb3, 0x40043714bc3bac92,
        ],
    ),
    (
        "fast-path-aerodynamic-jump",
        &[
            0x3f205867a416d459, 0x3f22a0c06ffdb63d, 0x3f2154be9f7c29d6,
        ],
    ),
    (
        "trajectory-solver-jump/icao-sea-level/rh0",
        &[
            0x3fdb6fe388131471, 0x0000000000000000, 0x3f205867a416d459, 0x0000000000000000,
            0x0000000000000000, 0x3ff0000000000000,
        ],
    ),
    (
        "trajectory-solver-jump/icao-sea-level/rh50",
        &[
            0x3fdb6fe388131471, 0x0000000000000000, 0x3f205867a416d459, 0x0000000000000000,
            0x0000000000000000, 0x3ff0000000000000,
        ],
    ),
    (
        "trajectory-solver-jump/icao-sea-level/rh100",
        &[
            0x3fdb6fe388131471, 0x0000000000000000, 0x3f205867a416d459, 0x0000000000000000,
            0x0000000000000000, 0x3ff0000000000000,
        ],
    ),
    (
        "trajectory-solver-jump/1500m-25C-830hPa/rh0",
        &[
            0x3fdf44c419356379, 0x0000000000000000, 0x3f22a0c06ffdb63d, 0x0000000000000000,
            0x0000000000000000, 0x3ff0000000000000,
        ],
    ),
    (
        "trajectory-solver-jump/1500m-25C-830hPa/rh50",
        &[
            0x3fdf44c419356379, 0x0000000000000000, 0x3f22a0c06ffdb63d, 0x0000000000000000,
            0x0000000000000000, 0x3ff0000000000000,
        ],
    ),
    (
        "trajectory-solver-jump/1500m-25C-830hPa/rh100",
        &[
            0x3fdf44c419356379, 0x0000000000000000, 0x3f22a0c06ffdb63d, 0x0000000000000000,
            0x0000000000000000, 0x3ff0000000000000,
        ],
    ),
];

/// Kernel direct (uniform) mode, density 1.1 kg/m3 and sound speed 335 m/s: `compute_derivatives`,
/// `try_integrate_trajectory` RK4 and RK45, `try_solve_trajectory_rust`, `fast_integrate` and
/// `fast_integrate_with_segments`. 0.50.0 migrates the tuple to the uniform `KernelAtmosphere`; the
/// values do not move.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 197 of 250 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `direct(1.1,335)/compute_derivatives` muzzle.ax: -362.77691598319484 -> -362.7768927654732 (+6.40e-08)
/// - `direct(1.1,335)/try_integrate_trajectory/RK4` trajectory[1337].z: -1.4569350850927358 -> -1.4569348406540428 (+1.68e-07)
/// - `direct(1.1,335)/try_integrate_trajectory/RK45` trajectory[41].z: -1.4569511649943852 -> -1.4569509206851814 (+1.68e-07)
/// - `direct(1.1,335)/try_solve_trajectory_rust/RK45` points[41].z: -1.4569511649943852 -> -1.4569509206851814 (+1.68e-07)
/// - `direct(1.1,335)/fast_integrate` fast[1337].z: -1.4569349685359214 -> -1.456934840654043 (+8.78e-08)
/// - `direct(1.1,335)/fast_integrate_with_segments` fast[43].z: -1.4569541065623397 -> -1.456953862200224 (+1.68e-07)
#[rustfmt::skip]
const KERNEL_DIRECT: Pinned = &[
    (
        "direct(1.1,335)/compute_derivatives",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc076ac6e271bc34d,
            0xc025afb210ccc381, 0xc002a837880b245d, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc076ac6e271bc34d, 0xc025afb210ccc381, 0xc002a837880b245d,
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc076ac6e271bc34d,
            0xc025afb210ccc381, 0xc002a837880b245d,
        ],
    ),
    (
        "direct(1.1,335)/try_integrate_trajectory/RK4",
        &[
            0x000000000000053a, 0x3f50624dd2f1a9fc, 0x3fea54181acca1cd, 0x3f5ae14daffa269a,
            0xbeb2fed8bec61d7e, 0x4089b44295d7f778, 0x3ffa2a09e559c085, 0xbf628c33d84f80a4,
            0x3fc5604189374bcb, 0x406067aeabb9d318, 0x3fc09eae30113225, 0xbf9edc348b619bc9,
            0x4087739e54a955cb, 0xbfb06961dbdf21c9, 0xbfd690e5e351458f, 0x3fd5604189374bcb,
            0x406f65aa61097175, 0xbf8b1b7f9e815e63, 0xbfbd7e66658753df, 0x40857af11ba41223,
            0xbffa08daae1e0b0e, 0xbfe5182fa967975c, 0x3fe56872b020c4a0, 0x407cf52395a195a1,
            0xbff09720d1d2bbde, 0xbfdb24f4f93713eb, 0x40823cd14f3644f9, 0xc011a9d80379dc64,
            0xbff29dd35521c566, 0x3ff00c49ba5e3541, 0x408420dc26f1559f, 0xc007671c1f15b6f8,
            0xbfec34e9c60e6831, 0x407f5ec1a2f4417a, 0xc01b5d0a3e4a0546, 0xbff8f7e273a27732,
            0x3ff56170b286f6f2, 0x4089000000000000, 0xc01647a17a389096, 0xbff74f9ae8503180,
            0x407b3c74ee185a1d, 0xc021faa6318c6f89, 0xbffe1ca75949036f, 0xb1be810f6cf88f0c,
        ],
    ),
    (
        "direct(1.1,335)/try_integrate_trajectory/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037ac2ea7f39bf4, 0x3fa624117067bc89,
            0xbf4ef47633749b52, 0x40894d312cac2f90, 0x3ff5653d7f7a79d7, 0xbfb09c13074d594b,
            0x3fc1cac083126e97, 0x405b8453932d018f, 0x3fc05b57653cb1ca, 0xbf958bc35bf1e881,
            0x4087cf4b8c2b4659, 0x3fcb157dbe4ca658, 0xbfd3005ce2c4e72c, 0x3fd27ef9db22d0e7,
            0x406b7c4bd90f8b73, 0x3faa07051ef1e8ae, 0xbfb659659394c12d, 0x4085fc2ddc250dfd,
            0xbff380b961dcde4d, 0xbfe294fb60470d65, 0x3fe3ced916872b05, 0x407b1cbcdcbce288,
            0xbfea6d58f2c3df1c, 0xbfd787430e8d26ec, 0x4082abdca9fff64f, 0xc0101955231d9a60,
            0xbff1897ef1fc2f7f, 0x3fee0c49ba5e3545, 0x40831c3c2a9b6d40, 0xc00403483fc11733,
            0xbfe914df237c99a7, 0x408021eae72b51b4, 0xc019990796eb308c, 0xbff7dadb900d7707,
            0x3ff56174e9a3cc6a, 0x4089000000000000, 0xc01647ba9b15b013, 0xbff74fabc4c384e4,
            0x407b3c764f00ab23, 0xc021faa71a6e5f84, 0xbffe1ca5a22fd255, 0x40910095d29b6e75,
        ],
    ),
    (
        "direct(1.1,335)/try_solve_trajectory_rust/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037ac2ea7f39bf4, 0x3fa624117067bc89,
            0xbf4ef47633749b52, 0x40894d312cac2f90, 0x3ff5653d7f7a79d7, 0xbfb09c13074d594b,
            0x3fc1cac083126e97, 0x405b8453932d018f, 0x3fc05b57653cb1ca, 0xbf958bc35bf1e881,
            0x4087cf4b8c2b4659, 0x3fcb157dbe4ca658, 0xbfd3005ce2c4e72c, 0x3fd27ef9db22d0e7,
            0x406b7c4bd90f8b73, 0x3faa07051ef1e8ae, 0xbfb659659394c12d, 0x4085fc2ddc250dfd,
            0xbff380b961dcde4d, 0xbfe294fb60470d65, 0x3fe3ced916872b05, 0x407b1cbcdcbce288,
            0xbfea6d58f2c3df1c, 0xbfd787430e8d26ec, 0x4082abdca9fff64f, 0xc0101955231d9a60,
            0xbff1897ef1fc2f7f, 0x3fee0c49ba5e3545, 0x40831c3c2a9b6d40, 0xc00403483fc11733,
            0xbfe914df237c99a7, 0x408021eae72b51b4, 0xc019990796eb308c, 0xbff7dadb900d7707,
            0x3ff56174e9a3cc6a, 0x4089000000000000, 0xc01647ba9b15b013, 0xbff74fabc4c384e4,
            0x407b3c764f00ab23, 0xc021faa71a6e5f84, 0xbffe1ca5a22fd255, 0x40910095d29b6e75,
        ],
    ),
    (
        "direct(1.1,335)/fast_integrate",
        &[
            0x0000000000000001, 0x000000000000053a, 0x3f50624dd2f1a9fc, 0x3fea54181acca1cd,
            0x3f5ae14daffa269b, 0xbeb2fed8bec61d7f, 0x4089b44295d7f778, 0x3ffa2a09e559c085,
            0xbf628c33d84f80a5, 0x3fc5604189374bc7, 0x406067aeabb9d318, 0x3fc09eae30113225,
            0xbf9edc348b619bcb, 0x4087739e54a955cb, 0xbfb06961dbdf21cb, 0xbfd690e5e3514590,
            0x3fd5604189374bc7, 0x406f65aa61097176, 0xbf8b1b7f9e815e66, 0xbfbd7e66658753e0,
            0x40857af11ba41223, 0xbffa08daae1e0b0e, 0xbfe5182fa967975d, 0x3fe56872b020c49c,
            0x407cf52395a195a1, 0xbff09720d1d2bbde, 0xbfdb24f4f93713ec, 0x40823cd14f3644f8,
            0xc011a9d80379dc64, 0xbff29dd35521c566, 0x3ff00c49ba5e353f, 0x408420dc26f1559f,
            0xc007671c1f15b6f9, 0xbfec34e9c60e6833, 0x407f5ec1a2f44178, 0xc01b5d0a3e4a0546,
            0xbff8f7e273a27732, 0x3ff56170b286f796, 0x4089000000000000, 0xc01647a17a389096,
            0xbff74f9ae8503181, 0x407b3c74ee185a1b, 0xc021faa6318c6f89, 0xbffe1ca75949036f,
            0x371380b354a38b08, 0x0000000000000001, 0x3ff56170b286f796, 0x0000000000000001,
            0x3fc47ae147ae147b, 0x0000000000000000,
        ],
    ),
    (
        "direct(1.1,335)/fast_integrate_with_segments",
        &[
            0x0000000000000001, 0x000000000000002c, 0x3f947ae147ae147b, 0x40305e067118dec3,
            0x3f9f84f64a731f56, 0xbf3d8568e8d8a4f0, 0x40896e0d5a958289, 0x3ff6eb74d29839f1,
            0xbfa6ff79a9d82df5, 0x3fbeb851eb851eb7, 0x4057e108411f4252, 0x3fbf396f8696e323,
            0xbf9024bd7c5e98ee, 0x40880ebee54f04b7, 0x3fd9ab7b3dcd33aa, 0xbfd088c913bacf0b,
            0x3fd147ae147ae149, 0x4069ce6e7f0649a2, 0x3fb284713a55659f, 0xbfb39b77cb805d07,
            0x4086343176d0c3d7, 0xbff0b36d149caca2, 0xbfe17e3442aa0c23, 0x3fe3333333333336,
            0x407a66487d0cab2f, 0xbfe8069f266218ef, 0xbfd63623f6edc674, 0x4082d71c2347bf86,
            0xc00efdec41b620e2, 0xbff11de0015a9047, 0x3fee66666666666c, 0x4083498dcc87cefc,
            0xc004944fee1c6cee, 0xbfe99bc56311d90c, 0x40800de6c3494d6d, 0xc019e776bee23638,
            0xbff80caaca3c7e94, 0x3ff56175af0aa464, 0x4089000000000000, 0xc01647bf35225799,
            0xbff74faeda5ee4c6, 0x407b3c768f78e04d, 0xc021faa745086690, 0xbffe1ca551f8c6a2,
            0x5c2420c4bf86c042, 0x0000000000000001, 0x3ff56175af0aa464, 0x0000000000000001,
            0x3fc48b78fd80706d, 0x0000000000000000,
        ],
    ),
];

/// Kernel standard mode at RH 0, station and zones dry, the same families plus the lean Monte
/// Carlo, at both stations.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Compared to a relative 1e-15 until 0.50.0, which made it bits like every other group: a
/// last-ulp movement was thought possible here when 0.50.0 moved the kernels onto `air_at`, but
/// none happened.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 708 of 910 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `standard/icao-sea-level/rh0/no-zones/compute_derivatives` 500m-downrange.ax: -406.80923730761816 -> -406.809211271828 (+6.40e-08)
/// - `standard/icao-sea-level/rh0/no-zones/try_integrate_trajectory/RK4` trajectory[1401].z: -1.713809804229209 -> -1.7138095088831347 (+1.72e-07)
/// - `standard/icao-sea-level/rh0/no-zones/try_integrate_trajectory/RK45` trajectory[42].z: -1.7138208378641016 -> -1.7138205422733972 (+1.72e-07)
/// - `standard/icao-sea-level/rh0/no-zones/try_solve_trajectory_rust/RK45` points[42].z: -1.7138208378641016 -> -1.7138205422733972 (+1.72e-07)
/// - `standard/icao-sea-level/rh0/no-zones/fast_integrate` fast[1401].z: -1.7138096671219694 -> -1.7138095088831344 (+9.23e-08)
/// - `standard/icao-sea-level/rh0/no-zones/fast_integrate_with_segments` fast[43].z: -1.7138138224961872 -> -1.7138135268367973 (+1.73e-07)
/// - `standard/icao-sea-level/rh0/zones-rh0-rh0/compute_derivatives` muzzle.ax: -403.3213924161513 -> -403.3213666035832 (+6.40e-08)
/// - `standard/icao-sea-level/rh0/zones-rh0-rh0/try_integrate_trajectory/RK4` trajectory[1399].z: -1.7063441349658834 -> -1.7063438407248817 (+1.72e-07)
/// - `standard/icao-sea-level/rh0/zones-rh0-rh0/try_integrate_trajectory/RK45` trajectory[42].z: -1.7063037143596607 -> -1.706303420440193 (+1.72e-07)
/// - `standard/icao-sea-level/rh0/zones-rh0-rh0/fast_integrate` fast[1399].z: -1.706343998455924 -> -1.7063438407248819 (+9.24e-08)
/// - `standard/icao-sea-level/rh0/zones-rh0-rh0/fast_integrate_with_segments` fast[43].z: -1.7062762003496306 -> -1.7062759063647692 (+1.72e-07)
/// - `standard/icao-sea-level/rh0/solve_trajectory_for_monte_carlo` energy: 890.9183450590593 -> 890.9184461426789 (+1.13e-07)
/// - `standard/1500m-25C-830hPa/rh0/no-zones/compute_derivatives` 500m-downrange.ax: -324.205343911196 -> -324.2053231620548 (+6.40e-08)
/// - `standard/1500m-25C-830hPa/rh0/no-zones/try_integrate_trajectory/RK4` trajectory[161].vy: 0.001708814430532989 -> 0.0017088183432928273 (+2.29e-06)
/// - `standard/1500m-25C-830hPa/rh0/no-zones/try_integrate_trajectory/RK45` trajectory[41].z: -1.255833533205168 -> -1.255833326810894 (+1.64e-07)
/// - `standard/1500m-25C-830hPa/rh0/no-zones/try_solve_trajectory_rust/RK45` points[41].z: -1.255833533205168 -> -1.255833326810894 (+1.64e-07)
/// - `standard/1500m-25C-830hPa/rh0/no-zones/fast_integrate` fast[161].vy: 0.0017088144305961138 -> 0.001708818343292758 (+2.29e-06)
/// - `standard/1500m-25C-830hPa/rh0/no-zones/fast_integrate_with_segments` fast[43].z: -1.255835842277541 -> -1.255835635842423 (+1.64e-07)
/// - `standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/compute_derivatives` muzzle.ax: -321.2676095313925 -> -321.2675889702663 (+6.40e-08)
/// - `standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/try_integrate_trajectory/RK4` trajectory[160].vy: 0.012053848052133673 -> 0.012053851936734519 (+3.22e-07)
/// - `standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/try_integrate_trajectory/RK45` trajectory[41].z: -1.2500342016319066 -> -1.250033996075224 (+1.64e-07)
/// - `standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/fast_integrate` fast[160].vy: 0.012053848052195145 -> 0.012053851936734456 (+3.22e-07)
/// - `standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/fast_integrate_with_segments` fast[43].z: -1.2500078566282777 -> -1.250007651035261 (+1.64e-07)
/// - `standard/1500m-25C-830hPa/rh0/solve_trajectory_for_monte_carlo` wind_drift: -1.2558174099345292 -> -1.2558173039079958 (+8.44e-08)
#[rustfmt::skip]
const KERNEL_STANDARD_RH0: Pinned = &[
    (
        "standard/icao-sea-level/rh0/no-zones/compute_derivatives",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc0796c4afdcdb095,
            0xc025f00c79465b65, 0xc004eb6534517b5c, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc0796cf28784c0e5, 0xc025f01bca9ec636, 0xc004ebef106d3cb7,
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc078aa3fac91f0d2,
            0xc025de4ebafd9a51, 0xc0044bb983c2b1ae,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/no-zones/try_integrate_trajectory/RK4",
        &[
            0x000000000000057a, 0x3f50624dd2f1a9fc, 0x3fea53dc397a39c0, 0x3f5ae1107de75dee,
            0xbeb552e279c51e12, 0x4089b3cdab975e77, 0x3ffa29928809c79d, 0xbf64d2146d3acd2d,
            0x3fc666666666666b, 0x40610e3ca68680ca, 0x3fc061ffe33f51a9, 0xbfa2dcb03664786d,
            0x408715b4cf6c9658, 0xbfc3379a46fbe4b6, 0xbfda37af835a7638, 0x3fd666666666666b,
            0x407034b26df8b9a7, 0xbfa597855a22a9a7, 0xbfc1e3b410aaec9e, 0x4084d9986921f8ac,
            0xbffc4a3322c1f3ba, 0xbfe83b31fcec6708, 0x3fe66e978d4fdf40, 0x407d871d6a6558c7,
            0xbff2ccc1e9d0e7d8, 0xbfe03fcc8b42687a, 0x4081462d0282b147, 0xc0126deddaa868d0,
            0xbff503958f0fc52d, 0x3ff0d0e560418921, 0x40844f93a78f6f5b, 0xc009c6ab69949ff1,
            0xbff0b8a2b6a30d0d, 0x407d11cae0f98ce7, 0xc01c21218eb2c96f, 0xbffbd4b1113fa8b3,
            0x3ff6687ad9b3d2b6, 0x4089000000000000, 0xc0183c682e2b1864, 0xbffb6bc38503a152,
            0x4078c4873a054100, 0xc022530588cb9754, 0xc000977598acade3,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/no-zones/try_integrate_trajectory/RK45",
        &[
            0x000000000000002b, 0x3f9db22d0e56041a, 0x4037a624fdef1258, 0x3fa61e3dc7be0307,
            0xbf515b058a0f66c0, 0x4089404c92b46f61, 0x3ff5592e5842f021, 0xbfb29d69c29da11e,
            0x3fc1cac083126e97, 0x405b63e7eee9ba4d, 0x3fc0434aa10245e7, 0xbf98112e1771de2a,
            0x4087976ae0f544bf, 0x3fca0b92232ef064, 0xbfd52c8f60298208, 0x3fd27ef9db22d0e7,
            0x406b3c2d388c637a, 0x3fa925ca7aa50421, 0xbfb8d7a244ad0808, 0x40859699fbe6fdd2,
            0xbff38d1d8e146762, 0xbfe48e86aea23f98, 0x3fe3ced916872b05, 0x407aa25620531127,
            0xbfea522d41f8b234, 0xbfd9e871a5828b73, 0x408205b1b7843ac9, 0xc00fe2183ab5c058,
            0xbff326ff7dfe711c, 0x3ff024dd2f1a9fc1, 0x4083b1b8f9c742f3, 0xc007758162ee261c,
            0xbfef22a4c1646cce, 0x407da8a6c4a8ed4e, 0xc01b09149b901705, 0xbffb18fd01bf5a3d,
            0x3ff6687dbe240711, 0x4089000000000000, 0xc0183c7852d2002b, 0xbffb6bcf16c46f85,
            0x4078c4885f159116, 0xc022530661d73a28, 0xc0009774e25ae4ee,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/no-zones/try_solve_trajectory_rust/RK45",
        &[
            0x000000000000002b, 0x3f9db22d0e56041a, 0x4037a624fdef1258, 0x3fa61e3dc7be0307,
            0xbf515b058a0f66c0, 0x4089404c92b46f61, 0x3ff5592e5842f021, 0xbfb29d69c29da11e,
            0x3fc1cac083126e97, 0x405b63e7eee9ba4d, 0x3fc0434aa10245e7, 0xbf98112e1771de2a,
            0x4087976ae0f544bf, 0x3fca0b92232ef064, 0xbfd52c8f60298208, 0x3fd27ef9db22d0e7,
            0x406b3c2d388c637a, 0x3fa925ca7aa50421, 0xbfb8d7a244ad0808, 0x40859699fbe6fdd2,
            0xbff38d1d8e146762, 0xbfe48e86aea23f98, 0x3fe3ced916872b05, 0x407aa25620531127,
            0xbfea522d41f8b234, 0xbfd9e871a5828b73, 0x408205b1b7843ac9, 0xc00fe2183ab5c058,
            0xbff326ff7dfe711c, 0x3ff024dd2f1a9fc1, 0x4083b1b8f9c742f3, 0xc007758162ee261c,
            0xbfef22a4c1646cce, 0x407da8a6c4a8ed4e, 0xc01b09149b901705, 0xbffb18fd01bf5a3d,
            0x3ff6687dbe240711, 0x4089000000000000, 0xc0183c7852d2002b, 0xbffb6bcf16c46f85,
            0x4078c4885f159116, 0xc022530661d73a28, 0xc0009774e25ae4ee,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/no-zones/fast_integrate",
        &[
            0x0000000000000001, 0x000000000000057a, 0x3f50624dd2f1a9fc, 0x3fea53dc397a39c0,
            0x3f5ae1107de75def, 0xbeb552e279c51e13, 0x4089b3cdab975e77, 0x3ffa29928809c79d,
            0xbf64d2146d3acd2d, 0x3fc6666666666667, 0x40610e3ca68680cb, 0x3fc061ffe33f51aa,
            0xbfa2dcb03664786e, 0x408715b4cf6c9658, 0xbfc3379a46fbe4b6, 0xbfda37af835a7638,
            0x3fd6666666666667, 0x407034b26df8b9a7, 0xbfa597855a22a9a6, 0xbfc1e3b410aaec9f,
            0x4084d9986921f8ac, 0xbffc4a3322c1f3ba, 0xbfe83b31fcec6708, 0x3fe66e978d4fdf3c,
            0x407d871d6a6558c8, 0xbff2ccc1e9d0e7d9, 0xbfe03fcc8b42687b, 0x4081462d0282b147,
            0xc0126deddaa868d1, 0xbff503958f0fc52d, 0x3ff0d0e560418937, 0x40844f93a78f6f5c,
            0xc009c6ab69949ff2, 0xbff0b8a2b6a30d0e, 0x407d11cae0f98ce7, 0xc01c21218eb2c970,
            0xbffbd4b1113fa8b4, 0x3ff6687ad9b3d378, 0x4089000000000000, 0xc0183c682e2b1862,
            0xbffb6bc38503a151, 0x4078c4873a054101, 0xc022530588cb9753, 0xc000977598acade2,
            0x0000000000000001, 0x3ff6687ad9b3d378, 0x0000000000000001, 0x3fc47ae147ae147b,
            0x0000000000000000,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/no-zones/fast_integrate_with_segments",
        &[
            0x0000000000000001, 0x000000000000002c, 0x3f947ae147ae147b, 0x40305b2312cdaefc,
            0x3f9f7f482e3ceafe, 0xbf408ead685a3878, 0x408965158d03c1b1, 0x3ff6e2d234833515,
            0xbfa9c99a3ebce976, 0x3fc0a3d70a3d70a3, 0x4059afe093b29d18, 0x3fbff42966c00c6a,
            0xbf951c52b0c1273c, 0x4087b889d1003d31, 0x3fd2c214c69034eb, 0xbfd3e2e15301e47e,
            0x3fd1eb851eb851ed, 0x406a74b38ed5de1f, 0x3fae96ddb73cb9dc, 0xbfb761e24e938a98,
            0x4085b3657720c700, 0xbff23cbd4c0bd75a, 0xbfe3ff3761cd92ce, 0x3fe3851eb851eb88,
            0x407a4f18254a2534, 0xbfe92ee8721ef38c, 0xbfd938e8d9862894, 0x40821b7432f63944,
            0xc00f53685358d756, 0xbff2f0d98f4b9298, 0x3ff0000000000003, 0x40838f7b510d8663,
            0xc006f978944a4096, 0xbfeea6254cbbd4f1, 0x407dc98a0c138d3d, 0xc01acc7c52b9fa87,
            0xbffaf0117ac6ee83, 0x3ff6687be757be9e, 0x4089000000000000, 0xc0183c6e0f178d9b,
            0xbffb6bc7bb934dac, 0x4078c487a4a6ea89, 0xc0225305d8101ed9, 0xc00097755656619c,
            0x0000000000000001, 0x3ff6687be757be9e, 0x0000000000000001, 0x3fc46e8826bac0b2,
            0x0000000000000000,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/zones-rh0-rh0/compute_derivatives",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc0793524514ec6aa,
            0xc025eb019fa12749, 0xc004be038d82a666, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc079b0b55043002f, 0xc025f64dc87e6e60, 0xc00523b0fd4a262f,
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc078e9dfe54f96e8,
            0xc025e41ff073e117, 0xc004801464eb2ea5,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/zones-rh0-rh0/try_integrate_trajectory/RK4",
        &[
            0x0000000000000578, 0x3f50624dd2f1a9fc, 0x3fea53e0bd8a6a80, 0x3f5ae1151b5cf29a,
            0xbeb525ef32d68b14, 0x4089b3d67cda5f4e, 0x3ffa299b88973ff0, 0xbf64a6323511f8a8,
            0x3fc666666666666b, 0x40611022d7607f2b, 0x3fc0648968958923, 0xbfa2b6e1461f64ee,
            0x40871ada774e7443, 0xbfc323d8e4e88da7, 0xbfda0473c4bb13a2, 0x3fd666666666666b,
            0x407038216b31581f, 0xbfa586675c5002c9, 0xbfc1c186bdc70e4a, 0x4084e26fa2a850be,
            0xbffc4aefc14df6cd, 0xbfe80f3217620830, 0x3fe666666666666b, 0x407d88ec71f2e6bb,
            0xbff2baf0914e7ace, 0xbfe01a87b469356a, 0x4081507dabb70d8b, 0xc01265b092e9f0a5,
            0xbff4e9ea5ff38501, 0x3ff0ccccccccccb7, 0x4084528ce58e6161, 0xc009b52ba990075a,
            0xbff0a0da165b373f, 0x407d161bc14ccf6d, 0xc01c109a00cb1ef3, 0xbffbcf52589dcfaa,
            0x3ff660d5c5317e51, 0x4089000000000000, 0xc0182423e6f0e160, 0xbffb4d2f32fa4f76,
            0x4078c0bbd9cd3e1a, 0xc022436e29938ce7, 0xc00099d1e781a604,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/zones-rh0-rh0/try_integrate_trajectory/RK45",
        &[
            0x000000000000002b, 0x3f9db22d0e56041a, 0x4037a699b5ff8ec1, 0x3fa61eae6995a45c,
            0xbf5136b71d41d5f6, 0x4089414602058ba9, 0x3ff55a179e2853d2, 0xbfb2769e6a4e518e,
            0x3fc1cac083126e97, 0x405b665abb9a0618, 0x3fc0451b40eaabf7, 0xbf97e06ff509af1a,
            0x40879ba2d96291ae, 0x3fca1f9c0a72c5c6, 0xbfd5029183d29d54, 0x3fd27ef9db22d0e7,
            0x406b410616f8c792, 0x3fa936b05c051d67, 0xbfb8a762d966141b, 0x40859e4b33018dc4,
            0xbff38c3b564bfeca, 0xbfe4683e0c53a133, 0x3fe3ced916872b05, 0x407aab8030248d18,
            0xbfea54042d71a0d2, 0xbfd9bad579dd6f4b, 0x408210374bbfde70, 0xc00fe4eeb59aebf2,
            0xbff30cd09f9ec76d, 0x3ff024dd2f1a9fc1, 0x4083b8687ed1430a, 0xc007733346120af7,
            0xbfef015ea71006ba, 0x407daaefd72d95ce, 0xc01b00540b54d1ae, 0xbffb16250aaf0f30,
            0x3ff660cb2ca24b00, 0x4089000000000000, 0xc0182414a7e63558, 0xbffb4d04d0bd7f40,
            0x4078c0d3b7740927, 0xc0224368833726ff, 0xc00099c30e9906db,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/zones-rh0-rh0/fast_integrate",
        &[
            0x0000000000000001, 0x0000000000000578, 0x3f50624dd2f1a9fc, 0x3fea53e0bd8a6a80,
            0x3f5ae1151b5cf29b, 0xbeb525ef32d68b14, 0x4089b3d67cda5f4e, 0x3ffa299b88973ff0,
            0xbf64a6323511f8a8, 0x3fc6666666666667, 0x40611022d7607f2b, 0x3fc0648968958923,
            0xbfa2b6e1461f64ee, 0x40871ada774e7443, 0xbfc323d8e4e88daa, 0xbfda0473c4bb13a2,
            0x3fd6666666666667, 0x407038216b31581f, 0xbfa586675c5002d0, 0xbfc1c186bdc70e4a,
            0x4084e26fa2a850be, 0xbffc4aefc14df6cd, 0xbfe80f3217620830, 0x3fe6666666666667,
            0x407d88ec71f2e6bb, 0xbff2baf0914e7acf, 0xbfe01a87b469356a, 0x4081507dabb70d8b,
            0xc01265b092e9f0a6, 0xbff4e9ea5ff38501, 0x3ff0cccccccccccc, 0x4084528ce58e6161,
            0xc009b52ba990075c, 0xbff0a0da165b3740, 0x407d161bc14ccf6d, 0xc01c109a00cb1ef4,
            0xbffbcf52589dcfaa, 0x3ff660d5c5317f14, 0x4089000000000000, 0xc0182423e6f0e161,
            0xbffb4d2f32fa4f77, 0x4078c0bbd9cd3e1a, 0xc022436e29938ce7, 0xc00099d1e781a604,
            0x0000000000000001, 0x3ff660d5c5317f14, 0x0000000000000001, 0x3fc47ae147ae147b,
            0x0000000000000000,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/zones-rh0-rh0/fast_integrate_with_segments",
        &[
            0x0000000000000001, 0x000000000000002c, 0x3f947ae147ae147b, 0x40305b5ae09e80e4,
            0x3f9f7fb5ed1ef79a, 0xbf406bf5fb167c06, 0x408965c2ed06122a, 0x3ff6e37922f212d2,
            0xbfa993ac41867bac, 0x3fc0a3d70a3d70a3, 0x4059b207d4114cf7, 0x3fbff76ed39143f7,
            0xbf94f1748b8290e3, 0x4087bc843f6f6699, 0x3fd2cbfa6854e26a, 0xbfd3bb480381cd20,
            0x3fd1eb851eb851ed, 0x406a79465ef98071, 0x3faea77b1384e49c, 0xbfb7345c366d4478,
            0x4085bae8214723bc, 0xbff23ba8625d550b, 0xbfe3d9d66d441c4a, 0x3fe3851eb851eb88,
            0x407a5811db5f51f3, 0xbfe930a5bd246022, 0xbfd90c3d50ecaa8b, 0x4082264e1de78c7f,
            0xc00f56bd6c437700, 0xbff2d5d8d143a6f9, 0x3ff0000000000003, 0x4083962c2c86ec9a,
            0xc006f758a82bcb34, 0xbfee84d88a21631e, 0x407dcc382e00a28f, 0xc01ac40237597f00,
            0xbffaecbbc5b52e80, 0x3ff660c3f632138e, 0x4089000000000000, 0xc018240fac75e9f5,
            0xbffb4ce7f6fca18e, 0x4078c0e77bfacfda, 0xc02243645f1cb1d7, 0xc00099b6c25db295,
            0x0000000000000001, 0x3ff660c3f632138e, 0x0000000000000001, 0x3fc470907fdcedf2,
            0x0000000000000000,
        ],
    ),
    (
        "standard/icao-sea-level/rh0/solve_trajectory_for_monte_carlo",
        &[
            0x40186f9b615e4b95, 0xbffb6bc38503a151, 0x3ff6687ad9b3d378, 0x4078c64f38bb9b87,
            0x408bd758fa4a8f8c, 0x3ff2a3422acc8b05, 0x0000000000000000, 0x4089000000000000,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/no-zones/compute_derivatives",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc07442c8285cd4e7,
            0xc0257739902edf72, 0xc000abfb027e1fd4, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc074434900f0a230, 0xc025774557ea7756, 0xc000ac65081676d5,
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc073ad7db91ea905,
            0xc02569934e6c7ae2, 0xc0003122b2a896c8,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/no-zones/try_integrate_trajectory/RK4",
        &[
            0x0000000000000508, 0x3f50624dd2f1a9fc, 0x3fea544b088f4e8e, 0x3f5ae181bc259f9b,
            0xbeb103e8de208036, 0x4089b4a6082557da, 0x3ffa2a6f6d04caca, 0xbf609d43d14989b3,
            0x3fc49ba5e353f7d3, 0x405fd3d2b92a95e1, 0x3fc0bf5b66f7d9ba, 0xbf99d85c365888a8,
            0x4087be4d44116980, 0x3f5bff4db98d45c8, 0xbfd3a982ece1883f, 0x3fd49ba5e353f7d3,
            0x406ea1517edd62b6, 0x3f7d6e0258ec828d, 0xbfb8d71501bc9617, 0x4085feb4b529feeb,
            0xbff84d2b634e6f13, 0xbfe28868107536b8, 0x3fe49ba5e353f7d3, 0x407c7f8448cf4c50,
            0xbfeddaa0e735f6fb, 0xbfd707f4374e8d4e, 0x40830e7031cdee94, 0xc0110acf1225d83a,
            0xbff094314a631758, 0x3feee978d4fdf3bd, 0x4083fd2a3c621ea8, 0xc0059f2e439ef392,
            0xbfe82a25fd4cdfcf, 0x4080ac1a612b56ea, 0xc01abdc9f46f9da7, 0xbff682fd0a04b95f,
            0x3ff4937ef11b0f34, 0x4089000000000000, 0xc014c67fca16f6d9, 0xbff417d3e2a0925d,
            0x407d68a7fe47d816, 0xc021b1ac3ffedd62, 0xbffb689cf6428194,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/no-zones/try_integrate_trajectory/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037b156c38f9ab4, 0x3fa6290b5798fac6,
            0xbf4bbf33c4b430b4, 0x408958394e355e0b, 0x3ff56f8ed770efae, 0xbfadc9ae4e435e7e,
            0x3fc1cac083126e97, 0x405ba04b776766a8, 0x3fc070131d887fcb, 0xbf935efa6cace284,
            0x4087ffcb0c3796d0, 0x3fcbfc3a74d8a60a, 0xbfd11d9ee4569fee, 0x3fd27ef9db22d0e7,
            0x406bb451ea93c17a, 0x3faaca9781d70bf1, 0xbfb42bbed1033a10, 0x4086561cd9da0b45,
            0xbff375eb4e9bab90, 0xbfe0d563b4e93b0a, 0x3fe3ced916872b05, 0x407b8a482bdba0c0,
            0xbfea8690b90943b7, 0xbfd56611a5d54bc1, 0x40834318cd02a98a, 0xc0103d7f69fca28d,
            0xbff0112750f62048, 0x3fed6872b020c4a1, 0x408332a5a044f3a7, 0xc0032bd9c2a53cee,
            0xbfe615f814784ccb, 0x4080fe0dcd372988, 0xc01964bc6bc75d8d, 0xbff5b70e8c41f5b9,
            0x3ff4938324626ff7, 0x4089000000000000, 0xc014c69ab688208c, 0xbff417e4afbe1321,
            0x407d68a937cedf52, 0xc021b1acfc59c94b, 0xbffb689b7028c3b1,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/no-zones/try_solve_trajectory_rust/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037b156c38f9ab4, 0x3fa6290b5798fac6,
            0xbf4bbf33c4b430b4, 0x408958394e355e0b, 0x3ff56f8ed770efae, 0xbfadc9ae4e435e7e,
            0x3fc1cac083126e97, 0x405ba04b776766a8, 0x3fc070131d887fcb, 0xbf935efa6cace284,
            0x4087ffcb0c3796d0, 0x3fcbfc3a74d8a60a, 0xbfd11d9ee4569fee, 0x3fd27ef9db22d0e7,
            0x406bb451ea93c17a, 0x3faaca9781d70bf1, 0xbfb42bbed1033a10, 0x4086561cd9da0b45,
            0xbff375eb4e9bab90, 0xbfe0d563b4e93b0a, 0x3fe3ced916872b05, 0x407b8a482bdba0c0,
            0xbfea8690b90943b7, 0xbfd56611a5d54bc1, 0x40834318cd02a98a, 0xc0103d7f69fca28d,
            0xbff0112750f62048, 0x3fed6872b020c4a1, 0x408332a5a044f3a7, 0xc0032bd9c2a53cee,
            0xbfe615f814784ccb, 0x4080fe0dcd372988, 0xc01964bc6bc75d8d, 0xbff5b70e8c41f5b9,
            0x3ff4938324626ff7, 0x4089000000000000, 0xc014c69ab688208c, 0xbff417e4afbe1321,
            0x407d68a937cedf52, 0xc021b1acfc59c94b, 0xbffb689b7028c3b1,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/no-zones/fast_integrate",
        &[
            0x0000000000000001, 0x0000000000000508, 0x3f50624dd2f1a9fc, 0x3fea544b088f4e8f,
            0x3f5ae181bc259f9b, 0xbeb103e8de208037, 0x4089b4a6082557da, 0x3ffa2a6f6d04caca,
            0xbf609d43d14989b3, 0x3fc49ba5e353f7cf, 0x405fd3d2b92a95e1, 0x3fc0bf5b66f7d9ba,
            0xbf99d85c365888a8, 0x4087be4d44116980, 0x3f5bff4db98d4488, 0xbfd3a982ece1883f,
            0x3fd49ba5e353f7cf, 0x406ea1517edd62b6, 0x3f7d6e0258ec824a, 0xbfb8d71501bc9617,
            0x4085feb4b529feeb, 0xbff84d2b634e6f14, 0xbfe28868107536b8, 0x3fe49ba5e353f7cf,
            0x407c7f8448cf4c50, 0xbfeddaa0e735f6fd, 0xbfd707f4374e8d4e, 0x40830e7031cdee94,
            0xc0110acf1225d83b, 0xbff094314a631758, 0x3feee978d4fdf3b6, 0x4083fd2a3c621ea8,
            0xc0059f2e439ef393, 0xbfe82a25fd4cdfd2, 0x4080ac1a612b56ea, 0xc01abdc9f46f9da8,
            0xbff682fd0a04b95f, 0x3ff4937ef11b0fbf, 0x4089000000000000, 0xc014c67fca16f6db,
            0xbff417d3e2a0925f, 0x407d68a7fe47d816, 0xc021b1ac3ffedd63, 0xbffb689cf6428194,
            0x0000000000000001, 0x3ff4937ef11b0fbf, 0x0000000000000001, 0x3fc49ba5e353f7cf,
            0x0000000000000000,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/no-zones/fast_integrate_with_segments",
        &[
            0x0000000000000001, 0x000000000000002c, 0x3f947ae147ae147b, 0x4030607d2af1edb8,
            0x3f9f89ceb150acfa, 0xbf3a74a41be2baf0, 0x408975b688f1589b, 0x3ff6f2d52b70d5d3,
            0xbfa49d6f49239d0d, 0x3fbeb851eb851eb7, 0x4057f6153ae02aab, 0x3fbf5a45e2acb18b,
            0xbf8d0356cf2c736e, 0x4088393cba4960dd, 0x3fda1aa39c76c86d, 0xbfcdc3a998ac58d2,
            0x3fd147ae147ae149, 0x4069ffcc56fbb7ae, 0x3fb2e23a183a0bcc, 0xbfb1b014a0f7df0b,
            0x4086896c9d1d5f3d, 0xbff0a40274521c4b, 0xbfdfac0809329633, 0x3fe3333333333336,
            0x407ace216524526a, 0xbfe81a91e8b079d8, 0xbfd4314ce9c86819, 0x40836bb25097f435,
            0xc00f404a304e062b, 0xbfef583ee812fbfd, 0x3fedc28f5c28f5c8, 0x408362641033d9d6,
            0xc003bbc2ddc13539, 0xbfe690cca16e393f, 0x4080eaacbd5b2f2f, 0xc019b5fde012a8db,
            0xbff5e747f613e301, 0x3ff49383bf574c06, 0x4089000000000000, 0xc014c69e98c9b7a7,
            0xbff417e71b91835e, 0x407d68a96571443a, 0xc021b1ad17d98239, 0xbffb689b37612b1a,
            0x0000000000000001, 0x3ff49383bf574c06, 0x0000000000000001, 0x3fc4a307b4954c6d,
            0x0000000000000000,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/compute_derivatives",
        &[
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc07414480b5f4106,
            0xc02572f92fe8e08e, 0xc00085b7a00829ce, 0x4085e00000000000, 0x4000000000000000,
            0x3fe0000000000000, 0xc0747a4a5a9ebcb2, 0xc0257c4cc7fa625a, 0xc000d9a7f8a5b9fd,
            0x4085e00000000000, 0x4000000000000000, 0x3fe0000000000000, 0xc073e158ce14556d,
            0xc0256e5107327c05, 0xc0005bce319ea0fe,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/try_integrate_trajectory/RK4",
        &[
            0x0000000000000506, 0x3f50624dd2f1a9fc, 0x3fea544edb8e7915, 0x3f5ae185a4a66a40,
            0xbeb0ddd815626d2a, 0x4089b4ad7fc3a957, 0x3ffa2a770cafd579, 0xbf607819d6a6f03b,
            0x3fc47ae147ae147f, 0x405fa5f1244596fa, 0x3fc0c110fcef5a3d, 0xbf99512c35ac980a,
            0x4087c56596d58dbc, 0x3f88afb09edf705b, 0xbfd362e38536871a, 0x3fd48b4395810629,
            0x406e8fef38923ddd, 0x3f820df79e41da26, 0xbfb87df97f2a6471, 0x408608bdb1df64df,
            0xbff827c02b4c1e6d, 0xbfe25676694d1b44, 0x3fe49374bc6a7efe, 0x407c7e5998f2e01a,
            0xbfedb93ef29df526, 0xbfd6cc398acfcfa9, 0x408318da0ab9c6e9, 0xc01102d8cc013d23,
            0xbff07a476e6130ff, 0x3feed916872b0213, 0x4083fa67e699ea71, 0xc0058212d309b961,
            0xbfe7f6582636c615, 0x4080b0f1cfc4e9af, 0xc01aa82ff52b2509, 0xbff676f0c2839099,
            0x3ff48d968a07278d, 0x4089000000000000, 0xc014b505ac1a5336, 0xbff400324650f3b2,
            0x407d663a9c2676a5, 0xc021a557af6bbe61, 0xbffb6ba21b3628cc,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/try_integrate_trajectory/RK45",
        &[
            0x000000000000002a, 0x3f9db22d0e56041a, 0x4037b1b9ca6c0ca2, 0x3fa6296ae8b19668,
            0xbf4b81989b11ac91, 0x4089590d0978525d, 0x3ff57054e420ba46, 0xbfad87d1f6534664,
            0x3fc1cac083126e97, 0x405ba2659d46fea2, 0x3fc071a2094c2a98, 0xbf93352123b8eafa,
            0x40880372239f8168, 0x3fcc0d9dde91bc0c, 0xbfd0f94322740dca, 0x3fd27ef9db22d0e7,
            0x406bb88d55462759, 0x3faad959cc56c52a, 0xbfb4019ea6b17160, 0x40865cf0efaf1c70,
            0xbff375185c9de602, 0xbfe0b3679ea0baad, 0x3fe3ced916872b05, 0x407b927744a475fa,
            0xbfea87fbcad3264e, 0xbfd53d5682c5b88a, 0x40834c1ef2dd566a, 0xc0103e3cb38092ec,
            0xbfeff56533ef811f, 0x3fed6872b020c4a1, 0x4083385d187590f5, 0xc0032ab49e76708f,
            0xbfe5f9848105390e, 0x4081004d2df8ad6a, 0xc0195ecf833fb156, 0xbff5b176bde6ae17,
            0x3ff48d92e1e30b38, 0x4089000000000000, 0xc014b51775f86968, 0xbff40023a5c0801f,
            0x407d6653800bcf6c, 0xc021a55446132e49, 0xbffb6b83231a0730,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/fast_integrate",
        &[
            0x0000000000000001, 0x0000000000000506, 0x3f50624dd2f1a9fc, 0x3fea544edb8e7915,
            0x3f5ae185a4a66a40, 0xbeb0ddd815626d2b, 0x4089b4ad7fc3a957, 0x3ffa2a770cafd579,
            0xbf607819d6a6f03b, 0x3fc47ae147ae147b, 0x405fa5f1244596fa, 0x3fc0c110fcef5a3d,
            0xbf99512c35ac980b, 0x4087c56596d58dbc, 0x3f88afb09edf7037, 0xbfd362e38536871a,
            0x3fd48b4395810625, 0x406e8fef38923ddd, 0x3f820df79e41da21, 0xbfb87df97f2a6471,
            0x408608bdb1df64df, 0xbff827c02b4c1e6e, 0xbfe25676694d1b44, 0x3fe49374bc6a7efa,
            0x407c7e5998f2e01c, 0xbfedb93ef29df527, 0xbfd6cc398acfcfa9, 0x408318da0ab9c6e9,
            0xc01102d8cc013d24, 0xbff07a476e6130ff, 0x3feed916872b020c, 0x4083fa67e699ea72,
            0xc0058212d309b962, 0xbfe7f6582636c616, 0x4080b0f1cfc4e9af, 0xc01aa82ff52b250a,
            0xbff676f0c2839099, 0x3ff48d968a072816, 0x4089000000000000, 0xc014b505ac1a5336,
            0xbff400324650f3b1, 0x407d663a9c2676a6, 0xc021a557af6bbe60, 0xbffb6ba21b3628cb,
            0x0000000000000001, 0x3ff48d968a072816, 0x0000000000000001, 0x3fc49ba5e353f7cf,
            0x0000000000000000,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/zones-rh0-rh0/fast_integrate_with_segments",
        &[
            0x0000000000000001, 0x000000000000002c, 0x3f947ae147ae147b, 0x403060ac7f773e96,
            0x3f9f8a2bc6a69166, 0xbf3a39c05bf068bb, 0x40897649a56c95e2, 0x3ff6f362d32a5a8c,
            0xbfa46facb3ab61fe, 0x3fbeb851eb851eb7, 0x4057f7aa0ac3e877, 0x3fbf5cbd54a6e612,
            0xbf8cc4610f207782, 0x40883c6f848f822e, 0x3fda230217a860c3, 0xbfcd83fd5f536e5d,
            0x3fd147ae147ae149, 0x406a03866d0a2467, 0x3fb2e94d393cd5be, 0xbfb18afbcd00ca70,
            0x40868fe384e2c108, 0xbff0a2d624039313, 0xbfdf6baf5c50f14c, 0x3fe3333333333336,
            0x407ad5f718b090fb, 0xbfe81bdb806cc062, 0xbfd40a4eb0cc6529, 0x4083754b0791ae24,
            0xc00f42975e4a823d, 0xbfef287c065463b0, 0x3fedc28f5c28f5c8, 0x408368253177a70d,
            0xc003ba80b500f0c4, 0xbfe67428f9acfe01, 0x4080ecc1352969bb, 0xc019afd3f7f13207,
            0xbff5e21aef59d2e5, 0x3ff48d8bf9e6b420, 0x4089000000000000, 0xc014b50ca96e07d7,
            0xbff4000805cf23be, 0x407d666673f05124, 0xc021a550dd7c1e5d, 0xbffb6b6b8e3a1418,
            0x0000000000000001, 0x3ff48d8bf9e6b420, 0x0000000000000001, 0x3fc4a4ce76181dae,
            0x0000000000000000,
        ],
    ),
    (
        "standard/1500m-25C-830hPa/rh0/solve_trajectory_for_monte_carlo",
        &[
            0x4014f9b2fd4a2a0e, 0xbff417d3e2a0925f, 0x3ff4937ef11b0fbf, 0x407d6a0965a9d867,
            0x40939f64f32b2b8d, 0x3ff5c0f71f1cb5cc, 0x0000000000000000, 0x4089000000000000,
        ],
    ),
];

/// One in-process call through each JSON front end, RH 0: solve-json decoded and run by `solve_v1`
/// (Euler at sea level, RK45 at 1500 m), and `card_service::come_ups_v1` at both stations.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 126 of 348 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `solve_v1/euler/icao-sea-level/rh0` samples[12].windage_m: -0.7632197002615541 -> -0.7632196328208755 (+8.84e-08)
/// - `solve_v1/rk45/1500m-25C-830hPa/rh0` samples[12].windage_m: -0.5410821603566855 -> -0.541082113213938 (+8.71e-08)
/// - `card.come_ups/icao-sea-level/rh0` rows[0].drop_adj: 9.376641035384382e-5 -> 9.375019120338617e-5 (-1.73e-04)
/// - `card.come_ups/1500m-77F-24.51inHg/rh0` rows[0].drop_adj: 0.00070867037476879 -> 0.0007086575280717042 (-1.81e-05)
#[rustfmt::skip]
const FRONT_ENDS_DRY: Pinned = &[
    (
        "solve_v1/euler/icao-sea-level/rh0",
        &[
            0x4082c00000000000, 0x3ff436ef70a4bbfa, 0x3fee4b88953ebe54, 0x407e90199ddb36ed,
            0x40952f672b2ab23e, 0x40045740e3177afb, 0x3fbb8509bbdd5c8e, 0x3fdb6fe388131471,
            0x3f54ccccccccccce, 0x000000000000000d, 0x4049000000000000, 0x3fafba77b2f4392e,
            0x4088bc29282f3711, 0xbf4ae168fb965800, 0xbf70ed019aefa7ba, 0x40029b9fab09b799,
            0x4072c00000000000, 0x3fda62133ed5f569, 0x408422d75cd1b030, 0x3fd9cb4e128fd554,
            0xbfc56ce6f463f359, 0x3ffe4be0066f48de, 0x4082c00000000000, 0x3fee4b88953ebe54,
            0x407e90199ddb36ed, 0x40078aafd5f8992c, 0xbfe86c4b94542f6b, 0x3ff6fdfecbfd99ee,
            0xa6cab07ddf901ace,
        ],
    ),
    (
        "solve_v1/rk45/1500m-25C-830hPa/rh0",
        &[
            0x4082c00000000000, 0x3ff43d1c652e5013, 0x3fec9187d30be852, 0x40812d418853a215,
            0x409ac4253cff32fe, 0x4009b189f7926aec, 0x3fbd22f25b0e0163, 0x3fdf44c419356379,
            0x3f54933333333334, 0x000000000000000d, 0x4049000000000000, 0x3faf97acb8493671,
            0x4088eecd8c1d2beb, 0xbf571d8b84542400, 0xbf68225746eabe8e, 0x400270825f9c6997,
            0x4072c00000000000, 0x3fd9b2854707577b, 0x408534d2f97ec450, 0x3fd7d9f09fc621e0,
            0xbfbf232ec8318060, 0x3fff5df4d6e795fd, 0x4082c00000000000, 0x3fec9187d30be852,
            0x40812d418853a215, 0x400526318282db73, 0xbfe1508b6f968ab7, 0x3ff9682117fb24cd,
            0xb62e31c65e214bca,
        ],
    ),
    (
        "card.come_ups/icao-sea-level/rh0",
        &[
            0x0000000000000008, 0x0000000000000001, 0x4059000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3f18937805565ee5, 0x0000000000000001,
            0x3f18937805565ee5, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a3a1ce079714ab, 0x0000000000000001,
            0x40a32aa7b9de0b4e, 0x0000000000000001, 0x3fbd7c91d45905aa, 0x0000000000000001,
            0x4069000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x3fe1d35eec2ac34f, 0x0000000000000001, 0x3fe1d29a506a989c, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a23a57aa064a0e, 0x0000000000000001, 0x40a085dff567b304, 0x0000000000000001,
            0x3fce9a3e31ad9398, 0x0000000000000001, 0x4072c00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ff55bca138251a8, 0x0000000000000001,
            0x3fe8e4353ad9e001, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a0e258652a745d, 0x0000000000000001,
            0x409c5a7051472adc, 0x0000000000000001, 0x3fd7da11b612b539, 0x0000000000000001,
            0x4079000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4001efebeb16dac6, 0x0000000000000001, 0x3fed081b8556c7c8, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409f33677be9b169, 0x0000000000000001, 0x409834a18aeba80d, 0x0000000000000001,
            0x3fe08c2628457a3f, 0x0000000000000001, 0x407f400000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x400a2c58a40d8a99, 0x0000000000000001,
            0x3ff078d971ed5fa6, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409cbcf0e9d2f894, 0x0000000000000001,
            0x40948902bef1f862, 0x0000000000000001, 0x3fe58e89a1784aac, 0x0000000000000001,
            0x4082c00000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4011bd903330e47f, 0x0000000000000001, 0x3ff29d8f84a87cca, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409a5e53fd5bed35, 0x0000000000000001, 0x409149d2c419ebcc, 0x0000000000000001,
            0x3feb01850b55b8e8, 0x0000000000000001, 0x4085e00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40170211a873c43a, 0x0000000000000001,
            0x3ff51205d50b7eec, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4098160a173c591c, 0x0000000000000001,
            0x408cd99e743eb443, 0x0000000000000001, 0x3ff07aa8129cb750, 0x0000000000000001,
            0x4089000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x401cff77fbfa661e, 0x0000000000000001, 0x3ff7f5994e1a8790, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4095e4cb554209e9, 0x0000000000000001, 0x4087d64d2a8e5898, 0x0000000000000001,
            0x3ff3bedf8e5ddd89,
        ],
    ),
    (
        "card.come_ups/1500m-77F-24.51inHg/rh0",
        &[
            0x0000000000000008, 0x0000000000000001, 0x4059000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3f4738a6741ce831, 0x0000000000000001,
            0x3f4738a6741ce831, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a3ec47148a7352, 0x0000000000000001,
            0x40a3bd25aa51a167, 0x0000000000000001, 0x3fbd45120028efee, 0x0000000000000001,
            0x4069000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x3fe11fc4db3bc866, 0x0000000000000001, 0x3fe119f6b19ec12c, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a2c9f6a11669b1, 0x0000000000000001, 0x40a18e41a47f89c7, 0x0000000000000001,
            0x3fce2420c9c2d671, 0x0000000000000001, 0x4072c00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ff4527f8cdf69ee, 0x0000000000000001,
            0x3fe7853a3e830b76, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a1b1688b1ddfb5, 0x0000000000000001,
            0x409f2287f202600e, 0x0000000000000001, 0x3fd74c368b5251d2, 0x0000000000000001,
            0x4079000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4000dee5591a6a9c, 0x0000000000000001, 0x3fead6964aaad694, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a0a2ea186533a9, 0x0000000000000001, 0x409b86f71a6c8a29, 0x0000000000000001,
            0x3fe0053f41c37f11, 0x0000000000000001, 0x407f400000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40084f311d8951bf, 0x0000000000000001,
            0x3fedc12f11bb9c8c, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409f3b8c29615fda, 0x0000000000000001,
            0x40984145c75cd5ce, 0x0000000000000001, 0x3fe4ac825f474b3e, 0x0000000000000001,
            0x4082c00000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40103f1aabae3d25, 0x0000000000000001, 0x3ff05e0873a65116, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409d41d182914108, 0x0000000000000001, 0x4095489fe39fdf91, 0x0000000000000001,
            0x3fe9a2d68f927e2b, 0x0000000000000001, 0x4085e00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4014bf20d349c11f, 0x0000000000000001,
            0x3ff200189e6e0fe8, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409b5753289337d5, 0x0000000000000001,
            0x4092965a3ac9b4f3, 0x0000000000000001, 0x3feef0a66cfc1f41, 0x0000000000000001,
            0x4089000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4019b363b4b3d591, 0x0000000000000001, 0x3ff3d10b85a851c8, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40997b17df0dcdd0, 0x0000000000000001, 0x409024de14b1a6d8, 0x0000000000000001,
            0x3ff24fce1393d287,
        ],
    ),
];

/// As `FRONT_ENDS_DRY` with humidity: solve-json at RH 0.5 (RK4, sea level) and 0.9 (RK45, 1500 m),
/// and the come-ups card at 50 and 100 %.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 202 of 638 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `solve_v1/rk4/icao-sea-level/rh0.5` samples[6].windage_m: -0.1662096260304339 -> -0.1662097665282316 (+8.45e-07)
/// - `solve_v1/rk45/1500m-25C-830hPa/rh0.9` samples[1].windage_m: -0.0029060136027916706 -> -0.0029060236587567126 (+3.46e-06)
/// - `card.come_ups/icao-sea-level/rh50` rows[0].drop_adj: 4.782293688882372e-06 -> 4.782677659831119e-06 (+8.03e-05)
/// - `card.come_ups/icao-sea-level/rh100` rows[0].drop_adj: -8.413634726556538e-05 -> -8.41355824696185e-05 (-9.09e-06)
/// - `card.come_ups/1500m-77F-24.51inHg/rh50` rows[7].energy: 1040.0857480660966 -> 1040.0876549435054 (+1.83e-06)
/// - `card.come_ups/1500m-77F-24.51inHg/rh100` rows[7].energy: 1046.994806293369 -> 1046.9985981368106 (+3.62e-06)
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 206 of 638 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `solve_v1/rk4/icao-sea-level/rh0.5` samples[12].windage_m: -0.7587181574174132 -> -0.7587180904367582 (+8.83e-08)
/// - `solve_v1/rk45/1500m-25C-830hPa/rh0.9` samples[12].windage_m: -0.5331729604615951 -> -0.5331729141811881 (+8.68e-08)
/// - `card.come_ups/icao-sea-level/rh50` rows[0].drop_adj: 4.782677659831119e-6 -> 4.766465605272745e-6 (-3.39e-03)
/// - `card.come_ups/icao-sea-level/rh100` rows[0].drop_adj: -8.41355824696185e-5 -> -8.415178753057011e-5 (-1.93e-04)
/// - `card.come_ups/1500m-77F-24.51inHg/rh50` rows[0].drop_adj: 0.0005482519028659089 -> 0.000548239068391794 (-2.34e-05)
/// - `card.come_ups/1500m-77F-24.51inHg/rh100` rows[0].drop_adj: 0.0003878081344964288 -> 0.0003877953119422015 (-3.31e-05)
#[rustfmt::skip]
const FRONT_ENDS_HUMID: Pinned = &[
    (
        "solve_v1/rk4/icao-sea-level/rh0.5",
        &[
            0x4082c00000000000, 0x3ff43727c93b22d1, 0x3fee41cf36b6494f, 0x407e9f3603c7b160,
            0x4095445f3bfd1bf3, 0x40045740e3177afb, 0x3fbb74e1ae7a8b93, 0x3fdb6fe388131471,
            0x3f54b33333333334, 0x000000000000000d, 0x4049000000000000, 0x3fafb76091501191,
            0x4088bcfedb677dfe, 0xbf4b462c6110a800, 0xbf708aa5eeef1f78, 0x400295e85d970446,
            0x4072c00000000000, 0x3fda5d20ece676d1, 0x4084274f1d409e72, 0x3fd9b90a3a6fb5b0,
            0xbfc5465c779df045, 0x3ffe4842bb0d322e, 0x4082c00000000000, 0x3fee41cf36b6494f,
            0x407e9f3603c7b160, 0x400779d35b6c97ba, 0xbfe8476b2929e6fd, 0x3ff70182a06b989f,
            0x2c9678b3bcb2d391,
        ],
    ),
    (
        "solve_v1/rk45/1500m-25C-830hPa/rh0.9",
        &[
            0x4082c00000000000, 0x3ff43d3638cb0260, 0x3fec80548ef08aa9, 0x408141d324a7762c,
            0x409b04662f91620f, 0x4009b189f7926aec, 0x3fbd02e02ed133d2, 0x3fdf44c419356379,
            0x3f54933333333334, 0x000000000000000d, 0x4049000000000000, 0x3faf965ad7d529ca,
            0x4088f0e3cddd6e4c, 0xbf572c7db227c800, 0xbf67ce5f7205e89d, 0x40025897156d872e,
            0x4072c00000000000, 0x3fd9ab846a662069, 0x4085407014c5b96d, 0x3fd7c8b0a6e04f6e,
            0xbfbeb676a6ffc279, 0x3fff43be0c7b3a8a, 0x4082c00000000000, 0x3fec80548ef08aa9,
            0x408141d324a7762c, 0x40050f550ceed713, 0xbfe10fc0a4b0add0, 0x3ff9635137d0ab72,
            0x82fa499ea2c0ebb4,
        ],
    ),
    (
        "card.come_ups/icao-sea-level/rh50",
        &[
            0x0000000000000008, 0x0000000000000001, 0x4059000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ed3fdf416cf1f5b, 0x0000000000000001,
            0x3ed3fdf416cf1f5b, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a3a2be990be113, 0x0000000000000001,
            0x40a32c7d7ff05b9a, 0x0000000000000001, 0x3fbd7bdcd8b595bd, 0x0000000000000001,
            0x4069000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x3fe1d048248a5106, 0x0000000000000001, 0x3fe1d03e2590459e, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a23c2828b72f46, 0x0000000000000001, 0x40a0892a3802fdc8, 0x0000000000000001,
            0x3fce98b92d377c33, 0x0000000000000001, 0x4072c00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ff557d4a2014e23, 0x0000000000000001,
            0x3fe8df611f784b40, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a0e4f77334a777, 0x0000000000000001,
            0x409c633ec83d7982, 0x0000000000000001, 0x3fd7d836fd0d4cab, 0x0000000000000001,
            0x4079000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4001ec19336fdc87, 0x0000000000000001, 0x3fed00bb89bcd5d6, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409f3a15f6fe6180, 0x0000000000000001, 0x40983f00a2ca257d, 0x0000000000000001,
            0x3fe08a5ed85737c3, 0x0000000000000001, 0x407f400000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x400a25a97789d3c2, 0x0000000000000001,
            0x3ff073208833ee76, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409cc4e651ab9e55, 0x0000000000000001,
            0x40949464098cc191, 0x0000000000000001, 0x3fe58b864b41223a, 0x0000000000000001,
            0x4082c00000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4011b8373356accd, 0x0000000000000001, 0x3ff29589de470bb0, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409a67704fdddf5c, 0x0000000000000001, 0x409155c72f119c97, 0x0000000000000001,
            0x3feafccf743d4f4a, 0x0000000000000001, 0x4085e00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4016fa02e54c19b3, 0x0000000000000001,
            0x3ff5072ec7d5b398, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409820310fbac3bf, 0x0000000000000001,
            0x408cf1f59edf7af0, 0x0000000000000001, 0x3ff0772b9b8ba25d, 0x0000000000000001,
            0x4089000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x401cf381aa2b43c8, 0x0000000000000001, 0x3ff7e5fb137ca854, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4095efdba2d33265, 0x0000000000000001, 0x4087ee6aacfa6ffc, 0x0000000000000001,
            0x3ff3b9dcfa31b19c,
        ],
    ),
    (
        "card.come_ups/icao-sea-level/rh100",
        &[
            0x0000000000000008, 0x0000000000000001, 0x4059000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0xbf160f54b38d4f26, 0x0000000000000001,
            0xbf160f54b38d4f26, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a3a3af04b2e7cd, 0x0000000000000001,
            0x40a32e5312a6eed4, 0x0000000000000001, 0x3fbd7b2804532daf, 0x0000000000000001,
            0x4069000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x3fe1cd320c55bcee, 0x0000000000000001, 0x3fe1cde286fb5958, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a23df868440a0c, 0x0000000000000001, 0x40a08c745be2110e, 0x0000000000000001,
            0x3fce9734920eee08, 0x0000000000000001, 0x4072c00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ff553e0343fd98d, 0x0000000000000001,
            0x3fe8da8e5c29f62c, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a0e7962a76fcc1, 0x0000000000000001,
            0x409c6c0d794b9464, 0x0000000000000001, 0x3fd7d65ce0def9ff, 0x0000000000000001,
            0x4079000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4001e84798bcabad, 0x0000000000000001, 0x3fecf95dfa72fb9a, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409f40c3ad674383, 0x0000000000000001, 0x40984960c15622df, 0x0000000000000001,
            0x3fe0889838961ec0, 0x0000000000000001, 0x407f400000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x400a1efc7c674ce2, 0x0000000000000001,
            0x3ff06d69c755426a, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409cccdb196f5e80, 0x0000000000000001,
            0x40949fc7953e26d1, 0x0000000000000001, 0x3fe588844855f6c0, 0x0000000000000001,
            0x4082c00000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4011b2e020c7f25f, 0x0000000000000001, 0x3ff28d878a512fb8, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409a708c499fdabc, 0x0000000000000001, 0x409161bf460b6c43, 0x0000000000000001,
            0x3feaf81c244dbce4, 0x0000000000000001, 0x4085e00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4016f1f7437f0c3a, 0x0000000000000001,
            0x3ff4fc5c8adc676c, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40982a5809fadfb6, 0x0000000000000001,
            0x408d0a570dfbf244, 0x0000000000000001, 0x3ff073b0f69166be, 0x0000000000000001,
            0x4089000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x401ce797e8f45166, 0x0000000000000001, 0x3ff7d68295d514b0, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4095faecaeb7dd65, 0x0000000000000001, 0x40880695fc18c3a4, 0x0000000000000001,
            0x3ff3b4de43eed608,
        ],
    ),
    (
        "card.come_ups/1500m-77F-24.51inHg/rh50",
        &[
            0x0000000000000008, 0x0000000000000001, 0x4059000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3f41f6f66f3fb9da, 0x0000000000000001,
            0x3f41f6f66f3fb9da, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a3edff49917fd4, 0x0000000000000001,
            0x40a3c08e17466c8d, 0x0000000000000001, 0x3fbd43ce1bfdeea4, 0x0000000000000001,
            0x4069000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x3fe11a3d9cc826d7, 0x0000000000000001, 0x3fe115bfdf2c56e9, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a2cd4f530ea8a0, 0x0000000000000001, 0x40a1948321341d46, 0x0000000000000001,
            0x3fce2172042c29e0, 0x0000000000000001, 0x4072c00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ff44bc2ba640b00, 0x0000000000000001,
            0x3fe77d47d7ffef29, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a1b6499c4c8740, 0x0000000000000001,
            0x409f33b65a2bfc57, 0x0000000000000001, 0x3fd74900cb1fd651, 0x0000000000000001,
            0x4079000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4000d891b7c2a7df, 0x0000000000000001, 0x3feacac16a42897c, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a0a935a37d1162, 0x0000000000000001, 0x409b9bd016c7c8c2, 0x0000000000000001,
            0x3fe002385b28b0c4, 0x0000000000000001, 0x407f400000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x400844534e79432f, 0x0000000000000001,
            0x3fedaf065ada6d40, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409f4ab44a03371d, 0x0000000000000001,
            0x409858d6098b46ea, 0x0000000000000001, 0x3fe4a777dea385ac, 0x0000000000000001,
            0x4082c00000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x401036b3aed20a7d, 0x0000000000000001, 0x3ff052281e55a396, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409d53522c06bbd6, 0x0000000000000001, 0x4095621e9bb0d0f1, 0x0000000000000001,
            0x3fe99b2101de9eb6, 0x0000000000000001, 0x4085e00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4014b29404cb8e95, 0x0000000000000001,
            0x3ff1ef8157e61060, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409b6afc7663b888, 0x0000000000000001,
            0x4092b11f6cfca87a, 0x0000000000000001, 0x3feee570dd296ebf, 0x0000000000000001,
            0x4089000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4019a170d3a37b19, 0x0000000000000001, 0x3ff3bb733b5fb210, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409990bfa77734df, 0x0000000000000001, 0x4090405a8b26ea98, 0x0000000000000001,
            0x3ff247f7ffbd3aa4,
        ],
    ),
    (
        "card.come_ups/1500m-77F-24.51inHg/rh100",
        &[
            0x0000000000000008, 0x0000000000000001, 0x4059000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3f396a202ead6ec8, 0x0000000000000001,
            0x3f396a202ead6ec8, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a3efb7c87fd0c9, 0x0000000000000001,
            0x40a3c3f7620ec827, 0x0000000000000001, 0x3fbd428a2ba07930, 0x0000000000000001,
            0x4069000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x3fe114b60c8aff80, 0x0000000000000001, 0x3fe11188c88529d2, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a2d0a8c6e8a2cb, 0x0000000000000001, 0x40a19ac725dd5c5d, 0x0000000000000001,
            0x3fce1ec347872f7f, 0x0000000000000001, 0x4072c00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x3ff44505c2a49843, 0x0000000000000001,
            0x3fe7755578be3106, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x40a1bb2c0712c2a0, 0x0000000000000001,
            0x409f44ee418a5bdc, 0x0000000000000001, 0x3fd745cb5caf721c, 0x0000000000000001,
            0x4079000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4000d23e4303fc4b, 0x0000000000000001, 0x3feabeed86c6c0a6, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40a0af82e3c5bf52, 0x0000000000000001, 0x409bb0b6a02fd64d, 0x0000000000000001,
            0x3fdffe641c8e55c0, 0x0000000000000001, 0x407f400000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4008397683c6195f, 0x0000000000000001,
            0x3fed9ce103087450, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409f59e14b5e9e5a, 0x0000000000000001,
            0x40987079532d6c9a, 0x0000000000000001, 0x3fe4a26eea6aeaa4, 0x0000000000000001,
            0x4082c00000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40102e4dfb6f0fb1, 0x0000000000000001, 0x3ff0464ae6300c06, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x409d64d9c74bc96d, 0x0000000000000001, 0x40957bb6b668891d, 0x0000000000000001,
            0x3fe9936e768d42a5, 0x0000000000000001, 0x4085e00000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x4014a609dd66b39c, 0x0000000000000001,
            0x3ff1deef87de8fac, 0x0000000000000000, 0x0000000000000000, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000001, 0x409b7eaf283272a1, 0x0000000000000001,
            0x4092cc04af7b1bf8, 0x0000000000000001, 0x3feeda40961bcc21, 0x0000000000000001,
            0x4089000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x40198fad2237c31b, 0x0000000000000001, 0x3ff3a68d13443dfc, 0x0000000000000000,
            0x0000000000000000, 0x0000000000000000, 0x0000000000000000, 0x0000000000000001,
            0x4099a674c8f0a890, 0x0000000000000001, 0x40905bff5a79f9af, 0x0000000000000001,
            0x3ff2402b1b5061ca,
        ],
    ),
];

/// The bridge `solve` command (`bridge_call`) on the `FRONT_ENDS_DRY` requests.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[cfg(feature = "bridge")]
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 46 of 58 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `bridge-solve/euler/icao-sea-level/rh0` samples[12].windage_m: -0.7632197002615541 -> -0.7632196328208755 (+8.84e-08)
/// - `bridge-solve/rk45/1500m-25C-830hPa/rh0` samples[12].windage_m: -0.5410821603566855 -> -0.541082113213938 (+8.71e-08)
#[rustfmt::skip]
const BRIDGE_SOLVE_DRY: Pinned = &[
    (
        "bridge-solve/euler/icao-sea-level/rh0",
        &[
            0x4082c00000000000, 0x3ff436ef70a4bbfa, 0x3fee4b88953ebe54, 0x407e90199ddb36ed,
            0x40952f672b2ab23e, 0x40045740e3177afb, 0x3fbb8509bbdd5c8e, 0x3fdb6fe388131471,
            0x3f54ccccccccccce, 0x000000000000000d, 0x4049000000000000, 0x3fafba77b2f4392e,
            0x4088bc29282f3711, 0xbf4ae168fb965800, 0xbf70ed019aefa7ba, 0x40029b9fab09b799,
            0x4072c00000000000, 0x3fda62133ed5f569, 0x408422d75cd1b030, 0x3fd9cb4e128fd554,
            0xbfc56ce6f463f359, 0x3ffe4be0066f48de, 0x4082c00000000000, 0x3fee4b88953ebe54,
            0x407e90199ddb36ed, 0x40078aafd5f8992c, 0xbfe86c4b94542f6b, 0x3ff6fdfecbfd99ee,
            0xa6cab07ddf901ace,
        ],
    ),
    (
        "bridge-solve/rk45/1500m-25C-830hPa/rh0",
        &[
            0x4082c00000000000, 0x3ff43d1c652e5013, 0x3fec9187d30be852, 0x40812d418853a215,
            0x409ac4253cff32fe, 0x4009b189f7926aec, 0x3fbd22f25b0e0163, 0x3fdf44c419356379,
            0x3f54933333333334, 0x000000000000000d, 0x4049000000000000, 0x3faf97acb8493671,
            0x4088eecd8c1d2beb, 0xbf571d8b84542400, 0xbf68225746eabe8e, 0x400270825f9c6997,
            0x4072c00000000000, 0x3fd9b2854707577b, 0x408534d2f97ec450, 0x3fd7d9f09fc621e0,
            0xbfbf232ec8318060, 0x3fff5df4d6e795fd, 0x4082c00000000000, 0x3fec9187d30be852,
            0x40812d418853a215, 0x400526318282db73, 0xbfe1508b6f968ab7, 0x3ff9682117fb24cd,
            0xb62e31c65e214bca,
        ],
    ),
];

/// The bridge `solve` command on the `FRONT_ENDS_HUMID` requests.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 42 of 58 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `bridge-solve/rk4/icao-sea-level/rh0.5` samples[6].windage_m: -0.1662096260304339 -> -0.1662097665282316 (+8.45e-07)
/// - `bridge-solve/rk45/1500m-25C-830hPa/rh0.9` samples[1].windage_m: -0.0029060136027916706 -> -0.0029060236587567126 (+3.46e-06)
#[cfg(feature = "bridge")]
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 46 of 58 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `bridge-solve/rk4/icao-sea-level/rh0.5` samples[12].windage_m: -0.7587181574174132 -> -0.7587180904367582 (+8.83e-08)
/// - `bridge-solve/rk45/1500m-25C-830hPa/rh0.9` samples[12].windage_m: -0.5331729604615951 -> -0.5331729141811881 (+8.68e-08)
#[rustfmt::skip]
const BRIDGE_SOLVE_HUMID: Pinned = &[
    (
        "bridge-solve/rk4/icao-sea-level/rh0.5",
        &[
            0x4082c00000000000, 0x3ff43727c93b22d1, 0x3fee41cf36b6494f, 0x407e9f3603c7b160,
            0x4095445f3bfd1bf3, 0x40045740e3177afb, 0x3fbb74e1ae7a8b93, 0x3fdb6fe388131471,
            0x3f54b33333333334, 0x000000000000000d, 0x4049000000000000, 0x3fafb76091501191,
            0x4088bcfedb677dfe, 0xbf4b462c6110a800, 0xbf708aa5eeef1f78, 0x400295e85d970446,
            0x4072c00000000000, 0x3fda5d20ece676d1, 0x4084274f1d409e72, 0x3fd9b90a3a6fb5b0,
            0xbfc5465c779df045, 0x3ffe4842bb0d322e, 0x4082c00000000000, 0x3fee41cf36b6494f,
            0x407e9f3603c7b160, 0x400779d35b6c97ba, 0xbfe8476b2929e6fd, 0x3ff70182a06b989f,
            0x2c9678b3bcb2d391,
        ],
    ),
    (
        "bridge-solve/rk45/1500m-25C-830hPa/rh0.9",
        &[
            0x4082c00000000000, 0x3ff43d3638cb0260, 0x3fec80548ef08aa9, 0x408141d324a7762c,
            0x409b04662f91620f, 0x4009b189f7926aec, 0x3fbd02e02ed133d2, 0x3fdf44c419356379,
            0x3f54933333333334, 0x000000000000000d, 0x4049000000000000, 0x3faf965ad7d529ca,
            0x4088f0e3cddd6e4c, 0xbf572c7db227c800, 0xbf67ce5f7205e89d, 0x40025897156d872e,
            0x4072c00000000000, 0x3fd9ab846a662069, 0x4085407014c5b96d, 0x3fd7c8b0a6e04f6e,
            0xbfbeb676a6ffc279, 0x3fff43be0c7b3a8a, 0x4082c00000000000, 0x3fec80548ef08aa9,
            0x408141d324a7762c, 0x40050f550ceed713, 0xbfe10fc0a4b0add0, 0x3ff9635137d0ab72,
            0x82fa499ea2c0ebb4,
        ],
    ),
];

/// The FFI single solve `ballistics_calculate_trajectory` (RK4, sampling and spin drift on) at both
/// stations, RH 0.
///
/// IMMUTABLE: nothing in 0.50.0 may change it, the aloft vapour model included.
#[cfg(feature = "ffi")]
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 24 of 34 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `ffi-trajectory/rk4/icao-sea-level/rh0` points[last].position_z: -0.8689721879942892 -> -0.8689721162167251 (+8.26e-08)
/// - `ffi-trajectory/rk4/1500m-25C-830hPa/rh0` points[last].position_z: -0.6549740056844114 -> -0.6549739547671379 (+7.77e-08)
#[rustfmt::skip]
const FFI_TRAJECTORY_DRY: Pinned = &[
    (
        "ffi-trajectory/rk4/icao-sea-level/rh0",
        &[
            0x4082c00000000000, 0x3fc087dde63b855f, 0x3fee47f69bceac08, 0x407e92d3e40459bd,
            0x4095332f60a722d9, 0x7ff8000000000000, 0x00000000000003b4, 0x3fee47f69bceac08,
            0x4082c00000000000, 0xc0042c09c0f52207, 0xbfebce9e9c892d05, 0x407e92d3e40459bd,
            0x12088bdaf9d8ccf0, 0x000000000000000d, 0x5c6b4bebef0edac8, 0x408423b09e85e653,
            0x3ffe4d26e7c3648c,
        ],
    ),
    (
        "ffi-trajectory/rk4/1500m-25C-830hPa/rh0",
        &[
            0x4082c00000000000, 0x3fc0bf5b66f7d9ba, 0x3fec91b1f0c807f7, 0x40812d06b761c880,
            0x409ac36df06c76ea, 0x7ff8000000000000, 0x000000000000037e, 0x3fec91b1f0c807f7,
            0x4082c00000000000, 0xc001dc1ed0912e84, 0xbfe4f58bf06e9ccd, 0x40812d06b761c880,
            0xd5de6dfde68d1578, 0x000000000000000d, 0x8a64ccd2e6ba655c, 0x408534b00a71c1b8,
            0x3fff5dc12aeff19e,
        ],
    ),
];

/// As `FFI_TRAJECTORY_DRY`, at RH 50 and 100.
///
/// MAY CHANGE ONLY WITH THE ALOFT VAPOUR MODEL: byte-identical through every other change in
/// 0.50.0.
///
/// Re-pinned by the aloft vapour model (0.50.0): the unified aloft vapour model holds the
/// governing air's (the station's or the zone's) water-vapour mole fraction for the lapse, the
/// density and the sound speed, with a virtual-temperature lapse. 48 of 68 values moved, all in
/// cases with a humidity above 0 and all off the station's own height; every RH-0 and
/// station-height value is unchanged. The largest float shift of each moved case,
/// pinned before the aloft vapour model -> pinned now:
/// - `ffi-trajectory/rk4/icao-sea-level/rh50` impact_energy: 1360.9028469099487 -> 1360.9033619221536 (+3.78e-07)
/// - `ffi-trajectory/rk4/icao-sea-level/rh100` impact_energy: 1365.0156018568925 -> 1365.0166285531138 (+7.52e-07)
/// - `ffi-trajectory/rk4/1500m-25C-830hPa/rh50` impact_energy: 1721.766284074095 -> 1721.7671717118649 (+5.16e-07)
/// - `ffi-trajectory/rk4/1500m-25C-830hPa/rh100` impact_energy: 1730.7141932216796 -> 1730.7159555847395 (+1.02e-06)
#[cfg(feature = "ffi")]
///
/// Re-pinned by 0.53.0's exact unit constants: the drag kernels and the Miller stability
/// convert m/s to fps with the exact 1 / 0.3048 instead of the rounded 3.28084 (the drag 3.2e-8
/// lower), the RK45 kernel's wind segments convert km/h with the exact 1000 / 3600 instead of
/// 0.2777778, the aerodynamic jump converts m/s to mph with the exact 1 / 0.44704 instead of
/// 2.2369362920544, and an inHg reading converts with the conventional inch of mercury
/// (33.86388640341 hPa) instead of 33.8639. With those factors put back, every old pin held bit
/// for bit, so the new pins are exactly the exact-constant result. 48 of 68 values moved. No
/// engine but this one computes them, so a group that was held to 0.49.0 is now held to its
/// pins. Captured on macOS (aarch64); not yet checked on Linux glibc.
/// The largest float shift of each moved case, pinned before -> pinned now:
/// - `ffi-trajectory/rk4/icao-sea-level/rh50` points[last].position_z: -0.8660913476548521 -> -0.8660912761769355 (+8.25e-08)
/// - `ffi-trajectory/rk4/icao-sea-level/rh100` points[last].position_z: -0.8632170406261882 -> -0.8632169694468593 (+8.25e-08)
/// - `ffi-trajectory/rk4/1500m-25C-830hPa/rh50` points[last].position_z: -0.6503016149902722 -> -0.6503015644945689 (+7.76e-08)
/// - `ffi-trajectory/rk4/1500m-25C-830hPa/rh100` points[last].position_z: -0.6456393761106579 -> -0.6456393260348361 (+7.76e-08)
#[rustfmt::skip]
const FFI_TRAJECTORY_HUMID: Pinned = &[
    (
        "ffi-trajectory/rk4/icao-sea-level/rh50",
        &[
            0x4082c00000000000, 0x3fc0888f1a308323, 0x3fee421038009ffd, 0x407e9eaa47c577fe,
            0x4095439d26089f95, 0x7ff8000000000000, 0x00000000000003b3, 0x3fee421038009ffd,
            0x4082c00000000000, 0xc00423ec27cd9469, 0xbfebb7050d50fca8, 0x407e9eaa47c577fe,
            0xfa3e0d435b330025, 0x000000000000000d, 0x19cd4f358fe23e56, 0x40842724d0438ebe,
            0x3ffe48032ba8bf8f,
        ],
    ),
    (
        "ffi-trajectory/rk4/icao-sea-level/rh100",
        &[
            0x4082c00000000000, 0x3fc089403afda191, 0x3fee3c2d411563d6, 0x407eaa80915f68fa,
            0x409554112231ca18, 0x7ff8000000000000, 0x00000000000003b2, 0x3fee3c2d411563d6,
            0x4082c00000000000, 0xc0041bd3dca2994c, 0xbfeb9f7931a40c39, 0x407eaa80915f68fa,
            0xca9b8ab8f2bd5665, 0x000000000000000d, 0xf5e7643973fe06b1, 0x40842a9893461efe,
            0x3ffe42e9181cf492,
        ],
    ),
    (
        "ffi-trajectory/rk4/1500m-25C-830hPa/rh50",
        &[
            0x4082c00000000000, 0x3fc0c0a6a7b898e2, 0x3fec8820432cb669, 0x4081387294cead7d,
            0x409ae711af0382c3, 0x7ff8000000000000, 0x000000000000037d, 0x3fec8820432cb669,
            0x4082c00000000000, 0xc001cf6340c35e3f, 0xbfe4cf453a01567e, 0x4081387294cead7d,
            0xacd9b37efc0678ce, 0x000000000000000d, 0x1afe249f0539b208, 0x40853b234bd994f3,
            0x3fff4f1908861a55,
        ],
    ),
    (
        "ffi-trajectory/rk4/1500m-25C-830hPa/rh100",
        &[
            0x4082c00000000000, 0x3fc0c1f2346da5a8, 0x3fec7e93e81f06de, 0x408143e3995ae343,
            0x409b0add3cf75333, 0x7ff8000000000000, 0x000000000000037c, 0x3fec7e93e81f06de,
            0x4082c00000000000, 0xc001c2b0ecaf0a4b, 0xbfe4a913cdca9864, 0x408143e3995ae343,
            0xd1f0b47c2205529a, 0x000000000000000d, 0x5856afffd753695d, 0x40854198507ce262,
            0x3fff40addf175543,
        ],
    ),
];
