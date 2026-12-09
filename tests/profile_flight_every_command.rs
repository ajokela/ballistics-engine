//! Every subcommand that reads a saved profile (`--profile` / `--saved-profile`) flies the
//! profile's drag description as `trajectory` does: its drag model, its BC segments (stored, or
//! estimated from its BC under `use_bc_segments`), its drag curve, its BC reference and its DSF
//! table. They travel with the profile's BC, so a typed `--bc` flies alone, on the typed
//! `--drag-model` or G1.
//!
//! Through 0.52.0 range-table, mpbr, wind-card, hold-corridor, `reticle hold` and the four
//! inverse solvers flew a profile's scalar BC alone (and the last six flew it on G1 whatever
//! the profile's model); come-ups, lead and compare ignored the BC reference and
//! `use_bc_segments`; `trajectory`, come-ups and lead flew a profile's segments or curve
//! under a typed `--bc`; and only `trajectory` and come-ups scaled the drop by a profile's DSF
//! table (under a typed `--bc` too).
//!
//! Each also zeroes the profile at its one stored zero, `auto_zero`, then `zero_distance`;
//! through 0.52.0 plan-truing read `zero_distance` first and six others read it alone.
//!
//! Hermetic: every run gets a private `HOME` holding the profiles.

#![cfg(feature = "cli")]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// The scalar load every profile shares but its velocity: 140 gr .264, G7 0.326.
const BASE: &str = r#""bc": 0.326, "mass": 140.0, "diameter": 0.264,
    "sight_height": 1.5, "zero_distance": 100.0, "units": "imperial", "temperature": 59.0,
    "pressure": 29.92, "humidity": 50.0, "altitude": 0.0, "elevation_click": "0.1mil""#;

/// The walk's muzzle velocity, fps.
const FAST: f64 = 2710.0;

/// Each profile: the shared load on G7, plus one piece of drag description.
const PROFILES: &[(&str, &str)] = &[
    ("pg7", r#""drag_model": "G7""#),
    ("pg1", r#""drag_model": "G1""#),
    (
        "pseg",
        r#""drag_model": "G7", "bc_segments": [{"bc": 0.300, "velocity_mps": 800.0},
            {"bc": 0.280, "velocity_mps": 600.0}, {"bc": 0.250, "velocity_mps": 400.0}]"#,
    ),
    (
        "pcurve",
        r#""drag_model": "G7", "drag_curve": [{"mach": 0.5, "cd": 0.150},
            {"mach": 0.8, "cd": 0.155}, {"mach": 0.95, "cd": 0.200}, {"mach": 1.0, "cd": 0.330},
            {"mach": 1.2, "cd": 0.360}, {"mach": 1.5, "cd": 0.330}, {"mach": 2.0, "cd": 0.300},
            {"mach": 3.0, "cd": 0.250}]"#,
    ),
    (
        "pasm",
        r#""drag_model": "G7", "bc_reference": "army-standard-metro""#,
    ),
    ("puse", r#""drag_model": "G7", "use_bc_segments": true"#),
    // compare's second load, the same in every run.
    ("other", r#""drag_model": "G1""#),
];

/// The profiles whose drag description differs from `pg7`'s scalar G7 BC.
const DESCRIBED: &[&str] = &["pseg", "pcurve", "pasm", "puse"];

/// A DSF table scales the drop below Mach 1.2 only, which the walk's load does not reach by
/// 600 yd, so the DSF pair flies at 1250 fps: below Mach 1.2 from the muzzle. `pdsf` is
/// `pslow` with a table.
const SLOW: f64 = 1250.0;
const DSF_PROFILES: &[(&str, &str)] = &[
    ("pslow", r#""drag_model": "G7""#),
    (
        "pdsf",
        r#""drag_model": "G7", "dsf_points": [{"mach": 0.85, "dsf": 1.08},
            {"mach": 1.0, "dsf": 1.05}]"#,
    ),
];

/// Flying subcommands a DSF table leaves alone. It scales the drop and nothing else: wind-card
/// and lead print no drop (drift, and lead from the time of flight). plan-truing plans the
/// observations an MV/BC truing reduces against the unscaled flight.
const DSF_INERT: &[&str] = &["wind-card", "lead", "plan-truing"];

/// Subcommands whose output no zero moves: lead (from the time of flight), mpbr and
/// optimal-zero (which find their own zero), and the two that fly nothing.
const ZERO_INERT: &[&str] = &["lead", "mpbr", "optimal-zero", "stability", "dial-plan"];

/// `pg7` storing two zeros, and its twin storing the one every command flies (`auto_zero`, then
/// `zero_distance`): `pzz` keeps the shared `zero_distance` of 100 yd beside an `auto_zero` of
/// 200 yd, `pz200` stores 200 yd as its `zero_distance` alone.
fn zero_profiles() -> [(&'static str, String); 2] {
    [
        ("pzz", format!(r#"{BASE}, "auto_zero": 200.0"#)),
        (
            "pz200",
            BASE.replace(r#""zero_distance": 100.0"#, r#""zero_distance": 200.0"#),
        ),
    ]
}

fn scratch() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-profile-flight-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join(".ballistics/profiles")).expect("scratch HOME");
    dir
}

/// (Re)writes every profile: `dsf` saves the point it adds into the profile it reads.
fn write_profiles(home: &Path) {
    let fast = PROFILES.iter().map(|(name, extra)| (name, extra, FAST));
    let slow = DSF_PROFILES.iter().map(|(name, extra)| (name, extra, SLOW));
    let shared = fast
        .chain(slow)
        .map(|(name, extra, velocity)| (*name, format!(r#"{BASE}, {extra}"#), velocity));
    let zeros = zero_profiles()
        .into_iter()
        .map(|(name, load)| (name, format!(r#"{load}, "drag_model": "G7""#), FAST));
    for (name, load, velocity) in shared.chain(zeros) {
        std::fs::write(
            home.join(format!(".ballistics/profiles/{name}.json")),
            format!(r#"{{"name": "{name}", "velocity": {velocity:.1}, {load}, "created": "0"}}"#),
        )
        .expect("write profile");
    }
}

fn run(home: &Path, args: &[&str]) -> Output {
    Command::new(BIN)
        .args(args)
        .env("HOME", home)
        .current_dir(home)
        .output()
        .expect("run the CLI")
}

/// A private HOME with the profiles, a calm wind-scenario file and a mil reticle.
fn home() -> PathBuf {
    let home = scratch();
    write_profiles(&home);
    std::fs::write(
        home.join("calm.json"),
        r#"{"version": 1, "nominal": "calm", "scenarios": [{"name": "calm", "segments": ["0:90:2000"]}]}"#,
    )
    .expect("scenario file");
    let reticle = run(
        &home,
        &[
            "reticle",
            "generate",
            "mil-grid",
            "--spacing",
            "1",
            "--extent",
            "10",
            "-o",
            "json",
        ],
    );
    assert!(reticle.status.success(), "reticle generate failed");
    std::fs::write(home.join("reticle.json"), reticle.stdout).expect("reticle file");
    home
}

/// One profile-reading subcommand: its words, then its arguments around the profile flag.
struct Walk {
    command: &'static [&'static str],
    /// The flag that names the saved profile.
    profile_flag: &'static str,
    rest: &'static [&'static str],
    /// Whether it flies a load (stability and dial-plan read no drag from a profile).
    flies: bool,
    /// Whether it takes `--bc` / `--drag-model`.
    typed_bc: bool,
}

const WALK: &[Walk] = &[
    Walk {
        command: &["trajectory"],
        profile_flag: "--saved-profile",
        rest: &["--auto-zero", "100", "--max-range", "500", "--full"],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["range-table"],
        profile_flag: "--profile",
        rest: &[
            "--zero-distance",
            "100",
            "--start",
            "500",
            "--end",
            "600",
            "--step",
            "100",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["come-ups"],
        profile_flag: "--profile",
        rest: &[
            "--zero-distance",
            "100",
            "--start",
            "500",
            "--end",
            "600",
            "--step",
            "100",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["wind-card"],
        profile_flag: "--profile",
        rest: &[
            "--zero-distance",
            "100",
            "--start",
            "700",
            "--end",
            "800",
            "--step",
            "100",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["lead"],
        profile_flag: "--profile",
        rest: &[
            "--target-speed",
            "5",
            "--start",
            "500",
            "--end",
            "600",
            "--step",
            "100",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["mpbr"],
        profile_flag: "--profile",
        rest: &["-o", "json"],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["compare"],
        profile_flag: "--profile",
        rest: &[
            "--profile",
            "other",
            "--zero-distance",
            "100",
            "--start",
            "500",
            "--end",
            "600",
            "--step",
            "100",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: false,
    },
    Walk {
        command: &["hold-corridor"],
        profile_flag: "--profile",
        rest: &["--scenarios", "calm.json", "--ranges", "600", "-o", "json"],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["reticle", "hold"],
        profile_flag: "--profile",
        rest: &[
            "--reticle-json",
            "reticle.json",
            "--range",
            "600",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["mark-to-range"],
        profile_flag: "--profile",
        rest: &["--mark", "5", "-o", "json"],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["bdc-match"],
        profile_flag: "--profile",
        rest: &[
            "--mark-range",
            "2:400",
            "--mark-range",
            "4:550",
            "--mark-range",
            "6:700",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["optimal-zero"],
        profile_flag: "--profile",
        rest: &[
            "--target", "300", "--target", "500", "--vital", "8", "-o", "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["adaptive-card"],
        profile_flag: "--profile",
        rest: &["--start", "100", "--end", "600", "-o", "json"],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["plan-truing"],
        profile_flag: "--profile",
        rest: &[
            "--range-grid",
            "300:1000:100",
            "--measurement-resolution",
            "0.1",
            "-o",
            "json",
        ],
        flies: true,
        typed_bc: true,
    },
    Walk {
        command: &["dsf"],
        profile_flag: "--saved-profile",
        rest: &["--range", "1300", "--observed-drop", "15mil"],
        flies: true,
        typed_bc: false,
    },
    Walk {
        command: &["stability"],
        profile_flag: "--profile",
        rest: &["--length", "1.35", "--twist-rate", "8"],
        flies: false,
        typed_bc: false,
    },
    Walk {
        command: &["dial-plan"],
        profile_flag: "--profile",
        rest: &["--elevation", "4.1mil", "--range", "600"],
        flies: false,
        typed_bc: false,
    },
];

impl Walk {
    fn name(&self) -> String {
        self.command.join(" ")
    }

    /// The run's stdout with the profile's name replaced, so two profiles compare by their
    /// numbers; `Err` carries a refusal's stderr.
    fn out(&self, home: &Path, profile: &str, extra: &[&str]) -> Result<String, String> {
        self.out_with(home, profile, self.rest, extra)
    }

    /// [`Walk::out`] with `rest` in place of the walk's own.
    fn out_with(
        &self,
        home: &Path,
        profile: &str,
        rest: &[&str],
        extra: &[&str],
    ) -> Result<String, String> {
        write_profiles(home);
        let mut args: Vec<&str> = self.command.to_vec();
        args.extend([self.profile_flag, profile]);
        args.extend(rest);
        args.extend(extra);
        let output = run(home, &args);
        if output.status.success() {
            Ok(String::from_utf8_lossy(&output.stdout).replace(profile, "PROFILE"))
        } else {
            Err(String::from_utf8_lossy(&output.stderr).into_owned())
        }
    }
}

/// Every subcommand whose help offers `--profile <...>` or `--saved-profile <...>`, found by
/// walking `--help` (nested subcommands included).
fn profile_reading_subcommands(home: &Path, prefix: &[&str], found: &mut BTreeSet<String>) {
    let mut args = prefix.to_vec();
    args.push("--help");
    let help = String::from_utf8_lossy(&run(home, &args).stdout).into_owned();
    let commands: Vec<String> = help
        .lines()
        .skip_while(|line| !line.starts_with("Commands:"))
        .skip(1)
        .take_while(|line| !line.trim().is_empty())
        .filter_map(|line| line.strip_prefix("  "))
        .filter_map(|line| line.split_whitespace().next())
        .filter(|name| *name != "help" && !name.starts_with('-'))
        .map(str::to_string)
        .collect();
    for command in commands {
        let mut path = prefix.to_vec();
        path.push(&command);
        let mut help_args = path.clone();
        help_args.push("--help");
        let help = String::from_utf8_lossy(&run(home, &help_args).stdout).into_owned();
        if help.lines().any(|line| line.starts_with("Commands:")) {
            profile_reading_subcommands(home, &path, found);
        }
        if help.contains("--profile <") || help.contains("--saved-profile <") {
            found.insert(path.join(" "));
        }
    }
}

#[test]
fn the_walk_covers_every_subcommand_that_reads_a_profile() {
    let home = home();
    let mut found = BTreeSet::new();
    profile_reading_subcommands(&home, &[], &mut found);
    let walked: BTreeSet<String> = WALK.iter().map(Walk::name).collect();
    assert_eq!(
        found, walked,
        "a subcommand reads a saved profile and is not walked below (or the reverse)"
    );
}

/// Runs `check` on every walk entry at once, each in its own thread and its own HOME (a run
/// rewrites its HOME's profiles). A failing entry panics with its own message, and the test
/// fails once every entry has finished.
fn each_walk(check: impl Fn(&Walk, &Path) + Sync) {
    std::thread::scope(|scope| {
        for walk in WALK {
            let check = &check;
            scope.spawn(move || check(walk, &home()));
        }
    });
}

#[test]
fn every_subcommand_flies_a_profiles_drag_description_with_its_bc() {
    each_walk(|walk, home| {
        let name = walk.name();
        let scalar = walk
            .out(home, "pg7", &[])
            .unwrap_or_else(|e| panic!("{name} --profile pg7 failed: {e}"));
        if !walk.flies {
            // Reads no drag from a profile: every profile's drag description is inert here.
            for profile in DESCRIBED {
                assert_eq!(
                    walk.out(home, profile, &[]).as_ref(),
                    Ok(&scalar),
                    "{name}: {profile}'s drag description changed a command that flies none"
                );
            }
            return;
        }

        // The profile's model flies with its BC.
        assert_ne!(
            walk.out(home, "pg1", &[]).as_ref(),
            Ok(&scalar),
            "{name}: a G7 profile flew as its G1 twin"
        );

        // Each piece of drag description flies, or plan-truing refuses a ladder or curve it
        // cannot reduce to the scalar BC it plans for.
        for profile in DESCRIBED {
            match walk.out(home, profile, &[]) {
                Ok(described) => assert_ne!(
                    described, scalar,
                    "{name}: {profile}'s drag description did not fly"
                ),
                Err(refusal) => assert!(
                    name == "plan-truing"
                        && *profile != "pasm"
                        && refusal.contains("cannot be reduced to the scalar"),
                    "{name} --profile {profile} failed: {refusal}"
                ),
            }
        }

        // A typed --bc replaces the profile's whole drag description.
        if walk.typed_bc {
            let typed = ["--bc", "0.326", "--drag-model", "g7"];
            let typed_scalar = walk
                .out(home, "pg7", &typed)
                .unwrap_or_else(|e| panic!("{name} --profile pg7 --bc failed: {e}"));
            assert_eq!(typed_scalar, scalar, "{name}: typing pg7's own BC moved it");
            for profile in DESCRIBED {
                assert_eq!(
                    walk.out(home, profile, &typed).as_ref(),
                    Ok(&scalar),
                    "{name}: {profile}'s drag description flew under a typed --bc"
                );
            }
        }
    });
}

/// A profile's DSF table scales the drop on every subcommand that flies the profile and prints
/// one (through 0.52.0 only `trajectory` and come-ups did), and travels with its BC.
#[test]
fn every_subcommand_that_prints_a_drop_scales_it_by_a_profiles_dsf_table() {
    each_walk(|walk, home| {
        let name = walk.name();
        // dsf builds the table, fitting each point against the unscaled flight.
        if name == "dsf" {
            return;
        }
        let out = |profile: &str, extra: &[&str]| {
            walk.out(home, profile, extra)
                .unwrap_or_else(|e| panic!("{name} --profile {profile} {extra:?} failed: {e}"))
        };
        let plain = out("pslow", &[]);
        if walk.flies && !DSF_INERT.contains(&name.as_str()) {
            assert_ne!(
                out("pdsf", &[]),
                plain,
                "{name}: the profile's DSF table did not fly"
            );
        } else {
            assert_eq!(
                out("pdsf", &[]),
                plain,
                "{name}: a DSF table moved what it cannot"
            );
        }
        // It travels with the profile's BC.
        if walk.typed_bc {
            let typed = ["--bc", "0.326", "--drag-model", "g7"];
            assert_eq!(
                out("pdsf", &typed),
                out("pslow", &typed),
                "{name}: the profile's DSF table flew under a typed --bc"
            );
        }
    });
}

/// Every subcommand zeroes a profile that stores two zeros at the one `trajectory` flies,
/// `auto_zero`, then `zero_distance`, when no zero is typed. Through 0.52.0 plan-truing read
/// `zero_distance` first, and the four inverse solvers, hold-corridor and `reticle hold` read
/// `zero_distance` alone, so `pzz` zeroed at 100 yd there and at 200 yd everywhere else.
#[test]
fn every_subcommand_zeroes_a_profile_at_its_one_stored_zero() {
    each_walk(|walk, home| {
        let name = walk.name();
        let out = |profile: &str| {
            // The walk's typed zero dropped, and compare's second load the first.
            let mut rest: Vec<&str> = Vec::new();
            let mut args = walk.rest.iter();
            while let Some(arg) = args.next() {
                match *arg {
                    "--zero-distance" | "--auto-zero" => {
                        args.next();
                    }
                    "other" => rest.push(profile),
                    _ => rest.push(arg),
                }
            }
            walk.out_with(home, profile, &rest, &[])
                .unwrap_or_else(|e| panic!("{name} --profile {profile} failed: {e}"))
        };
        let both = out("pzz");
        assert_eq!(
            both,
            out("pz200"),
            "{name}: auto_zero 200 beside zero_distance 100 did not zero at 200 yd"
        );
        if ZERO_INERT.contains(&name.as_str()) {
            assert_eq!(both, out("pg7"), "{name}: the stored zero moved it");
        } else {
            assert_ne!(both, out("pg7"), "{name}: the stored zero did not fly");
        }
    });
}

/// stdout of a run that must succeed.
fn stdout(home: &Path, args: &[&str]) -> String {
    let output = run(home, args);
    assert!(
        output.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8_lossy(&output.stdout).into_owned()
}

/// range-table, come-ups, wind-card and compare zero at the profile's stored zero when
/// `--zero-distance` is untyped (through 0.52.0 each demanded the flag); a typed one wins.
#[test]
fn card_commands_zero_at_the_profiles_stored_zero() {
    let home = home();
    let stored_300 = BASE.replace(r#""zero_distance": 100.0"#, r#""zero_distance": 300.0"#);
    assert_ne!(stored_300, BASE);
    std::fs::write(
        home.join(".ballistics/profiles/pz300.json"),
        format!(
            r#"{{"name": "pz300", "velocity": {FAST:.1}, {stored_300}, "drag_model": "G7", "created": "0"}}"#
        ),
    )
    .expect("write profile");
    let rows = [
        "--start", "500", "--end", "600", "--step", "100", "-o", "json",
    ];
    for command in [
        &["range-table", "--profile", "pz300"][..],
        &["come-ups", "--profile", "pz300"],
        &["wind-card", "--profile", "pz300"],
        &["compare", "--profile", "pz300", "--profile", "pz300"],
    ] {
        let with = |zero: &[&str]| {
            let args: Vec<&str> = [command, &rows[..], zero].concat();
            stdout(&home, &args)
        };
        let untyped = with(&[]);
        assert_eq!(
            untyped,
            with(&["--zero-distance", "300"]),
            "{command:?}: the untyped zero is not the profile's 300 yd"
        );
        assert_ne!(
            untyped,
            with(&["--zero-distance", "100"]),
            "{command:?}: a typed --zero-distance lost to the profile's"
        );
    }

    // compare zeroes every load at one distance: profiles that store different zeros need it
    // typed.
    let refused = run(
        &home,
        &[
            "compare",
            "--profile",
            "pz300",
            "--profile",
            "pg7",
            "--start",
            "500",
            "--end",
            "600",
            "--step",
            "100",
        ],
    );
    assert!(!refused.status.success());
    let stderr = String::from_utf8_lossy(&refused.stderr);
    assert!(
        stderr.contains("--zero-distance is required")
            && stderr.contains("'pz300' 300 yd")
            && stderr.contains("'pg7' 100 yd"),
        "{stderr}"
    );
}

fn json(home: &Path, args: &[&str]) -> serde_json::Value {
    let output = run(home, args);
    assert!(
        output.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("JSON output")
}

/// The same profile reads the same at 500 and 600 yd on trajectory, range-table, reticle hold
/// and hold-corridor: one flight, whichever command asks.
#[test]
fn every_surface_flies_one_profile_alike() {
    let home = home();
    for profile in ["pg7", "pseg", "pcurve", "pasm", "puse"] {
        let trajectory = json(
            &home,
            &[
                "trajectory",
                "--saved-profile",
                profile,
                "--auto-zero",
                "100",
                "--max-range",
                "500",
                "-o",
                "json",
            ],
        )["impact_velocity"]
            .as_f64()
            .unwrap();
        let table = json(
            &home,
            &[
                "range-table",
                "--profile",
                profile,
                "--zero-distance",
                "100",
                "--start",
                "500",
                "--end",
                "600",
                "--step",
                "100",
                "--wind-speed",
                "0",
                "-o",
                "json",
            ],
        );
        let at_500 = table["data"][0]["velocity"].as_f64().unwrap();
        let drop_600 = table["data"][1]["drop_adj"].as_f64().unwrap();
        assert!(
            (trajectory - at_500).abs() < 0.5,
            "{profile}: trajectory {trajectory} fps vs range-table {at_500} fps at 500 yd"
        );
        let hold = json(
            &home,
            &[
                "reticle",
                "hold",
                "--reticle-json",
                "reticle.json",
                "--profile",
                profile,
                "--range",
                "600",
                "-o",
                "json",
            ],
        )["hold"]["down_mil"]
            .as_f64()
            .unwrap();
        let corridor = json(
            &home,
            &[
                "hold-corridor",
                "--scenarios",
                "calm.json",
                "--ranges",
                "600",
                "--profile",
                profile,
                "-o",
                "json",
            ],
        )["rows"][0]["elevation_max_mil"]
            .as_f64()
            .unwrap();
        for (surface, mil) in [("reticle hold", hold), ("hold-corridor", corridor)] {
            assert!(
                (mil - drop_600).abs() < 0.002,
                "{profile}: {surface} {mil} mil vs range-table {drop_600} mil at 600 yd"
            );
        }
    }
}
