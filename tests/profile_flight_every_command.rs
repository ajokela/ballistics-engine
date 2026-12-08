//! Every subcommand that reads a saved profile (`--profile` / `--saved-profile`) flies the
//! profile's drag description as `trajectory` does: its drag model, its BC segments (stored, or
//! estimated from its BC under `use_bc_segments`), its drag curve and its BC reference. They
//! travel with the profile's BC, so a typed `--bc` flies alone, on the typed `--drag-model` or
//! G1.
//!
//! Through 0.52.0 range-table, mpbr, wind-card, hold-corridor, `reticle hold` and the four
//! inverse solvers flew a profile's scalar BC alone (and the last six flew it on G1 whatever
//! the profile's model); come-ups, lead and compare ignored the BC reference and
//! `use_bc_segments`; and `trajectory`, come-ups and lead flew a profile's segments or curve
//! under a typed `--bc`.
//!
//! Hermetic: every run gets a private `HOME` holding the profiles.

#![cfg(feature = "cli")]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// The scalar load every profile shares: 140 gr .264 at 2710 fps, G7 0.326.
const BASE: &str = r#""velocity": 2710.0, "bc": 0.326, "mass": 140.0, "diameter": 0.264,
    "sight_height": 1.5, "zero_distance": 100.0, "units": "imperial", "temperature": 59.0,
    "pressure": 29.92, "humidity": 50.0, "altitude": 0.0, "elevation_click": "0.1mil""#;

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
    for (name, extra) in PROFILES {
        std::fs::write(
            home.join(format!(".ballistics/profiles/{name}.json")),
            format!(r#"{{"name": "{name}", {BASE}, {extra}, "created": "0"}}"#),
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
        rest: &["--auto-zero", "100", "--max-range", "500", "-o", "json"],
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
        write_profiles(home);
        let mut args: Vec<&str> = self.command.to_vec();
        args.extend([self.profile_flag, profile]);
        args.extend(self.rest);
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

#[test]
fn every_subcommand_flies_a_profiles_drag_description_with_its_bc() {
    let home = home();
    for walk in WALK {
        let name = walk.name();
        let scalar = walk
            .out(&home, "pg7", &[])
            .unwrap_or_else(|e| panic!("{name} --profile pg7 failed: {e}"));
        if !walk.flies {
            // Reads no drag from a profile: every profile's drag description is inert here.
            for profile in DESCRIBED {
                assert_eq!(
                    walk.out(&home, profile, &[]).as_ref(),
                    Ok(&scalar),
                    "{name}: {profile}'s drag description changed a command that flies none"
                );
            }
            continue;
        }

        // The profile's model flies with its BC.
        assert_ne!(
            walk.out(&home, "pg1", &[]).as_ref(),
            Ok(&scalar),
            "{name}: a G7 profile flew as its G1 twin"
        );

        // Each piece of drag description flies, or plan-truing refuses a ladder or curve it
        // cannot reduce to the scalar BC it plans for.
        for profile in DESCRIBED {
            match walk.out(&home, profile, &[]) {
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
                .out(&home, "pg7", &typed)
                .unwrap_or_else(|e| panic!("{name} --profile pg7 --bc failed: {e}"));
            assert_eq!(typed_scalar, scalar, "{name}: typing pg7's own BC moved it");
            for profile in DESCRIBED {
                assert_eq!(
                    walk.out(&home, profile, &typed).as_ref(),
                    Ok(&scalar),
                    "{name}: {profile}'s drag description flew under a typed --bc"
                );
            }
        }
    }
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
