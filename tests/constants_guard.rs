//! MBA-1327: guards against a duplicate, truncated, or rounded grain<->gram
//! conversion constant creeping back into `src/` outside `src/constants.rs`.
//!
//! Before this fix, three different approximations of the exact grain<->gram
//! conversion (0.45359237 kg / 7000 grains) coexisted in the crate:
//!   - `0.0647989`  (truncated grams-per-grain, in main.rs and api_client.rs)
//!   - `15.4323584` (rounded grains-per-gram, in wasm.rs)
//!   - `0.06479891` (the correct, exact value, duplicated locally in main.rs
//!     instead of coming from a shared constant)
//!
//! `src/constants.rs` now defines the single source of truth
//! (`GRAMS_PER_GRAIN` / `GRAINS_PER_GRAM`). This test scans the raw text of
//! every other file under `src/` (not just parsed code -- comments count
//! too, since a stray comment reintroducing the wrong digits is just as
//! misleading as code doing it) and fails if the truncated or rounded
//! literals reappear anywhere else.
//!
//! Deliberately scoped to `src/` only (not `tests/`): test fixtures are
//! allowed to hardcode the exact value independently as a cross-check
//! against the production constant.

use std::fs;
use std::path::{Path, PathBuf};

/// Recursively collect `.rs` file paths under `dir`.
fn collect_rs_files(dir: &Path, out: &mut Vec<PathBuf>) {
    let entries = match fs::read_dir(dir) {
        Ok(e) => e,
        Err(_) => return,
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            collect_rs_files(&path, out);
        } else if path.extension().and_then(|e| e.to_str()) == Some("rs") {
            out.push(path);
        }
    }
}

/// True if `text` contains the truncated grams-per-grain literal
/// `0.0647989` that is *not* immediately followed by a further `1`.
///
/// This deliberately does not flag the correct, exact `0.06479891` (which
/// is `0.0647989` followed by `1`) -- only the previously-shipped truncated
/// 7-significant-digit approximation.
fn contains_truncated_grams_per_grain(text: &str) -> bool {
    let needle = "0.0647989";
    text.match_indices(needle)
        .any(|(idx, _)| !text[idx + needle.len()..].starts_with('1'))
}

/// True if `text` contains the previously-shipped rounded grains-per-gram
/// literal (`15.4323584`) or any of its truncated prefixes.
fn contains_rounded_grains_per_gram(text: &str) -> bool {
    text.contains("15.4323") || text.contains("15.432358")
}

/// True if `text` contains the bare kg-scale grain literal (`0.00006479891`,
/// exact) instead of referencing `constants::GRAINS_TO_KG` (MBA-1333). Unlike
/// the two checks above this bans the *correct* digits too: ~60 sites used to
/// duplicate them, and every `src/` site now goes through the named constant.
/// `tests/` fixtures still hardcode the value independently as a cross-check.
fn contains_kg_scale_grain_literal(text: &str) -> bool {
    text.contains("0.00006479891") || text.contains("6.479891e-5") || text.contains("6.479891E-5")
}

/// The rounded or re-derived unit factors that `src/constants.rs`' exact constants replaced in
/// 0.53.0 (`INCHES_PER_METER`, `MPS_TO_FPS`, `YARDS_PER_METER`, `MPH_PER_MPS`, `MPS_PER_KMH`,
/// `GRAINS_PER_GRAM`, `HPA_PER_INHG`, `FOOT_POUNDS_PER_JOULE`, `JOULES_PER_FOOT_POUND`). Each
/// one moved results in the last digits and made two surfaces disagree (the browser terminal
/// converted inHg with one factor and the CLI with another).
const ROUNDED_UNIT_LITERALS: [&str; 13] = [
    "39.3701",
    "3.28084",
    "3.280839895",
    "3.280_839_895",
    "1.09361",
    "2.23694",
    "0.2777778",
    "15.4324",
    "33.8639",
    "33.863886666",
    "33.863_886_666",
    "0.737562",
    "1.35582",
];

/// The first rounded unit literal in `text`, if any.
fn rounded_unit_literal(text: &str) -> Option<&'static str> {
    ROUNDED_UNIT_LITERALS
        .into_iter()
        .find(|literal| text.contains(literal))
}

#[test]
fn no_rounded_unit_factors_outside_constants_rs() {
    let src_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    collect_rs_files(&src_dir, &mut files);
    assert!(
        !files.is_empty(),
        "found no .rs files under {}",
        src_dir.display()
    );

    let mut offenders = Vec::new();
    for path in files {
        if path.file_name().and_then(|n| n.to_str()) == Some("constants.rs") {
            continue;
        }
        let Ok(text) = fs::read_to_string(&path) else {
            continue;
        };
        if let Some(literal) = rounded_unit_literal(&text) {
            offenders.push(format!("{}: {literal}", path.display()));
        }
    }
    assert!(
        offenders.is_empty(),
        "a rounded unit factor outside src/constants.rs -- use the exact constant from \
         ballistics_engine::constants instead:\n{}",
        offenders.join("\n")
    );
}

#[test]
fn no_duplicate_grain_gram_constants_outside_constants_rs() {
    let src_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    collect_rs_files(&src_dir, &mut files);
    assert!(
        !files.is_empty(),
        "sanity check failed: found no .rs files under {}",
        src_dir.display()
    );

    let mut offenders = Vec::new();
    for path in files {
        if path.file_name().and_then(|n| n.to_str()) == Some("constants.rs") {
            continue; // the single source of truth is allowed to define these
        }
        let Ok(text) = fs::read_to_string(&path) else {
            continue; // non-UTF8/unreadable file is not this test's concern
        };
        if contains_truncated_grams_per_grain(&text)
            || contains_rounded_grains_per_gram(&text)
            || contains_kg_scale_grain_literal(&text)
        {
            offenders.push(path.display().to_string());
        }
    }

    assert!(
        offenders.is_empty(),
        "MBA-1327/MBA-1333: found a duplicate/truncated/rounded grain<->gram or bare \
         kg-scale grain conversion literal outside src/constants.rs -- use \
         ballistics_engine::constants::{{GRAMS_PER_GRAIN, GRAINS_PER_GRAM, GRAINS_TO_KG}} \
         instead:\n{}",
        offenders.join("\n")
    );
}
