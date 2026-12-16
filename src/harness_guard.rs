//! Keeps the test suite off the network and out of the user's home directory.
//!
//! Cargo puts `CARGO_BIN_EXE_ballistics` in the environment of every integration test and
//! benchmark of this package it runs, and every `ballistics` process such a test spawns inherits
//! it. `cargo run`, an installed binary and an app that embeds the library never have it. The
//! library's own unit tests, which Cargo does not mark, count too (`cfg(test)`). Under the
//! harness:
//!
//! - [`check_url`] refuses every host but loopback, so a test reaches a mock server it started
//!   and nothing else: no live service, no Terms of Service download, no BC table download;
//! - [`home_dir`] and [`cache_dir`] answer only for a directory inside the temp dir, so a test
//!   that did not give the CLI a private `HOME` reads none of the user's `~/.ballistics`
//!   (credentials, Terms of Service acceptance, profiles, fonts) and writes nothing there;
//! - `credentials::load_token` (with the `online` feature) ignores `BALLISTICS_API_TOKEN`, so
//!   the only token a test can send is one it wrote into its own private home.
//!
//! `tests/harness_guard.rs` fails if Cargo stops setting the variable, so the guard cannot lapse
//! unnoticed.

use std::net::IpAddr;
use std::path::{Path, PathBuf};

/// The variable Cargo sets for this package's integration tests and benchmarks.
const HARNESS_VARIABLE: &str = "CARGO_BIN_EXE_ballistics";

/// Whether this process runs under this package's test harness, or was spawned by it.
pub fn under_test_harness() -> bool {
    cfg!(test) || std::env::var_os(HARNESS_VARIABLE).is_some()
}

/// The user's home directory, as [`dirs::home_dir`] gives it. Under the test harness, only a
/// home inside the temp dir is given: any other is the user's own.
pub fn home_dir() -> Option<PathBuf> {
    home_dir_or_reason().ok()
}

/// [`home_dir`], or why there is none, for a refusal to print.
pub fn home_dir_or_reason() -> Result<PathBuf, String> {
    let home = dirs::home_dir().ok_or_else(|| "Could not determine home directory".to_string())?;
    if under_test_harness() && !inside_temp_dir(&home) {
        return Err(format!(
            "under the test harness the home directory must be a private one inside the temp \
             dir, and HOME is {}; give the command a temporary HOME",
            home.display()
        ));
    }
    Ok(home)
}

/// The user's cache directory, as [`dirs::cache_dir`] gives it, under the same rule as
/// [`home_dir`].
pub fn cache_dir() -> Option<PathBuf> {
    dirs::cache_dir().filter(|dir| !under_test_harness() || inside_temp_dir(dir))
}

/// Refuses `url` under the test harness unless its host is loopback (`localhost`, `127.0.0.0/8`
/// or `::1`). Outside the harness every URL passes.
pub fn check_url(url: &str) -> Result<(), String> {
    if !under_test_harness() {
        return Ok(());
    }
    let host = url_host(url);
    if is_loopback(host) {
        Ok(())
    } else {
        Err(format!(
            "refusing to contact '{host}' under the test harness: a test may reach only a \
             loopback server it started (give the command --api-url http://127.0.0.1:PORT)"
        ))
    }
}

/// The host of `url`: the authority after the scheme, without user info or port.
fn url_host(url: &str) -> &str {
    let rest = url.split_once("://").map_or(url, |(_, rest)| rest);
    let authority = rest.split(['/', '?', '#']).next().unwrap_or_default();
    let host_port = authority
        .rsplit_once('@')
        .map_or(authority, |(_, host)| host);
    if let Some(bracketed) = host_port.strip_prefix('[') {
        return bracketed.split(']').next().unwrap_or_default();
    }
    host_port.split(':').next().unwrap_or_default()
}

fn is_loopback(host: &str) -> bool {
    host.eq_ignore_ascii_case("localhost")
        || host
            .parse::<IpAddr>()
            .is_ok_and(|address| address.is_loopback())
}

/// Whether `path` lies inside [`std::env::temp_dir`], compared as given and canonicalized (on
/// macOS the temp dir is reached through the `/var` symlink).
fn inside_temp_dir(path: &Path) -> bool {
    let temp = std::env::temp_dir();
    let roots = [temp.canonicalize().ok(), Some(temp)];
    let paths = [path.canonicalize().ok(), Some(path.to_path_buf())];
    roots.iter().flatten().any(|root| {
        paths
            .iter()
            .flatten()
            .any(|candidate| candidate.starts_with(root))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The library's own unit tests, which Cargo does not mark, are under the harness too.
    #[test]
    fn this_unit_test_build_counts_as_the_harness() {
        assert!(under_test_harness());
        assert!(check_url("https://example.com/").is_err());
    }

    #[test]
    fn the_host_is_read_from_every_url_shape() {
        for (url, host) in [
            ("http://127.0.0.1:8080/v1/true-velocity", "127.0.0.1"),
            ("https://ballistics.rs/terms.txt", "ballistics.rs"),
            ("http://localhost", "localhost"),
            ("http://[::1]:9/x", "::1"),
            ("http://user:pass@127.0.0.1:9/", "127.0.0.1"),
            ("http://127.0.0.1.example.com/", "127.0.0.1.example.com"),
            ("http://example.com?next=http://127.0.0.1", "example.com"),
            ("127.0.0.1:9", "127.0.0.1"),
        ] {
            assert_eq!(url_host(url), host, "{url}");
        }
    }

    #[test]
    fn only_loopback_hosts_count_as_loopback() {
        for host in ["127.0.0.1", "127.1.2.3", "::1", "localhost", "LOCALHOST"] {
            assert!(is_loopback(host), "{host}");
        }
        for host in [
            "ballistics.rs",
            "192.0.2.1",
            "0.0.0.0",
            "127.0.0.1.example.com",
            "localhost.example.com",
            "",
        ] {
            assert!(!is_loopback(host), "{host}");
        }
    }

    #[test]
    fn a_path_inside_the_temp_dir_is_inside_it_and_others_are_not() {
        let temp = std::env::temp_dir();
        assert!(inside_temp_dir(&temp.join("a-home-that-does-not-exist")));
        assert!(inside_temp_dir(&temp));
        assert!(!inside_temp_dir(Path::new("/nonexistent-ballistics-home")));
    }
}
