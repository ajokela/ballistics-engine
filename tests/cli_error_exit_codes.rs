//! A refusal is an error: `-o pdf` on a command whose report has no PDF form prints its refusal
//! and exits 1, never 0 (it used to print the refusal and exit 0, so a script saw success and an
//! empty file). `trajectory --online -o pdf` is refused before the terms prompt and before any
//! request.
//!
//! No test here reaches the network: every run has a private, empty `HOME` (so no saved token
//! or accepted terms), stdin closed, `--offline` where the command has it, and every proxy
//! variable pointed at a closed local port, so a request a regression made would fail on this
//! machine rather than leave it.

use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU32, Ordering};

const BIN: &str = env!("CARGO_BIN_EXE_ballistics");

/// A private, empty `HOME`, so no saved profile, config, token or terms acceptance is read.
fn private_home() -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let dir = std::env::temp_dir().join(format!(
        "bx-error-exit-codes-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

struct Run {
    code: Option<i32>,
    stdout: String,
    stderr: String,
    home: PathBuf,
}

fn run(args: &[&str]) -> Run {
    let home = private_home();
    let mut command = Command::new(BIN);
    command
        .env("HOME", &home)
        .env_remove("NO_PROXY")
        .env_remove("no_proxy")
        .stdin(Stdio::null())
        .args(args);
    for proxy in [
        "ALL_PROXY",
        "all_proxy",
        "HTTPS_PROXY",
        "https_proxy",
        "HTTP_PROXY",
        "http_proxy",
    ] {
        command.env(proxy, "http://127.0.0.1:9");
    }
    let out = command.output().expect("run the CLI");
    Run {
        code: out.status.code(),
        stdout: String::from_utf8(out.stdout).unwrap(),
        stderr: String::from_utf8(out.stderr).unwrap(),
        home,
    }
}

/// A refused run writes nothing to `HOME`: no terms acceptance, config or cache.
fn assert_home_untouched(run: &Run, line: &str) {
    let left_behind: Vec<_> = std::fs::read_dir(&run.home).unwrap().collect();
    assert!(left_behind.is_empty(), "{line}: {left_behind:?}");
}

fn split(line: &str) -> Vec<&str> {
    line.split_whitespace().collect()
}

const NO_PDF_HINT: &str = "Hint: Use --output json, --output csv, or --output table instead.\n";

#[test]
fn every_report_without_a_pdf_form_refuses_pdf_with_exit_1() {
    let cases = [
        (
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100 -o pdf",
            "zero calculation",
        ),
        (
            "zero -v 2700 -b 0.475 -m 168 -d 0.308 --from-angle 0.1 -o pdf",
            "zero calculation",
        ),
        (
            "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8 -o pdf",
            "BC estimation",
        ),
        (
            "generate-bc-segments -b 0.475 -m 168 -d 0.308 -o pdf",
            "BC segment generation",
        ),
        (
            "true-velocity --offline --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308 \
             -o pdf",
            "velocity truing results",
        ),
        (
            "true-velocity --offline --range 300 --measured-drop 1.8 --observed 600:5.1 \
             -b 0.475 -m 168 -d 0.308 -o pdf",
            "velocity truing results",
        ),
        (
            "true-wind --miss 500:12.4 --miss 700:26.8 -v 2700 -b 0.475 -m 168 -d 0.308 \
             --twist-rate 11 -o pdf",
            "wind truing results",
        ),
    ];
    for (line, what) in cases {
        let run = run(&split(line));
        assert_eq!(run.code, Some(1), "{line}: {}", run.stderr);
        assert_eq!(run.stdout, "", "{line}");
        let refusal = format!("Error: PDF output is not supported for {what}.\n{NO_PDF_HINT}");
        assert!(run.stderr.ends_with(&refusal), "{line}: {}", run.stderr);
        assert_home_untouched(&run, line);
    }
}

/// The same lines with a format the report has still succeed, so the exit status above is the
/// refusal's, not the solve's.
#[test]
fn the_same_reports_succeed_in_a_format_they_have() {
    for line in [
        "zero -v 2700 -b 0.475 -m 168 -d 0.308 --target-distance 100 -o json",
        "estimate-bc -v 2700 -m 168 -d 0.308 --data 100,2.1;200,9.4;300,22.8 -o csv",
        "generate-bc-segments -b 0.475 -m 168 -d 0.308 -o table",
        "true-velocity --offline --range 300 --measured-drop 1.8 -b 0.475 -m 168 -d 0.308 -o json",
        "true-velocity --offline --range 300 --measured-drop 1.8 --observed 600:5.1 \
         -b 0.475 -m 168 -d 0.308 -o csv",
    ] {
        let run = run(&split(line));
        assert_eq!(run.code, Some(0), "{line}: {}", run.stderr);
        assert!(!run.stdout.is_empty(), "{line}");
    }
}

/// An API result has no PDF form: refused at once, with exit 1, before the terms prompt (which
/// would fetch the terms) and before any request, so the private `HOME` gets no terms file.
#[cfg(feature = "online")]
#[test]
fn trajectory_online_pdf_is_refused_before_the_terms_prompt_and_any_request() {
    for line in [
        "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --online -o pdf",
        "trajectory -v 2700 -b 0.475 -m 168 -d 0.308 --online --output=pdf",
    ] {
        let run = run(&split(line));
        assert_eq!(run.code, Some(1), "{line}: {}", run.stderr);
        assert_eq!(run.stdout, "", "{line}");
        assert_eq!(
            run.stderr,
            "Error: PDF output is not supported for API trajectory results.\n\
             Hint: Use local calculation (without --online) for PDF dope card generation.\n",
            "{line}"
        );
        assert_home_untouched(&run, line);
    }
}
