//! Every install one-liner the repository prints pipes the installer script into `sh`.
//!
//! The download site's bare domain serves its HTML download page, to curl as to a browser, so a
//! one-liner that fetches the domain and pipes it into `sh` runs HTML. The GitHub release notes
//! printed exactly that for a while. The installer is the site's `/install.sh` (POSIX sh, so `sh`
//! and not `bash`: the BSDs ship no bash). This reads every file that prints the command: the
//! docs, the release workflow that writes the notes, and the browser terminal's hint.

const FILES: &[(&str, &str)] = &[
    ("README.md", include_str!("../README.md")),
    ("CLI_USAGE.md", include_str!("../CLI_USAGE.md")),
    ("CHANGELOG.md", include_str!("../CHANGELOG.md")),
    ("README-npm.md", include_str!("../README-npm.md")),
    (
        ".github/workflows/build-and-release.yml",
        include_str!("../.github/workflows/build-and-release.yml"),
    ),
    (
        "src/terminal_commands.rs",
        include_str!("../src/terminal_commands.rs"),
    ),
];

#[test]
fn every_install_one_liner_pipes_the_installer_script() {
    let mut piped = 0;
    for (file, text) in FILES {
        for (at, _) in text.match_indices("| sh") {
            let before = text[..at].trim_end();
            let url = before
                .rsplit([' ', '(', '`', '"'])
                .next()
                .unwrap_or_default();
            if !url.contains("ballistics.zip") {
                continue;
            }
            piped += 1;
            assert_eq!(
                url, "https://ballistics.zip/install.sh",
                "{file}: an install one-liner pipes {url:?} into sh"
            );
            // The whole command, read across a Rust string's `\` line continuation.
            let command = before.replace('\\', " ");
            let command: Vec<&str> = command.split_whitespace().collect();
            assert!(
                command.join(" ").ends_with(
                    "curl --proto '=https' --tlsv1.2 -sSf https://ballistics.zip/install.sh"
                ),
                "{file}: {}",
                command[command.len().saturating_sub(8)..].join(" ")
            );
        }
    }
    assert!(piped >= 4, "only {piped} install one-liners found");
}
