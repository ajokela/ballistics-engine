"""Verify release assets locally and at both download destinations."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys


HOSTED = {
    "macos": ("macos-aarch64", "macos-x86_64"),
    "linux": ("linux-aarch64", "linux-x86_64"),
    "windows": ("windows-x86_64.exe",),
    "bsd": ("freebsd-x86_64", "netbsd-x86_64", "openbsd-x86_64"),
}
BSD_FLEET = {
    f"{os}-{arch}" for os in ("freebsd", "netbsd", "openbsd") for arch in ("aarch64", "riscv64")
}


def manifest(version, hosted=None):
    """Only the six fleet BSD targets have provenance sidecars."""
    groups = HOSTED if hosted is None else {g.strip().lower() for g in hosted.split(",")}
    unknown = set(groups) - HOSTED.keys()
    if unknown:
        raise ValueError(f"unknown hosted platform groups: {sorted(unknown)}")
    platforms = {p for group in groups for p in HOSTED[group]}
    if hosted is None:
        platforms.update(BSD_FLEET, ("linux-riscv64", "linux-mips64el"))
    names = set()
    for platform in platforms:
        binary = f"ballistics-{version}-{platform}"
        names.update((binary, binary + ".sha256"))
        if platform in BSD_FLEET:
            names.add(binary + ".provenance.json")
    return names


def check_names(source, expected, names):
    counts = Counter(names)
    problems = []
    for label, items in (
        ("missing", expected - counts.keys()),
        ("unexpected", counts.keys() - expected),
        ("duplicate", {name for name, count in counts.items() if count > 1}),
    ):
        if items:
            problems.append(f"{label}: {', '.join(sorted(items))}")
    if problems:
        raise ValueError(f"{source}: " + "; ".join(problems))


def check_provenance(path, binary, digest):
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except ValueError as exc:
        raise ValueError(f"invalid provenance in {path}: {exc}") from exc
    artifacts = data.get("artifacts") if isinstance(data, dict) else None
    required = {"name": binary.name, "sha256": digest, "size_bytes": binary.stat().st_size}
    if not (
        isinstance(artifacts, list)
        and len(artifacts) == 1
        and isinstance(artifacts[0], dict)
        and required.items() <= artifacts[0].items()
    ):
        raise ValueError(f"provenance does not match binary: {path}")
    # Cross-builds write the correct digest before the runtime test runs.
    tests = data.get("tests")
    if not isinstance(tests, list) or [
        test.get("status")
        for test in tests
        if isinstance(test, dict) and test.get("name") == "cli-version-and-trajectory-smoke"
    ] != ["passed"]:
        raise ValueError(f"missing or unsuccessful runtime test: {path}")


def check_local(directory, expected, hosted):
    paths = []
    for entry in directory.iterdir():
        if hosted:
            # download-artifact creates one directory per job. Flattening
            # these directories first would silently overwrite duplicates.
            if entry.is_symlink() or not entry.is_dir():
                raise ValueError(f"expected artifact directory: {entry}")
            paths.extend(entry.iterdir())
        else:
            paths.append(entry)
    check_names(directory, expected, [p.name for p in paths])
    for path in paths:
        if path.is_symlink() or not path.is_file() or not path.stat().st_size:
            raise ValueError(f"expected a nonempty regular file: {path}")

    files = {p.name: p for p in paths}
    for name in sorted(expected):
        if name.endswith((".sha256", ".provenance.json")):
            continue
        binary = files[name]
        digest = hashlib.sha256(binary.read_bytes()).hexdigest()
        # Compare the entire record, including the exact bare filename. Never
        # follow a path supplied by a checksum file or accept a second record.
        record = files[name + ".sha256"].read_text(encoding="ascii").splitlines()
        if record != [f"{digest}  {name}"]:
            raise ValueError(f"checksum or filename mismatch: {name}.sha256")
        provenance = files.get(name + ".provenance.json")
        if provenance:
            check_provenance(provenance, binary, digest)
    print(f"ok   {directory}: verified {len(expected)} release files")


def check_remote(version, expected):
    prefix = f"gs://ballistics-releases/{version}/"
    gh = ["gh", "release", "view", f"v{version}", "--repo", "ajokela/ballistics-engine"]
    issues = []
    for source, command, names in (
        ("GitHub", gh + ["--json", "assets", "--jq", ".assets[].name"], expected),
        ("GCS", ["gsutil", "ls", prefix], {prefix + n for n in expected}),
    ):
        try:
            output = subprocess.check_output(command, text=True)
            check_names(source, names, output.splitlines())
        except (OSError, subprocess.CalledProcessError) as exc:
            issues.append(f"{source} listing failed: {exc}")
        except ValueError as exc:
            issues.append(str(exc))
        else:
            print(f"ok   {source}: matched all {len(names)} release filenames")
    if issues:
        raise ValueError("\n".join(issues))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    local = actions.add_parser("local", help="check files and their contents before upload")
    local.add_argument("version")
    local.add_argument("directory", type=Path)
    local.add_argument("--hosted", help="comma-separated hosted groups from the release workflow")
    remote = actions.add_parser("remote", help="check GitHub and GCS listings after upload")
    remote.add_argument("version")
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+(?:-[A-Za-z0-9.-]+)?", args.version):
        parser.error("expected a release version such as 0.54.0")
    if args.action == "local":
        check_local(args.directory, manifest(args.version, args.hosted), args.hosted is not None)
    else:
        check_remote(args.version, manifest(args.version))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"FAIL release assets: {exc}")
