"""Exercise the release CLI with tiny files and offline GitHub/GCS stand-ins."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest


RELEASE = Path(__file__).resolve().parents[1]
VERSION = "1.2.3"
HOSTED = (
    "macos-x86_64",
    "macos-aarch64",
    "linux-x86_64",
    "linux-aarch64",
    "windows-x86_64.exe",
    "freebsd-x86_64",
    "netbsd-x86_64",
    "openbsd-x86_64",
)
BSD = (
    "freebsd-aarch64",
    "netbsd-aarch64",
    "openbsd-aarch64",
    "freebsd-riscv64",
    "netbsd-riscv64",
    "openbsd-riscv64",
)


def write_assets(folder, platforms):
    folder.mkdir(exist_ok=True)
    for platform in platforms:
        name = f"ballistics-{VERSION}-{platform}"
        content = platform.encode()
        (folder / name).write_bytes(content)
        digest = hashlib.sha256(content).hexdigest()
        (folder / (name + ".sha256")).write_text(f"{digest}  {name}\n")
        if platform in BSD:
            record = {"name": name, "sha256": digest, "size_bytes": len(content)}
            test = {"name": "cli-version-and-trajectory-smoke", "status": "passed"}
            (folder / (name + ".provenance.json")).write_text(
                json.dumps({"artifacts": [record], "tests": [test]})
            )


class ReleaseAssetsTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.assets = self.root / "release files"
        write_assets(self.assets, HOSTED + BSD + ("linux-mips64el", "linux-riscv64"))
        self.names = sorted(p.name for p in self.assets.iterdir())
        self.assertEqual(len(self.names), 38)
        self.binary = self.assets / f"ballistics-{VERSION}-linux-x86_64"

    def local(self, *args):
        return subprocess.run(
            [sys.executable, RELEASE / "release_assets.py", "local", VERSION, self.assets, *args],
            capture_output=True,
            text=True,
        )

    def test_full_release(self):
        result = self.local()
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_misnamed_checksum_and_wrong_contents(self):
        checksum = Path(str(self.binary) + ".sha256")
        good = checksum.read_text()
        for bad in (good.replace("x86_64", "aarch64"), good + good, "0" * 64 + good[64:]):
            with self.subTest(bad=bad):
                checksum.write_text(bad)
                result = self.local()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(checksum.name, result.stderr)

    def test_provenance_must_match_its_binary(self):
        first, second, *_ = self.assets.glob("*.provenance.json")
        first.write_bytes(second.read_bytes())
        result = self.local()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(first.name, result.stderr)

    def test_symlink_is_not_an_asset(self):
        outside = self.binary.rename(self.root / "elsewhere")
        self.binary.symlink_to(outside)
        result = self.local()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(self.binary.name, result.stderr)

    def test_unvalidated_build_is_incomplete_even_with_a_matching_digest(self):
        path = next(self.assets.glob("*.provenance.json"))
        data = json.loads(path.read_text())
        for status in ("pending", "failed", None):
            with self.subTest(status=status):
                data["tests"][0]["status"] = status
                path.write_text(json.dumps(data))
                result = self.local()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("runtime test", result.stderr)
                self.assertIn(path.name, result.stderr)

    def test_hosted_tag_and_partial_dispatch(self):
        self.assets = self.root / "downloads"
        self.assets.mkdir()
        write_assets(self.assets / "windows", ("windows-x86_64.exe",))
        result = self.local("--hosted", "windows")
        self.assertEqual(result.returncode, 0, result.stderr)
        all_groups = ("--hosted", "macos,linux,windows,bsd")
        self.assertIn("missing", self.local(*all_groups).stderr)
        for platform in HOSTED:
            if not platform.endswith(".exe"):
                write_assets(self.assets / platform, (platform,))
        result = self.local(*all_groups)
        self.assertEqual(result.returncode, 0, result.stderr)
        write_assets(self.assets / "second-job", ("linux-x86_64",))
        result = self.local(*all_groups)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("duplicate", result.stderr)

    def assemble(self, github=None, gcs=None, existing=False):
        # A closed PATH keeps this test offline even if a stub is missing.
        tools = self.root / "tools"
        tools.mkdir()
        for name in ("bash", "dirname", "mktemp", "rm", "cat"):
            (tools / name).symlink_to(shutil.which(name))
        (tools / "python3").symlink_to(sys.executable)
        for name in ("assemble.sh", "release_assets.py"):
            shutil.copy(RELEASE / name, tools)
        scripts = {
            "extract-notes.sh": "echo notes",
            "gh": """
echo "$1 $2" >> "$HOME/calls"
case "$2" in
  view) cat "$HOME/github" ;;
  create) exit "$EXISTING" ;;
  upload) printf '%s\\n' "$@" > "$HOME/gh-args" ;;
  *) exit 1 ;;
esac
""",
            "gsutil": """
echo "$1" >> "$HOME/calls"
case "$1" in
  ls) cat "$HOME/gcs" ;;
  -m) printf '%s\\n' "$@" > "$HOME/gcs-args" ;;
  *) exit 1 ;;
esac
""",
        }
        for name, script in scripts.items():
            (tools / name).write_text("#!/bin/sh\n" + script + "\n")
            (tools / name).chmod(0o755)
        if github is None:
            github = self.names
        if gcs is None:
            gcs = self.names
        (self.root / "github").write_text("\n".join(github) + "\n")
        prefix = f"gs://ballistics-releases/{VERSION}/"
        (self.root / "gcs").write_text("".join(prefix + n + "\n" for n in gcs))
        return subprocess.run(
            ["tools/assemble.sh", VERSION, self.assets.name],
            cwd=self.root,
            env={"HOME": str(self.root), "PATH": str(tools), "EXISTING": str(int(existing))},
            capture_output=True,
            text=True,
        )

    def test_missing_checksum_with_extra_file_blocks_both_uploads(self):
        Path(str(self.binary) + ".sha256").rename(self.assets / f"ballistics-{VERSION}-extra")
        result = self.assemble()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("missing", result.stderr)
        self.assertIn("unexpected", result.stderr)
        self.assertFalse((self.root / "calls").exists())

    def test_checks_both_destinations_after_upload(self):
        result = self.assemble()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            (self.root / "calls").read_text().splitlines(),
            ["release create", "-m", "release view", "ls"],
        )

    def test_duplicate_at_github_does_not_hide_a_gap(self):
        result = self.assemble(github=self.names[1:] + [self.names[1]])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("GitHub", result.stderr)
        self.assertIn("duplicate", result.stderr)
        self.assertIn("missing", result.stderr)

    def test_existing_release_receives_exactly_the_validated_assets(self):
        result = self.assemble(existing=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        github = (self.root / "gh-args").read_text().splitlines()
        gcs = (self.root / "gcs-args").read_text().splitlines()
        self.assertCountEqual(github[github.index("--clobber") + 1 :], self.names)
        self.assertEqual(gcs[-1], f"gs://ballistics-releases/{VERSION}/")
        self.assertCountEqual(gcs[2:-1], self.names)

    def test_reports_both_incomplete_destinations(self):
        result = self.assemble(github=self.names[1:], gcs=self.names[:-1])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("GitHub: missing", result.stderr)
        self.assertIn("GCS: missing", result.stderr)

    def test_gcs_must_match_the_whole_object_path(self):
        result = self.assemble(gcs=self.names[1:] + ["nested/" + self.names[0]])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("GCS", result.stderr)
        self.assertIn("unexpected", result.stderr)
