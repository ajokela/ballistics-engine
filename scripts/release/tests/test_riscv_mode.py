"""Exercise RISC-V host selection without a build or network access."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


BUILD = Path(__file__).resolve().parents[1] / "build-riscv.sh"


class RiscvModeTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "out"
        # Keep real network tools off PATH. Stop at the first connection attempt
        # and log any additional attempts so a silent retry on cross is visible.
        (self.root / "mkdir").symlink_to(shutil.which("mkdir"))
        ssh = self.root / "ssh"
        ssh.write_text("""#!/bin/sh
while [ "$1" = -o ]; do shift 2; done
echo "$1" >> "$HOME/hosts"
exit 1
""")
        ssh.chmod(0o755)

    def build(self, mode):
        env = {
            "HOME": str(self.root),
            "PATH": str(self.root),
            "RISCV_HOST": "native.invalid",
            "CROSS_HOST": "cross.invalid",
        }
        if mode is not None:
            env["RISCV_MODE"] = mode
        return subprocess.run(
            [shutil.which("bash"), str(BUILD), "0.0.0", str(self.out)],
            env=env,
            capture_output=True,
            text=True,
        )

    def test_default_and_explicit_native_stop_after_failed_preflight(self):
        for mode in (None, "native"):
            with self.subTest(mode=mode):
                result = self.build(mode)
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("preflight failed", result.stderr)
                hosts = self.root / "hosts"
                self.assertEqual(hosts.read_text().splitlines(), ["native.invalid"])
                hosts.unlink()

    def test_explicit_cross(self):
        result = self.build("cross")
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual((self.root / "hosts").read_text().splitlines(), ["cross.invalid"])

    def test_bad_modes_fail_before_any_side_effects(self):
        for mode in ("", "natvie", "Cross"):
            with self.subTest(mode=mode):
                result = self.build(mode)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn("RISCV_MODE", result.stderr)
                self.assertFalse(self.out.exists())
                self.assertFalse((self.root / "hosts").exists())
