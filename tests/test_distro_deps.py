import os
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REQUIRED = {"autoconf", "automake", "libtool"}


class DistroDepsTest(unittest.TestCase):
    def packages(self, distro):
        with tempfile.TemporaryDirectory() as folder:
            for name, output in (("lsb_release", distro), ("uname", "Linux")):
                fake = Path(folder) / name
                fake.write_text(f"#!/bin/sh\necho {output}\n")
                fake.chmod(0o755)
            environment = dict(os.environ, PATH=folder + os.pathsep + os.environ["PATH"], REPO_ROOT=str(ROOT))
            result = subprocess.run(
                ["bash", str(ROOT / "scripts" / "distro-deps.sh"), "-s"],
                env=environment, capture_output=True, text=True, check=True,
            )
        return set(result.stdout.split())

    def test_libdash_build_tools_are_listed_for_every_distro(self):
        for distro in ("Ubuntu", "Debian", "Fedora", "Arch", "FreeBSD"):
            with self.subTest(distro=distro):
                self.assertLessEqual(REQUIRED, self.packages(distro))


if __name__ == "__main__":
    unittest.main()
