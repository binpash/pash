import re
import unittest
from pathlib import Path

README = Path(__file__).resolve().parents[1] / "evaluation" / "benchmarks" / "README.md"


class BenchmarkLinksTest(unittest.TestCase):
    def test_relative_links_exist(self):
        links = re.findall(r"\]\(([^)]*)\)", README.read_text(encoding="utf-8"))
        broken = [
            link for link in links
            if not link.startswith(("http://", "https://", "#", "mailto:"))
            and (not link or not (README.parent / link.split("#")[0]).exists())
        ]
        self.assertEqual(broken, [])


if __name__ == "__main__":
    unittest.main()
