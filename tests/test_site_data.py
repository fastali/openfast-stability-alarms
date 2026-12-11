"""Check byte fidelity and regeneration of the GitHub Pages assets."""

import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = {
    f"data/{name}": f"results/{name}"
    for name in ("alarm_rates.csv", "window_scores.csv.gz", "frozen_thresholds.json", "inflow_summary.csv")
} | {
    f"figures/v3_{name}.svg": f"results/analysis/figures/v3_{name}.svg"
    for name in ("transfer", "roc", "seed", "inflow")
}


class SiteDataTest(unittest.TestCase):
    def test_snapshot_and_regenerated_files_match_frozen_artifacts(self):
        with tempfile.TemporaryDirectory() as folder:
            subprocess.run([sys.executable, str(ROOT / "scripts/build_site_data.py"),
                            "--output", folder], check=True)
            output = Path(folder)
            self.assertEqual({str(p.relative_to(output)) for p in output.rglob("*") if p.is_file()}, set(FILES))
            for dest, source in FILES.items():
                with self.subTest(dest=dest):
                    expected = (ROOT / source).read_bytes()
                    self.assertEqual((ROOT / "docs" / dest).read_bytes(), expected)
                    self.assertEqual((output / dest).read_bytes(), expected)

    def test_published_row_counts(self):
        for name, expected in (("alarm_rates.csv", 8304), ("window_scores.csv.gz", 82800),
                               ("inflow_summary.csv", 20)):
            with self.subTest(name=name):
                opener = gzip.open if name.endswith(".gz") else open
                with opener(ROOT / "docs/data" / name, "rt", encoding="utf-8", newline="") as file:
                    self.assertEqual(sum(1 for _ in csv.DictReader(file)), expected)


if __name__ == "__main__":
    unittest.main()
