"""Optional coordinate tests for the preliminary open-circle figure."""
import importlib.util
import math
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
DEPENDENCIES = all(importlib.util.find_spec(name) is not None
                   for name in ("matplotlib", "Bio", "dna_features_viewer"))


@unittest.skipUnless(DEPENDENCIES, "Optional figure dependencies are not installed")
class TestCircularFigure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(ROOT / "workflow"))
        spec = importlib.util.spec_from_file_location(
            "plot_pa_virus_circular", ROOT / "workflow/plot_pa_virus_circular.py")
        cls.plot = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.plot)

    def test_sequence_endpoints_remain_distinct(self):
        start = self.plot.angle_at(0, 71984, 18)
        end = self.plot.angle_at(71984, 71984, 18)
        self.assertAlmostEqual(math.degrees(start - end), 342)
        self.assertNotEqual(self.plot.xy(0, 1, 71984, 18),
                            self.plot.xy(71984, 1, 71984, 18))
        with self.assertRaises(ValueError):
            self.plot.angle_at(71985, 71984, 18)

    def test_arrow_tips_match_predicted_strand_boundaries(self):
        start, end, length, gap = 100, 500, 71984, 18
        middle = (0.9 + 1.0) / 2
        plus = self.plot.gene_polygon(start, end, 1, 0.9, 1.0, length, gap)
        minus = self.plot.gene_polygon(start, end, -1, 0.9, 1.0, length, gap)
        self.assertIn(self.plot.xy(end, middle, length, gap), plus)
        self.assertEqual(minus[-1], self.plot.xy(start, middle, length, gap))
        with self.assertRaises(ValueError):
            self.plot.gene_polygon(-1, end, 1, 0.9, 1.0, length, gap)
        with self.assertRaises(ValueError):
            self.plot.gene_polygon(start, end, 0, 0.9, 1.0, length, gap)

    def test_gc_windows_do_not_wrap_sequence_ends(self):
        import plot_pa_virus_figure as core
        record = core.read_record(ROOT / "results/PAvirus.gbk")
        positions, values = core.gc_windows(str(record.seq), 1000, 250)
        self.assertEqual(len(values), 284)
        self.assertEqual(positions[-1] + 0.5, 71250)
        self.assertLess(positions[-1] + 0.5, len(record.seq))


if __name__ == "__main__":
    unittest.main()
