"""Optional scientific-plot checks; skip when the figure dependencies are absent."""
import importlib.util
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
DEPENDENCIES = all(importlib.util.find_spec(name) is not None
                   for name in ("matplotlib", "Bio", "dna_features_viewer"))


@unittest.skipUnless(DEPENDENCIES, "Optional figure dependencies are not installed")
class TestPreliminaryFigure(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        spec = importlib.util.spec_from_file_location(
            "plot_pa_virus_figure", ROOT / "workflow/plot_pa_virus_figure.py")
        cls.plot = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.plot)

    def test_inclusive_blast_endpoints_to_viewer_boundaries(self):
        self.assertEqual(self.plot.interval_edges(1, 100), (-0.5, 99.5))
        self.assertEqual(self.plot.interval_edges(100, 1), (99.5, -0.5))

    def test_gc_excludes_ambiguous_bases(self):
        xs, gc = self.plot.gc_windows("ACGTNN", 6, 1)
        self.assertEqual(xs, [2.5])
        self.assertEqual(gc, [50.0])
        self.assertTrue(math.isnan(self.plot.gc_windows("NNNN", 4, 1)[1][0]))

    def test_query_annotation_coordinates_and_categories_match(self):
        query = self.plot.read_record(ROOT / "results/PAvirus.gbk")
        rows = self.plot.read_category_table(ROOT / "results/PAvirus_cds_final_merged_output.tsv")
        features = self.plot.get_query_cds(query, rows)
        self.assertEqual(len(features), 99)
        self.assertEqual(sum(rows[f.qualifiers["locus_tag"][0]]["category"] == "unknown function"
                             for f in features), 73)

    def test_real_hsps_ids_coordinates_and_filter(self):
        path = ROOT / "analysis/PAvirus_vs_L15_blastn.tsv"
        read = self.plot.read_hsps
        args = (path, "PA_virus_provisional", "OQ992559.1", 71984, 71977)
        hsps = read(*args, 1000)
        self.assertEqual(len(hsps), 2)
        self.assertEqual([(h["qstart"], h["qend"], h["sstart"], h["send"]) for h in hsps],
                         [(1, 59118, 12868, 71977), (59118, 71984, 1, 12867)])
        self.assertEqual([h["identity"] for h in hsps], [98.637, 97.365])
        self.assertEqual(len(read(*args, 13000)), 1)
        with self.assertRaises(ValueError):
            read(*args, 60000)
        with self.assertRaises(ValueError):
            read(path, "wrong_query", "OQ992559.1", 71984, 71977, 1000)


if __name__ == "__main__":
    unittest.main()
