"""Optional L15 reference figure provenance tests."""
from collections import Counter
import hashlib
import importlib.util
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
DEPENDENCIES = all(importlib.util.find_spec(name) is not None
                   for name in ("matplotlib", "Bio", "dna_features_viewer"))


@unittest.skipUnless(DEPENDENCIES, "Optional figure dependencies are not installed")
class TestL15Circular(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(ROOT / "workflow"))
        spec = importlib.util.spec_from_file_location("plot_l15_circular", ROOT / "workflow/plot_l15_circular.py")
        cls.plot = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.plot)

    def test_source_is_published_reference(self):
        from Bio import SeqIO

        record = self.plot.read_record(ROOT / "data/reference_Pseudomonas_phage_L15_OQ992559.1.gbk")
        fasta = SeqIO.read(ROOT / "data/reference_Pseudomonas_phage_L15_OQ992559.1.fasta", "fasta")
        self.assertEqual(record.id, "OQ992559.1")
        self.assertEqual(len(record.seq), 71977)
        self.assertEqual(record.annotations.get("topology"), "linear")
        self.assertEqual(sum(f.type == "CDS" for f in record.features), 89)
        self.assertEqual(str(fasta.seq).upper(), str(record.seq).upper())
        digest = hashlib.sha256(str(record.seq).upper().encode("ascii")).hexdigest()
        self.assertEqual(digest, "d94f7a4448ca1d8a3c4ab4b04cdc4416dccd59f2b11d8851f549e448de451bea")

    def test_pharokka_uses_reference_sequence_and_consistent_cds(self):
        source = self.plot.read_record(ROOT / "data/reference_Pseudomonas_phage_L15_OQ992559.1.gbk")
        annotated = self.plot.read_record(ROOT / "results_L15/L15.gbk")
        rows = self.plot.read_category_table(ROOT / "results_L15/L15_cds_final_merged_output.tsv")
        self.assertEqual(str(annotated.seq).upper(), str(source.seq).upper())
        features = self.plot.get_query_cds(annotated, rows)
        self.assertEqual(len(features), len(rows))
        self.assertEqual(len(features), 99)
        self.assertEqual(Counter(row["category"] for row in rows.values())["unknown function"], 73)
        self.assertTrue(set(self.plot.CALLOUTS).issubset(rows))
        for tag, (_, expected) in self.plot.CALLOUTS.items():
            self.assertEqual(rows[tag]["annot"], expected)


if __name__ == "__main__":
    unittest.main()
