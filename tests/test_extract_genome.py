import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DOCX = ROOT / "data" / "original_gap_filled_genome.docx"
REFERENCE_FASTA = ROOT / "data" / "PA_virus_provisional.fasta"
MODULE_PATH = ROOT / "workflow" / "extract_genome.py"

spec = importlib.util.spec_from_file_location("extract_genome", MODULE_PATH)
extract_genome = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract_genome)


class ExtractGenomeTests(unittest.TestCase):
    def test_extraction_matches_reference_and_metadata(self):
        result = extract_genome.extract(DOCX)
        reference = REFERENCE_FASTA.read_text(encoding="ascii")
        expected_sequence = "".join(reference.splitlines()[1:])

        self.assertEqual(result["sequence"], expected_sequence)
        self.assertEqual(result["length_nt"], 71984)
        self.assertEqual(result["length_nt"], len(expected_sequence))
        self.assertEqual(result["green_highlight_intervals"], [
            [43796, 43880],
            [44475, 44576],
            [45830, 45946],
            [71958, 71984],
        ])
        self.assertEqual(result["sequence_sha256"], hashlib.sha256(
            expected_sequence.encode("ascii")
        ).hexdigest())
        self.assertEqual(sum(result["base_counts"].values()), 71984)
        self.assertEqual(result["base_counts"], {
            base: expected_sequence.count(base) for base in "ACGT"
        })

    def test_cli_fasta_is_exact_reference_and_report_has_requested_fields(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            fasta = directory / "out.fasta"
            report = directory / "report.json"
            subprocess.run(
                [
                    sys.executable,
                    str(MODULE_PATH),
                    str(DOCX),
                    "--fasta",
                    str(fasta),
                    "--report",
                    str(report),
                ],
                check=True,
                cwd=ROOT,
            )
            self.assertEqual(fasta.read_text(encoding="ascii"),
                             REFERENCE_FASTA.read_text(encoding="ascii"))
            metadata = json.loads(report.read_text(encoding="utf-8"))
            self.assertEqual(set(metadata), {
                "docx_sha256",
                "sequence_sha256",
                "length_nt",
                "base_counts",
                "green_highlight_intervals",
            })
            self.assertEqual(metadata["length_nt"], 71984)
            self.assertEqual(metadata["green_highlight_intervals"], [
                [43796, 43880], [44475, 44576], [45830, 45946], [71958, 71984]
            ])


if __name__ == "__main__":
    unittest.main()
