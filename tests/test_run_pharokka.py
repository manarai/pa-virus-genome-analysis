"""Exercise wrapper safety, version gating and exact arguments using stub tools."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
WRAPPER = ROOT / 'workflow' / 'run_pharokka.sh'


class WrapperTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.bin = self.root / 'bin'
        self.bin.mkdir()
        self.fasta = self.root / 'input.fasta'
        self.fasta.write_text('>example\nACGT\n')
        self.database = self.root / 'database'
        self.database.mkdir()
        self.output = self.root / 'output'
        self.args_file = self.root / 'captured_args'
        self.tool('pharokka', '#!/bin/sh\nif [ "$1" = "--version" ]; then echo "${PHAROKKA_VERSION:-pharokka v1.10.1}"; else printf "%s\\n" "$@" > "$CAPTURE_ARGS"; fi\n')
        self.tool('mmseqs', '#!/bin/sh\necho "${MMSEQS_VERSION:-18.8cc5c}"\n')
        self.env = os.environ.copy()
        self.env.update(PATH=str(self.bin) + os.pathsep + self.env['PATH'], CAPTURE_ARGS=str(self.args_file))

    def tearDown(self):
        self.temp.cleanup()

    def tool(self, name, content):
        path = self.bin / name
        path.write_text(content)
        path.chmod(0o755)

    def run_wrapper(self):
        return subprocess.run(['bash', str(WRAPPER), str(self.fasta), str(self.database), str(self.output)],
                              env=self.env, text=True, capture_output=True)

    def test_exact_full_run_arguments(self):
        result = self.run_wrapper()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.args_file.read_text().splitlines(),
                         ['run', '-i', str(self.fasta), '-d', str(self.database), '-o', str(self.output),
                          '-t', '4', '-p', 'PAvirus', '-l', 'PAVTMP'])

    def test_existing_output_is_not_overwritten(self):
        self.output.mkdir()
        sentinel = self.output / 'keep'
        sentinel.write_text('unchanged')
        result = self.run_wrapper()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('output already exists', result.stderr)
        self.assertEqual(sentinel.read_text(), 'unchanged')
        self.assertFalse(self.args_file.exists())

    def test_wrong_tool_versions_are_rejected(self):
        for key, value in [('PHAROKKA_VERSION', 'pharokka v1.9.0'), ('MMSEQS_VERSION', '20.ae60e')]:
            with self.subTest(tool=key):
                self.env[key] = value
                result = self.run_wrapper()
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('expected', result.stderr)
                self.assertFalse(self.args_file.exists())
                del self.env[key]


if __name__ == '__main__':
    unittest.main()
