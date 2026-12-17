"""Exercise release validation without historical simulation arrays."""
import gzip
import shutil
import tempfile
import unittest
from pathlib import Path

from scripts.validate import ROOT, TABLES, validate
from scripts.verify import verify


class ReleaseTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        for name in ('reference', 'figures', 'configs', 'definitions', 'evidence'):
            shutil.copytree(ROOT/name, self.root/name)
        (self.root/'docs').mkdir()
        shutil.copy(ROOT/'docs/archive_checksums.csv', self.root/'docs')
        self.paper = self.root/'build/from_seed/paper'
        self.paper.mkdir(parents=True)
        # Synthetic matching fixture tests the comparator, not scientific reproduction.
        shutil.copy(self.root/'reference/paper_numbers.json', self.paper)
        for name in TABLES:
            source = self.root/'reference/tables'/f'{name}.csv.gz'
            (self.paper/f'{name}.csv').write_bytes(gzip.decompress(source.read_bytes()))

    def test_archive_optional(self):
        self.assertEqual(len(validate(self.root)['tables']), 13)
        with self.assertRaises(FileNotFoundError):
            verify(self.root, archive=True)

    def test_altered_reference_rejected(self):
        (self.root/'reference/paper_numbers.json').write_text('{}')
        with self.assertRaisesRegex(ValueError, 'Checksum mismatch'):
            validate(self.root)

    def test_missing_table_rejected(self):
        validate(self.root)
        (self.paper/'panel_curves.csv').unlink()
        with self.assertRaises(FileNotFoundError):
            validate(self.root)

        import json
        self.assertEqual(json.loads((self.paper/'table_comparison.json').read_text())['status'], 'failed')

    def test_altered_summary_rejected(self):
        import json
        path = self.paper/'paper_numbers.json'
        summary = json.loads(path.read_text())
        summary['benchmark']['threshold'] += 0.01
        path.write_text(json.dumps(summary))
        with self.assertRaises(AssertionError):
            validate(self.root)

    def test_altered_count_rejected(self):
        path = self.paper/'coarse_recovery.csv'
        text = path.read_text()
        self.assertIn(',20,20', text)
        path.write_text(text.replace(',20,20', ',19.99999999,20', 1))
        with self.assertRaises(AssertionError):
            validate(self.root)

    def test_missingness_must_match(self):
        path = self.paper/'benchmark_mapping.csv'
        lines = path.read_text().splitlines()
        row = lines[1].split(',')
        row[3] = ''
        lines[1] = ','.join(row)
        path.write_text('\n'.join(lines) + '\n')
        with self.assertRaisesRegex(ValueError, 'missingness'):
            validate(self.root)

    def test_coarse_rejects_incomplete_coverage(self):
        import json
        from unittest.mock import patch
        import numpy as np
        from workflows import coarse

        out = self.root/'build/from_seed/development_01'
        out.mkdir()
        (out/'completion.json').write_text(json.dumps({
            'population': 1, 'checks': {'extension_port_vs_frozen_observer': {'passed': True}}}))
        (out/'fields').mkdir()
        path = out/'genetics.npz'
        np.savez(path, subsample_order=np.arange(250), genotypes=np.zeros((250, 1)))
        from pipeline.run import digest
        (out/'stages.json').write_text(json.dumps({'genetics': {'files': {'genetics.npz': digest(path)}}}))
        with patch.object(coarse, 'ROOT', self.root):
            with self.assertRaisesRegex(RuntimeError, 'Incomplete or overlapping'):
                coarse.endpoint_population(1)

    def test_demo_uses_only_scientific_sources(self):
        import csv
        import subprocess
        import sys
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ('simulator', 'configs'):
                shutil.copytree(ROOT/name, root/name)
            (root/'scripts').mkdir()
            script = root/'scripts/smoke_simulator.py'
            shutil.copyfile(ROOT/'scripts/smoke_simulator.py', script)
            subprocess.run([sys.executable, str(script)], check=True, capture_output=True)
            demo = root/'build/simulator_smoke'
            with (demo/'measurements.csv').open() as f:
                header, row = csv.reader(f)
            self.assertEqual(len(header), 52)
            self.assertEqual(len(row), len(header))
            self.assertTrue((demo/'development.png').is_file())
