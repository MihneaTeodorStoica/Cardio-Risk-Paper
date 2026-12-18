# SPDX-License-Identifier: MIT
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class RunnerTests(unittest.TestCase):
    def test_refuses_nonempty_destination_without_touching_existing_artifacts(self):
        with tempfile.TemporaryDirectory() as work:
            output = Path(work) / 'existing'
            output.mkdir()
            previous = output / 'fidelity.csv'
            previous.write_bytes(b'prior result\n')
            env = dict(os.environ, TMPDIR=work)
            result = subprocess.run([sys.executable, '-m', 'experiments.public_synthetic.run',
                                     'smoke', '--output', str(output)], env=env,
                                    capture_output=True, text=True, check=False)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('must be absent or empty', result.stderr)
            self.assertEqual(list(output.iterdir()), [previous])
            self.assertEqual(previous.read_bytes(), b'prior result\n')
            receipts = list(Path(work).glob('cardio-synthetic-failed-*.log'))
            self.assertEqual(len(receipts), 1)
            self.assertIn('Traceback', receipts[0].read_text())
