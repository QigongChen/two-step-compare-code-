import csv
import io
import random
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import main
import experiment_cdr as cdr


class CdrTests(unittest.TestCase):
    def test_required_repair(self):
        star = main.StarNetwork(10)
        tree = cdr.two.build_star_structure(10, star.root, star.neighbors)
        for truth in (0, 1):
            faults = {x for x, _ in tree.branches}
            if truth:
                faults.add(tree.root)
            env = main.PMCEnvironment(tree.graph(), tree.tests, faults, random.Random(2))
            with patch.object(env, 'test', wraps=env.test) as test:
                self.assertEqual(cdr.paired_two(tree, env), (None, truth))
                test.assert_called_once()
                self.assertEqual(test.call_args.args[1], tree.root)
                self.assertNotIn(test.call_args.args[0], env.faults)

    def test_cdr_and_resume(self):
        with tempfile.TemporaryDirectory() as folder, redirect_stdout(io.StringIO()):
            args = ['cdr', '--repeats', '10', '--execute', '--output', folder]
            main.main(args)
            path = Path(folder)/'counts.csv'
            original = path.read_bytes()
            with path.open(encoding='utf-8-sig') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 80)
            for f in range(20):
                a, b, c, d = rows[4*f:4*f+4]
                self.assertEqual(a['target_faulty'], b['target_faulty'])
                self.assertEqual(c['target_faulty'], d['target_faulty'])
                self.assertEqual(float(d['p']), f/19)
                self.assertEqual(int(a['errors'])-int(b['errors']), int(b['repairs']))
            self.assertEqual(rows[3]['target_faulty'], '0')
            self.assertEqual(rows[-1]['target_faulty'], '10')
            self.assertEqual(rows[-1]['correct'], '10')
            with patch.object(cdr, 'level', side_effect=AssertionError):
                main.main(args)
            self.assertEqual(path.read_bytes(), original)
