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
            with patch.object(cdr.zhang, 'diagnose', wraps=cdr.zhang.diagnose) as diagnose:
                main.main(args)
                self.assertEqual(diagnose.call_count, 20 * 10)
                for call in diagnose.call_args_list:
                    self.assertEqual(call.args[2:], (0.5, 0.5, 0.5))
            path = Path(folder)/'counts.csv'
            original = path.read_bytes()
            with path.open(encoding='utf-8-sig') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 350)
            for f in range(20):
                a, b, c, d = rows[4*f:4*f+4]
                self.assertEqual(a['target_faulty'], b['target_faulty'])
                self.assertEqual(c['target_faulty'], d['target_faulty'])
                self.assertEqual(float(d['p']), 0.5)
                self.assertEqual(int(a['errors'])-int(b['errors']), int(b['repairs']))
            self.assertEqual(rows[3]['target_faulty'], '0')
            self.assertEqual(rows[79]['target_faulty'], '10')
            self.assertEqual([(int(r['f']), r['algorithm']) for r in rows[80:]],
                             [(f, m) for f in range(20, 155) for m in cdr.METHODS[:2]])
            for row in rows[-2:]:
                self.assertEqual(row['target_faulty'], '10')
                self.assertEqual(row['TN'], '0')
                self.assertEqual(row['FP'], '0')
            with (path.parent/'twostep_no_repair.csv').open(encoding='utf-8-sig') as stream:
                self.assertEqual(list(csv.DictReader(stream)), [
                    dict(r, CDR_percent=str(round(100*float(r['CDR']), 10)))
                    for r in rows if r['algorithm'] == 'twostep_no_repair'])
            with patch.object(cdr, 'level', side_effect=AssertionError):
                main.main(args)
            self.assertEqual(path.read_bytes(), original)
