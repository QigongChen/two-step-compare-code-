"""精确MAP与全结构联合分布穷举对照；验证实验接入和续跑。"""
import contextlib
import io
from itertools import product
import json
from math import log
from pathlib import Path
import tempfile
import unittest

import main
import zhang2025_local as zhang


class ZhangTests(unittest.TestCase):
    def test_exact_map_against_full_joint_enumeration(self):
        for a, b in ((2, 0), (0, 1), (1, 1)):
            tree = zhang.build_structure(a, b, 0)
            nodes = tuple(tree.graph())
            for p, p1, p2 in ((.01, .5, .5), (.2, .3, .8)):
                for outcomes in product((0, 1), repeat=len(tree.tests)):
                    syndrome = dict(zip(tree.tests, outcomes))
                    joint = [0.0, 0.0]
                    for bits in product((0, 1), repeat=len(nodes)):
                        state = dict(zip(nodes, bits))
                        mass = p**sum(bits) * (1-p)**(len(nodes)-sum(bits))
                        for (tester, target), outcome in syndrome.items():
                            positive = (p2 if state[target] else p1) if state[tester] else state[target]
                            mass *= positive if outcome else 1-positive
                        joint[state[tree.root]] += mass
                    expected = log(joint[0]) - log(joint[1])
                    actual = zhang.log_posterior_odds(tree, syndrome, p, p1, p2)
                    self.assertAlmostEqual(actual, expected, places=10)
                    if abs(expected) > 1e-10:
                        self.assertEqual(zhang.diagnose(tree, syndrome, p, p1, p2), int(expected < 0))

    def test_star_shape_and_validation(self):
        star = main.StarNetwork(10)
        tree = zhang.build_star_structure(10, star.root)
        self.assertEqual((len(tree.graph()), len(tree.tests), tree.parameters), (19, 18, (9, 0, 0)))
        for tester, target in tree.tests:
            self.assertIn(target, star.neighbors(tester))
        self.assertIsNone(star._full)
        syndrome = dict.fromkeys(tree.tests, 0)
        self.assertEqual(zhang.diagnose(tree, syndrome), 0)
        with self.assertRaises(ValueError):
            zhang.diagnose(tree, syndrome, p=0)
        with self.assertRaises(ValueError):
            zhang.diagnose(tree, {})
        with self.assertRaises(ValueError):
            zhang.diagnose(zhang.build_structure(0, 0, 1), {})

    def test_fixed_count_pipeline_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            argv = ['--algorithm', 'zhang', '--fault-end', '18', '--repeats', '3',
                    '--output', tmp, '--execute']
            with contextlib.redirect_stdout(io.StringIO()):
                main.main(argv)
            folder = Path(tmp)/'zhang_n10'
            plan = json.loads((folder/'config.json').read_text(encoding='utf-8'))
            self.assertEqual(plan['zhang_prior_p'], .01)
            self.assertEqual(plan['zhang_test_p1'], .5)
            self.assertEqual(plan['population'], 19)
            self.assertFalse(plan['bound_condition_enforced'])
            self.assertIn('chen2025_onestep.py', plan['source_hashes'])
            result = json.loads((folder/'summary.json').read_text(encoding='utf-8'))
            self.assertEqual(len(result['metrics']), 19)
            self.assertEqual(result['timing_at_diagnosability']['completed_trials'], 3)
            self.assertEqual(result['metrics'][0]['target']['FNR'], 0)
            self.assertTrue(all(row['completed_trials']==3 and 'global' not in row for row in result['metrics']))
            raw = (folder/'trials.jsonl').read_bytes()
            self.assertTrue(all(row['repairs']==0 for row in map(json.loads, raw.splitlines())))
            with contextlib.redirect_stdout(io.StringIO()):
                main.main(argv)
            self.assertEqual((folder/'trials.jsonl').read_bytes(), raw)
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(ValueError):
            main.main(['--algorithm', 'zhang', '--fault-end', '20'])


if __name__ == '__main__':
    unittest.main()
