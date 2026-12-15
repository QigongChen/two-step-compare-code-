import unittest
from unittest.mock import patch

import experiment2 as exp
import main


class ExpenseTests(unittest.TestCase):
    def test_repair_is_counted_and_shared_syndrome_is_unchanged(self):
        star = main.StarNetwork(6)
        graph = star.full()
        tree = exp.two.build_star_structure(6, star.root, star.neighbors)
        small = exp.chen.build_star_structure(6, star.root)
        tests = tuple((a,b) for a in graph for b in graph[a])
        faults = set(star.neighbors(star.root))
        faults.update([node for node in graph if node not in tree.graph()][:10])
        snapshots = []

        def environment(*args):
            env = main.PMCEnvironment(*args)
            snapshots.extend([env.syndrome.copy(),env.syndrome])
            return env

        with patch.object(exp.zheng, 'sample_faults', return_value=faults):
            rows = list(exp.trial(star, tuple(graph), tests,
                                  dict(TwoStep=tree, Chen=small, Zhang=small),
                                  environment, 123, 0))
        self.assertEqual(*snapshots)
        by_name = {r['algorithm']:r for r in rows}
        self.assertEqual(by_name['TwoStep']['NR'], 1)
        self.assertEqual(by_name['TwoStep']['NT'], 46)
        self.assertEqual(by_name['TwoStep']['cost'], 56)
        for name, count in zip(exp.METHODS, (46,10,10,3600,3600)):
            row = by_name[name]
            self.assertEqual(row['NT'], count)
            self.assertAlmostEqual(row['total_ms'], count+10*row['NR']+row['DA_ms'])
