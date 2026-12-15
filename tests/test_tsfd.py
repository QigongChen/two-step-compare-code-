from collections import Counter
import contextlib
import io
import json
from pathlib import Path
import random
import tempfile
import unittest

import networkx as nx
import main
import liu2026_tsfd_global as tsfd


def author_reference(graph, sym, n):
    """固定提交TSFD.py及tool.py的列表语义，用于核对集合优化没有改变结果。"""
    counts = Counter([item for targets in sym.values() for item in targets])
    candidates = [key for key, count in counts.items() if count >= n-3]
    for element in candidates[:]:
        zeros = list(graph.neighbors(element))
        ones = sym.get(element, [])
        for neighbor in ones:
            zeros.remove(neighbor)
        if all(x in candidates for x in ones) and all(x not in candidates for x in zeros):
            candidates.remove(element)
    return set(candidates)


class TestTSFD(unittest.TestCase):
    def test_sparse_symptoms_match_common_pmc(self):
        graph = main.StarNetwork(5).full()
        tests = tuple((u,v) for u in graph for v in graph[u])
        faults = set(list(graph)[:20])
        dense = main.PMCEnvironment(graph, tests, faults, random.Random(7))
        sparse = main.PMCEnvironment(graph, tests, faults, random.Random(7), sparse=True)
        expected = {}
        for (u,v), value in dense.syndrome.items():
            if value:
                expected.setdefault(u, []).append(v)
        self.assertEqual(sparse.syndrome, expected)

    def test_matches_author_reference_and_preserves_inputs(self):
        graph = main.StarNetwork(5).full()
        rng = random.Random(6)
        for count in (0,1,10,24,60,120):
            for _ in range(20):
                faults = set(rng.sample(list(graph), count))
                env = main.PMCEnvironment(graph, ((u,v) for u in graph for v in graph[u]), faults, rng, sparse=True)
                before = {k:list(v) for k,v in env.syndrome.items()}
                result = tsfd.diagnose(graph, env.syndrome, 5)
                self.assertEqual(result.predicted_faulty, author_reference(graph, before, 5))
                self.assertEqual(env.syndrome, before)
                self.assertFalse(result.predicted_faulty & result.predicted_healthy)
                self.assertEqual(result.predicted_faulty | result.predicted_healthy, set(graph))

    def test_variant_and_dynamic_order(self):
        graph = nx.path_graph(['A','B','C'])
        sym = {'A':['B'], 'B':['A']}
        self.assertEqual(tsfd.diagnose(graph,sym,5,'source').predicted_faulty,set())
        self.assertEqual(tsfd.diagnose(graph,sym,5,'paper').predicted_faulty,{'A'})
        reversed_sym = {'B':['A'], 'A':['B']}
        self.assertEqual(tsfd.diagnose(graph,reversed_sym,5,'paper').predicted_faulty,{'B'})
        with self.assertRaises(ValueError):
            tsfd.diagnose(graph,{'A':['C']},5)

    def test_plan_and_main_pipeline(self):
        self.assertEqual(tsfd.diagnosability(10),31)
        self.assertEqual(tsfd.diagnosability(10,r=3),45)
        self.assertEqual(tsfd.diagnosability(10,r=2),31)
        with self.assertRaises(ValueError):
            tsfd.diagnosability(10,h=2)
        with tempfile.TemporaryDirectory() as tmp:
            args=['--algorithm','tsfd','--n','6','--repeats','1','--timing-repeats','1','--output',tmp,'--execute']
            with contextlib.redirect_stdout(io.StringIO()):
                main.main(args)
            output=Path(tmp)/'tsfd_n6'
            config=json.loads((output/'config.json').read_text(encoding='utf-8'))
            self.assertEqual((config['r'],config['diagnosability'],config['tsfd_candidate_threshold']),(2,15,3))
            self.assertEqual(config['sampler'],'source-conditional')
            self.assertFalse(config['bound_condition_enforced'])
            result=json.loads((output/'summary.json').read_text(encoding='utf-8'))
            self.assertEqual([x['fault_count'] for x in result['metrics']],[7,15,22,30,37,45])
            for row in result['metrics']:
                self.assertEqual(row['completed_trials'],1)
                self.assertEqual(row['global']['coverage'],1)
                self.assertEqual(sum(row['global'][k] for k in main.COUNTS),720)
            self.assertEqual(result['timing_at_diagnosability']['completed_trials'],1)


if __name__=='__main__':
    unittest.main()
