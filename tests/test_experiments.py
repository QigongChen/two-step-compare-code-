import contextlib
import io
import json
from pathlib import Path
import random
import tempfile
import unittest

import networkx as nx
import main
import twostep_local as two
import chen2025_onestep as chen
import yang2026_global as yang
import zheng2026_global as zheng


class Tests(unittest.TestCase):
    def test_star_and_local_scopes(self):
        star = main.StarNetwork(10)
        tree = two.build_star_structure(10, star.root, star.neighbors)
        self.assertEqual((len(tree.graph()), tree.diagnosability), (154, 23))
        one = chen.build_star_structure(10, star.root)
        self.assertEqual((len(one.graph()), one.diagnosability), (19, 9))
        self.assertIsNone(star._full)
        small = main.StarNetwork(4).full()
        self.assertEqual((len(small), small.number_of_edges()), (24, 36))
        with self.assertRaises(ValueError):
            star.full()

    def test_twostep_repair_and_bound(self):
        star = main.StarNetwork(10)
        tree = two.build_star_structure(10, star.root, star.neighbors)
        graph = tree.graph()
        first = {x for x, pairs in tree.branches}
        for root_fault in (False, True):
            faults = first | ({star.root} if root_fault else set())
            env = main.PMCEnvironment(graph, tree.tests, faults, random.Random(1))
            for x in first:
                env.syndrome[x, star.root] = 0
            stats = {}
            self.assertEqual(two.diagnose(tree, env.syndrome, env.repair_and_retest, stats), int(root_fault))
            self.assertEqual(stats['repairs'], 1)
            self.assertEqual(len(env.faults), len(faults)-1)
        rng = random.Random(19)
        for count in range(24):
            for _ in range(20):
                faults = set(rng.sample(list(graph), count))
                env = main.PMCEnvironment(graph, tree.tests, faults, rng)
                self.assertEqual(two.diagnose(tree, env.syndrome, env.repair_and_retest), int(star.root in faults))

    def test_chen_paper_example(self):
        structure = chen.build_structure(3, 1, 3)
        syndrome = dict.fromkeys(structure.tests, 0)
        for v, w in structure.type_a[1:]:
            syndrome[v, structure.root] = syndrome[w, v] = 1
        for x in structure.type_c[1:]:
            syndrome[x, structure.root] = 1
        self.assertEqual(chen.diagnose(structure, syndrome), 0)

    def test_yang_certified_and_uncertified(self):
        graph = nx.hypercube_graph(5)
        faults = {(0,0,0,0,0), (1,0,0,0,0)}
        env = main.PMCEnvironment(graph, ((u,v) for u in graph for v in graph[u]), faults, random.Random(1))
        for u, v in env.syndrome:
            if u in faults:
                env.syndrome[u,v] = int(v not in faults)
        result = yang.diagnose(graph, env.syndrome, 1, env.repair_and_retest)
        self.assertEqual(result.stop_reason, 'algorithm2_conditions_not_certified')
        self.assertEqual(len(result.unresolved), 32)
        result = yang.diagnose(graph, env.syndrome, 1, env.repair_and_retest,
            certificate_provider=lambda i,r: yang.Algorithm2Certificate(2,2,12))
        self.assertEqual(result.predicted_faulty, faults)
        self.assertFalse(result.unresolved)

    def test_zheng_directions_internal_conflict_and_termination(self):
        for order in (range(4), reversed(range(4))):
            graph = nx.Graph()
            graph.add_nodes_from(order)
            graph.add_edges_from(((0,1),(1,2),(2,3)))
            syndrome = {(u,v):0 for u in graph for v in graph[u]}
            syndrome[2,1] = 1
            result = zheng.diagnose(graph, syndrome, g=0)
            self.assertEqual(result.predicted_faulty, {0,1})
        graph = nx.complete_graph(3)
        syndrome = {(u,v):0 for u in graph for v in graph[u]}
        self.assertEqual(zheng.diagnose(graph, syndrome).predicted_healthy, set(graph))
        syndrome[0,2] = syndrome[2,0] = 1
        self.assertEqual(zheng.diagnose(graph, syndrome).predicted_faulty, set(graph))

    def test_rates_unknown_and_no_faults(self):
        c = main.rates(dict(TP=1,TN=2,FP=0,FN=1,unknown_faulty=2,unknown_healthy=0))
        self.assertEqual(c['CDR'], .5)
        self.assertEqual(c['FNR'], .25)
        self.assertEqual(c['miss_rate_including_unknown'], .75)
        self.assertIsNone(main.rates({'TN':2})['FNR'])

    def test_main_local_ranges_extra_timing_and_resume(self):
        for name, bound in (('twostep',23), ('chen',9)):
            with tempfile.TemporaryDirectory() as tmp:
                args = ['--algorithm',name,'--fault-start','0','--fault-end','2',
                        '--repeats','2','--timing-repeats','3','--output',tmp,'--execute']
                with contextlib.redirect_stdout(io.StringIO()):
                    main.main(args)
                folder = Path(tmp)/f'{name}_n10'
                summary = json.loads((folder/'summary.json').read_text(encoding='utf-8'))
                self.assertEqual([r['fault_count'] for r in summary['metrics']], [0,1,2])
                self.assertTrue(all(r['completed_trials']==2 for r in summary['metrics']))
                timing = summary['timing_at_diagnosability']
                self.assertEqual((timing['fault_count'], timing['completed_trials']), (bound,3))
                raw = (folder/'trials.jsonl').read_bytes()
                records = [json.loads(s) for s in raw.splitlines()]
                self.assertAlmostEqual(timing['total_seconds'], sum(r['diagnosis_ns'] for r in records if r['phase']=='timing')/1e9)
                with contextlib.redirect_stdout(io.StringIO()):
                    main.main(args)
                self.assertEqual((folder/'trials.jsonl').read_bytes(), raw)
        with self.assertRaises(ValueError), contextlib.redirect_stdout(io.StringIO()):
            main.main(['--algorithm','chen','--fault-end','20'])

    def test_global_plan_and_full_pipeline(self):
        self.assertEqual(yang.diagnosability(10), 725759)
        self.assertEqual(zheng.diagnosability(10), 31)
        with tempfile.TemporaryDirectory() as tmp:
            with contextlib.redirect_stdout(io.StringIO()):
                main.main(['--algorithm','yang','--n','4','--g','1','--repeats','1',
                    '--timing-repeats','1','--sampler','guarded-star','--output',tmp,'--execute'])
            folder=Path(tmp)/'yang_n4'
            summary=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
            self.assertEqual(len(summary['metrics']),6)
            self.assertEqual(summary['timing_at_diagnosability']['completed_trials'],1)
            self.assertTrue(any(x['status']=='sampling_failed' for x in summary['metrics']))
            for row in summary['metrics']:
                if 'global' in row:
                    self.assertEqual(sum(row['global'][k] for k in main.COUNTS),24)


if __name__ == '__main__':
    unittest.main()
