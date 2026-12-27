import csv
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import main
import study


class StudyTests(unittest.TestCase):
    def test_intervals(self):
        self.assertEqual(study.wilson(0, 0), ('NA',)*3)
        self.assertAlmostEqual(study.wilson(5000, 5000)[1], .999232298, places=8)
        self.assertEqual(study.bootstrap([1000]*5, 42, 260), (1,1,1))
        self.assertEqual(study.rounded(19,50),10)
        self.assertEqual(study.rounded(154,25),39)

    def test_pair_and_timing(self):
        star = main.StarNetwork(10)
        tree = study.structures(star)['twostep']
        faults = {u for u,_ in tree.branches}
        for reverse in (False, True):
            env = main.PMCEnvironment(tree.graph(), tree.tests, faults, random.Random(7))
            ticks = [0,10,109,110,120,135] if reverse else [0,15,20,30,129,130]
            with patch.object(study, 'perf_counter_ns', side_effect=ticks):
                out, repaired = study.paired(tree,env,reverse)
            self.assertEqual(out['twostep_no_repair'], (None,15))
            self.assertEqual(out['twostep'], (0,11))
            self.assertIn(repaired, faults)

    def test_replay_and_repair_report(self):
        with tempfile.TemporaryDirectory() as folder:
            argv = ['study','--mode','repair','--max-fault','1','--trials','5',
                    '--bootstrap','20','--output',folder,'--no-plot','--execute']
            main.main(argv)
            path = Path(folder)
            with (path/'batches.csv').open(encoding='utf-8-sig') as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows),40)
            self.assertEqual(len({r['seed'] for r in rows}),20)
            self.assertEqual(rows[0]['seed'],rows[1]['seed'])
            with (path/'repair_S10.csv').open(encoding='utf-8-sig') as stream:
                first = next(csv.DictReader(stream))
            self.assertEqual(first['healthy_share'],'NA')
            self.assertEqual(first['trials'],'50')
            data = (path/'summary.csv').read_bytes()
            main.main(argv)
            self.assertEqual(data,(path/'summary.csv').read_bytes())

    def test_healthy_before_repair(self):
        def fake(tree, syndrome, callback):
            if callback is None:
                return None
            tester = tree.branches[0][0]
            return callback({tester})[tester,tree.root]
        with patch.object(study.two,'diagnose',fake):
            tree = study.structures(main.StarNetwork(10))['twostep']
            args = study.argparse.Namespace(seed=23,batches=2,trials=4,bootstrap=15)
            for count, healthy in [(0,8),(154,0)]:
                rows = study.level(args,'count',10,count,'twostep',tree,main.PMCEnvironment)['rows']
                self.assertEqual(rows[0]['undecided'],8)
                self.assertEqual(rows[1]['healthy_repairs'],healthy)
                self.assertEqual(rows[1]['correct'],8)

    def test_five_algorithms_and_guo_limits(self):
        args = study.argparse.Namespace(n=list(range(8,13)),mode='all',common=False,max_fault=None)
        tasks = list(study.jobs(args,main.StarNetwork))
        self.assertEqual(len(tasks),1915)
        self.assertEqual(set(study.LABELS),{'twostep_no_repair','twostep','chen','zhang','guo'})
        for n in args.n:
            star = main.StarNetwork(n)
            jobs = [(m,x,t) for m,k,x,name,t in tasks if k==n and name=='guo']
            self.assertEqual([x for m,x,t in jobs if m=='count'],list(range(len(study.structures(star)["twostep"].graph())+1)))
            self.assertEqual([x for m,x,t in jobs if m=='ratio'],list(range(0,71,5)))
            tree = jobs[0][2]
            graph = tree.graph()
            d = n-1
            self.assertEqual(len(graph),{8:218,9:345,10:514,11:731,12:1002}[n])
            for u in graph:
                self.assertEqual(set(graph[u]),set(star.neighbors(u)) & graph.nodes)
            sample = study.guo_environment(tree.tests)
            faults = set(list(graph)[::5])
            env = sample(graph,tree.tests,faults,random.Random(1))
            for u,v in tree.tests:
                if u not in faults:
                    self.assertEqual(env.syndrome[u,v],int(v in faults))

    def test_shared_chen_zhang(self):
        star = main.StarNetwork(8)
        tree = study.structures(star)['chen']
        env = main.PMCEnvironment(tree.graph(),tree.tests,{star.root},random.Random(1))
        for reverse in (False,True):
            with patch.object(study.zhang,'diagnose',wraps=study.zhang.diagnose) as fn:
                out,_ = study.measure('chen',tree,env,reverse)
                fn.assert_called_once_with(tree,env.syndrome,.5,.5,.5)
                self.assertEqual(set(out),{'chen','zhang'})
