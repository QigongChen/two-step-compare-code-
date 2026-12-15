import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import main


class TestChenZhangRandomTarget(unittest.TestCase):
    def test_default_plans(self):
        for name in ('chen','zhang'):
            with contextlib.redirect_stdout(io.StringIO()) as stream:
                main.main(['--algorithm',name])
            plan=json.loads(stream.getvalue())
            self.assertEqual(plan['population'],19)
            self.assertEqual([x['fault_count'] for x in plan['phases']],list(range(19)))
            self.assertTrue(all(x['trials']==1000 for x in plan['phases']))
            self.assertEqual((plan['timing_source'],plan['timing_trials']),('metrics:9',1000))
            self.assertEqual(plan['target_fault_probability'],.5)
            self.assertTrue(plan['rebuild_structure_each_trial'])
            with self.assertRaises(ValueError), contextlib.redirect_stdout(io.StringIO()):
                main.main(['--algorithm',name,'--fault-end','19'])

    def test_rebuild_protocol_and_time(self):
        for name in ('chen','zhang'):
            with tempfile.TemporaryDirectory() as tmp:
                module=main.ALGORITHMS[name]
                with patch.object(module,'build_star_structure',wraps=module.build_star_structure) as builder:
                    with contextlib.redirect_stdout(io.StringIO()):
                        main.main(['--algorithm',name,'--repeats','3','--output',tmp,'--execute'])
                folder=Path(tmp)/f'{name}_n10'
                rows=[json.loads(s) for s in (folder/'trials.jsonl').read_text(encoding='utf-8').splitlines()]
                self.assertEqual(len(rows),57)
                self.assertEqual(builder.call_count,58)
                self.assertEqual({x['target_faulty_before_diagnosis'] for x in rows if x['fault_count']==0},{True,False})
                for record in rows:
                    self.assertEqual(record['actual_total_fault_count'],record['fault_count']+int(record['target_faulty_before_diagnosis']))
                    self.assertEqual(record['tree_node_count'],19)
                    self.assertEqual(record['diagnosis_ns'],record['construction_ns']+record['decision_ns'])
                    self.assertGreater(record['construction_ns'],0)
                    self.assertEqual(record['repairs'],0)
                result=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
                self.assertEqual(len(result['metrics']),19)
                self.assertTrue(all(x['completed_trials']==3 for x in result['metrics']))
                timed=[x for x in rows if x['fault_count']==9]
                timing=result['timing_at_diagnosability']
                self.assertEqual(timing['completed_trials'],3)
                self.assertAlmostEqual(timing['total_seconds'],sum(x['diagnosis_ns'] for x in timed)/1e9)
                self.assertAlmostEqual(timing['mean_seconds'],sum(x['diagnosis_ns'] for x in timed)/3/1e9)
                self.assertAlmostEqual(timing['total_seconds'],timing['construction_total_seconds']+timing['decision_total_seconds'])


if __name__=='__main__':
    unittest.main()
