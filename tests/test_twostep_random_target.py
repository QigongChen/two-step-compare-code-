import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import main
import twostep_local


class TestRandomTargetTwostep(unittest.TestCase):
    def test_default_plan(self):
        with contextlib.redirect_stdout(io.StringIO()) as stream:
            main.main(['--algorithm','twostep'])
        plan=json.loads(stream.getvalue())
        self.assertEqual([p['fault_count'] for p in plan['phases']],list(range(51)))
        self.assertTrue(all(p['trials']==1000 for p in plan['phases']))
        self.assertEqual(plan['target_fault_probability'],.5)
        self.assertEqual(plan['population'],154)
        self.assertEqual(plan['timing_source'],'metrics:23')
        self.assertEqual(plan['timing_trials'],1000)
        self.assertTrue(plan['rebuild_structure_each_trial'])

    def test_full_range_records_rebuilds_and_statistics(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch.object(twostep_local,'build_star_structure',wraps=twostep_local.build_star_structure) as builder:
                with contextlib.redirect_stdout(io.StringIO()):
                    main.main(['--algorithm','twostep','--fault-end','50','--repeats','4','--output',tmp,'--execute'])
            folder=Path(tmp)/'twostep_n10'
            raw=[json.loads(line) for line in (folder/'trials.jsonl').read_text(encoding='utf-8').splitlines()]
            self.assertEqual(len(raw),204)
            self.assertEqual(builder.call_count,len(raw)+1) # 计划验证一次；正式每次都重建。
            result=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
            self.assertEqual(len(result['metrics']),51)
            self.assertEqual({x['target_faulty_before_diagnosis'] for x in raw if x['fault_count']==0},{True,False})
            for record in raw:
                self.assertEqual(record['actual_total_fault_count'],record['fault_count']+int(record['target_faulty_before_diagnosis']))
                self.assertEqual(record['diagnosis_ns'],record['construction_ns']+record['decision_ns'])
                self.assertGreater(record['construction_ns'],0)
                self.assertEqual(record['repaired_node_count'],len(set(record['repaired_nodes'])))
                self.assertNotIn('123456789a',record['repaired_nodes'])
                self.assertEqual(record['repaired_node_fraction'],record['repaired_node_count']/154)
                self.assertEqual(record['repair_triggered'],record['repaired_node_count']>0)
            for row in result['metrics']:
                selected=[x for x in raw if x['fault_count']==row['fault_count']]
                s=row['repair_statistics']
                total=sum(x['repaired_node_count'] for x in selected)
                self.assertEqual(s['total_repaired_nodes'],total)
                self.assertEqual(s['mean_repaired_nodes'],total/4)
                self.assertAlmostEqual(s['mean_repaired_node_fraction'],total/(4*154))
                self.assertEqual(s['repair_trigger_rate'],sum(x['repair_triggered'] for x in selected)/4)
            timed=[x for x in raw if x['fault_count']==23]
            timing=result['timing_at_diagnosability']
            self.assertEqual(timing['completed_trials'],4)
            self.assertAlmostEqual(timing['total_seconds'],sum(x['diagnosis_ns'] for x in timed)/1e9)
            self.assertAlmostEqual(timing['mean_seconds'],sum(x['diagnosis_ns'] for x in timed)/4/1e9)


if __name__=='__main__':
    unittest.main()
