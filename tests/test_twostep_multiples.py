import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

import main


class TestTwostepMultiples(unittest.TestCase):
    def test_plan(self):
        with contextlib.redirect_stdout(io.StringIO()) as stream:
            main.main(['--algorithm','twostep','--local-range-mode','multiples'])
        plan=json.loads(stream.getvalue())
        self.assertEqual([p['fault_count'] for p in plan['phases']],[11,23,34,46,57,69])
        self.assertEqual([p['label'] for p in plan['phases']],['0.5','1','1.5','2','2.5','3'])
        self.assertTrue(all(p['trials']==1000 for p in plan['phases']))
        self.assertEqual((plan['timing_source'],plan['timing_trials']),('metrics:1',1000))
        with self.assertRaises(ValueError),contextlib.redirect_stdout(io.StringIO()):
            main.main(['--algorithm','twostep','--local-range-mode','multiples','--fault-end','50'])
        with self.assertRaises(ValueError),contextlib.redirect_stdout(io.StringIO()):
            main.main(['--algorithm','chen','--local-range-mode','multiples'])

    def test_metrics_timing_and_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            args=['--algorithm','twostep','--local-range-mode','multiples','--repeats','4','--output',tmp,'--execute']
            with contextlib.redirect_stdout(io.StringIO()):
                main.main(args)
            folder=Path(tmp)/'twostep_n10'
            result=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
            raw=(folder/'trials.jsonl').read_bytes()
            trials=[json.loads(x) for x in raw.splitlines()]
            self.assertEqual(len(trials),24)
            for row in result['metrics']:
                selected=[x for x in trials if x['phase']=='metrics:'+row['label']]
                counts=row['target']
                self.assertEqual(row['completed_trials'],4)
                self.assertEqual(counts['CDR'],sum(x['target']['TP']+x['target']['TN'] for x in selected)/4)
                actual=sum(x['target_faulty_before_diagnosis'] for x in selected)
                self.assertEqual(counts['FNR'],sum(x['target']['FN'] for x in selected)/actual if actual else None)
            timing=result['timing_at_diagnosability']
            measured=[x['diagnosis_ns'] for x in trials if x['fault_count']==23]
            self.assertEqual(timing['completed_trials'],4)
            self.assertAlmostEqual(timing['total_seconds'],sum(measured)/1e9)
            with contextlib.redirect_stdout(io.StringIO()):
                main.main(args)
            self.assertEqual((folder/'trials.jsonl').read_bytes(),raw)


if __name__=='__main__':
    unittest.main()
