import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

import main


class TestR2Experiments(unittest.TestCase):
    def test_both_default_plans_are_r2_and_1000(self):
        for name in ('tsfd', 'zheng'):
            with contextlib.redirect_stdout(io.StringIO()) as stream:
                main.main(['--algorithm', name, '--n', '10'])
            plan = json.loads(stream.getvalue())
            self.assertEqual((plan['g'],plan['r'],plan['diagnosability']), (1,2,31))
            self.assertEqual([p['fault_count'] for p in plan['phases']], [15,31,46,62,77,93])
            self.assertTrue(all(p['trials']==1000 for p in plan['phases']))
            self.assertEqual(plan['timing_source'], 'metrics:1')
            self.assertEqual(plan['timing_trials'],1000)
            with contextlib.redirect_stdout(io.StringIO()) as stream:
                main.main(['--algorithm',name,'--repeats','7'])
            self.assertEqual(json.loads(stream.getvalue())['timing_trials'],7)

    def test_means_and_bound_time_match_raw_trials(self):
        for name in ('tsfd', 'zheng'):
            with tempfile.TemporaryDirectory() as tmp:
                with contextlib.redirect_stdout(io.StringIO()):
                    main.main(['--algorithm',name,'--n','5','--repeats','3',
                               '--sampler','unconditional','--output',tmp,'--execute'])
                folder = Path(tmp)/f'{name}_n5'
                rows = [json.loads(s) for s in (folder/'trials.jsonl').read_text(encoding='utf-8').splitlines()]
                result = json.loads((folder/'summary.json').read_text(encoding='utf-8'))
                self.assertEqual(len(rows),18)  # 六档，每档三次；不额外跑5000次。
                for level in result['metrics']:
                    selected = [x for x in rows if x['phase']=='metrics:'+level['label']]
                    self.assertEqual(level['completed_trials'],3)
                    metrics = [main.rates(x['global']) for x in selected]
                    for rate in ('CDR','FNR'):
                        self.assertAlmostEqual(level['global'][rate],sum(x[rate] for x in metrics)/3)
                timed = [x['diagnosis_ns'] for x in rows if x['fault_count']==11]
                timing = result['timing_at_diagnosability']
                self.assertEqual(timing['completed_trials'],3)
                self.assertAlmostEqual(timing['total_seconds'],sum(timed)/1e9)
                self.assertAlmostEqual(timing['mean_seconds'],sum(timed)/3/1e9)
                self.assertIn('计划3次', (folder/'results.txt').read_text(encoding='utf-8-sig'))


if __name__=='__main__':
    unittest.main()
