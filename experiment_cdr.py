"""实验一：固定总故障数，同结构算法共享每次抽样和症状。"""
import argparse
import csv
import hashlib
import json
import random
from pathlib import Path

import chen2025_onestep as chen
import twostep_local as two
import zhang2025_local as zhang

METHODS = ('twostep_no_repair', 'twostep', 'chen', 'zhang')


def paired_two(tree, env):
    first = two.diagnose(tree, env.syndrome, None)
    if first is not None:
        return first, first
    # 仅进入修复时重新调用判定逻辑，沿用原始症状，不重复采集测试。
    full = two.diagnose(tree, env.syndrome,
                        lambda nodes: env.replace_and_test_root(nodes, tree.root))
    return None, full


def paired_small(tree, syndrome, p):
    # 退化先验直接确定状态，避免对零取对数。
    pred = int(p) if p in (0, 1) else zhang.diagnose(tree, syndrome, p, .5, .5)
    return chen.diagnose(tree, syndrome), pred


def level(f, repeats, seed, structures, environment):
    p = f / 19
    groups = []
    for i, tree in enumerate(structures):
        graph = tree.graph()
        groups.append((tree, graph, tuple(graph), tree.tests,
                       random.Random(f'{seed}:{f}:{i}')))
    counts = {m: dict(TP=0, TN=0, FP=0, FN=0, failed=0, failed_faulty=0)
              for m in METHODS}
    repairs = 0
    for _ in range(repeats):
        for i, (tree, graph, nodes, tests, rng) in enumerate(groups):
            faults = set(rng.sample(nodes, f))
            truth = int(tree.root in faults)
            env = environment(graph, tests, faults, rng)
            if i == 0:
                predictions = paired_two(tree, env)
                repairs += predictions[0] is None
            else:
                predictions = paired_small(tree, env.syndrome, p)
            for method, pred in zip(METHODS[2*i:2*i+2], predictions):
                c = counts[method]
                if pred is None:
                    c['failed'] += 1
                    c['failed_faulty'] += truth
                else:
                    c[('TN', 'FP', 'FN', 'TP')[2*truth + pred]] += 1
    rows = []
    for method, c in counts.items():
        correct = c['TP'] + c['TN']
        rows.append(dict(f=f, algorithm=method, trials=repeats,
                         target_faulty=c['TP']+c['FN']+c['failed_faulty'],
                         **c, correct=correct, errors=repeats-correct,
                         CDR=correct/repeats, repairs=repairs if method=='twostep' else 0,
                         retests=repairs if method=='twostep' else 0,
                         p=p if method=='zhang' else None))
    if rows[1]['correct'] - rows[0]['correct'] != repairs:
        raise RuntimeError('Repair consistency check failed')
    return rows


def run_cdr(argv, network, environment):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repeats', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=20261205)
    parser.add_argument('--output', type=Path, default=Path('output/cdr_s10'))
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args(argv)
    if args.repeats < 1:
        parser.error('repeats must be positive')
    base = Path(__file__).parent
    sources = [Path(__file__), base/'main.py', *(Path(m.__file__) for m in (two, chen, zhang))]
    plan = dict(n=10, algorithms=list(METHODS), fault_counts=list(range(20)),
                sampling='uniform without replacement including target',
                p='f/19', p1=.5, p2=.5, repeats=args.repeats, seed=args.seed,
                source_hashes={s.name: hashlib.sha256(s.read_bytes()).hexdigest() for s in sources})
    print(json.dumps(plan, indent=2))
    if not args.execute:
        return
    star = network(10)
    trees = (two.build_star_structure(10, star.root, star.neighbors),
             chen.build_star_structure(10, star.root))
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    config = out/'config.json'
    if config.exists():
        if json.loads(config.read_text(encoding='utf8')) != plan:
            raise ValueError('配置或代码已变更，请使用新的输出目录')
    elif any(out.iterdir()):
        raise ValueError('请使用空输出目录')
    else:
        config.write_text(json.dumps(plan, indent=2), encoding='utf8')
    results, comparison = [], []
    for f in plan['fault_counts']:
        checkpoint = out/f'f{f:02}.json'
        if not checkpoint.exists():
            rows = level(f, args.repeats, args.seed, trees, environment)
            tmp = checkpoint.with_suffix('.tmp')
            tmp.write_text(json.dumps(rows, indent=2), encoding='utf8')
            tmp.replace(checkpoint)
        rows = json.loads(checkpoint.read_text(encoding='utf8'))
        results.extend(rows)
        comparison.append(dict(f=f, **{r['algorithm']: 100*r['CDR'] for r in rows}))
        print(comparison[-1], flush=True)
    for filename, data in [('counts.csv', results), ('cdr_percent.csv', comparison)]:
        with (out/filename).open('w', encoding='utf-8-sig', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
