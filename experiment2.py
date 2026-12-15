"""实验二：共享全网症状的配对比较。"""
import argparse
import csv
import json
import random
import sys
from pathlib import Path
from statistics import mean, median
from time import perf_counter_ns

import networkx as nx
import chen2025_onestep as chen
import liu2026_tsfd_global as liu
import twostep_local as two
import zhang2025_local as zhang
import zheng2026_global as zheng
from experiment_cdr import ZHANG_PRIOR

METHODS = ('TwoStep', 'Chen', 'Zhang', 'Liu', 'Zheng')


def trial(star, nodes, tests, trees, environment, seed, index):
    n, graph = star.n, star.full()
    rng = random.Random(f'{seed}:{n}:{index}')
    count = max(liu.diagnosability(n), zheng.diagnosability(n))
    # Protect a uniformly selected directed edge, independent of the target.
    u = rng.choice(nodes)
    v = rng.choice(tuple(graph[u]))
    faults = zheng.sample_faults(graph, count, rng, protected_component={u, v})
    env = environment(graph, tests, faults, rng)
    full = env.syndrome
    order = list(METHODS)
    rng.shuffle(order)
    for name in order:
        repairs = retest_ns = 0

        def repair(selected):
            nonlocal repairs, retest_ns
            start = perf_counter_ns()
            # Isolated copy of the repair outcome. Healthy tester reads root exactly.
            tester, = selected
            repairs += 1
            result = {(tester, star.root): int(star.root in faults)}
            retest_ns += perf_counter_ns() - start
            return result

        start = perf_counter_ns()
        if name in trees:
            tree = trees[name]
            data = {edge: full[edge] for edge in tree.tests}
            initial = len(data)
        elif name == 'Liu':
            data = {}
            for (a, b), value in full.items():
                if value:
                    data.setdefault(a, []).append(b)
            initial = len(full)
        else:
            data, initial = full, len(full)
        ready = perf_counter_ns()
        if name == 'TwoStep':
            result = two.diagnose(tree, data, repair)
        elif name == 'Chen':
            result = chen.diagnose(tree, data)
        elif name == 'Zhang':
            result = zhang.diagnose(tree, data, ZHANG_PRIOR, .5, .5)
        elif name == 'Liu':
            result = liu.diagnose(graph, data, n)
        else:
            result = zheng.diagnose(graph, data)
        elapsed = perf_counter_ns() - ready - retest_ns
        correct = (result == int(star.root in faults) if name in trees
                   else result.predicted_faulty == faults)
        del result, data
        nt = initial + repairs
        da = elapsed / 1e6
        delay = nt * 1.0 + repairs * 10.0
        yield dict(n=n, trial=index, algorithm=name, nodes=len(nodes), faults=count,
                   protected_edge=f'{u}-{v}', target_faulty=int(star.root in faults),
                   initial=initial, retests=repairs, NT=nt, NR=repairs,
                   cost=nt + 10 * repairs, delay_ms=delay, DA_ms=da,
                   total_ms=delay + da, prep_ms=(ready-start)/1e6, correct=int(correct))


def summarize(rows):
    for n in sorted({r['n'] for r in rows}):
        for name in METHODS:
            group = [r for r in rows if r['n']==n and r['algorithm']==name]
            keys = ('initial','retests','NT','NR','cost','delay_ms','DA_ms','total_ms','prep_ms')
            yield dict(n=n, algorithm=name, nodes=group[0]['nodes'], faults=group[0]['faults'],
                       trials=len(group), repairs=sum(r['NR'] for r in group),
                       median_DA_ms=median(r['DA_ms'] for r in group),
                       **{k:mean(r[k] for r in group) for k in keys})


def run(argv, network, environment):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dims', type=int, nargs='+', default=[6,7,8])
    parser.add_argument('--repeats', type=int, default=30)
    parser.add_argument('--seed', type=int, default=20261205)
    parser.add_argument('--output', type=Path, default=Path('output/exp2'))
    args = parser.parse_args(argv)
    if args.repeats < 1 or len(set(args.dims)) != len(args.dims) or not set(args.dims) <= {6,7,8}:
        parser.error('Use positive repeats and distinct dimensions within 6..8')
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        parser.error('Choose an empty output directory')
    config = dict(dims=args.dims, repeats=args.repeats, seed=args.seed, CT=1, CR=10,
                  DT_ms=1, DR_ms=10, p=ZHANG_PRIOR, g=1, r=2, liu_variant='source',
                  sampler='random protected edge', python=sys.version, networkx=nx.__version__)
    (out/'config.json').write_text(json.dumps(config, indent=2), encoding='utf8')
    rows = []
    with (out/'trials.csv').open('w', encoding='utf-8-sig', newline='') as stream:
        for n in args.dims:
            star = network(n)
            graph = star.full()
            nodes = tuple(graph)
            tests = tuple((a,b) for a in nodes for b in graph[a])
            small = chen.build_star_structure(n, star.root)
            trees = dict(TwoStep=two.build_star_structure(n, star.root, star.neighbors),
                         Chen=small, Zhang=small)
            for i in range(args.repeats):
                batch = list(trial(star, nodes, tests, trees, environment, args.seed, i))
                if not rows:
                    writer = csv.DictWriter(stream, fieldnames=list(batch[0]))
                    writer.writeheader()
                writer.writerows(batch)
                stream.flush()
                rows.extend(batch)
                if (i+1)%5 == 0:
                    print(n, i+1, flush=True)
    summary = list(summarize(rows))
    with (out/'summary.csv').open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
