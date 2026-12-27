"""新版实验一、三。输入为各结构内固定数量的均匀随机故障。"""
import argparse
import csv
import hashlib
import json
import platform
import random
import sys
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import networkx as nx
import chen2025_onestep as chen
import guo2025_local as guo
import zhang2025_local as zhang
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from types import SimpleNamespace
import twostep_local as two

LABELS = {'twostep_no_repair': 'Two-step (no repair)', 'twostep': 'Two-step',
          'chen': 'Chen (2025)', 'zhang': 'Zhang (2025)', 'guo': 'Guo (2025)'}
COLORS = dict(zip(LABELS, ['#e38418', '#1267aa', '#178562', '#9b4d98', '#b43942']))


def wilson(k, n):
    if not n:
        return ('NA',) * 3
    p, z = k / n, 1.959963984540054
    scale = 1 + z*z/n
    center = (p + z*z/(2*n)) / scale
    half = z * ((p*(1-p) + z*z/(4*n))/n)**0.5 / scale
    return p, 0 if not k else center-half, 1 if k == n else center+half


def bootstrap(ns, seed, repeats):
    """Percentile bootstrap of the sample mean; output in microseconds."""
    values = np.asarray(ns, dtype=float) / 1000
    rng = np.random.default_rng(seed)
    means = np.empty(repeats)
    for i in range(0, repeats, 256):
        chunk = means[i:i+256]
        indices = rng.integers(len(values), size=(len(chunk), len(values)), dtype=np.int32)
        chunk[:] = values[indices].mean(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return float(values.mean()), float(lo), float(hi)


def seed_for(*parts):
    return int.from_bytes(hashlib.sha256(repr(parts).encode()).digest()[:8], 'big')


def rounded(size, percent):
    return (size * percent + 50) // 100


def structures(star):
    n, root = star.n, star.root
    return {'twostep': two.build_star_structure(n, root, star.neighbors),
            'chen': chen.build_star_structure(n, root),
            'guo': guo.build_star_structure(star)}


def paired(tree, env, reverse):
    # Keep the original syndrome available even when the full method runs first.
    initial = env.syndrome.copy()
    repaired = None
    excluded = 0

    def replace(nodes):
        nonlocal repaired, excluded
        start = perf_counter_ns()
        repaired, = nodes
        result = env.replace_and_test_root(nodes, tree.root)
        excluded = perf_counter_ns() - start
        return result

    def full():
        start = perf_counter_ns()
        pred = two.diagnose(tree, env.syndrome, replace)
        return pred, perf_counter_ns() - start - excluded

    def partial():
        start = perf_counter_ns()
        pred = two.diagnose(tree, initial, None)
        return pred, perf_counter_ns() - start

    if reverse:
        b, a = full(), partial()
    else:
        a, b = partial(), full()
    if (a[0] is None) != (repaired is not None) or (a[0] is not None and a[0] != b[0]):
        raise RuntimeError('Inconsistent first-stage diagnosis')
    return {'twostep_no_repair': a, 'twostep': b}, repaired


def measure(method, tree, env, reverse):
    if method == 'twostep':
        return paired(tree, env, reverse)
    syndrome = env.syndrome
    if method == 'chen':
        # Both methods use exactly the same tree and syndrome.
        predictions = {}
        for m in (('zhang','chen') if reverse else ('chen','zhang')):
            if m == 'zhang':
                start = perf_counter_ns()
                pred = zhang.diagnose(tree, syndrome, .5, .5, .5)
            else:
                start = perf_counter_ns()
                pred = chen.diagnose(tree, syndrome)
            elapsed = perf_counter_ns() - start
            predictions[m] = pred, elapsed
        return predictions, None
    if method != 'guo':
        raise ValueError(method)
    start = perf_counter_ns()
    pred = guo.diagnose(tree, syndrome)
    elapsed = perf_counter_ns() - start
    return {method: (pred, elapsed)}, None


def guo_environment(tests):
    # Generate the same PMC law on a large tree, updating only affected edges.
    zeros = dict.fromkeys(tests, 0)
    incoming = {}
    outgoing = {}
    for edge in tests:
        u, v = edge
        incoming.setdefault(v, []).append(edge)
        outgoing[u] = edge

    def sample(graph, edges, faults, rng):
        syndrome = zeros.copy()
        for v in faults:
            for edge in incoming.get(v, ()):
                syndrome[edge] = 1
        for u in sorted(faults):
            if u in outgoing:
                syndrome[outgoing[u]] = rng.getrandbits(1)
        return SimpleNamespace(syndrome=syndrome)
    return sample


def interval(row, key, values):
    for suffix, value in zip(('', '_lo', '_hi'), values):
        row[key+suffix] = value


def level(args, mode, n, x, name, tree, environment):
    graph, tests = tree.graph(), tree.tests
    nodes = tuple(graph)
    if name == "guo":
        environment = guo_environment(tests)
    f = x if mode == 'count' else rounded(len(nodes), x)
    key = args.seed, mode, n, x, name
    methods = {'twostep': ('twostep_no_repair','twostep'), 'chen': ('chen','zhang'), 'guo': ('guo',)}[name]
    times = {m: [] for m in methods}
    batches = []
    total = args.batches * args.trials
    # Warm up separately without consuming a seed or trial from the measured sample.
    warm = random.Random(seed_for(*key, 'warmup'))
    for i in range(4):
        env = environment(graph, tests, set(warm.sample(nodes, f)), warm)
        measure(name, tree, env, i % 2)
    for batch in range(args.batches):
        seed = seed_for(*key, batch)
        rng = random.Random(seed)
        correct = dict.fromkeys(methods, 0)
        repairs = healthy = positives = 0
        for i in range(args.trials):
            faults = set(rng.sample(nodes, f))
            truth = int(tree.root in faults)
            positives += truth
            env = environment(graph, tests, faults, rng)
            outcomes, repaired = measure(name, tree, env, (i+batch) % 2)
            if repaired is not None:
                repairs += 1
                healthy += repaired not in faults
            for m, (pred, ns) in outcomes.items():
                correct[m] += pred == truth
                times[m].append(ns)
        for m in methods:
            batches.append(dict(mode=mode, n=n, x=x, f=f, algorithm=m, batch=batch+1,
                                seed=str(seed), trials=args.trials, target_faulty=positives,
                                correct=correct[m], repairs=repairs if m == 'twostep' else 0,
                                healthy_repairs=healthy if m == 'twostep' else 0))
    rows = []
    for m in methods:
        group = [b for b in batches if b['algorithm'] == m]
        row = dict(mode=mode, n=n, algorithm=m, x=x, size=len(nodes), f=f,
                   actual_pct=100*f/len(nodes), bound=tree.diagnosability if m in ('chen','twostep') else 'NA',
                   trials=total)
        for field in ('target_faulty', 'correct', 'repairs', 'healthy_repairs'):
            row[field] = sum(b[field] for b in group)
        row['undecided'] = sum(b['repairs'] for b in batches) if m == 'twostep_no_repair' else 0
        interval(row, 'cdr', wilson(row['correct'], total))
        interval(row, 'mean_us', bootstrap(times[m], seed_for(*key, m, 'bootstrap'), args.bootstrap))
        rows.append(row)
    return dict(rows=rows, batches=batches, runtime_ns=times)


def repair_rows(rows):
    result = []
    for r in rows:
        if r['mode'] == 'count' and r['algorithm'] == 'twostep' and r['n'] == 10:
            record = {k: r[k] for k in ('n','f','trials','repairs','healthy_repairs')}
            interval(record, 'repair_rate', wilson(r['repairs'], r['trials']))
            interval(record, 'healthy_share', wilson(r['healthy_repairs'], r['repairs']))
            result.append(record)
    return result


def write_csv(path, rows):
    tmp = path.with_suffix('.csv.tmp')
    with tmp.open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def plot(output, rows, repairs):
    import os
    os.environ.setdefault("MPLCONFIGDIR", str((output/".mpl").resolve()))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    def line(ax, data, x, y, label, color, scale):
        xx = [r[x] for r in data]
        def series(suffix):
            return [np.nan if r[y+suffix] == 'NA' else scale*r[y+suffix] for r in data]
        ax.plot(xx, series(''), color=color, label=label, marker='.', ms=3)
        ax.fill_between(xx, series('_lo'), series('_hi'), color=color, alpha=.16)
        ax.grid(alpha=.18)

    for mode, n in sorted({(r['mode'],r['n']) for r in rows}):
        fig, (a,b) = plt.subplots(2, sharex=True, figsize=(9,7), layout='constrained')
        for m, label in LABELS.items():
            data = [r for r in rows if (r['mode'],r['n'],r['algorithm']) == (mode,n,m)]
            if not data:
                continue
            bound = data[0]['bound']
            if mode == 'count' and bound != 'NA' and data[0]['x'] <= bound <= data[-1]['x']:
                a.axvline(bound, color=COLORS[m], ls='--', lw=1)
                label += f' (t={bound}' + (', conditional)' if m == 'guo' else ')')
            line(a,data,'x','cdr',label,COLORS[m],100)
            line(b,data,'x','mean_us',label,COLORS[m],1)
        a.legend(ncol=2, fontsize=9)
        a.set(title=f'S{n}   /   Uniform faults within each structure', ylabel='(a) CDR (%) — Wilson 95% CI')
        b.set(ylabel='(b) Mean runtime (μs) — Bootstrap 95% CI',
              xlabel='Number of faulty nodes' if mode == 'count' else 'Requested faulty node ratio (%)')
        fig.savefig(output/f'{mode}_S{n}.png', dpi=220)
        plt.close(fig)
    if repairs:
        fig, axes = plt.subplots(2, sharex=True, figsize=(9,6), layout='constrained')
        for ax, key, label in zip(axes, ('repair_rate','healthy_share'), ('Repair trigger (%)','Healthy among repaired (%)')):
            line(ax,repairs,'f',key,label,'#1267aa',100)
            ax.set_ylabel(label)
        axes[0].set_title('S10   /   Repairs with Wilson 95% CI')
        axes[1].set_xlabel('Number of faulty nodes (gaps indicate no repairs)')
        fig.savefig(output/'repair_S10.png',dpi=220)
        plt.close(fig)


def jobs(args, network):
    for n in sorted(set(args.n)):
        if args.mode == 'repair' and n != 10:
            continue
        trees = structures(network(n))
        if args.mode != 'ratio':
            stop = min(len(t.graph()) for t in trees.values()) if args.common else None
            for name, tree in trees.items():
                if args.mode == 'repair' and name != 'twostep':
                    continue
                size = len(tree.graph())
                end = min(size, stop if stop is not None else size,
                          args.max_fault if args.max_fault is not None else size)
                if name == 'guo':
                    end = min(end, len(trees['twostep'].graph()))
                for f in range(end+1):
                    yield 'count', n, f, name, tree
        if args.mode in ('all','ratio'):
            for name, tree in trees.items():
                for pct in range(0,71,5):
                    yield 'ratio', n, pct, name, tree


@lru_cache(maxsize=5)
def worker_trees(n):
    from main import StarNetwork
    return structures(StarNetwork(n))


def compute(job):
    from main import PMCEnvironment
    args, mode, n, x, name, path = job
    data = level(args, mode, n, x, name, worker_trees(n)[name], PMCEnvironment)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data), encoding='utf8')
    tmp.replace(path)


def run(argv, network, environment):
    p = argparse.ArgumentParser(description='实验一和三。默认仅预览。')
    p.add_argument('--mode', choices=['all','count','ratio','repair'], default='all')
    p.add_argument('--n', type=int, choices=range(8,13), nargs='+', default=list(range(8,13)))
    p.add_argument('--max-fault', type=int, help='仅限制按数量抽样的档位')
    p.add_argument('--common', action='store_true', help='仅比较各结构共有的故障数量范围')
    p.add_argument('--seed', type=int, default=20261224)
    p.add_argument('--batches', type=int, default=10)
    p.add_argument('--trials', type=int, default=500, help='每个种子试验次数')
    p.add_argument('--bootstrap', type=int, default=10000)
    p.add_argument('--output', type=Path, default=Path('output/study_L5_70'))
    p.add_argument('--execute', action='store_true')
    p.add_argument('--no-plot', action='store_true')
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--strict-guo', action='store_true',
                   help='连固定起点也禁止共享邻居。完整星图第二层存在必然冲突，将报告冲突并停止。')
    args = p.parse_args(argv)
    if min(args.batches,args.trials,args.bootstrap,args.workers) < 1 or (args.max_fault or 0) < 0:
        p.error('重复次数须为正，故障数非负')
    if args.mode == 'repair' and (10 not in args.n or args.common):
        p.error('实验三仅适用于 S10，请勿使用 --common')
    if args.mode != 'repair':
        if args.strict_guo:
            guo.build_star_structure(network(args.n[0]), strict=True)
        print('Guo h=1, ceil(L/5): only fixed path starts may share neighbors. Uniform fault sampling.')
    tasks = list(jobs(args,network))
    print(f'{args.mode}: {len(tasks)} 个结构档位，每档 {args.batches} × {args.trials} 次，'
          f'Bootstrap {args.bootstrap} 次。输出 {args.output}')
    if not args.execute:
        print('仅预览；添加 --execute 正式运行。')
        return
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    cache = output/'levels'
    config = {k:v for k,v in vars(args).items() if k not in ('output','execute','no_plot')}
    config.update(guo_path_nodes={str(n):guo.path_nodes(n-1) for n in args.n},
                  guo_neighbors='fixed_start_pairs_only', fault_sampling='uniform_without_replacement_including_root',
                  guo_h=1, guo_max_count={str(n):len(tree.graph()) for mode,n,x,name,tree in tasks
                                if name=='twostep' and x==0}, ratio_max_pct=70, zhang_prior=0.5, python=sys.version, system=platform.platform(), numpy=np.__version__,
                  networkx=nx.__version__, source={
                      src.name:hashlib.sha256(src.read_bytes()).hexdigest()
                      for src in [Path(__file__), Path(__file__).with_name('main.py'),
                                  Path(two.__file__),Path(chen.__file__),Path(zhang.__file__),Path(guo.__file__)]})
    manifest = output/'config.json'
    if manifest.exists():
        if json.loads(manifest.read_text(encoding='utf8')) != config:
            p.error('配置或代码不同，请指定新的 --output 目录')
    elif any(output.iterdir()):
        p.error('为保护已有数据，请指定空目录')
    else:
        manifest.write_text(json.dumps(config, indent=2),encoding='utf8')
    cache.mkdir(exist_ok=True)
    if args.workers > 1:
        pending = []
        for mode,n,x,name,tree in tasks:
            path = cache/f'{mode}_{n}_{name}_{x}.json'
            if not path.exists():
                pending.append((args,mode,n,x,name,path))
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for j,_ in enumerate(pool.map(compute, pending), 1):
                if j % 20 == 0:
                    print(f'Computed {j}/{len(pending)}',flush=True)
    rows, batches = [], []
    for i, (mode,n,x,name,tree) in enumerate(tasks,1):
        path = cache/f'{mode}_{n}_{name}_{x}.json'
        if path.exists():
            data = json.loads(path.read_text(encoding='utf8'))
        else:
            data = level(args, mode,n,x,name,tree,environment)
            tmp = path.with_suffix('.tmp')
            tmp.write_text(json.dumps(data),encoding='utf8')
            tmp.replace(path)
        rows.extend(data['rows'])
        batches.extend(data['batches'])
        if i % 20 == 0 or i == len(tasks):
            print(f'{i}/{len(tasks)}',flush=True)
    write_csv(output/'summary.csv',rows)
    write_csv(output/'batches.csv',batches)
    repairs = repair_rows(rows)
    if repairs:
        write_csv(output/'repair_S10.csv',repairs)
    if not args.no_plot:
        plot(output,rows,repairs)
