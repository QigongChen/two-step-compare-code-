"""唯一实验入口：星图、故障设置、症状采集、算法调用、指标及计时。"""
import argparse
from collections import Counter
from decimal import Decimal
import hashlib
from itertools import permutations
import json
from math import factorial
from pathlib import Path
import random
from time import perf_counter_ns

import networkx as nx
import twostep_local
import chen2025_onestep
import zhang2025_local
import yang2026_global
import zheng2026_global
import liu2026_tsfd_global

ALGORITHMS = {'twostep': twostep_local, 'chen': chen2025_onestep, 'zhang': zhang2025_local,
              'yang': yang2026_global, 'zheng': zheng2026_global, 'tsfd': liu2026_tsfd_global}
DEFAULT_N = 10
DEFAULT_TRIALS = 5000
ALGORITHM_TRIALS = {'twostep': 1000, 'chen': 1000, 'zhang': 1000, 'tsfd': 1000, 'zheng': 1000}
DIAGNOSABILITY_FACTORS = ('0.5', '1', '1.5', '2', '2.5', '3')
COUNTS = ('TP', 'TN', 'FP', 'FN', 'unknown_faulty', 'unknown_healthy')


class StarNetwork:
    def __init__(self, n, max_nodes=100000):
        if not 3 <= n <= 35:
            raise ValueError('3<=n<=35 required')
        self.n, self.max_nodes = n, max_nodes
        self.root = ''.join(str(i) if i < 10 else chr(i+87) for i in range(1, n+1))
        self._full = None

    @staticmethod
    def neighbors(node):
        return tuple(node[i]+node[1:i]+node[0]+node[i+1:] for i in range(1, len(node)))

    def full(self):
        if factorial(self.n) > self.max_nodes:
            raise ValueError(f'完整S{self.n}有{factorial(self.n)}节点，超过--max-nodes限制')
        if self._full is None:
            graph = nx.Graph()
            for p in permutations(self.root):
                u = ''.join(p)
                graph.add_node(u)
                graph.add_edges_from((u, v) for v in self.neighbors(u) if u < v)
            self._full = graph
        return self._full


class PMCEnvironment:
    """真值只在仿真环境中；算法接收症状、修复回调，不接收故障集合。"""
    def __init__(self, graph, tests, faults, rng, sparse=False):
        self.graph, self.faults, self.rng = graph, set(faults), rng
        self.sparse = sparse
        if sparse:
            self.syndrome = {}
            for u, v in tests:
                if self.test(u, v) == 1:
                    self.syndrome.setdefault(u, []).append(v)
        else:
            self.syndrome = {(u, v): self.test(u, v) for u, v in tests}

    def test(self, tester, target):
        return self.rng.randint(0, 1) if tester in self.faults else int(target in self.faults)

    def replace_and_test_root(self, nodes, root):
        """实验一仅替换一个邻居，重新测试一次目标。"""
        tester, = nodes
        edge = tester, root
        if edge not in self.syndrome:
            raise ValueError('Missing initial test to root')
        self.faults.discard(tester)
        self.syndrome[edge] = self.test(*edge)
        return {edge: self.syndrome[edge]}

    def repair_and_retest(self, nodes):
        if self.sparse:
            raise ValueError('Sparse TSFD symptoms do not support repair callbacks')
        self.faults.difference_update(nodes)
        edges = {(a, b) for u in nodes for v in self.graph[u]
                 for a, b in ((u, v), (v, u)) if (a, b) in self.syndrome}
        updates = {edge: self.test(*edge) for edge in sorted(edges)}
        self.syndrome.update(updates)
        return updates


def score(nodes, faults, healthy, faulty):
    nodes, faults = set(nodes), set(faults)
    unknown = nodes - healthy - faulty
    return {'TP': len(nodes & faults & faulty), 'TN': len((nodes-faults) & healthy),
            'FP': len((nodes-faults) & faulty), 'FN': len(nodes & faults & healthy),
            'unknown_faulty': len(unknown & faults), 'unknown_healthy': len(unknown-faults)}


def rates(counts):
    c = {key: counts.get(key, 0) for key in COUNTS}
    total = sum(c.values())
    actual = c['TP'] + c['FN'] + c['unknown_faulty']
    return {**c, 'correct_count': c['TP']+c['TN'],
            'CDR': (c['TP']+c['TN'])/total if total else None,
            'FNR': c['FN']/actual if actual else None,
            'miss_rate_including_unknown': (c['FN']+c['unknown_faulty'])/actual if actual else None,
            'coverage': 1-(c['unknown_faulty']+c['unknown_healthy'])/total if total else None}


def make_plan(name, args, network):
    local = name in ('twostep', 'chen', 'zhang')
    r = args.r if args.r is not None else 2
    metric_trials = args.repeats if args.repeats is not None else ALGORITHM_TRIALS.get(name, DEFAULT_TRIALS)
    timing_trials = args.timing_repeats if args.timing_repeats is not None else metric_trials
    sampler = args.sampler or ('source-conditional' if name == 'tsfd' else 'conditional')
    structure = None
    if local:
        degree = args.t if args.t is not None else args.n-1
        if name == 'twostep':
            structure = twostep_local.build_star_structure(args.n, network.root, network.neighbors, degree)
        else:
            structure = ALGORITHMS[name].build_star_structure(args.n, network.root, degree)
        bound, population = structure.diagnosability, len(structure.graph())
        capacity = population-1
        if args.local_range_mode == 'multiples':
            if args.fault_end is not None or args.fault_start != 0:
                raise ValueError('倍数模式不应同时设置--fault-start/--fault-end')
            levels = [(f, int(Decimal(f)*bound)) for f in DIAGNOSABILITY_FACTORS]
            if any(count > capacity for _, count in levels):
                raise ValueError(f'{name}: 倍数对应额外故障数超过其余{capacity}个节点')
        else:
            end = (50 if name == 'twostep' else capacity) if args.fault_end is None else args.fault_end
            if end is None or not 0 <= args.fault_start <= end <= capacity:
                raise ValueError(f'{name}: 请设置有效--fault-start/--fault-end，范围为0..{capacity}')
            levels = [(str(k), k) for k in range(args.fault_start, end+1)]
        bound_type = ('MLDA reference bound; not a deterministic guarantee for exact MAP'
                      if name == 'zhang' else 'local diagnosability')
    else:
        g = args.g if args.g is not None else (2 if name == 'yang' else 1)
        if name == 'yang':
            bound = yang2026_global.diagnosability(args.n, g, args.p)
        elif name == 'tsfd':
            bound = liu2026_tsfd_global.diagnosability(args.n, g, r)
        else:
            bound = zheng2026_global.diagnosability(args.n, g, r)
        population = factorial(args.n)
        levels = [(f, int(Decimal(f)*bound)) for f in DIAGNOSABILITY_FACTORS]
        bound_type = ('Theorem 8 conditional lower bound' if name == 'yang' else
                      'Liu Theorem 1/2 compound diagnosability' if name == 'tsfd' else
                      'Theorem 3 compound diagnosability')
        allowed = ({'conditional','guarded-star','unconditional'} if name=='yang' else
                   {'conditional','protected-edge','source-conditional','unconditional'} if name=='tsfd' else
                   {'conditional','protected-edge','unconditional'})
        if sampler not in allowed:
            raise ValueError(f'{name}不支持采样模式{sampler}')
    if bound <= 0 or metric_trials < 1 or timing_trials < 1:
        raise ValueError('Positive bound and repeat counts required')
    if any(k > population for _, k in levels):
        raise ValueError('故障数超过故障空间节点数')
    phases = [{'id': 'metrics:'+label, 'kind': 'metrics', 'label': label,
               'fault_count': count, 'trials': metric_trials} for label, count in levels]
    timing_source = next((p['id'] for p in phases if p['fault_count'] == bound), None)
    if timing_source is None or metric_trials < timing_trials:
        phases.append({'id': 'timing', 'kind': 'timing', 'label': 'bound',
                       'fault_count': bound, 'trials': timing_trials})
        timing_source = 'timing'
    plan = {'algorithm': name, 'n': args.n, 't': args.t, 'target': network.root,
            'scope': 'local_structure' if local else 'whole_network', 'population': population,
            'range_mode': args.local_range_mode if local else 'multiples',
            'diagnosability': bound, 'bound_type': bound_type, 'phases': phases,
            'timing_source': timing_source, 'timing_trials': timing_trials,
            'metric_trials': metric_trials,
            'aggregation': 'Global: pooled ratios equal arithmetic means at fixed fault count and network size; target: pooled counts',
            'g': args.g if args.g is not None else (2 if name == 'yang' else 1),
            'p': args.p, 'r': r, 'sampler': 'uniform' if local else sampler,
            'tsfd_variant': args.tsfd_variant if name=='tsfd' else None,
            'tsfd_source_commit': liu2026_tsfd_global.SOURCE_COMMIT if name=='tsfd' else None,
            'tsfd_candidate_threshold': (args.n-3 if args.tsfd_variant=='source' else 1) if name=='tsfd' else None,
            'bound_condition_enforced': sampler not in ('unconditional','source-conditional') if not local else True,
            'certificate_mode': args.certificate_mode, 'seed': args.seed,
            'max_attempts': args.max_attempts,
            'source_hashes': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                              for p in (Path(__file__), Path(ALGORITHMS[name].__file__))}}
    if name == 'zhang':
        plan.update(zhang_variant='exact_MAP_Theorem2',
                    zhang_prior_p=zhang2025_local.PRIOR_P,
                    zhang_test_p1=zhang2025_local.TEST_P1,
                    zhang_test_p2=zhang2025_local.TEST_P2,
                    structure_parameters={'a': len(structure.type_a), 'b': 0},
                    fault_model='fixed additional fault count excluding independent Bernoulli(0.5) target; independent prior assumed by decoder only',
                    timing_reference='MLDA a+2b bound',
                    bound_condition_enforced=False)
        dependency = Path(chen2025_onestep.__file__)
        plan['source_hashes'][dependency.name] = hashlib.sha256(dependency.read_bytes()).hexdigest()
    if local:
        plan.update(target_fault_probability=0.5,
                    fault_count_semantics='additional faulty vertices excluding target; target is separately Bernoulli(0.5)',
                    actual_total_fault_count='k + target_faulty_before_diagnosis',
                    rebuild_structure_each_trial=True,
                    timing_scope='construction_ns + decision_ns; excludes fault sampling, initial syndrome, scoring and file IO',
                    timing_reference=f'{bound} additional faults; actual total is {bound} or {bound+1}; bound is originally about total faults')
    return plan, structure


def export(output, plan, records):
    rows = []
    for phase in plan['phases']:
        if phase['kind'] != 'metrics':
            continue
        selected = [x for x in records if x['phase'] == phase['id'] and 'error' not in x]
        failed = [x for x in records if x['phase'] == phase['id'] and 'error' in x]
        row = {'label': phase['label'], 'fault_count': phase['fault_count'],
               'completed_trials': len(selected), 'planned_trials': phase['trials'],
               'status': 'sampling_failed' if failed else ('complete' if len(selected)==phase['trials'] else 'partial')}
        for scope in ('target', 'global'):
            if selected and selected[0][scope] is not None:
                c = Counter()
                for record in selected:
                    c.update(record[scope])
                row[scope] = rates(c)
        if failed:
            row['error'] = failed[-1]['error']
        if plan['algorithm'] == 'twostep':
            count = len(selected)
            total = sum(x['repaired_node_count'] for x in selected)
            triggers = sum(x['repair_triggered'] for x in selected)
            row['repair_statistics'] = {
                'total_repaired_nodes': total,
                'mean_repaired_nodes': total/count if count else None,
                'tree_nodes': plan['population'],
                'mean_repaired_node_fraction': sum(x['repaired_node_fraction'] for x in selected)/count if count else None,
                'repair_trigger_count': triggers,
                'repair_trigger_rate': triggers/count if count else None,
                'actually_faulty_repaired_nodes': sum(x['actually_faulty_repaired_count'] for x in selected)}
            row['actual_total_fault_count_range'] = ([min(x['actual_total_fault_count'] for x in selected),
                                                     max(x['actual_total_fault_count'] for x in selected)] if count else None)
        rows.append(row)
    timed = [x for x in records if x['phase']==plan['timing_source'] and 'error' not in x][:plan['timing_trials']]
    timing = {'fault_count': plan['diagnosability'], 'completed_trials': len(timed),
              'planned_trials': plan['timing_trials'], 'total_seconds': sum(x['diagnosis_ns'] for x in timed)/1e9,
              'mean_seconds': sum(x['diagnosis_ns'] for x in timed)/len(timed)/1e9 if timed else None}
    if plan['scope'] == 'local_structure':
        timing.update(scope=plan['timing_scope'], fault_count_semantics=plan['fault_count_semantics'],
                      construction_total_seconds=sum(x['construction_ns'] for x in timed)/1e9,
                      decision_total_seconds=sum(x['decision_ns'] for x in timed)/1e9,
                      construction_mean_seconds=sum(x['construction_ns'] for x in timed)/len(timed)/1e9 if timed else None,
                      decision_mean_seconds=sum(x['decision_ns'] for x in timed)/len(timed)/1e9 if timed else None)
    result = {'metrics': rows, 'timing_at_diagnosability': timing}
    (output/'summary.json').write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    lines = ['算法：'+plan['algorithm'], '故障点范围：'+plan['scope'], '诊断度/条件下界：'+str(plan['diagnosability']),
             '采样模式：'+plan['sampler'], '是否强制诊断度对应故障条件：'+str(plan['bound_condition_enforced']),
             'TSFD版本（其他算法为空）：'+str(plan['tsfd_variant']),
             'FNR=明确误判为正常的故障数/实际故障数；未判定另列，禁止当作正常。',
             'miss_rate_including_unknown含未判定故障；coverage表示完成分类比例。',
             'CDR=正确分类数/全部评估数。目标点按试验计数，全网按全部节点计数。',
             ('局部实验先独立随机目标，k仅表示其余节点故障数；实际总数为k或k+1。计时含每次构树及判定，不含抽样和初始症状。'
              if plan['scope']=='local_structure' else
              '无实际故障评估样本时FNR为空。计时只含诊断、修复重测及条件提供器；不含构图、初始采样/症状。'),
             '倍数/档位\t故障数\t完成次数\t状态\t目标CDR\t目标FNR\t全网CDR\t全网FNR\t全网coverage']
    for row in rows:
        a, b = row.get('target', {}), row.get('global', {})
        lines.append('\t'.join(map(str, (row['label'], row['fault_count'], row['completed_trials'], row['status'],
            a.get('CDR'), a.get('FNR'), b.get('CDR'), b.get('FNR'), b.get('coverage')))))
    if plan['algorithm'] == 'twostep':
        lines.extend(['', 'twostep新实验口径：k为目标以外的故障数，目标先独立以50%概率故障。',
                      '每次重新构树，实际总故障数为k或k+1；k=23并非总故障数恒为23。',
                      '诊断时间=构树时间+状态判定时间（含修复重测），不含故障抽样和初始症状采集。',
                      'FNR=漏检次数/目标实际故障次数，CDR=正确次数/完成次数。',
                      '修复节点总数跨试验累加；平均占比=平均每次修复节点数/每棵树节点数。',
                      '触发率=至少修复一次的试验次数/完成次数。',
                      '其余故障数\t修复节点总数\t平均修复数\t树节点数\t平均修复节点占比\t触发次数\t触发率'])
        for row in rows:
            s = row['repair_statistics']
            lines.append('\t'.join(map(str, (row['fault_count'], s['total_repaired_nodes'],
                s['mean_repaired_nodes'], s['tree_nodes'], s['mean_repaired_node_fraction'],
                s['repair_trigger_count'], s['repair_trigger_rate']))))
    if plan['algorithm'] == 'zhang':
        lines.extend(['', 'Zhang：Theorem 2精确MAP；a='+str(plan['structure_parameters']['a'])+'，b=0。',
                      '固定先验p='+str(plan['zhang_prior_p'])+'；p1=p2=0.5；与Yang的--p无关。',
                      '目标独立以50%概率故障，其余节点固定故障数；与解码器独立Bernoulli先验不同。',
                      '诊断度字段仅作MLDA参考界和计时档位，不是精确MAP的确定性保证。'])
    lines.extend(['', f'诊断度/参考界档位计时（计划{plan["timing_trials"]}次；不足时仅为部分结果）：', json.dumps(timing, ensure_ascii=False)])
    (output/'results.txt').write_text('\n'.join(lines)+'\n', encoding='utf-8-sig')


def run(plan, structure, args, network):
    output = args.output / f'{plan["algorithm"]}_n{args.n}'
    output.mkdir(parents=True, exist_ok=True)
    config = output/'config.json'
    if config.exists() and json.loads(config.read_text(encoding='utf-8')) != plan:
        raise ValueError('输出目录含不同配置/代码的结果，请换--output')
    config.write_text(json.dumps(plan, ensure_ascii=False, indent=2), encoding='utf-8')
    raw = output/'trials.jsonl'
    records = [json.loads(line) for line in raw.read_text(encoding='utf-8').splitlines()] if raw.exists() else []
    done = {(x['phase'], x['trial']) for x in records}
    if len(done) != len(records):
        raise ValueError('重复的检查点记录')
    expected = {(p['id'], i) for p in plan['phases'] for i in range(p['trials'])}
    if not done <= expected:
        raise ValueError('检查点含计划以外的记录')
    failed = {x['phase'] for x in records if 'error' in x}
    if all((p['id'], i) in done or p['id'] in failed for p in plan['phases'] for i in range(p['trials'])):
        export(output, plan, records)
        print('已读取已有结果，无需重复运行。', flush=True)
        return
    local = structure is not None
    print('准备局部结构' if local else '正在构建/复用完整星图（可能耗时较长）', flush=True)
    built = perf_counter_ns()
    graph = structure.graph() if local else network.full()
    print(f'结构准备完成：{len(graph)}节点，耗时{(perf_counter_ns()-built)/1e9:.3f}秒', flush=True)
    nodes = tuple(graph)
    name, g, r = plan['algorithm'], plan['g'], plan['r']
    sampler = plan['sampler']
    export(output, plan, records)
    with raw.open('a', encoding='utf-8') as stream:
        for phase_index, phase in enumerate(plan['phases']):
            if any(x['phase']==phase['id'] and 'error' in x for x in records):
                continue
            for trial in range(phase['trials']):
                if (phase['id'], trial) in done:
                    continue
                rng = random.Random(args.seed + phase_index*1000000 + trial)
                record = {'phase': phase['id'], 'trial': trial, 'fault_count': phase['fault_count']}
                if local:
                    # 先确定目标状态，再真实重新构造本次诊断所使用的结构。
                    target_faulty = bool(rng.getrandbits(1))
                    build_started = perf_counter_ns()
                    degree = args.t if args.t is not None else args.n-1
                    if name == 'twostep':
                        structure = twostep_local.build_star_structure(args.n, network.root, network.neighbors, degree)
                    else:
                        structure = ALGORITHMS[name].build_star_structure(args.n, network.root, degree)
                    graph = structure.graph()
                    nodes = tuple(graph)
                    local_tests = structure.tests
                    construction_ns = perf_counter_ns()-build_started
                if not local:
                    print(f'{name} {phase["id"]} 第{trial+1}次：设置全网故障', flush=True)
                try:
                    if local:
                        faults = set(rng.sample(tuple(v for v in nodes if v != network.root), phase['fault_count']))
                        if target_faulty:
                            faults.add(network.root)
                    elif sampler == 'unconditional':
                        faults = set(rng.sample(nodes, phase['fault_count']))
                    elif name == 'tsfd' and sampler == 'source-conditional':
                        faults = yang2026_global.sample_faults(graph, phase['fault_count'], rng, 1, args.max_attempts)
                    elif name == 'yang':
                        if sampler == 'guarded-star':
                            faults = yang2026_global.sample_guarded_star_faults(graph, phase['fault_count'], g, rng)
                        elif sampler == 'conditional':
                            faults = yang2026_global.sample_faults(graph, phase['fault_count'], rng, g, args.max_attempts)
                        else:
                            raise ValueError('Yang不支持protected-edge采样')
                    else:
                        protected = {network.root, network.neighbors(network.root)[0]} if sampler=='protected-edge' else None
                        if sampler not in ('conditional', 'protected-edge'):
                            raise ValueError('Zheng不支持guarded-star采样')
                        faults = zheng2026_global.sample_faults(graph, phase['fault_count'], rng, g=g, r=r,
                            protected_component=protected, max_attempts=args.max_attempts)
                except (ValueError, RuntimeError) as error:
                    record['error'] = str(error)
                    stream.write(json.dumps(record, ensure_ascii=False)+'\n'); stream.flush()
                    records.append(record)
                    export(output, plan, records)
                    print(f'{name} {phase["id"]}: 采样失败：{error}', flush=True)
                    break
                tests = local_tests if local else ((u,v) for u in graph for v in graph[u])
                if not local:
                    print('正在采集初始症状集', flush=True)
                env = PMCEnvironment(graph, tests, faults, rng, sparse=name=='tsfd')
                stats = {}
                def certificate(iteration, result):
                    if not env.faults:
                        return None
                    b = max(map(len, nx.connected_components(graph.subgraph(env.faults))))
                    lam = (g+1)*b
                    return yang2026_global.Algorithm2Certificate(len(env.faults), b, lam*(lam-1))
                if not local:
                    print('正在诊断（此阶段开始计时）', flush=True)
                started = perf_counter_ns()
                if name == 'twostep':
                    prediction = twostep_local.diagnose(structure, env.syndrome, env.repair_and_retest, stats)
                elif name == 'chen':
                    prediction = chen2025_onestep.diagnose(structure, env.syndrome)
                elif name == 'zhang':
                    prediction = zhang2025_local.diagnose(structure, env.syndrome,
                        plan['zhang_prior_p'], plan['zhang_test_p1'], plan['zhang_test_p2'])
                elif name == 'yang':
                    prediction = yang2026_global.diagnose(graph, env.syndrome, g, env.repair_and_retest,
                        certificate_provider=certificate if args.certificate_mode=='simulation-parameters' else None,
                        copy_syndrome=False)
                elif name == 'tsfd':
                    prediction = liu2026_tsfd_global.diagnose(graph, env.syndrome, args.n, plan['tsfd_variant'])
                else:
                    prediction = zheng2026_global.diagnose(graph, env.syndrome, g, r)
                record['diagnosis_ns'] = perf_counter_ns()-started
                if local:
                    repaired = set(stats.get('repaired_nodes', []))
                    record.update(decision_ns=record['diagnosis_ns'], construction_ns=construction_ns,
                                  target_faulty_before_diagnosis=target_faulty,
                                  additional_fault_count=phase['fault_count'], actual_total_fault_count=len(faults),
                                  tree_node_count=len(graph), repaired_nodes=sorted(repaired),
                                  repaired_node_count=len(repaired), repaired_node_fraction=len(repaired)/len(graph),
                                  repair_triggered=bool(repaired), actually_faulty_repaired_count=len(repaired & faults))
                    record['diagnosis_ns'] += construction_ns
                if local:
                    healthy = {network.root} if prediction==0 else set()
                    faulty = {network.root} if prediction==1 else set()
                    record['global'] = None
                else:
                    healthy, faulty = prediction.predicted_healthy, prediction.predicted_faulty
                    record['global'] = score(nodes, faults, healthy, faulty)
                record.update(target=score({network.root}, faults, healthy, faulty),
                              repairs=stats.get('repairs', 0), stop_reason=getattr(prediction, 'stop_reason', 'classified'))
                stream.write(json.dumps(record, ensure_ascii=False)+'\n'); stream.flush()
                records.append(record)
                if (trial+1)%100 == 0 or trial+1==phase['trials']:
                    export(output, plan, records)
                print(f'{name} {phase["id"]}: {trial+1}/{phase["trials"]}', flush=True)
                del env, prediction, faults
    export(output, plan, records)


def main(argv=None):
    import sys
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == 'study':
        from study import run as run_study
        return run_study(argv[1:], StarNetwork, PMCEnvironment)
    if argv and argv[0] == 'exp2':
        from experiment2 import run as run_exp2
        return run_exp2(argv[1:], StarNetwork, PMCEnvironment)
    if argv and argv[0] == 'cdr':
        from experiment_cdr import run_cdr
        return run_cdr(argv[1:], StarNetwork, PMCEnvironment)
    p = argparse.ArgumentParser(description=__doc__ + ' 新版实验一和三请用 main.py study --help，旧版用 main.py cdr --help')
    p.add_argument('--algorithm', nargs='+', choices=ALGORITHMS, required=True)
    p.add_argument('--n', type=int, default=DEFAULT_N)
    p.add_argument('--t', type=int)
    p.add_argument('--fault-start', type=int, default=0)
    p.add_argument('--fault-end', type=int)
    p.add_argument('--local-range-mode', choices=('count','multiples'), default='count',
                   help='局部故障范围：逐个增加(count)或0.5至3倍诊断度(multiples)')
    p.add_argument('--repeats', type=int, help='每档次数：局部算法及Liu/Zheng默认1000，Yang默认5000')
    p.add_argument('--timing-repeats', type=int, help='诊断度档位计时次数，默认跟随--repeats')
    p.add_argument('--g', type=int)
    p.add_argument('--p', type=int, default=1)
    p.add_argument('--r', type=int, help='默认2；Liu可显式选3')
    p.add_argument('--sampler', choices=('conditional', 'guarded-star', 'protected-edge', 'source-conditional', 'unconditional'))
    p.add_argument('--tsfd-variant', choices=('source', 'paper'), default='source')
    p.add_argument('--certificate-mode', choices=('none', 'simulation-parameters'), default='none')
    p.add_argument('--max-attempts', type=int, default=1000)
    p.add_argument('--max-nodes', type=int, default=100000)
    p.add_argument('--seed', type=int, default=20261205)
    p.add_argument('--output', type=Path, default=Path('output/comparison'))
    p.add_argument('--execute', action='store_true', help='不加此项只预览计划')
    args = p.parse_args(argv)
    network = StarNetwork(args.n, args.max_nodes)
    plans = [make_plan(name, args, network) for name in args.algorithm]
    for plan, structure in plans:
        print(json.dumps(plan, ensure_ascii=False, indent=2), flush=True)
        if args.execute:
            run(plan, structure, args, network)


if __name__ == '__main__':
    main()
