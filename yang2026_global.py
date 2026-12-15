"""Yang et al., IEEE TR 75 (2026), pp.64–72, Algorithms 1 and 2.

症状键为(测试者,被测试者)。Algorithm 1使用双向零边图G0'的分量。
Algorithm 2的Step 6依赖不可从症状直接获得的理论参数，须显式提供证书；
缺少证书时返回未判定，绝不读取真实故障集合来选择分量。
NetworkX后端适合先验证小图；完整S10有3628800节点、16329600无向边。
"""
from dataclasses import dataclass, field
from math import factorial
import random
from time import perf_counter

import networkx as nx


def is_g_good_neighbor(graph, faults, g):
    """论文Definition 1要求所有节点（含故障节点）均有>=g个正常邻居。"""
    faults = set(faults)
    return faults <= set(graph) and all(sum(w not in faults for w in graph[v]) >= g for v in graph)


def sample_faults(graph, count, rng=None, g=None, max_attempts=10000):
    """均匀无放回采样；g非空时做有界拒绝采样，禁止悄悄放宽条件。"""
    rng = random if rng is None else rng
    nodes = tuple(graph)
    if not isinstance(count, int) or not 0 <= count <= len(nodes):
        raise ValueError('fault count must be between 0 and |V|')
    if g is not None and (g < 1 or g > min(dict(graph.degree()).values())):
        raise ValueError('g must be between 1 and minimum degree')
    if g is not None:
        maximum = max(dict(graph.degree()).values())
        # 所有节点的正常邻居数之和 >=g|V|，又至多为Delta*(正常节点数)。
        minimum_healthy = (g * len(nodes) + maximum - 1) // maximum
        if count > len(nodes) - minimum_healthy:
            raise ValueError('Fault count violates necessary g-good-neighbor cardinality bound')
    for _ in range(max_attempts):
        faults = set(rng.sample(nodes, count))
        if g is None or is_g_good_neighbor(graph, faults, g):
            return faults
    raise RuntimeError('No admissible g-good-neighbor fault set sampled; check count/g')


def sample_guarded_star_faults(graph, count, g, rng=None):
    """显式构造分布：保留首符号属于g+1个随机符号的节点全部正常。

    每个星图节点至少有g个这样的邻居；从剩余节点均匀抽取指定数量故障。
    不宣称在所有满足g-GN的故障集合上均匀。最后仍逐节点验证约束。
    """
    rng = random if rng is None else rng
    root = next(iter(graph))
    if not isinstance(root, str) or len(set(root)) != len(root) or not 1 <= g < len(root) - 1:
        raise ValueError('Guarded sampler requires star permutation labels and 1<=g<n-1')
    protected = set(rng.sample(list(root), g + 1))
    eligible = [node for node in graph if node[0] not in protected]
    if not isinstance(count, int) or not 0 <= count <= len(eligible):
        raise ValueError('Requested faults exceed guarded-star sampler capacity')
    faults = set(rng.sample(eligible, count))
    if not is_g_good_neighbor(graph, faults, g):
        raise ValueError('Graph is not a compatible star topology or g-GN check failed')
    return faults


@dataclass(frozen=True)
class Algorithm2Certificate:
    """Step 6的外部理论条件，不包含真实故障节点标签。

    fault_count_bound应覆盖当前剩余故障数；largest_faulty_aggregate_size为当前
    |B|（不是简单取最大的零边分量）；i_hat_at_lambda来自有效凸上界函数。
    本类检查数值不等式；参数适用性与凸上界性质由调用方负责证明/核验。
    """
    fault_count_bound: int
    largest_faulty_aggregate_size: int
    i_hat_at_lambda: float

    def permits(self, graph, g):
        degrees = dict(graph.degree()).values()
        delta, maximum = min(degrees), max(degrees)
        b = self.largest_faulty_aggregate_size
        lam = (g + 1) * b
        ih = self.i_hat_at_lambda
        denominator = (maximum + delta) * lam - ih
        return (b >= 1 and 0 <= self.fault_count_bound <= len(graph) and ih >= 0
                and lam <= len(graph) and denominator > 0
                and g <= min(delta - 2, maximum // 2)
                and self.fault_count_bound * (maximum + g - 1) <= g * len(graph) + b - 2
                and b * denominator < 2 * lam * (b - 1) + (delta * lam - ih) * len(graph))


@dataclass
class DiagnosisResult:
    predicted_faulty: set = field(default_factory=set)
    predicted_healthy: set = field(default_factory=set)
    unresolved: set = field(default_factory=set)
    repair_batches: list = field(default_factory=list)
    iterations: int = 0
    algorithm2_steps: int = 0
    stop_reason: str = ''
    diagnosis_seconds: float = 0.0


def diagnose(graph, syndrome, g, repair_and_retest, *, algorithm='auto',
             certificate_provider=None, max_iterations=None, copy_syndrome=True):
    """Algorithms 1/2。repair_and_retest(nodes)返回更新后的有向症状。

    auto：优先Algorithm 1；无可判定分量时，有合法证书才调用Algorithm 2。
    不满足理论条件时保留unresolved，不把它们自动当作正常节点。
    计时含分量计算、修复及重测回调，不含初始图/症状构造和真值评分。
    """
    start = perf_counter()
    if graph.is_directed() or graph.is_multigraph() or nx.number_of_selfloops(graph):
        raise ValueError('A simple undirected topology is required')
    if not graph or not nx.is_connected(graph):
        raise ValueError('Topology must be nonempty and connected')
    delta = max(dict(graph.degree()).values())
    if not isinstance(g, int) or not 1 <= g <= (delta + 1) // 2:
        raise ValueError('Algorithm 1 requires 1 <= g <= floor((Delta+1)/2)')
    if algorithm not in ('auto', 'algorithm1', 'algorithm2'):
        raise ValueError('Unknown algorithm')
    tau = dict(syndrome) if copy_syndrome else syndrome
    # 不额外存储整张图的有向边集合，降低全局实验的峰值内存。
    if any((u, v) not in tau or tau[u, v] not in (0, 1) for u in graph for v in graph[u]):
        raise ValueError('All directed tests must have a binary syndrome')
    result = DiagnosisResult()
    max_iterations = len(graph) + 1 if max_iterations is None else max_iterations
    for iteration in range(max_iterations):
        result.iterations += 1
        mutual = nx.Graph()
        mutual.add_nodes_from(graph)
        mutual.add_edges_from((u, v) for u, v in graph.edges if tau[u, v] == tau[v, u] == 0)
        components = list(nx.connected_components(mutual))
        trivial = set().union(*(c for c in components if len(c) == 1))
        certified = [c for c in components
                     if min(mutual.degree(v) for v in c) >= delta - (g - 1)]
        candidates = trivial - result.predicted_faulty
        # Algorithm 1: Step 9优先所有平凡分量；否则Step 11选一个正常分量。
        healthy = set()
        if not candidates:
            for component in certified:
                healthy = component
                boundary = {v for u in component for v in graph[u]} - component
                candidates = boundary - result.predicted_faulty
                if candidates:
                    break
        if not candidates and not certified and not trivial:
            if algorithm == 'algorithm1':
                result.stop_reason = 'no_fathomed_components'
                break
            cert = certificate_provider(iteration, result) if certificate_provider else None
            if cert is None or not cert.permits(graph, g):
                result.stop_reason = 'algorithm2_conditions_not_certified'
                break
            # Algorithm 2: Steps 7—11；>=平局时保留最后一个分量。
            largest = set()
            for component in components:
                if len(component) >= len(largest):
                    largest = component
            healthy = largest
            candidates = ({v for u in largest for v in graph[u]} - largest) - result.predicted_faulty
            result.algorithm2_steps += 1
        result.predicted_healthy.update(healthy - result.predicted_faulty)
        if not candidates:
            result.stop_reason = 'no_more_repairs'
            break
        result.predicted_faulty.update(candidates)
        result.predicted_healthy.difference_update(candidates)
        result.repair_batches.append(frozenset(candidates))
        updates = repair_and_retest(frozenset(candidates))
        affected = {(a, b) for u in candidates for v in graph[u] for a, b in ((u, v), (v, u))}
        if not affected <= updates.keys() or any(updates[edge] not in (0, 1) for edge in affected):
            raise ValueError('Repair callback must return binary retests on every affected arc')
        tau.update(updates)
    else:
        result.stop_reason = 'iteration_limit'
    result.unresolved = set(graph) - result.predicted_faulty - result.predicted_healthy
    result.diagnosis_seconds = perf_counter() - start
    return result




def diagnosability(n, g=2, p=1):
    """Theorem 8条件下界；不宣称无条件精确诊断度。"""
    if n < 3 or not 1 <= g <= n//2 or p < 1:
        raise ValueError('Invalid n/g/p for Theorem 8')
    return (g*factorial(n)-p)//(n+g-2)
