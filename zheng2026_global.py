"""Zheng等(2026), Characterization of Compound Conditional Diagnosability
for Interconnection Networks，第VI节Algorithm 1，DAPMC。

症状键=(测试者,被测试者)。诊断器只读取拓扑和症状，无修复及真值查询。
补全伪代码遗漏：Step26判正常的分量必须移出待处理集合，否则while不终止。
无向边的非对称症状检查双向；Step28的Vi,Vj解释为对应分量的节点集。
"""
from dataclasses import dataclass
import random
from time import perf_counter

import networkx as nx


@dataclass
class DAPMCResult:
    predicted_healthy: set
    predicted_faulty: set
    diagnosis_seconds: float
    component_count: int
    greedy_healthy_components: int


def diagnose(graph, syndrome, g=1, r=2):
    """DAPMC完整四阶段。r描述故障模式，不参与论文Algorithm 1的判定式。

    g/r条件只由实验驱动独立检查，诊断函数不接收真实故障集合。
    分量大小不变，使用大小桶实现最大分量选择，避免重复全图扫描。
    大小平局时按图节点遍历得到的分量顺序选择第一个。
    """
    started = perf_counter()
    if not isinstance(g, int) or g < 0 or not isinstance(r, int) or r < 1:
        raise ValueError('g>=0 and r>=1 are required')
    if graph.is_directed() or graph.is_multigraph() or nx.number_of_selfloops(graph):
        raise ValueError('A simple undirected topology is required')
    if not graph or not nx.is_connected(graph):
        raise ValueError('Topology must be nonempty and connected')
    mutual = nx.Graph()
    mutual.add_nodes_from(graph)
    for u, v in graph.edges:
        if any((a, b) not in syndrome or syndrome[a, b] not in (0, 1)
               for a, b in ((u, v), (v, u))):
            raise ValueError(f'Missing or nonbinary bidirectional test: {(u, v)!r}')
        if syndrome[u, v] == syndrome[v, u] == 0:
            mutual.add_edge(u, v)
    components = list(nx.connected_components(mutual))
    ids = {v: i for i, component in enumerate(components) for v in component}
    # -1待定、0正常、1故障；整分量分类，不在遍历时修改原图。
    status = [1 if len(component) <= g else -1 for component in components]
    adjacent = [set() for _ in components]
    for u, v in graph.edges:
        i, j = ids[u], ids[v]
        uv, vu = syndrome[u, v], syndrome[v, u]
        # Steps13—17：0报告的发起者是故障节点，两种方向均须检查。
        if uv == 0 and vu == 1:
            status[i] = 1
        if vu == 0 and uv == 1:
            status[j] = 1
        # Steps18—24：同一零分量内部有原图边未进入零图，整分量故障。
        if i == j and not (uv == vu == 0):
            status[i] = 1
        if i != j:
            adjacent[i].add(j)
            adjacent[j].add(i)
    buckets = {}
    for i in reversed(range(len(components))):
        if status[i] == -1:
            buckets.setdefault(len(components[i]), []).append(i)
    maximum = max(buckets, default=0)
    greedy = 0
    while maximum > 0:
        bucket = buckets.get(maximum, [])
        while bucket and status[bucket[-1]] != -1:
            bucket.pop()
        if not bucket:
            maximum -= 1
            continue
        i = bucket.pop()
        status[i] = 0  # 选择后即移出待处理集合，补全Step26的遗漏。
        greedy += 1
        for j in adjacent[i]:
            if status[j] == -1:
                status[j] = 1
    healthy, faulty = set(), set()
    for component, state in zip(components, status):
        (healthy if state == 0 else faulty).update(component)
    return DAPMCResult(healthy, faulty, perf_counter() - started, len(components), greedy)


def compound_pattern(graph, faults, g=1, r=2):
    """Definition 1：G-F至少r个分量，每个分量严格大于g。"""
    if g < 0 or r < 1:
        raise ValueError('g>=0 and r>=1 required')
    faults = set(faults)
    if not faults <= set(graph):
        raise ValueError('Fault set must belong to topology')
    sizes = [len(c) for c in nx.connected_components(graph.subgraph(set(graph) - faults))]
    return {'satisfied': len(sizes) >= r and all(size > g for size in sizes),
            'surviving_components': len(sizes), 'minimum_surviving_component_size': min(sizes, default=0)}


def sample_faults(graph, count, rng=None, *, g=1, r=2, enforce_pattern=True,
                  protected_component=None, max_attempts=1000):
    """有界条件采样，绝不降级成不满足约束的样本。

    默认：全网均匀采样后拒绝不合格集合。
    protected_component非空：保留该正常连通块，强制其边界故障，再随机补足。
    后者是显式构造分布，不宣称在所有合格故障集合上均匀。
    """
    rng = random if rng is None else rng
    if not isinstance(count, int) or not 0 <= count <= len(graph):
        raise ValueError('Fault count must be between 0 and |V|')
    if g < 0 or r < 1 or max_attempts < 1:
        raise ValueError('Invalid g/r/max_attempts')
    if enforce_pattern and len(graph) - count < r * (g + 1):
        raise ValueError('Too few surviving nodes for compound pattern')
    protected = set() if protected_component is None else set(protected_component)
    required = set()
    if protected_component is not None:
        if not protected or not protected <= set(graph) or not nx.is_connected(graph.subgraph(protected)):
            raise ValueError('Protected component must be nonempty and connected in topology')
        if enforce_pattern and len(protected) <= g:
            raise ValueError('Protected component must have more than g nodes')
        required = {v for u in protected for v in graph[u]} - protected
        if not len(required) <= count <= len(graph) - len(protected):
            raise ValueError('Requested count incompatible with this protected-component construction')
    candidates = tuple(v for v in graph if v not in required and v not in protected)
    for _ in range(max_attempts):
        faults = required | set(rng.sample(candidates, count - len(required)))
        if not enforce_pattern or compound_pattern(graph, faults, g, r)['satisfied']:
            return faults
    raise RuntimeError('No admissible compound sample found; change sampler/configuration')


def diagnosability(n, g=1, r=2):
    """Theorem3精确值只覆盖n>=5、g=1、r=2；不外推到其他参数。"""
    if not isinstance(n, int) or n < 5 or (g, r) != (1, 2):
        raise ValueError('Theorem 3 applies to S_n, n>=5, g=1, r=2 only')
    return 4 * n - 9


