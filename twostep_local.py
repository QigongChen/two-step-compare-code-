"""自己的twostep局部诊断：扩展树、3t-4诊断界限、修复重测判定。"""
from dataclasses import dataclass
import networkx as nx


@dataclass(frozen=True)
class Structure:
    root: str
    branches: tuple  # (xi, ((yij, zij), ...))

    @property
    def diagnosability(self):
        return 3 * len(self.branches) - 4

    @property
    def tests(self):
        tests = []
        for x, pairs in self.branches:
            tests.append((x, self.root))
            for y, z in pairs:
                tests.extend(((y, x), (z, y)))
        return tuple(tests)

    def graph(self):
        graph = nx.Graph()
        graph.add_node(self.root)
        graph.add_edges_from(self.tests)
        return graph


def build_star_structure(n, root, neighbors, degree=None):
    t = n - 1 if degree is None else degree
    if not 5 <= t <= n - 1:
        raise ValueError('twostep requires 5<=t<=n-1')
    first = tuple(neighbors(root))[:t]
    used = {root, *first}
    branches = []
    for x in first:
        second = [y for y in neighbors(x) if y != root][:t-1]
        pairs = []
        for y in second:
            if y in used:
                raise ValueError('Overlapping second-layer vertices')
            used.add(y)
            z = next((v for v in neighbors(y) if v not in used), None)
            if z is None:
                raise ValueError('Cannot embed extended tree')
            used.add(z)
            pairs.append((y, z))
        branches.append((x, tuple(pairs)))
    result = Structure(root, tuple(branches))
    if len(result.graph()) != 2*t*t-t+1:
        raise ValueError('Invalid extended-tree size')
    return result


def diagnose(structure, syndrome, repair_and_retest, stats=None):
    """只读症状；需要修复时通过环境回调修复邻居并重测根节点。"""
    t = len(structure.branches)
    A, A1, complement, r00s, r01s = [], [], [], [], []
    for i, (x, pairs) in enumerate(structure.branches):
        r00 = r01 = 0
        for y, z in pairs:
            p, q = syndrome[z, y], syndrome[y, x]
            r00 += (p, q) == (0, 0)
            r01 += (p, q) == (0, 1)
        r00s.append(r00)
        r01s.append(r01)
        if r00 > r01:
            (A if syndrome[x, structure.root] == 0 else A1).append(i)
        else:
            complement.append(i)
    if len(A) >= max(len(A1), 2):
        return 0
    if len(A1) >= max(len(A), 2):
        return 1
    if len(A) == 1 and r00s[A[0]] == t-1:
        return 0
    if len(A1) == 1 and r00s[A1[0]] == t-1:
        return 1
    if repair_and_retest is None:
        return None  # 第一阶段未判定，实验一直接计错
    if not complement:
        raise RuntimeError('No repair candidate')
    index = max(complement, key=lambda i: r01s[i])
    repaired = structure.branches[index][0]
    updates = repair_and_retest({repaired})
    if stats is not None:
        stats['repairs'] = stats.get('repairs', 0) + 1
        stats.setdefault('repaired_nodes', []).append(repaired)
    return updates[repaired, structure.root]
