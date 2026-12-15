"""Chen, Lin & Wang (2025), TCS 1041:115218，Definition 3.1 / Algorithm 1。

独立复现 T(u;a,2b,c) 及 LDA。症状键统一为 (测试者, 被测试者)。
诊断只接收结构和症状；故障集合仅供独立 PMC 仿真器生成测试结果。
"""
from dataclasses import dataclass

import networkx as nx


B0 = frozenset({(0, 0, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0)})
B1 = frozenset({(1, 1, 0, 0, 0), (1, 1, 1, 0, 0), (1, 1, 0, 1, 0)})
B2 = frozenset({(0, 1, 0, 1, 0), (1, 0, 1, 0, 0)} |
               {(0, 0, i, j, 1) for i in (0, 1) for j in (0, 1)})
B3 = frozenset({(0, 1, 1, 0, 0), (1, 0, 0, 1, 0)} |
               {(1, 1, i, j, 1) for i in (0, 1) for j in (0, 1)})


@dataclass(frozen=True)
class LDAStructure:
    """分支节点均互异。a 分支为(v,w)，b 分支为(p,q,y,z)，c 分支为x。"""
    root: object
    type_a: tuple = ()
    type_b: tuple = ()
    type_c: tuple = ()

    def __post_init__(self):
        object.__setattr__(self, 'type_a', tuple(tuple(x) for x in self.type_a))
        object.__setattr__(self, 'type_b', tuple(tuple(x) for x in self.type_b))
        object.__setattr__(self, 'type_c', tuple(self.type_c))
        if any(len(x) != 2 for x in self.type_a) or any(len(x) != 4 for x in self.type_b):
            raise ValueError('Type a requires (v,w); Type b requires (p,q,y,z)')
        nodes = [self.root] + [v for branch in self.type_a + self.type_b for v in branch] + list(self.type_c)
        if len(nodes) != len(set(nodes)):
            raise ValueError('All branch vertices and root must be distinct')

    @property
    def parameters(self):
        """返回(a,b,c)，论文记号中的第二个参数是2b。"""
        return len(self.type_a), len(self.type_b), len(self.type_c)

    @property
    def diagnosability(self):
        a, b, c = self.parameters
        return a + 2 * b + c // 2

    @property
    def tests(self):
        u = self.root
        result = []
        for v, w in self.type_a:
            result.extend(((v, u), (w, v)))
        for p, q, y, z in self.type_b:
            result.extend(((p, u), (q, u), (y, p), (y, q), (z, y)))
        result.extend((x, u) for x in self.type_c)
        return tuple(result)

    def graph(self):
        """Definition 3.1 的无向结构；b>0 时包含四环。"""
        graph = nx.Graph()
        graph.add_node(self.root)
        graph.add_edges_from(self.tests)
        return graph

    def validate_embedding(self, graph):
        """检查指定分支是否确实嵌入给定网络（结构不是诱导子图）。"""
        if self.root not in graph or any(not graph.has_edge(x, y) for x, y in self.tests):
            raise ValueError('Structure is not a subgraph of the supplied network')


def build_structure(a, b, c, root='u'):
    """生成带论文角色标签的完整三类抽象结构，不代表自动嵌入任意网络。"""
    if any(not isinstance(k, int) or isinstance(k, bool) or k < 0 for k in (a, b, c)):
        raise ValueError('a, b, c must be nonnegative integers')
    return LDAStructure(root,
                        tuple((("v", i), ("w", i)) for i in range(a)),
                        tuple((("p", i), ("q", i), ("y", i), ("z", i)) for i in range(b)),
                        tuple(("x", i) for i in range(c)))


def star_neighbors(node):
    return tuple(node[i] + node[1:i] + node[0] + node[i+1:] for i in range(1, len(node)))


def build_star_structure(n, root=None, degree=None):
    """无故障边的星图 S_n 中构造 T(u;degree,0,0)，不枚举 n! 个节点。

    星图无四环；n>=3 时可为各邻居选取互异的第二层节点。
    默认 degree=n-1。支持与现有代码一致的字符串排列节点。
    """
    if not isinstance(n, int) or n < 3:
        raise ValueError('Star embedding requires n >= 3')
    if root is None:
        root = ''.join(str(i) if i < 10 else chr(i + 87) for i in range(1, n + 1))
    if not isinstance(root, str) or len(root) != n or len(set(root)) != n:
        raise ValueError('root must be a string of n distinct symbols')
    degree = n - 1 if degree is None else degree
    if not isinstance(degree, int) or not 0 <= degree <= n - 1:
        raise ValueError('degree must be between 0 and n-1')
    used, branches = {root}, []
    neighbors = star_neighbors(root)[:degree]
    used.update(neighbors)
    for v in neighbors:
        w = next((w for w in star_neighbors(v) if w not in used), None)
        if w is None:
            raise ValueError('Cannot construct disjoint Type a branches')
        used.add(w)
        branches.append((v, w))
    return LDAStructure(root, tuple(branches))


def diagnose(structure, syndrome):
    """Algorithm 1：返回0正常、1故障；平局返回0，无修复及真值查询。"""
    # 只检查本结构所需症状，允许调用方提供更大范围的症状集。
    for test in structure.tests:
        if test not in syndrome or syndrome[test] not in (0, 1):
            raise ValueError(f'Missing or nonbinary syndrome: {test!r}')
    u = structure.root
    a0 = a1 = c0 = c1 = 0
    b_counts = [0, 0, 0, 0]
    for v, w in structure.type_a:
        pair = syndrome[v, u], syndrome[w, v]
        a0 += pair == (0, 0)
        a1 += pair == (1, 0)
    for p, q, y, z in structure.type_b:
        values = tuple(syndrome[test] for test in ((p, u), (q, u), (y, p), (y, q), (z, y)))
        for i, group in enumerate((B0, B1, B2, B3)):
            if values in group:
                b_counts[i] += 1
                break
        # B4 的分支不参与两侧得分。
    for x in structure.type_c:
        c0 += syndrome[x, u] == 0
        c1 += syndrome[x, u] == 1
    b0, b1, b2, b3 = b_counts
    score0 = a0 + 2 * b0 + b2 + c0 // 2
    score1 = a1 + 2 * b1 + b3 + c1 // 2
    return int(score0 < score1)
