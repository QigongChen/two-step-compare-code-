"""Lin et al., IEEE TC 62 (2013), 439 ff. Definition 4, Algorithms 1–3.
每条症状键为(测试者, 被测试者)。条件保证要求每个正常点有正常邻居。
"""
from dataclasses import dataclass
import networkx as nx


@dataclass(frozen=True)
class BranchTree:
    root: str
    branches: tuple  # (ui, ((a,b,c), ...))，a,b,c 从内向外

    @property
    def diagnosability(self):
        return 2 * len(self.branches) - 1

    @property
    def tests(self):
        edges = []
        for u, paths in self.branches:
            edges.append((u, self.root))
            for a, b, c in paths:
                edges.extend(((a, u), (b, a), (c, b)))
        return tuple(edges)

    def graph(self):
        g = nx.Graph()
        g.add_node(self.root)
        g.add_edges_from(self.tests)
        return g


# Table 3 的四列，按 j 排列。
_BASE = (
    ('31245 41235 51234', '41325 51324 15324', '51342 15342 35142'),
    ('23145 13245 43215', '42135 52134 25134', '52143 25143 15243'),
    ('24315 34215 14235', '32415 12435 52431', '52314 25314 35214'),
    ('25341 35241 45231', '32541 42531 12534', '42351 12354 21354'),
)


def _swap(u, i):
    return u[i] + u[1:i] + u[0] + u[i+1:]


def build_star_structure(n, root, degree=None):
    """Theorem 9. 保留 S5 基例。新增路径依次交换四个不同位置，
    其置换循环唯一确定交换序列，且至少移动一个基例外的位置。
    """
    if n < 5 or len(root) != n or len(set(root)) != n or degree not in (None, n-1):
        raise ValueError('LDUCF requires full degree S_n, n>=5, distinct symbols')
    branches = []
    for i in range(1, n):
        u = _swap(root, i)
        paths = []
        if i <= 4:
            for row in _BASE[i-1]:
                paths.append(tuple(''.join(root[int(x)-1] for x in word) + root[5:]
                                   for word in row.split()))
        for j in range(1, n):
            if i == j or max(i, j) <= 4:
                continue
            k, l = [x for x in range(1, n) if x not in (i, j)][:2]
            a = _swap(u, j)
            b = _swap(a, k)
            paths.append((a, b, _swap(b, l)))
        branches.append((u, tuple(paths)))
    return BranchTree(root, tuple(branches))


def ld(u, paths, syndrome):
    """Algorithm 1. 同时保留 Algorithm 2 所需的差值和首个 (1,0) 路径。"""
    margin = 0
    witness = None
    for a, b, c in paths:
        if syndrome[b, a] == 0:
            if syndrome[a, u]:
                margin -= 1
                if witness is None:
                    witness = (c, b)
            else:
                margin += 1
    return int(margin < 0), margin, witness


def vote(root, voters, syndrome):
    """Algorithm 3. 平票返回正常。"""
    return int(2 * sum(syndrome[u, root] for u in voters) > len(voters))


def diagnose(tree, syndrome):
    """Algorithm 2. 纸面上任取的 p,r 均按构造顺序取第一个。"""
    trusted = {}
    candidate = None
    for u, paths in tree.branches:
        status, margin, witness = ld(u, paths, syndrome)
        if not status:
            trusted[u] = margin
        elif margin == -1 and candidate is None:
            candidate = u, witness
    if len(trusted) == 2:
        return syndrome[max(trusted, key=trusted.get), tree.root]
    if trusted:
        return vote(tree.root, trusted, syndrome)
    if candidate is not None:
        u, edge = candidate
        if syndrome[edge]:
            return syndrome[u, tree.root]
    return 1


def guarded_vertices(nodes, neighbors):
    """原图中只有全体邻居均在抽样域内的点可能失去所有正常邻居。"""
    domain = set(nodes)
    boundary = {v for u in domain for v in neighbors(u)} - domain
    return {u: adj for u in domain | boundary
            if (adj := frozenset(neighbors(u))) <= domain}





def admissible(faults, guards):
    return all(u in faults or not adj.issubset(faults) for u, adj in guards.items())
