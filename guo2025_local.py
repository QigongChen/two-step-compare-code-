"""Guo et al., TCS 1040 (2025), 115210, §§5.2–5.3, Algorithm 1, h=1."""
from dataclasses import dataclass
from collections import Counter
import random
import networkx as nx


@dataclass(frozen=True)
class Tree:
    root: str
    branches: tuple  # (x, paths starting at children of x)

    @property
    def tests(self):
        edges = []
        for x, paths in self.branches:
            edges.append((x, self.root))
            for path in paths:
                edges.extend(zip(path, (x,) + path[:-1]))
        return tuple(edges)

    def graph(self):
        return nx.Graph(self.tests)


def path_nodes(d):
    """Guo §6 simulation, h=1. Count the starting vertex in ceil(L_v/5)."""
    m1 = 2*(d-1)
    lv = 2*m1 + 1
    return (lv + 4)//5


def check_neighbors(tree, neighbors, *, allow_fixed_starts=False):
    """§5.2 Step 2(3), evaluated in the original graph, not just the tree.

    Return counts of forced pairs (same branch, different branches).
    Only two distinct second-layer starts can qualify for the exception.
    """
    seen = set()
    owners = {}
    counts = [0, 0]
    for branch, paths in tree.branches:
        for path in paths:
            for pos, u in enumerate(path):
                if u in seen:
                    raise ValueError(f'Overlapping paths at {u}')
                seen.add(u)
                for w in neighbors(u):
                    prior = owners.setdefault(w, [])
                    for v, other_start, other_branch in prior:
                        if other_start == path[0]:
                            continue
                        if not allow_fixed_starts or pos or v != other_start:
                            raise ValueError(f'Cross-path common neighbor: {u} and {v} share {w}')
                        counts[branch != other_branch] += 1
                    prior.append((u, path[0], branch))
    return tuple(counts)


def build_star_structure(star, *, strict=False):
    # Adjacent vertices in Sn have no common neighbor: M1=2(d-1).
    root = star.root
    first = star.neighbors(root)
    d = len(first)
    if not 7 <= d <= 11:
        raise ValueError('Expected S8 to S12')
    length = path_nodes(d)
    children = {x: tuple(y for y in star.neighbors(x) if y != root) for x in first}
    used = {root, *first, *(y for ys in children.values() for y in ys)}
    if len(used) != 1+d*d:
        raise ValueError('Overlapping second layer')
    rng = random.Random(1 if d == 7 else 20261216)
    # Avoid chords and additional common neighbors across paths.
    pending = Counter(w for ys in children.values() for y in ys for w in star.neighbors(y))
    blocked = set()
    branches = []
    for x, starts in children.items():
        paths = []
        for y in starts:
            path = [y]
            pending.subtract(star.neighbors(y))
            # Retry a blocked path without changing any previously verified path.
            for attempt in range(500):
                while len(path) < length:
                    candidates = list(star.neighbors(path[-1]))
                    rng.shuffle(candidates)
                    for z in candidates:
                        if z in used or set(star.neighbors(z)) & used != {path[-1]}:
                            continue
                        if any(w in blocked or pending[w] for w in star.neighbors(z)):
                            continue
                        path.append(z)
                        used.add(z)
                        break
                    else:
                        break
                if len(path) == length:
                    break
                used.difference_update(path[1:])
                del path[1:]
            else:
                raise RuntimeError('Path extension failed')
            paths.append(tuple(path))
            blocked.update(w for z in path for w in star.neighbors(z))
        branches.append((x, tuple(paths)))
    tree = Tree(root, tuple(branches))
    check_neighbors(tree, star.neighbors, allow_fixed_starts=not strict)
    return tree


def diagnose(tree, syndrome):
    """At h=1 each IS(x) is the entire branch below x."""
    for x, paths in tree.branches:
        if all(syndrome[z, y] == 0 for path in paths
               for z, y in zip(path, (x,) + path[:-1])):
            return syndrome[x, tree.root]
    return 1


