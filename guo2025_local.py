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


def build_star_structure(star):
    # Adjacent vertices in S10 have no common neighbor: M1=2(d-1).
    root = star.root
    first = star.neighbors(root)
    d = len(first)
    if d != 9:
        raise ValueError('This embedding is for S10')
    length = 4*(d-1)+1
    children = {x: tuple(y for y in star.neighbors(x) if y != root) for x in first}
    used = {root, *first, *(y for ys in children.values() for y in ys)}
    if len(used) != 1+d*d:
        raise ValueError('Overlapping second layer')
    rng = random.Random(20261216)
    # Avoid chords and additional common neighbors across paths.
    pending = Counter(w for ys in children.values() for y in ys for w in star.neighbors(y))
    blocked = set()
    branches = []
    for x, starts in children.items():
        paths = []
        for y in starts:
            path = [y]
            pending.subtract(star.neighbors(y))
            for _ in range(length-1):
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
                    raise RuntimeError('Path extension failed')
            paths.append(tuple(path))
            blocked.update(w for z in path for w in star.neighbors(z))
        branches.append((x, tuple(paths)))
    return Tree(root, tuple(branches))


def diagnose(tree, syndrome):
    """At h=1 each IS(x) is the entire branch below x."""
    for x, paths in tree.branches:
        if all(syndrome[z, y] == 0 for path in paths
               for z, y in zip(path, (x,) + path[:-1])):
            return syndrome[x, tree.root]
    return 1


