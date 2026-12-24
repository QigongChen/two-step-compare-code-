import random
import unittest
from main import StarNetwork, PMCEnvironment
from lin2013_local import build_star_structure, diagnose


class TestLin(unittest.TestCase):
    def test_embedding(self):
        for n in (5, 6, 10, 15):
            net = StarNetwork(n)
            tree = build_star_structure(n, net.root[::-1])
            self.assertEqual(len(tree.graph()), 1+(n-1)*(3*n-5))
            self.assertEqual(len(tree.tests), len(tree.graph())-1)
            for x, y in tree.tests:
                self.assertIn(x, net.neighbors(y))

    def test_decisions(self):
        tree = build_star_structure(5, '12345')
        s = dict.fromkeys(tree.tests, 0)
        for i, (u, paths) in enumerate(tree.branches):
            s[u, tree.root] = i % 2
        self.assertEqual(diagnose(tree, s), 0)  # 2:2
        def margin(i, m):
            u, paths = tree.branches[i]
            for j, (a,b,c) in enumerate(paths):
                s[a,u] = int(j < -m)
                s[b,a] = int(j >= abs(m))
        margin(0, -2)
        self.assertEqual(diagnose(tree, s), 1)
        margin(3, -2)
        margin(1, 0)
        self.assertEqual(diagnose(tree, s), 0)
        margin(2, -2)
        self.assertEqual(diagnose(tree, s), 1)
        margin(1, -2)
        self.assertEqual(diagnose(tree, s), 1)
        margin(0, -1)
        self.assertEqual(diagnose(tree, s), 1)
        a,b,c = tree.branches[0][1][0]
        s[c,b] = 1
        self.assertEqual(diagnose(tree, s), 0)

    def test_conditional(self):
        net = StarNetwork(5)
        tree = build_star_structure(5, net.root)
        g, rng = tree.graph(), random.Random(173)
        full = net.full()
        for _ in range(500):
            faults = set(rng.sample(list(g), 7))
            if all(any(x not in faults for x in full[u]) for u in full if u not in faults):
                env = PMCEnvironment(g, tree.tests, faults, rng)
                self.assertEqual(diagnose(tree, env.syndrome), int(tree.root in faults))

    def test_original_graph_guard(self):
        from lin2013_local import guarded_vertices, admissible
        net = StarNetwork(5)
        full = net.full()
        tree = build_star_structure(5, net.root)
        domain = tuple(tree.graph())
        guards = guarded_vertices(domain, net.neighbors)
        self.assertFalse(admissible(set(net.neighbors(net.root)), guards))
        self.assertEqual(set(guards)-set(domain), {'15234'})
        self.assertFalse(admissible(set(domain), guards))
        net10 = StarNetwork(10)
        nodes10 = tuple(build_star_structure(10, net10.root).graph())
        guards10 = guarded_vertices(nodes10, net10.neighbors)
        self.assertEqual(len(guards10), 10)
        self.assertTrue(admissible(set(nodes10), guards10))
        rng = random.Random(19)
        for f in range(len(domain)+1):
            for _ in range(20):
                faults = set(rng.sample(domain, f))
                self.assertEqual(admissible(faults, guards),
                    all(u in faults or set(full[u])-faults for u in full))
        perimeter = set(net.neighbors(net.root))
        self.assertFalse(admissible(perimeter, guarded_vertices(perimeter, net.neighbors)))
