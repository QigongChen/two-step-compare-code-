import unittest
import numpy as np
import networkx as nx
from main import StarNetwork
from guo2025_local import build_star_structure, diagnose
from experiment1_guo import batch_predict, clustered


class GuoTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.star = StarNetwork(10)
        cls.tree = build_star_structure(cls.star)
        cls.edges = cls.tree.tests

    def test_embedding(self):
        graph = self.tree.graph()
        self.assertTrue(nx.is_tree(graph))
        self.assertEqual(len(graph), 514)
        for node in graph:
            self.assertEqual(set(graph[node]), set(self.star.neighbors(node)) & graph.nodes)
        seen = set()
        for x, paths in self.tree.branches:
            self.assertEqual(len(paths), 8)
            for path in paths:
                self.assertEqual(len(path), 7)
                self.assertFalse(seen.intersection(path))
                seen.update(path)

    def test_common_neighbor_limits(self):
        from guo2025_local import check_neighbors, Tree
        self.assertEqual(check_neighbors(self.tree, self.star.neighbors,
                                         allow_fixed_starts=True), (252, 36))
        with self.assertRaisesRegex(ValueError, 'common neighbor'):
            build_star_structure(self.star, strict=True)
        # The same external vertex touching an extension and another start is illegal.
        example = Tree('r', (('x', (('a','b'),('c','d'))),))
        for pair in ('bc','ad','bd'):
            with self.assertRaisesRegex(ValueError, 'common neighbor'):
                check_neighbors(example, lambda u: ['outside'] if u in pair else [],
                                allow_fixed_starts=True)

    def test_algorithm_one(self):
        rng = np.random.default_rng(3)
        outcomes = rng.random((200,513)) < .01
        outcomes[0,:] = False
        outcomes[1,:] = True
        outcomes[2,:] = False
        outcomes[2,0] = True
        outcomes[3,:] = False
        outcomes[3,:2] = True
        actual = batch_predict(outcomes)
        self.assertEqual(actual[:4].tolist(), [False,True,True,False])
        for tests, pred in zip(outcomes,actual):
            self.assertEqual(diagnose(self.tree, dict(zip(self.edges,tests))),pred)

    def test_clusters(self):
        idx = {self.tree.root:0, **{z:i for i,(z,_) in enumerate(self.edges,1)}}
        parents = np.array([idx[y] for _,y in self.edges])
        for f in (0,2,3,17,18,225,226):
            samples = clustered(np.random.default_rng(f),64,f,parents)
            self.assertTrue(np.all(samples.sum(1)==f))
            for sample in samples:
                faults = set(np.flatnonzero(sample))
                paired = set()
                for z in faults:
                    if z and parents[z-1] in faults:
                        paired.update((z,parents[z-1]))
                self.assertEqual(paired,faults)
                for y in [0,*range(1,len(idx),57)]:
                    if y not in faults:
                        self.assertTrue(any(idx[z] not in faults for z in
                            self.star.neighbors(list(idx)[y])))
