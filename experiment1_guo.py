"""S10 ELD-PMC fixed-count comparison. Requires numpy and networkx."""
import argparse
import csv
from pathlib import Path
import numpy as np
from main import StarNetwork
import guo2025_local as guo


PATH_NODES = guo.path_nodes(9)
BRANCH_SIZE = 1 + 8*PATH_NODES


def batch_predict(syndrome):
    # Tree.tests stores each x->root followed by all inward IS edges.
    blocks = syndrome.reshape(len(syndrome), 9, BRANCH_SIZE)
    valid = ~blocks[:, :, 1:].any(axis=2)
    first = valid.argmax(axis=1)
    return ~valid.any(axis=1) | blocks[np.arange(len(blocks)), first, 0]


def clustered(rng, size, f, parents):
    """Construct disjoint adjacent pairs and one triple for odd f.
    Uniform within each available edge draw, not uniform over admissible sets.
    Reject isolated healthy vertices, including the root and first layer.
    """
    if f == 1 or not 0 <= f <= 226: raise ValueError("No supported clustered sample")
    n = len(parents)+1
    state = np.zeros((size, n), bool)
    rows = np.arange(size)
    while rows.size:
        if f % 2:
            branch = rng.integers(9, size=rows.size)
            path = rng.integers(8, size=rows.size)
            start = 2+BRANCH_SIZE*branch+PATH_NODES*path+rng.integers(PATH_NODES-2, size=rows.size)
            state[rows[:,None], start[:,None]+np.arange(3)] = True
        for _ in range((f-3*(f%2))//2):
            pending = rows
            while pending.size:
                edge = rng.integers(n-1, size=pending.size)
                a, b = edge+1, parents[edge]
                ok = ~(state[pending,a] | state[pending,b])
                state[pending[ok],a[ok]] = True
                state[pending[ok],b[ok]] = True
                pending = pending[~ok]
        roots = state[rows,0]
        xs = state[rows,1::BRANCH_SIZE]
        ys = state[rows,1:].reshape(-1,9,BRANCH_SIZE)[:,:,1::PATH_NODES]
        reject = (~roots & xs.all(axis=1)) | (roots & (~xs & ys.all(axis=2)).any(axis=1))
        rows = rows[reject]
        state[rows] = False
    return state


def level(f, repeats, seed, parents, conditional=False):
    rng = np.random.default_rng([seed, f, 2025])
    counts = np.zeros(4, dtype=np.int64)

    n = len(parents)+1
    for start in range(0, repeats, 2048 if conditional else 512):
        size = min(2048, repeats-start) if conditional else min(512, repeats-start)
        if conditional:
            state = clustered(rng, size, f, parents)
        else:
            state = np.zeros((size, n), dtype=bool)
            for row in state:
                row[rng.choice(n, f, replace=False)] = True
        # Healthy testers report parent state. Faulty testers toss independent coins.
        syndrome = state[:, parents]
        bad = state[:, 1:]
        syndrome[bad] = rng.integers(2, size=int(bad.sum()), dtype=np.uint8)
        pred = batch_predict(syndrome)
        counts += np.bincount(2*state[:, 0]+pred, minlength=4)
    tn, fp, fn, tp = map(int, counts)
    return dict(f=f, algorithm='guo_cond' if conditional else 'guo', trials=repeats, target_faulty=tp+fn,
                TP=tp, TN=tn, FP=fp, FN=fn, failed=0, failed_faulty=0,
                correct=tp+tn, errors=fp+fn, CDR=(tp+tn)/repeats,
                repairs=0, retests=0, p='')


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repeats', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=20261205)
    parser.add_argument('--output', type=Path, default=Path('output/guo2025_L5'))
    parser.add_argument('--conditional', action='store_true')
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error('positive repeats required')
    tree = guo.build_star_structure(StarNetwork(10))
    edges = tree.tests
    idx = {tree.root: 0, **{z:i for i,(z,_) in enumerate(edges,1)}}
    parents = np.array([idx[y] for _,y in edges])
    args.output.mkdir(parents=True, exist_ok=True)
    if args.conditional:
        # Outside vertices are healthy. Only vertices with all 9 neighbors
        # in the sample domain can become isolated in the full S10.
        from collections import Counter
        hits = Counter(w for z in idx for w in StarNetwork.neighbors(z))
        assert {w for w, k in hits.items() if k == 9} == {tree.root, *(x for x,_ in tree.branches)}
    file = 'guo_cond_counts.csv' if args.conditional else 'guo_counts.csv'
    with (args.output/file).open('w', newline='', encoding='utf-8-sig') as stream:
        for f in range(201):
            if args.conditional and f == 1:
                continue
            row = level(f, args.repeats, args.seed, parents, args.conditional)
            if not f:
                writer = csv.DictWriter(stream, fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            if f%20==0:
                print(f, row['CDR'], flush=True)


if __name__ == '__main__':
    run()

