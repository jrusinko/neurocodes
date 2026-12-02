"""Random search behind Proposition E4's frequencies in docs/theory/embedding-dimension.md.

Noise-free convex fields on a grid, μ uniform.  For each random configuration
and each r, compute the population complex Δ_r (facet-baseline ratio ν) and its
Leray number, and count how often it exceeds the dimension d.

Run: python docs/theory/dimension_search.py 1 0 2000    (d, seed, trials; ~2 min)
     python docs/theory/dimension_search.py 2 1 1500    (~15 min)
Not run by CI.
"""

import sys
from collections import Counter

import numpy as np

from neurocodes.dimension import closure, leray_number

d, seed, trials = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
G = 200 if d == 2 else 4000
if d == 2:
    xs = (np.arange(G) + 0.5) / G
    X, Y = np.meshgrid(xs, xs)
    P = np.stack([X.ravel(), Y.ravel()], 1)
else:
    P = ((np.arange(G) + 0.5) / G)[:, None]


def rand_set():
    if d == 1:
        a, b = np.sort(rng.uniform(0, 1, 2))
        return (P[:, 0] > a) & (P[:, 0] < b)
    kind = rng.integers(3)
    if kind == 0:  # disk
        c = rng.uniform(0, 1, 2)
        r = rng.uniform(0.1, 0.5)
        return ((P - c) ** 2).sum(1) < r * r
    if kind == 1:  # half-plane
        th = rng.uniform(0, 2 * np.pi)
        n = np.array([np.cos(th), np.sin(th)])
        c = rng.uniform(0.2, 0.8, 2)
        return (P - c) @ n < 0
    A = rng.normal(size=(2, 2))  # ellipse
    c = rng.uniform(0, 1, 2)
    M = A @ A.T * rng.uniform(5, 60)
    D = P - c
    return np.einsum("ij,jk,ik->i", D, M, D) < 1


tally = Counter()
for _ in range(trials):
    n = rng.integers(4, 8)
    U = np.array([rand_set() for _ in range(n)])
    if (U.mean(1) < 0.01).any():
        continue
    p = U.mean(1)
    words = Counter(frozenset(np.flatnonzero(c).tolist()) for c in U.T)
    nerve = closure(words)
    q = {f: sum(k for w, k in words.items() if f <= w) / U.shape[1] for f in nerve}
    tally["configurations"] += 1
    for r in (0.1, 0.2, 0.3, 0.5):
        F = {frozenset()} | {frozenset([i]) for i in range(n)}
        for f in sorted(nerve, key=len):
            if len(f) >= 2 and all(f - {i} in F for i in f):
                if q[f] / (sum(p[i] * q[f - {i}] for i in f) / len(f)) > r:
                    F.add(f)
        L = leray_number(F).leray
        tally[(r, L)] += 1
        if L > d:
            tally[("inflated", r)] += 1
print(sorted(tally.items(), key=str))
