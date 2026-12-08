"""Checks for the worked examples of docs/experiments/brainstorm-model-space.md.

Exact (noise-free) codes only.  Each example builds the code of a population
from its fields, takes the complex of the code truncated at ``max_size = m``,
and reports Betti numbers over GF(2) (and, for X6, over Q) and the truncated
local dimension ``dhat_m`` of MATH T2 (docs/theory/intrinsic-dimension.md,
Definition 2.3).  ``closure_upto``, ``links_of`` and ``dhat`` are copied from
docs/theory/intrinsic_dimension_checks.py, which cannot be imported because it
runs its checks at import.

    X1  three tuned intervals read 1; three nested up-sets (monotone cells) read 0
    X2  a square explored in 2-D: tuned in both coordinates reads 2; tuned in x and
        monotone in y reads 1; a tuned-x population plus a monotone-y population reads 0
    X3  labelled lines (disjoint fields): one piece per cell, reads 0
    X4  random mixed selectivity (no geometry): reads the largest value visible (2)
        and shows hollows
    X5  a Y-shaped maze (three arms meeting): no loop, reads 1; the junction cell's
        link has three pieces, an arm cell's link two
    X6  the 6-vertex projective plane (an axial direction space): Betti (1,1,1) over
        GF(2), (1,0,0) over Q; reads 2
    X7  control: eight arcs on a ring read 1

Run: ``PYTHONPATH=src python docs/experiments/brainstorm_checks.py`` (about 5 s); prints ALL PASS.
"""

import sys
from itertools import combinations

import numpy as np

from neurocodes.dimension import reduced_betti

F = frozenset
ok = True


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}", flush=True)


# ------------------------------------------------- copied from intrinsic_dimension_checks.py
def closure_upto(codewords, m):
    """All nonempty subsets of size <= m of the codewords, plus the empty face."""
    out = {F()}
    for c in codewords:
        c = sorted(c)
        for k in range(1, min(m, len(c)) + 1):
            out.update(F(s) for s in combinations(c, k))
    return out


def links_of(faces):
    verts = sorted(set().union(*faces))
    lk = {i: set() for i in verts}
    for f in faces:
        for i in f:
            lk[i].add(f - {i})
    return lk


def top_degree(sub, kmax):
    """Largest k in [0, kmax] with H~_k(sub) != 0 over GF(2), or -1."""
    b = reduced_betti(sub, max_degree=kmax)
    ks = [k for k in b if 0 <= k <= kmax]
    return max(ks) if ks else -1


def dhat(faces, m):
    """Truncated local dimension (Definition 2.3 of intrinsic-dimension.md), with a witness."""
    faces = {f for f in faces if len(f) <= m} | {F()}
    lks = links_of(faces)
    best, wit, seen = 0, None, set()
    for tau in sorted(faces, key=len):
        for i in tau:
            lk = lks[i]
            W = F(set().union(*lk) - tau)
            if (i, W) in seen:
                continue
            seen.add((i, W))
            k = top_degree({f for f in lk if f <= W}, m - 3)
            if k + 1 > best:
                best, wit = k + 1, (i, W, k)
                if best == m - 2:
                    return best, wit
    return best, wit


# ------------------------------------------------------------------------- helpers
def betti_gf2(faces, top):
    rb = reduced_betti(faces, max_degree=top)
    b = [rb.get(k, 0) for k in range(top + 1)]
    b[0] += 1
    return tuple(b)


def betti_q(faces, top):
    """Betti numbers over Q from ranks of real boundary matrices (small complexes only)."""
    by = {}
    for f in faces:
        if f:
            by.setdefault(len(f) - 1, []).append(tuple(sorted(f)))
    idx = {k: {s: j for j, s in enumerate(sorted(v))} for k, v in by.items()}
    rank = {}
    for k in range(1, top + 2):
        if k not in by or k - 1 not in by:
            rank[k] = 0
            continue
        M = np.zeros((len(by[k - 1]), len(by[k])))
        for j, s in enumerate(sorted(by[k])):
            for t in range(len(s)):
                M[idx[k - 1][s[:t] + s[t + 1:]], j] = (-1) ** t
        rank[k] = int(np.linalg.matrix_rank(M))
    return tuple(len(by.get(k, [])) - rank.get(k, 0) - rank.get(k + 1, 0) for k in range(top + 1))


def code(cells, points):
    words = {F(i for i, c in enumerate(cells) if c(p)) for p in points}
    words.discard(F())
    return words


def link_pieces(faces, i):
    """Number of connected pieces of the link of vertex i (as a graph on its neighbours)."""
    lk = links_of(faces)[i]
    verts = set().union(*lk)
    parent = {v: v for v in verts}

    def find(v):
        while parent[v] != v:
            v = parent[v]
        return v

    for f in lk:
        if len(f) == 2:
            a, b = sorted(f)
            parent[find(a)] = find(b)
    return len({find(v) for v in verts})


# ------------------------------------------------------------------------------- X1
three_intervals = {F({0}), F({0, 1}), F({1}), F({1, 2}), F({2})}  # (0,2), (1,3), (2,4)
three_upsets = {F({0}), F({0, 1}), F({0, 1, 2})}  # (0,inf), (1,inf), (2,inf)
fi, fu = closure_upto(three_intervals, 3), closure_upto(three_upsets, 3)
di, wi = dhat(fi, 3)
du, wu = dhat(fu, 3)
report("X1 three tuned intervals read 1", di == 1 and betti_gf2(fi, 1) == (1, 0),
       f"Betti {betti_gf2(fi, 1)}, dhat_3 = {di}, witness cell {wi[0]}, W = {sorted(wi[1])}")
report("X1 three nested up-sets read 0", du == 0 and betti_gf2(fu, 1) == (1, 0),
       f"Betti {betti_gf2(fu, 1)}, dhat_3 = {du} (the complex is a full triangle)")

# ------------------------------------------------------------------------------- X2
g = np.linspace(0.01, 0.99, 60)
square = [(x, y) for x in g for y in g]
cx, cy, ty = np.linspace(0, 1, 6), np.linspace(0, 1, 6), np.linspace(0.1, 0.8, 4)
tuned_tuned = [lambda p, c=c, e=e: abs(p[0] - c) < 0.15 and abs(p[1] - e) < 0.15 for c in cx for e in cy]
tuned_mono = [lambda p, c=c, t=t: abs(p[0] - c) < 0.15 and p[1] > t for c in cx for t in ty]
two_pops = [lambda p, c=c: abs(p[0] - c) < 0.15 for c in cx] + [lambda p, t=t: p[1] > t for t in ty]
res = {}
for name, cells in [("tuned x and y", tuned_tuned), ("tuned x, monotone y", tuned_mono),
                    ("tuned-x cells + monotone-y cells", two_pops)]:
    fc = closure_upto(code(cells, square), 4)
    res[name] = (len(cells), dhat(fc, 4)[0], betti_gf2(fc, 2))
report("X2 square: tuned/tuned 2, tuned/monotone 1, two populations 0",
       [v[1] for v in res.values()] == [2, 1, 0] and all(v[2] == (1, 0, 0) for v in res.values()),
       "; ".join(f"{k}: {v[0]} cells, Betti {v[2]}, dhat_4 = {v[1]}" for k, v in res.items()))

# ------------------------------------------------------------------------------- X3
ll = closure_upto({F({i}) for i in range(6)}, 4)
report("X3 labelled lines: six pieces, read 0", betti_gf2(ll, 2) == (6, 0, 0) and dhat(ll, 4)[0] == 0,
       f"Betti {betti_gf2(ll, 2)}, dhat_4 = {dhat(ll, 4)[0]}")

# ------------------------------------------------------------------------------- X4
out = []
for s in range(3):
    A = np.random.default_rng(s).random((40, 12)) < 0.3
    fr = closure_upto({F(np.flatnonzero(r).tolist()) for r in A if r.any()}, 4)
    out.append((betti_gf2(fr, 2), dhat(fr, 4)[0]))
report("X4 random mixed selectivity (12 cells, 40 conditions, p = 0.3): reads 2 with hollows, 3/3 seeds",
       all(d == 2 and b[2] > 0 for b, d in out), "; ".join(f"Betti {b}, dhat_4 = {d}" for b, d in out))

# ------------------------------------------------------------------------------- X5
pts = [(arm, t) for arm in "abc" for t in np.linspace(0, 1, 100)]
cells = [lambda p, a=a, c=c: p[0] == a and abs(p[1] - c) < 0.2 for a in "abc" for c in (0.3, 0.6, 0.9)]
cells.append(lambda p: p[1] < 0.2)  # junction cell (index 9)
fy = closure_upto(code(cells, pts), 4)
junction, arm = link_pieces(fy, 9), link_pieces(fy, 1)
report("X5 Y-shaped maze: Betti (1,0,0), reads 1, junction link 3 pieces, arm link 2",
       betti_gf2(fy, 2) == (1, 0, 0) and dhat(fy, 4)[0] == 1 and junction == 3 and arm == 2,
       f"Betti {betti_gf2(fy, 2)}, dhat_4 = {dhat(fy, 4)[0]}, pieces of lk(junction) = {junction}, "
       f"of lk(middle of arm a) = {arm}")

# ------------------------------------------------------------------------------- X6
rp2 = [(1, 2, 3), (1, 3, 4), (1, 4, 5), (1, 5, 6), (1, 6, 2), (2, 3, 5), (3, 4, 6), (4, 5, 2), (5, 6, 3), (6, 2, 4)]
frp = closure_upto({F(t) for t in rp2}, 4)
nv, ne = len({f for f in frp if len(f) == 1}), len({f for f in frp if len(f) == 2})
report("X6 projective plane: GF(2) Betti (1,1,1), Q Betti (1,0,0), reads 2, Euler characteristic 1",
       betti_gf2(frp, 2) == (1, 1, 1) and betti_q(frp, 2) == (1, 0, 0) and dhat(frp, 4)[0] == 2
       and nv - ne + len(rp2) == 1,
       f"GF(2) {betti_gf2(frp, 2)}, Q {betti_q(frp, 2)}, dhat_4 = {dhat(frp, 4)[0]}, V-E+F = {nv - ne + len(rp2)}")

# ------------------------------------------------------------------------------- X7
ang = np.linspace(0, 2 * np.pi, 400, endpoint=False)
centres = np.linspace(0, 2 * np.pi, 8, endpoint=False)
arcs = [lambda p, c=c: np.cos(p[0] - c) > np.cos(np.pi / 4 + 0.15) for c in centres]
fa = closure_upto(code(arcs, [(a,) for a in ang]), 4)
report("X7 control: eight arcs on a ring, Betti (1,1,0), read 1",
       betti_gf2(fa, 2) == (1, 1, 0) and dhat(fa, 4)[0] == 1, f"Betti {betti_gf2(fa, 2)}, dhat_4 = {dhat(fa, 4)[0]}")

print("ALL PASS" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
