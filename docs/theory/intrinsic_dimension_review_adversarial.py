"""Adversarial computations for the independent review of T2 (research/reviews/2026-12-05-math-intrinsic-dimension-review.md).

Not a check script of the note and not run by CI (the file name has no "check").  Run from the repository root:

    python docs/theory/intrinsic_dimension_review_adversarial.py               # R1-R4, about 1 minute
    python docs/theory/intrinsic_dimension_review_adversarial.py --mutations   # also R5, several minutes

R1  the note's statistic dhat, recomputed with an independent GF(2) homology routine, on the D1 and D3 complexes
R2  the upper-bound check (local Leray over all W) can fail: on the circle cover without (G) it reads 2 > 1
R3  counterexample search beyond product covers: random open boxes covering the open interval / open square
    (intersections of boxes are boxes, so (G) holds; codewords exact from the grid of all endpoints).
    T2(a): local Leray <= d for every cover; T2-m: dhat_{d+2} = d whenever (E2) holds with |tau| <= d+2
R4  boundary: V = [0, 1] (allowed by the T1 setting, but a manifold WITH boundary), U1 = [0, 0.5), U2 = (0.4, 1].
    R is compact, so Lemma E's last clause would give (E) with B = [0, 0.4]; yet dhat_3 = 0, not 1.
    T2(b) needs V without boundary; with V = (0, 1) both cells touch the edge, (E2) fails and dhat = 0 is allowed.
R5  (--mutations) sabotage the note's check script and count FAIL lines / nonzero exits
"""

import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CHECKS = HERE / "intrinsic_dimension_checks.py"
SRC = CHECKS.read_text()
ns = {"__name__": "defs"}
exec(
    compile(SRC.split("# ============================================================ D1")[0], str(CHECKS), "exec"), ns
)
dhat, local_leray, closure_upto, pc, arcs, intervals = (
    ns[k] for k in ("dhat", "local_leray_all_w", "closure_upto", "pc", "arcs", "intervals")
)
F = frozenset
ok = True


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}", flush=True)


# ------------------------------------------------------------------ R1: independent homology
def rank2(M):
    M = M.copy() % 2
    r = 0
    for c in range(M.shape[1]):
        piv = np.nonzero(M[r:, c])[0]
        if len(piv) == 0:
            continue
        p = r + piv[0]
        M[[r, p]] = M[[p, r]]
        for q in np.nonzero(M[:, c])[0]:
            if q != r:
                M[q] ^= M[r]
        r += 1
        if r == M.shape[0]:
            break
    return r


def red_betti(faces, k):
    """Reduced Betti number b~_k over GF(2); faces is a set of frozensets containing the empty face."""
    by = {}
    for f in faces:
        by.setdefault(len(f) - 1, []).append(tuple(sorted(f)))

    def bd(dim):
        A, B = by.get(dim, []), by.get(dim - 1, [])
        if not A or not B:
            return 0
        idx = {f: i for i, f in enumerate(B)}
        M = np.zeros((len(B), len(A)), np.uint8)
        for j, f in enumerate(A):
            for v in range(len(f)):
                M[idx[f[:v] + f[v + 1 :]], j] = 1
        return rank2(M)

    return len(by.get(k, [])) - bd(k) - bd(k + 1)


def my_dhat(faces, m):
    """Definition of the note, written from scratch: 1 + max k <= m-3 with H~_k(lk(i)[V_i - tau]) != 0."""
    faces = {f for f in faces if len(f) <= m} | {F()}
    best = 0
    for i in set().union(*faces):
        lk = {f - {i} for f in faces if i in f}
        Vi = set().union(*lk)
        for tau in faces:
            if i not in tau:
                continue
            sub = {f for f in lk if f <= Vi - tau}
            for k in range(m - 3, best - 1, -1):
                if k >= 0 and red_betti(sub, k):
                    best = k + 1
                    break
    return best


print("R1  dhat recomputed with independent GF(2) homology")
RADIAL3 = [(-0.1, 0.4, False), (0.3, 0.7, False), (0.6, 1.1, False)]
long_arc = [(0.075, 0.975, True)] + arcs(3, 150 / 360)
cases = [
    ("ring 8 arcs", [arcs(8, 0.3)], 3, 1),
    ("annulus 8 x 3", [arcs(8, 0.3), intervals(3, 0.42)], 4, 2),
    ("annulus 3 x 3", [arcs(3, 150 / 360), RADIAL3], 4, 2),
    ("2-torus 4 x 4", [arcs(4, 0.3), arcs(4, 0.3)], 4, 2),
    ("open square 4 x 4", [intervals(4, 0.32), intervals(4, 0.32)], 4, 2),
    ("circle without (G)", [long_arc], 4, 2),
    ("thin annulus", [arcs(8, 0.3), [(-0.1, 1.1, False)]], 4, 1),
]
for name, fac, m, want in cases:
    N = pc(fac).nerve(m)
    a, b = dhat(N, m)[0], my_dhat(N, m)
    report(f"R1 {name}", a == b == want, f"script dhat_{m} = {a}, independent = {b}, note says {want}")
s3 = {F(c) for k in range(5) for c in itertools.combinations(range(5), k)}
vals = [(dhat(s3, m)[0], my_dhat(s3, m)) for m in (4, 5)]
report(
    "R1 3-sphere (boundary of the 4-simplex)", vals == [(0, 0), (3, 3)], f"(script, independent) at m = 4, 5: {vals}"
)

# ------------------------------------------------------------------ R2: the upper-bound check can fail
print("R2  local Leray check on a cover that is not good")
ub, exh = local_leray(pc([long_arc]).nerve(4), 4)
report("R2 circle without (G): local Leray exceeds d = 1", ub == 2 and exh, f"local Leray = {ub} (exhaustive: {exh})")


# ------------------------------------------------------------------ R3: random box covers
def box_atoms(lo, hi, d):
    cuts = [np.unique(np.clip(np.r_[0, 1, lo[:, c], hi[:, c]], 0, 1)) for c in range(d)]
    P = np.array(list(itertools.product(*[(e[:-1] + e[1:]) / 2 for e in cuts])))
    return np.all((P[:, None, :] > lo[None]) & (P[:, None, :] < hi[None]), axis=2)


print("R3  random open boxes covering (0,1)^d, d = 1, 2")
for seed, trials in ((1, 60), (2, 45)):
    g = np.random.default_rng(seed)
    tally = {1: [0, 0, 0, 0], 2: [0, 0, 0, 0]}
    bad = []
    for trial in range(trials):
        d = [1, 2, 2][trial % 3] if seed == 2 else [1, 2][trial % 2]
        n = (7 if seed == 1 else 8) if d == 1 else (14 if seed == 1 else 24)
        hr = (0.12, 0.45) if (d == 1 or seed == 1) else (0.1, 0.3)
        for _ in range(200):
            c = g.uniform(0, 1, (n, d))
            h = g.uniform(*hr, (n, d))
            lo, hi = c - h, c + h
            ind = box_atoms(lo, hi, d)
            if ind.any(1).all():
                break
        else:
            continue
        interior = np.all((lo > 0) & (hi < 1), axis=1)
        cws = {F(np.flatnonzero(r).tolist()) for r in ind}
        N = closure_upto(cws, d + 3)
        dh = dhat(N, d + 2)[0]
        ub, _ = local_leray(N, d + 3, cap=12, samples=80, seed=trial)
        enc = [len(w) for w in cws if all(interior[j] for j in w)]
        e_ok = bool(enc) and min(enc) <= d + 2
        t = tally[d]
        t[0] += 1
        t[1] += ub <= d
        t[2] += e_ok
        t[3] += (dh == d) if e_ok else (dh <= d)
        if ub > d or dh > d or (e_ok and dh != d):
            bad.append((trial, d, dh, ub, e_ok))
    report(
        f"R3 seed {seed}",
        not bad,
        "; ".join(
            f"d={d}: {t[0]} covers, upper bound {t[1]}, (E2) {t[2]}, dhat as predicted {t[3]}" for d, t in tally.items()
        )
        + f"; violations {bad}",
    )

# ------------------------------------------------------------------ R4: boundary
print("R4  a visited region with boundary")
edge = closure_upto([{0}, {0, 1}, {1}], 3)  # codewords of U1 = [0, 0.5), U2 = (0.4, 1] on [0, 1]
lk0 = {f - {0} for f in edge if 0 in f}
h0 = red_betti({f for f in lk0 if f <= {1}}, 0)
report(
    "R4 V = [0,1]: Lemma E's compact case gives (E) with tau = {0}, but the link has no hole",
    dhat(edge, 3)[0] == 0 and my_dhat(edge, 3) == 0 and h0 == 0,
    f"lk(0)[V_0 - tau] = one point, H~_0 = {h0}; dhat_3 = {dhat(edge, 3)[0]} (T2(b) would give 1)",
)

# ------------------------------------------------------------------ R5: mutations of the check script
MUTATIONS = [
    ("W = V_i (tau not removed)", "W = F(set().union(*lk) - tau)", "W = F(set().union(*lk) - {i})"),
    (
        "truncation k <= m-2",
        "k = top_degree({f for f in lk if f <= W}, m - 3)",
        "k = top_degree({f for f in lk if f <= W}, m - 2)",
    ),
    ("off by one in the reading", "best, wit = k + 1, (i, W, k)", "best, wit = k + 2, (i, W, k)"),
    (
        "only tau = {i}",
        "    for tau in sorted(faces, key=len):",
        "    for tau in sorted([t for t in faces if len(t) <= 1], key=len):",
    ),
    (
        "every cell interior",
        "all(fac[cell[c]][2] or (fac[cell[c]][0] > 0 and fac[cell[c]][1] < 1) for c, fac in enumerate(factors))",
        "True",
    ),
    ("threshold outside the windows (r = 0.9)", "r, m = 0.3, 4", "r, m = 0.9, 4"),
]
if "--mutations" in sys.argv:
    print("R5  mutations of intrinsic_dimension_checks.py (each must print FAIL or exit nonzero)")
    caught = 0
    with tempfile.TemporaryDirectory() as tmp:
        for name, old, new in MUTATIONS:
            assert old in SRC, name  # the first occurrence is the one in dhat
            p = Path(tmp) / "mutant.py"
            p.write_text(SRC.replace(old, new, 1))
            try:
                out = subprocess.run([sys.executable, str(p)], capture_output=True, text=True, timeout=240)
                fails, code = out.stdout.count("[FAIL]"), out.returncode
            except subprocess.TimeoutExpired as e:
                fails, code = (e.stdout or b"").decode().count("[FAIL]"), "timeout"
            hit = fails > 0 or code not in (0, "timeout")
            caught += hit
            print(f"    {name}: FAIL lines {fails}, exit {code} -> {'caught' if hit else 'NOT caught'}", flush=True)
    report("R5 mutations caught", caught == len(MUTATIONS), f"{caught} of {len(MUTATIONS)}")

print("ALL PASS" if ok else "SOME FAILED")
sys.exit(0 if ok else 1)
