"""Adversarial computations for the independent review of persistent-varieties.md
(research/reviews/2026-12-09-math-persistent-varieties-review.md).

Not a check script of the note and not run by CI (the file name has no "check").  Every
quantity is recomputed here from the definitions, with exact rational arithmetic, without
the note's check script; the package is called only to compare its output with this
independent computation.  Run from the repository root (about 1 minute):

    python docs/theory/persistent_varieties_review_adversarial.py

R1  f_{sigma,tau} = sum of rho_w over cube(Q), and sum over all v of rho_v = 1, as polynomials
    over any field (both sides multilinear, so agreement on {0,1}^n is equality); this gives
    "pseudo-monomial in J^k_C iff it vanishes on C" over every field, not only F_2 (P2, P8(a))
R2  P1(a)(b): exact evaluation of every generator of J^k_C at rational points, all codes n <= 3
    (C empty and C = {0,1}^n included) and random codes n = 4
R3  P1(c) and P2: maximal cubes by brute-force containment vs maximal_patterns,
    components_via_complement and canonical_form(C^c); all codes n <= 3, random n = 4, 5
R4  Lemma 4, T5(a)(c)(d), Lipschitz part of T5(b): random families n = 4 with tied tenths, every
    threshold j/40, exact; perturbation eps = 1/10 with values allowed outside [0, 1]
R5  P7(a): every family of 3 intervals (path) / 3 arcs (cycle, empty and full arcs included),
    G <= 9: the free part never takes all 8 values; distinct values <= 2d+1 (path), max(2d,1) (cycle)
R6  P8(c): facet bars vs the facets of Delta(C(theta)), with theta*_empty = +inf and
    max(empty) = -inf; P8(d): a facet bar of length 0 that becomes non-empty under an
    eps-perturbation (ends move by <= eps, but a bar can appear)
R7  package persistent_variety: components at thresholds off the breakpoints vs brute force
"""

import itertools
import random
from fractions import Fraction as Fr

import numpy as np

from neurocodes.algebra import canonical_form
from neurocodes.code import NeuralCode
from neurocodes.varieties import components_via_complement, maximal_patterns, persistent_variety

F = frozenset
INF = float("inf")
ok = True
rng = random.Random(20261208)


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}", flush=True)


def subsets(n):
    return [F(s) for r in range(n + 1) for s in itertools.combinations(range(n), r)]


def patterns(n):
    """All (sigma, tau, S) as triples of frozensets."""
    for a in itertools.product((0, 1, 2), repeat=n):  # 1 on, 0 off, 2 free
        yield (
            F(i for i in range(n) if a[i] == 1),
            F(i for i in range(n) if a[i] == 0),
            F(i for i in range(n) if a[i] == 2),
        )


def cube(Q):
    s, t, S = Q
    return [s | F(x) for r in range(len(S) + 1) for x in itertools.combinations(sorted(S), r)]


def fst(sig, tau, x):
    v = Fr(1)
    for i in sig:
        v *= x[i]
    for j in tau:
        v *= 1 - x[j]
    return v


def rho(v, n, x):
    return fst(v, F(range(n)) - v, x)


def max_cubes(C, n):
    cs = [Q for Q in patterns(n) if all(w in C for w in cube(Q))]
    sets = {Q: set(cube(Q)) for Q in cs}
    return {Q for Q in cs if not any(sets[Q] < sets[R] for R in cs)}


def sym(Q, n):
    s, t, S = Q
    return "".join("1" if i in s else "0" if i in t else "*" for i in range(n))


# ------------------------------------------------------------------ R1
bad = 0
for n in range(1, 6):
    pts = [tuple(Fr(int(b)) for b in bits) for bits in itertools.product((0, 1), repeat=n)]
    pts += [tuple(Fr(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(n)) for _ in range(30)]
    for Q in patterns(n):
        for x in pts:
            if fst(Q[0], Q[1], x) != sum(rho(w, n, x) for w in cube(Q)):
                bad += 1
    for x in pts:
        if sum(rho(v, n, x) for v in subsets(n)) != 1:
            bad += 1
report(
    "R1 identities",
    bad == 0,
    f"f = sum rho over the cube and sum rho = 1, n <= 5, 0/1 and random rational points: {bad} failures",
)

# ------------------------------------------------------------------ R2
VALS = [Fr(0), Fr(1), Fr(1, 2), Fr(2), Fr(-1), Fr(3, 7)]


def pattern_of(x):
    n = len(x)
    return (
        F(i for i in range(n) if x[i] == 1),
        F(i for i in range(n) if x[i] == 0),
        F(i for i in range(n) if x[i] not in (0, 1)),
    )


def on_LQ(x, Q):
    return all(x[i] == 1 for i in Q[0]) and all(x[j] == 0 for j in Q[1])


bad = cases = 0
codes = []
for n in (1, 2, 3):
    words = subsets(n)
    for mask in range(2 ** len(words)):
        codes.append((n, {w for k, w in enumerate(words) if mask >> k & 1}))
for _ in range(300):
    words = subsets(4)
    codes.append((4, {w for w in words if rng.random() < 0.6}))
for n, C in codes:
    mc = max_cubes(C, n) if C else set()
    pts = (
        [x for x in itertools.product(VALS, repeat=n)]
        if n <= 2
        else [tuple(rng.choice(VALS) for _ in range(n)) for _ in range(60)]
    )
    for x in pts:
        cases += 1
        inV = all(rho(v, n, x) == 0 for v in subsets(n) if v not in C)
        crit = all(w in C for w in cube(pattern_of(x)))
        union = any(on_LQ(x, Q) for Q in mc)
        if not (inV == crit == union):
            bad += 1
    if {
        w
        for w in subsets(n)
        if all(rho(v, n, tuple(Fr(int(i in w)) for i in range(n))) == 0 for v in subsets(n) if v not in C)
    } != C:
        bad += 1
report(
    "R2 P1(a)(b)",
    bad == 0,
    f"{cases} exact point tests on {len(codes)} codes (C empty and C full included): {bad} failures",
)

# ------------------------------------------------------------------ R3
bad = 0
ncodes = 0
pool = [c for c in codes if c[0] <= 3]
for _ in range(150):
    for n in (4, 5):
        pool.append((n, {w for w in subsets(n) if rng.random() < 0.55}))
for n, C in pool:
    if not C:
        continue
    ncodes += 1
    mine = {sym(Q, n) for Q in max_cubes(C, n)}
    pkg = {p.symbol() for p in maximal_patterns(list(C), n)}
    viac = {p.symbol() for p in components_via_complement(list(C), n)}
    comp = [w for w in subsets(n) if w not in C]
    cf = canonical_form(NeuralCode(n=n, codewords=comp)) if comp else {None}
    cfsym = set()
    for pm in cf:
        if pm is None:  # C^c empty: J_{C^c} is the whole ring, CF = {1}
            cfsym.add("*" * n)
        else:
            cfsym.add("".join("1" if i in pm.sigma else "0" if i in pm.tau else "*" for i in range(n)))
    if not (mine == pkg == viac == cfsym):
        bad += 1
report(
    "R3 P1(c), P2",
    bad == 0,
    f"{ncodes} non-empty codes (all n <= 3, random n = 4, 5): brute force = maximal_patterns"
    f" = via complement = CF(J_(C^c)); {bad} mismatches",
)


# ------------------------------------------------------------------ R4
def ab(lam, x, w):
    n = len(lam[0])
    b = min((lam[x][i] for i in w), default=INF)
    a = max((lam[x][j] for j in range(n) if j not in w), default=-INF)
    return a, b


def code_at(lam, th):
    n = len(lam[0])
    return {F(i for i in range(n) if row[i] >= th) for row in lam}


def g(lam, w, th):
    return max(min(b - th, th - a) for a, b in (ab(lam, x, w) for x in range(len(lam))))


def h(lam, Q, th):
    return min(g(lam, w, th) for w in cube(Q))


def ext(Q):
    s, t, S = Q
    return [(s - {i}, t, S | {i}) for i in s] + [(s, t - {j}, S | {j}) for j in t]


def k(lam, Q, th):
    return min([h(lam, Q, th)] + [-h(lam, R, th) for R in ext(Q)])


thetas = [Fr(j, 40) for j in range(1, 41)]
n = 4
fails = {"L4": 0, "a": 0, "lip": 0, "c": 0, "d": 0}
fam = 0
eps = Fr(1, 10)
for _ in range(60):
    G = rng.randint(1, 6)
    lam = [[Fr(rng.randint(0, 10), 10) for _ in range(n)] for _ in range(G)]
    lam2 = [[v + Fr(rng.randint(-10, 10), 100) for v in row] for row in lam]  # |lam - lam2| <= 1/10, may leave [0, 1]
    fam += 1
    pats = list(patterns(n))
    kv = {}
    for th in thetas:
        C, C2 = code_at(lam, th), code_at(lam2, th)
        for w in subsets(n):
            inL = any(a < th <= b for a, b in (ab(lam, x, w) for x in range(G)))
            gw = g(lam, w, th)
            if (w in C) != inL or (gw > 0 and w not in C) or (w in C and gw < 0):
                fails["L4"] += 1
        comps = max_cubes(C, n)
        comps2 = max_cubes(C2, n)
        for Q in pats:
            kq = k(lam, Q, th)
            kv[(Q, th)] = kq
            if (kq > 0 and Q not in comps) or (kq < 0 and Q in comps):
                fails["a"] += 1
            kq2 = k(lam2, Q, th)
            if abs(kq - kq2) > eps or abs(h(lam, Q, th) - h(lam2, Q, th)) > eps:
                fails["c"] += 1
            if (kq > eps and Q not in comps2) or (Q in comps2 and kq < -eps):
                fails["c"] += 1
        lo = max((len(Q[2]) for Q in pats if h(lam, Q, th) > eps), default=-1)
        hi = max(len(Q[2]) for Q in pats if h(lam, Q, th) >= -eps)
        d2 = max(len(Q[2]) for Q in comps2)
        if not (lo <= d2 <= hi):
            fails["d"] += 1
    for Q in pats:
        for t1, t2 in zip(thetas, thetas[1:]):
            if abs(kv[(Q, t1)] - kv[(Q, t2)]) > t2 - t1:
                fails["lip"] += 1
report(
    "R4 Lemma 4, T5",
    not any(fails.values()),
    f"{fam} families, n = 4, |X| <= 6, ties, 40 thresholds, all 81 patterns: failures {fails}",
)


# ------------------------------------------------------------------ R5
def path_intervals(G):
    out = [F()]
    for a in range(G):
        for b in range(a, G):
            out.append(F(range(a, b + 1)))
    return out


def cycle_arcs(G):
    out = {F(), F(range(G))}
    for a in range(G):
        for length in range(1, G):
            out.add(F((a + t) % G for t in range(length)))
    return list(out)


worst = {}
viol = 0
for kind, maker in (("path", path_intervals), ("cycle", cycle_arcs)):
    for G in range(1, 10):
        fams = maker(G)
        for d in (1, 2, 3):
            mx = 0
            for U in itertools.combinations_with_replacement(fams, d):
                vals = {F(s for s in range(d) if x in U[s]) for x in range(G)}
                mx = max(mx, len(vals))
            bound = 2 * d + 1 if kind == "path" else max(2 * d, 1)
            viol += mx > bound or (d == 3 and mx == 8)
            worst[(kind, d)] = max(worst.get((kind, d), 0), mx)
report(
    "R5 P7(a)",
    viol == 0 and worst[("path", 3)] < 8 and worst[("cycle", 3)] < 8 and worst[("cycle", 2)] == 4,
    f"G <= 9, all families of 1-3 intervals/arcs: max distinct free parts {worst}; 0 = {viol} violations",
)


# ------------------------------------------------------------------ R6
def star(lam, s):
    if not s:
        return INF
    return max(min(row[i] for i in s) for row in lam)


def facets(C):
    faces = {F(x) for w in C for r in range(len(w) + 1) for x in itertools.combinations(sorted(w), r)}
    return {f for f in faces if not any(f < g2 for g2 in faces)}


bad = checked = 0
for _ in range(80):
    n = rng.randint(1, 4)
    G = rng.randint(1, 6)
    lam = [[Fr(rng.randint(0, 10), 10) for _ in range(n)] for _ in range(G)]
    for th in thetas:
        fs = facets(code_at(lam, th))
        for Fc in subsets(n):
            death = max((star(lam, Fc | {v}) for v in range(n) if v not in Fc), default=-INF)
            inbar = death < th <= star(lam, Fc)
            checked += 1
            bad += inbar != (Fc in fs)
# P8(d): a length-0 bar that appears under an eps-perturbation
lam = [[Fr(4, 10), Fr(4, 10)]]  # face {0}: theta* = 0.4, death theta*_{01} = 0.4: empty bar (0.4, 0.4]
lam2 = [[Fr(45, 100), Fr(4, 10)]]  # ends move by 0.05: bar (0.4, 0.45] is non-empty
b1 = (star(lam, F({0, 1})), star(lam, F({0})))
b2 = (star(lam2, F({0, 1})), star(lam2, F({0})))
appear = b1[0] >= b1[1] and b2[0] < b2[1]
report(
    "R6 P8(c)(d)",
    bad == 0 and appear,
    f"{checked} (face, threshold) pairs, n <= 4, F = empty and F = [n] included: {bad} mismatches; "
    f"facet {{1}} bar {tuple(map(float, b1))} -> {tuple(map(float, b2))} under a 0.05 perturbation (appears: {appear})",
)

# ------------------------------------------------------------------ R7
bad = tests = 0
for _ in range(40):
    n = rng.randint(2, 4)
    G = rng.randint(2, 7)
    lam = [[Fr(rng.randint(0, 10), 10) for _ in range(n)] for _ in range(G)]
    pv = persistent_variety(np.array(lam, dtype=float), theta_min=0.05, theta_max=1.0)
    for j in range(2, 40):
        th = Fr(2 * j + 1, 80)  # off every breakpoint (breakpoints are tenths)
        if th > 1:
            continue
        tests += 1
        mine = {sym(Q, n) for Q in max_cubes(code_at(lam, th), n)}
        pkg = {p.symbol() for p in pv.at(float(th))}
        bad += mine != pkg
report(
    "R7 package bars",
    bad == 0,
    f"{tests} (family, threshold) tests off breakpoints, n <= 4: {bad} mismatches with brute force",
)

print("ALL PASS" if ok else "SOME FAILED")
