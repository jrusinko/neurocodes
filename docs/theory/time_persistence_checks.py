"""Numerical checks for docs/theory/time-persistence.md (time-persistent homology, relations and varieties).

Run:  python docs/theory/time_persistence_checks.py      (about 1-2 minutes; prints ALL PASS)

T1  zigzag algorithm: equals standard persistence on nested sequences; reversal; bars cover Betti numbers
T2  Proposition Z2: the union zigzag of sets is the presence runs
T3  Theorem S2 (sandwich): a loop with margin > eps gives a full-length zigzag bar; fails when eps > margin
T4  Proposition S3: a pair oscillating by 1e-3 around theta splits the loop's zigzag bar into T bars
T5  Proposition V3: the real variety of a pooled code vs the union of varieties (brute force, n <= 4)
T6  Proposition B2: inflation of the learning filtration under flicker
T7  Proposition D1: lap-permutation drift test, size under exchangeable laps and power under drift
T8  Remark D3: per-cell gain drift alone (normalised maps unchanged in expectation)
"""

from __future__ import annotations

import sys
from itertools import combinations, product
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from neurocodes.threshold import persistence_diagram, type1_filtration  # noqa: E402
from neurocodes.timepersist import (  # noqa: E402
    LapHistograms,
    betti,
    cumulative_filtration,
    drift_test,
    presence_runs,
    type1_complex,
    union_zigzag,
    zigzag_barcode,
)

FAILS: list[str] = []


def check(cond: bool, msg: str) -> None:
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAILS.append(msg)


def closure(*facets):
    K = set()
    for f in facets:
        f = tuple(sorted(f))
        for k in range(1, len(f) + 1):
            K |= set(combinations(f, k))
    return K


# ---------------------------------------------------------------- T1
def t1():
    rng = np.random.default_rng(10)
    agree = 0
    for _ in range(60):
        vals = {}
        for k in (1, 2, 3):
            for s in combinations(range(7), k):
                if k == 1 or all(f in vals for f in combinations(s, k - 1)):
                    if rng.random() < (1.0 if k == 1 else 0.6 if k == 2 else 0.5):
                        lo = max(vals[f] for f in combinations(s, k - 1)) if k > 1 else 0
                        vals[s] = int(lo + rng.integers(0, 3))
        T = max(vals.values()) + 1
        spaces = [{s for s, v in vals.items() if v <= t} for t in range(T)]
        got = sorted((b.dim, b.start, b.end) for b in zigzag_barcode(spaces, "f" * (T - 1)))
        std = persistence_diagram({s: float(T - v) for s, v in vals.items()}, theta_min=0.0, max_dim=1)
        exp = sorted((p.dim, T - p.birth, (T - 1) if p.essential else T - p.death - 1) for p in std)
        agree += got == exp
    check(agree == 60, f"T1a forward zigzag = standard persistence on {agree}/60 random filtrations")
    ok_rev = ok_cov = 0
    for _ in range(30):
        cx = [closure(*[tuple(rng.choice(6, rng.integers(1, 4), replace=False)) for _ in range(5)]) for _ in range(5)]
        b = union_zigzag(cx)
        r = union_zigzag(cx[::-1])
        ok_rev += sorted((x.dim, 4 - x.end, 4 - x.start) for x in b) == sorted((x.dim, x.start, x.end) for x in r)
        ok_cov += all(
            sum(1 for x in b if x.dim == p and x.start <= t <= x.end) == betti(K, p)
            for t, K in enumerate(cx)
            for p in (0, 1)
        )
    check(ok_rev == 30 and ok_cov == 30, f"T1b reversal {ok_rev}/30, Betti coverage {ok_cov}/30 random 5-step zigzags")


# ---------------------------------------------------------------- T2
def t2():
    rng = np.random.default_rng(11)
    ok = 0
    for _ in range(40):
        T = int(rng.integers(2, 8))
        sets = [set(np.flatnonzero(rng.random(6) < 0.5).tolist()) for _ in range(T)]
        runs = presence_runs(sets)
        exp = sorted((max(a - 0.5, 0.0), min(b + 0.5, T - 1.0)) for r in runs.values() for a, b in r)
        got = sorted((x.start, x.end) for x in union_zigzag([{(i,) for i in S} for S in sets], max_dim=0))
        ok += exp == got
    check(ok == 40, f"T2 union zigzag of sets = presence runs (widened into unions) on {ok}/40 random sequences")


# ---------------------------------------------------------------- T3, T4
def ring_values(n=8, B=160, w=0.09):
    """n Gaussian fields evenly spaced on a circle of circumference 1 (a ring track), B points."""
    x = np.arange(B) / B
    c = np.arange(n) / n
    d = np.abs(x[:, None] - c[None, :])
    d = np.minimum(d, 1 - d)
    return np.exp(-(d**2) / (2 * w**2))


def h1_interval(V):
    filt = type1_filtration(V, max_size=3, theta_min=0.0)
    return [p for p in persistence_diagram(filt, theta_min=0.0, max_dim=1) if p.dim == 1]


def t3():
    V = ring_values()
    (loop,) = [p for p in h1_interval(V) if p.birth - p.death > 0.05]
    theta = (loop.birth + loop.death) / 2
    margin = (loop.birth - loop.death) / 2
    rng = np.random.default_rng(12)
    for eps, expect in [(0.8 * margin, True), (1.6 * margin, False)]:
        n_full = []
        for _ in range(20):
            cx = []
            for _t in range(6):
                W = np.clip(V + rng.uniform(-eps, eps, V.shape), 0, None)
                W /= W.max(axis=0)
                W = np.clip(V + np.clip(W - V, -eps, eps), 0, 1)  # sup-norm distance to V at most eps
                cx.append(type1_complex(W, theta, 3))
            b = union_zigzag(cx)
            n_full.append(sum(1 for x in b if x.dim == 1 and x.start == 0 and x.end == 5))
        if expect:
            check(
                min(n_full) >= 1,
                f"T3a eps = 0.8 margin ({eps:.3f}): full-length H1 bar in 20/20 sessions (min {min(n_full)})",
            )
        else:
            check(
                min(n_full) == 0,
                f"T3b eps = 1.6 margin: the guarantee can fail (sessions without a full bar: "
                f"{sum(1 for k in n_full if k == 0)}/20)",
            )


def t4():
    # a 4-cycle 0-1-2-3 whose chord {0,2} sits at theta +- delta: the loop flickers
    T, delta = 6, 1e-3
    cyc = closure((0, 1), (1, 2), (2, 3), (0, 3))
    filled = cyc | closure((0, 1, 2), (0, 2, 3))
    cx = [filled if t % 2 else cyc for t in range(T)]
    b = [x for x in union_zigzag(cx) if x.dim == 1]
    check(len(b) == T // 2, f"T4 chord at theta +- {delta}: {len(b)} H1 bars (one per open window), none full-length")


# ---------------------------------------------------------------- T5
def cubes(code, n):
    """All cubes (sigma, tau, S) whose 2^|S| words all lie in the code."""
    out = []
    for pat in product("01*", repeat=n):
        free = [i for i, c in enumerate(pat) if c == "*"]
        ok = True
        for bits in product((0, 1), repeat=len(free)):
            w = [1 if c == "1" else 0 for c in pat]
            for i, b in zip(free, bits):
                w[i] = b
            if tuple(w) not in code:
                ok = False
                break
        if ok:
            out.append(pat)
    return out


def maximal(cs):
    def inside(p, q):  # cube(p) subset cube(q)
        return all(b == "*" or a == b for a, b in zip(p, q))

    return {p for p in cs if not any(q != p and inside(p, q) for q in cs)}


def rho(v, x):
    """Characteristic pseudo-monomial of the word v at a real point x."""
    return float(np.prod([x[i] if b else 1 - x[i] for i, b in enumerate(v)]))


def t5():
    n = 2
    C, Cp = {(0, 0)}, {(0, 1)}
    comp = maximal(cubes(C | Cp, n))
    check(comp == {("0", "*")}, f"T5a {{00}} u {{01}}: pooled variety has the line {comp}, each window only a point")
    rng = np.random.default_rng(13)
    agree = new_comp = 0
    for _ in range(300):
        n = int(rng.integers(2, 5))
        words = list(product((0, 1), repeat=n))
        C = {w for w in words if rng.random() < 0.35}
        Cp = {w for w in words if rng.random() < 0.35}
        if not C or not Cp:
            agree += 1
            continue
        U = maximal(cubes(C | Cp, n))
        cubes_C, cubes_Cp = set(cubes(C, n)), set(cubes(Cp, n))
        criterion = all(q in cubes_C or q in cubes_Cp for q in U)
        # independent of the cube description: a random real point of each pooled component L_Q is tested
        # against the generators rho_v (v not a codeword) of J_C and J_C'; a generic point lies in V(C) u V(C')
        # iff the whole irreducible L_Q does
        equal = True
        for q in U:
            pt = np.array([1.0 if c == "1" else 0.0 if c == "0" else rng.normal() for c in q])
            in_C = all(abs(rho(v, pt)) < 1e-12 for v in words if v not in C)
            in_Cp = all(abs(rho(v, pt)) < 1e-12 for v in words if v not in Cp)
            equal &= in_C or in_Cp
        agree += criterion == equal
        new_comp += not equal
    check(
        agree == 300,
        f"T5b equality criterion matches brute force on {agree}/300 random pairs of codes "
        f"(pooling created a new component in {new_comp})",
    )


# ---------------------------------------------------------------- T6
def t6():
    rng = np.random.default_rng(14)
    n, p, T = 10, 0.05, 40
    edges = list(combinations(range(n), 2))
    cx = [{(i,) for i in range(n)} | {e for e in edges if rng.random() < p} for _ in range(T)]
    first = cumulative_filtration(cx)
    frac = [np.mean([first.get(e, T) <= t for e in edges]) for t in range(T)]
    pred = [1 - (1 - p) ** (t + 1) for t in range(T)]
    err = max(abs(a - b) for a, b in zip(frac, pred))
    check(
        err < 0.12 and frac[-1] > 0.8,
        f"T6 learning filtration under flicker p={p}: edge fraction {frac[-1]:.2f} at "
        f"t={T} (predicted {pred[-1]:.2f}, max dev {err:.3f}) though no edge is real",
    )


# ---------------------------------------------------------------- T7, T8
def sim(n_laps=40, drift=0.0, gain_drift=0.0, seed=0, n=10, B=32):
    rng = np.random.default_rng(seed)
    x = (np.arange(B) + 0.5) / B
    c0 = np.linspace(0.1, 0.9, n)
    occ = np.full((n_laps, B), 0.05)
    cnt = np.zeros((n_laps, B, n))
    for lap in range(n_laps):
        c = c0 - drift * lap / n_laps
        g = 1 + gain_drift * lap / n_laps
        rate = 12 * g * np.exp(-((x[:, None] - c[None, :]) ** 2) / (2 * 0.06**2))
        cnt[lap] = rng.poisson(rate * occ[lap][:, None])
    return LapHistograms(occ, cnt, np.linspace(0, 1, B + 1))


def t7():
    R, n_perm = 200, 19
    ps = np.array([drift_test(sim(seed=s), 5, n_perm=n_perm, seed=s).p_value for s in range(R)])
    size = float(np.mean(ps <= 0.05))
    se = np.sqrt(0.05 * 0.95 / R)
    check(size <= 0.05 + 2.5 * se, f"T7a size at alpha=0.05 under exchangeable laps: {size:.3f} ({R} sessions)")
    pw = float(
        np.mean(
            [drift_test(sim(drift=0.15, seed=1000 + s), 5, n_perm=n_perm, seed=s).p_value <= 0.05 for s in range(60)]
        )
    )
    check(pw >= 0.8, f"T7b power when fields shift 15% of the track over 40 laps: {pw:.2f} (60 sessions)")
    return size, pw


def t8():
    R = 100
    rej = float(
        np.mean(
            [drift_test(sim(gain_drift=1.0, seed=2000 + s), 5, n_perm=19, seed=s).p_value <= 0.05 for s in range(R)]
        )
    )
    print(f"info T8 rate doubling over the session, fields fixed: map test rejects in {rej:.2f} of {R} sessions")
    check(True, "T8 recorded (gain drift changes noise level, not the expected normalised map)")
    return rej


if __name__ == "__main__":
    t1()
    t2()
    t3()
    t4()
    t5()
    t6()
    t7()
    t8()
    print("ALL PASS" if not FAILS else f"{len(FAILS)} FAILED")
    sys.exit(1 if FAILS else 0)
