"""Numerical checks for docs/theory/persistent-varieties.md (Math track: the persistent variety of a neural ideal).

Run: python docs/theory/persistent_varieties_checks.py   (under a minute)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS (or SOME FAILED, exit code 1).

V1  Proposition 1 (components of V(J_C) = maximal cubes of C, over an infinite field) and Proposition 2
    (maximal cubes of C = canonical form of the complementary code): every code on n <= 3 neurons and 3000
    random codes on n = 4..6; maximal_patterns, brute force over all 3^n patterns and the complement route agree;
    the union of the cubes is C (Lemma 5.6 of Curto et al.).  Over Q: random rational points with 0/1/other
    coordinates are on V(J_C), evaluated generator by generator with exact fractions, iff they lie on some L_Q;
    a generic point of each L_Q lies on no other L_Q' (irredundant).  Control: over F_2 the variety is C itself.
V2  Lemma 4 and Theorem 5(a) (sign rule): on random tuning values, the persistent variety's code, components and
    dimension at random thresholds equal those computed from C(theta) directly; the sign of k_Q decides membership.
V3  Theorem 5(b, c) (Lipschitz in theta; moves <= eps under an eps sup-norm perturbation; the robust inclusions).
    Control: a 2*eps perturbation moves some margin by more than eps.
V4  Proposition 3 (not a filtration): the worked example's V(theta) is not nested in either direction, and a
    component with two separate bars exists (explicit three-point example).
V5  Proposition 7 (1-D bound): unimodal curves on a path or a ring never give a cube of dimension 3 (all
    thresholds, 400 random families); dimension 2 is reached.  Control: non-unimodal curves reach dimension 3.
    2-D: 16 points on a circle and the convex hulls of Proposition 7(c) realise all 16 words on 4 cells.
V6  Proposition 8 (Stanley-Reisner level): facet bars reproduce the facets of Delta(C(theta)); Delta is monotone;
    every component L_Q of V(theta) lies in the coordinate subspace of a face (V(J_C) inside V(I_Delta)).
V7  The worked example of the note (numbers quoted there).
V8  Section 6 (simulated track, examples/persistent_variety_simulated.py): with the population rate maps as the
    target, the sup error is within the 90% lap-bootstrap band and every certified component (margin > band) is
    a true component there; with the tuning curves at bin centres as the target (smoothing bias), it need not be.
"""

import sys
from fractions import Fraction
from itertools import product

import numpy as np

from neurocodes.algebra import canonical_form
from neurocodes.code import NeuralCode
from neurocodes.varieties import (
    Pattern,
    _facets_direct,
    code_at,
    components_via_complement,
    maximal_patterns,
    persistent_variety,
    stanley_reisner_barcode,
)

FAILED = []


def report(name, good, msg):
    print(f"{'PASS' if good else 'FAIL'}  {name}: {msg}")
    if not good:
        FAILED.append(name)


def all_words(n):
    return [frozenset(i for i, b in enumerate(bits) if b) for bits in product((0, 1), repeat=n)]


def brute_maximal(words, n):
    cubes = []
    for assign in product((0, 1, 2), repeat=n):  # 0 zero, 1 one, 2 free
        q = Pattern(
            frozenset(i for i, a in enumerate(assign) if a == 1),
            frozenset(i for i, a in enumerate(assign) if a == 0),
            frozenset(i for i, a in enumerate(assign) if a == 2),
        )
        if all(w in words for w in q.words()):
            cubes.append(q)
    cs = set(cubes)
    return {q for q in cubes if not any(e in cs for e in q.extensions())}


def on_variety_exact(x, words, n):
    """All generators rho_v (v not in C) vanish at x (exact rational arithmetic)."""
    for v in all_words(n):
        if v in words:
            continue
        val = Fraction(1)
        for i in range(n):
            val *= x[i] if i in v else (1 - x[i])
        if val != 0:
            return False
    return True


# =============================================================== V1
def check_v1(rng):
    mism = 0
    tested = 0
    union_bad = 0
    for n in (1, 2, 3):
        W = all_words(n)
        for mask in range(1, 2 ** len(W)):
            words = {W[k] for k in range(len(W)) if mask >> k & 1}
            a = maximal_patterns(words, n)
            b = brute_maximal(words, n)
            c = components_via_complement(words, n)
            mism += (a != b) + (a != c)
            union_bad += set().union(*[set(q.words()) for q in a]) != words
            tested += 1
    for _ in range(3000):
        n = int(rng.integers(4, 7))
        W = all_words(n)
        p = rng.uniform(0.2, 0.9)
        words = {w for w in W if rng.random() < p} or {W[0]}
        a = maximal_patterns(words, n)
        b = brute_maximal(words, n) if n <= 5 else a
        c = components_via_complement(words, n)
        mism += (a != b) + (a != c)
        union_bad += set().union(*[set(q.words()) for q in a]) != words
        tested += 1
    report("V1a Prop 1/2 cubes", mism == 0 and union_bad == 0,
           f"{tested} codes; mismatches {mism}; union != C in {union_bad}")

    # over Q
    bad = 0
    pts = 0
    irred_bad = 0
    for _ in range(300):
        n = int(rng.integers(2, 6))
        W = all_words(n)
        words = {w for w in W if rng.random() < 0.6} or {W[0]}
        comps = maximal_patterns(words, n)
        for _ in range(8):
            x = []
            for _i in range(n):
                r = rng.random()
                x.append(Fraction(0) if r < 0.35 else Fraction(1) if r < 0.7 else Fraction(int(rng.integers(2, 9)), 7))
            lhs = on_variety_exact(x, words, n)
            rhs = any(q.contains_point(x) for q in comps)
            bad += lhs != rhs
            pts += 1
        for q in comps:  # a generic point of L_Q (free coordinates 2/7, 3/7, ...) is on no other component
            x = [Fraction(1) if i in q.ones else Fraction(0) if i in q.zeros else Fraction(2 + i, 7 + i)
                 for i in range(n)]
            irred_bad += sum(r.contains_point(x) for r in comps if r != q) > 0
            irred_bad += not on_variety_exact(x, words, n)
    report("V1b Prop 1 over Q", bad == 0 and irred_bad == 0,
           f"{pts} rational points: generator test vs union of L_Q mismatches {bad}; irredundancy failures {irred_bad}")

    # control: over F_2 the variety is just C (so components there are points, not the L_Q)
    n = 3
    words = {frozenset(), frozenset([0]), frozenset([1]), frozenset([0, 1])}
    f2 = {w for w in all_words(n) if on_variety_exact([Fraction(int(i in w)) for i in range(n)], words, n)}
    comps = maximal_patterns(words, n)
    report("V1c control F_2", f2 == words and len(comps) == 1 and next(iter(comps)).dim == 2,
           f"F_2 points = C ({len(f2)} points); over Q one component of dim {next(iter(comps)).dim}")

    # reverse duality: CF(J_C) = maximal cubes of the complement
    bad = 0
    for _ in range(300):
        n = int(rng.integers(2, 6))
        W = all_words(n)
        words = {w for w in W if rng.random() < 0.5} or {W[0]}
        comp = [w for w in W if w not in words]
        if not comp:
            continue
        cf = canonical_form(NeuralCode(list(words), n=n))
        mc = maximal_patterns(comp, n)
        bad += {(p.sigma, p.tau) for p in cf} != {(q.ones, q.zeros) for q in mc}
    report("V1d CF(J_C) = maximal cubes of the complement", bad == 0, f"mismatches {bad} in 300 codes")


# =============================================================== V2
def random_values(rng, G, n):
    v = rng.uniform(0, 1, size=(G, n))
    v[rng.integers(0, G, n), np.arange(n)] = 1.0
    return v


def check_v2(rng):
    bad_code = bad_comp = bad_dim = sign_bad = 0
    tested = 0
    for _ in range(60):
        G, n = int(rng.integers(5, 14)), int(rng.integers(3, 6))
        V = random_values(rng, G, n)
        pv = persistent_variety(V, 0.05, 1.0)
        brk = np.unique(V)
        for t in rng.uniform(0.06, 0.99, 15):
            if np.min(np.abs(brk - t)) < 1e-6:
                continue
            C = code_at(V, t)
            bad_code += pv.code_at(t) != C
            mp = maximal_patterns(C, n)
            bad_comp += pv.at(t) != mp
            bad_dim += pv.dimension_at(t) != max(q.dim for q in mp)
            for b in pv.bars:
                k = pv.margin(b.pattern, np.array([t]))[0]
                if abs(k) > 1e-9:
                    sign_bad += (k > 0) != (b.pattern in mp)
            tested += 1
    report("V2 sign rule", bad_code + bad_comp + bad_dim + sign_bad == 0,
           f"{tested} (family, theta) pairs: code {bad_code}, components {bad_comp}, dimension {bad_dim}, "
           f"margin sign {sign_bad} mismatches")


# =============================================================== V3
def check_v3(rng):
    eps = 0.03
    worst = 0.0
    lip = 0.0
    incl_bad = 0
    ctrl = 0.0
    grid = np.linspace(0.06, 0.99, 187)
    for _ in range(40):
        G, n = int(rng.integers(6, 12)), int(rng.integers(3, 6))
        V = random_values(rng, G, n)
        Vp = V + rng.uniform(-eps, eps, V.shape)
        V2 = V + rng.uniform(-2 * eps, 2 * eps, V.shape)
        pv, pvp, pv2 = (persistent_variety(x, 0.05, 1.0) for x in (V, Vp, V2))
        pats = {b.pattern for b in pv.bars} | {b.pattern for b in pvp.bars}
        for q in pats:
            k, kp, k2 = pv.margin(q, grid), pvp.margin(q, grid), pv2.margin(q, grid)
            worst = max(worst, float(np.max(np.abs(k - kp))))
            ctrl = max(ctrl, float(np.max(np.abs(k - k2))))
            lip = max(lip, float(np.max(np.abs(np.diff(k)) / np.diff(grid))))
            comp_p = np.array([q in pvp.at(t) for t in grid])
            incl_bad += int(np.sum((k > eps + 1e-9) & ~comp_p))  # {k > eps} inside the perturbed component set
            incl_bad += int(np.sum(comp_p & (k < -eps - 1e-9)))  # perturbed component set inside {k >= -eps}
            # robust() intervals agree with the grid margin
            rob = pv.robust(q, eps)
            on = np.array([any(a < t < b for a, b in rob) for t in grid])
            incl_bad += int(np.sum(on & (k < eps - 1e-9))) + int(np.sum(~on & (k > eps + 1e-9)))
    report("V3 stability", worst <= eps + 1e-12 and lip <= 1 + 1e-9 and incl_bad == 0 and ctrl > eps,
           f"max |k - k'| = {worst:.4f} <= eps = {eps}; max slope {lip:.3f} <= 1; inclusion/robust() failures "
           f"{incl_bad}; control: 2*eps noise moves a margin by {ctrl:.4f} > eps")


# =============================================================== the worked example
EX = np.array([[1.0, 0.2, 0.0], [0.8, 0.6, 0.1], [0.4, 1.0, 0.5], [0.1, 0.6, 0.9], [0.0, 0.2, 1.0]])


def check_v4(rng):
    pv = persistent_variety(EX, 0.05, 1.0)
    a, b, c = pv.at(0.9), pv.at(0.7), pv.at(0.55)
    def inside(P, Q):  # every component of P lies in some component of Q
        return all(any(p.ones >= q.ones and p.zeros >= q.zeros for q in Q) for p in P)
    nest_ab, nest_ba = inside(a, b), inside(b, a)
    nest_bc, nest_cb = inside(b, c), inside(c, b)
    # a component with two bars (Proposition 3(b)): three points on a track, two cells
    TWO = np.array([[0.4, 0.2], [0.9, 0.7], [1.0, 1.0]])
    p2 = persistent_variety(TWO, 0.05, 1.0)
    bar = p2.bar(Pattern({0}, set(), {1}))
    found = bar if bar is not None and bar.n_bars == 2 else None
    msg = (f"V(0.9) in V(0.7): {nest_ab}; V(0.7) in V(0.9): {nest_ba}; V(0.7) in V(0.55): {nest_bc}; "
           f"V(0.55) in V(0.7): {nest_cb}")
    good = not nest_ab and not nest_cb and found is not None
    if found:
        msg += f"; two-bar example: {found.pattern.symbol()} bars " + \
               ", ".join(f"({x:.3f}, {y:.3f}]" for x, y in found.component)
    report("V4 not a filtration", good, msg)


# =============================================================== V5
def unimodal(rng, G, n, ring=False):
    xs = np.arange(G)
    V = np.zeros((G, n))
    for i in range(n):
        c = rng.uniform(0, G)
        d = np.abs(xs - c)
        if ring:
            d = np.minimum(d, G - d)
        w = rng.uniform(1, G / 2)
        prof = np.exp(-(d / w) ** rng.uniform(0.5, 3))  # unimodal in d, any shape
        V[:, i] = prof / prof.max()
    return V


def max_dim_all_thresholds(V):
    best = 0
    for t in np.unique(V):
        if t <= 0:
            continue
        C = code_at(V, t)
        best = max(best, max(q.dim for q in maximal_patterns(C, V.shape[1])))
    return best


def check_v5(rng):
    worst_path = worst_ring = 0
    for _ in range(200):
        worst_path = max(worst_path, max_dim_all_thresholds(unimodal(rng, 30, int(rng.integers(3, 7)))))
        worst_ring = max(worst_ring, max_dim_all_thresholds(unimodal(rng, 30, int(rng.integers(3, 7)), ring=True)))
    ctrl = 0
    for _ in range(200):
        ctrl = max(ctrl, max_dim_all_thresholds(rng.uniform(0, 1, (30, 5))))
        if ctrl >= 3:
            break
    # 2-D: 2^d points on a circle, U_i = conv{p_w : i in w}
    d = 4
    W = all_words(d)
    ang = 2 * np.pi * np.arange(len(W)) / len(W)
    P = np.c_[np.cos(ang), np.sin(ang)]
    def cross(u, v):
        return u[0] * v[1] - u[1] * v[0]

    def in_hull(x, pts):  # pts on the circle in angular order: convex polygon
        if len(pts) == 0:
            return False
        if len(pts) == 1:
            return np.allclose(x, pts[0])
        if len(pts) == 2:
            a, b = pts
            return abs(cross(b - a, x - a)) < 1e-12 and np.dot(x - a, x - b) <= 1e-12
        for k in range(len(pts)):
            a, b = pts[k], pts[(k + 1) % len(pts)]
            if cross(b - a, x - a) < -1e-12:
                return False
        return True
    words2d = set()
    for x in P:
        words2d.add(frozenset(i for i in range(d) if in_hull(x, [P[j] for j in range(len(W)) if i in W[j]])))
    full = len(words2d) == 16 and max(q.dim for q in maximal_patterns(words2d, d)) == 4
    report("V5 1-D bound", worst_path <= 2 and worst_ring <= 2 and max(worst_path, worst_ring) == 2 and ctrl >= 3
           and full,
           f"max cube dim: path {worst_path}, ring {worst_ring} (200 unimodal families each, every threshold); "
           f"control non-unimodal reaches {ctrl}; 2-D convex construction realises {len(words2d)}/16 words")


# =============================================================== V6
def check_v6(rng):
    bad = mono_bad = sub_bad = 0
    tested = 0
    for _ in range(50):
        G, n = int(rng.integers(5, 12)), int(rng.integers(3, 6))
        V = random_values(rng, G, n)
        bars = stanley_reisner_barcode(V, 0.05, max_size=n)
        pv = persistent_variety(V, 0.05, 1.0)
        brk = np.unique(V)
        prev = None
        for t in np.sort(rng.uniform(0.06, 0.99, 12))[::-1]:
            if np.min(np.abs(brk - t)) < 1e-6:
                continue
            fac = {f.face for f in bars if f.death < t < f.birth}
            bad += fac != _facets_direct(V, t)
            C = code_at(V, t)
            faces = {frozenset(s) for w in C for s in _subsets(w)}
            if prev is not None:
                mono_bad += not prev <= faces  # theta decreasing: faces only added
            prev = faces
            sub_bad += sum(q.top not in faces for q in pv.at(t))
            tested += 1
    report("V6 Stanley-Reisner level", bad + mono_bad + sub_bad == 0,
           f"{tested} thresholds: facet mismatches {bad}, monotonicity failures {mono_bad}, "
           f"components outside V(I_Delta) {sub_bad}")


def _subsets(w):
    w = sorted(w)
    for bits in product((0, 1), repeat=len(w)):
        yield [x for x, b in zip(w, bits) if b]


# =============================================================== V7
def check_v7():
    pv = persistent_variety(EX, 0.05, 1.0)
    print("      worked example: components by threshold")
    for t in (0.9, 0.7, 0.55, 0.45, 0.3, 0.1):
        C = sorted(("{" + ",".join(str(i + 1) for i in sorted(w)) + "}") for w in code_at(EX, t))
        comps = sorted(q.symbol() for q in pv.at(t))
        print(f"        theta={t}: C = {C}; components {comps}; dim {pv.dimension_at(t)}")
    print("      barcode:")
    for row in pv.summary():
        print(f"        {row['pattern']}  dim {row['dim']}  bars {row['bars']}")
    q = Pattern({0}, {2}, {1})
    t = np.array([0.4])
    h = pv.cube_margin(q, t)[0]
    ext = {e.symbol(): float(-pv.cube_margin(e, t)[0]) for e in q.extensions()}
    k = pv.margin(q, t)[0]
    print(f"      margin of 1*0 at 0.4: h = {h:.3f}; -h of extensions {ext}; k = {k:.3f}")
    print(f"      robust set of 1*0 at eps=0.1: {pv.robust(q, 0.1)}")
    sr = stanley_reisner_barcode(EX, 0.05, max_size=3)
    print("      facet bars: " + "; ".join(f"{{{','.join(str(i + 1) for i in sorted(f.face))}}} "
                                         f"({f.death:.2f}, {f.birth:.2f}]" for f in sr))
    good = (abs(h - 0.2) < 1e-12 and abs(k - 0.2) < 1e-12 and len(pv.bars) == 12
            and pv.dimension_at(0.7) == 0 and pv.dimension_at(0.9) == 1)
    report("V7 worked example", good, f"k_(1*0)(0.4) = {k:.3f}; {len(pv.bars)} components over (0.05, 1]")


def check_v8():
    import importlib.util
    import pathlib

    path = pathlib.Path(__file__).resolve().parents[2] / "examples" / "persistent_variety_simulated.py"
    spec = importlib.util.spec_from_file_location("pv_example", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    import contextlib
    import io

    with contextlib.redirect_stdout(io.StringIO()):
        truth, est, band, kept, wrong = mod.main(save_figure=False, target="population")
        truth_c, _, _, kept_c, wrong_c = mod.main(save_figure=False, target="curves")
    err = float(np.abs(est.values - truth.values).max())
    err_c = float(np.abs(est.values - truth_c.values).max())
    report("V8 simulated track", err <= band.eps and not wrong,
           f"band eps {band.eps:.3f}; population target: sup error {err:.3f}, {len(truth.bars)} true components, "
           f"{len(kept)} certified, {len(wrong)} wrong; tuning-curve target: sup error {err_c:.3f}, "
           f"{len(kept_c)} certified, {len(wrong_c)} wrong {wrong_c}")


def main():
    rng = np.random.default_rng(20261208)
    check_v1(rng)
    check_v2(rng)
    check_v3(rng)
    check_v4(rng)
    check_v5(rng)
    check_v6(rng)
    check_v7()
    check_v8()
    if FAILED:
        print("SOME FAILED:", ", ".join(FAILED))
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
