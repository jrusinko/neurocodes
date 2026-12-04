"""Worked examples for the textbook chapters (docs/manuscript/textbook/).

Every number quoted in a chapter's "Worked example" boxes is printed by this script, and the
key ones are asserted, so the text cannot drift from the computation. These are small
illustrative computations on toy codes, toy tuning curves and short simulations. They are
**not** results of the project: results are on the results pages and in the theory notes,
and the chapters copy those numbers from there (see ../claims.md).

Run:  python docs/manuscript/textbook/worked_examples.py          (all chapters, under a minute)
      python docs/manuscript/textbook/worked_examples.py 3 7      (chapters 3 and 7 only)

Needs only numpy and the neurocodes package (pip install -e .). Chapter 10 also imports the
companion script docs/theory/polarized_stability.py.
"""
from __future__ import annotations

import itertools
import math
import sys
from pathlib import Path

import numpy as np

from neurocodes import NeuralCode, canonical_form, local_obstructions, relation_tests, significant_relations
from neurocodes.algebra import PseudoMonomial, implied_by
from neurocodes.boolean import boolean_rank, interval_cost, order_score
from neurocodes.calibrated import hyper_cdf
from neurocodes.convexity import binomial_lower, binomial_upper
from neurocodes.dimension import closure, leray_number, reduced_betti
from neurocodes.dropout import barrier, corrected_ratio, estimate_dropout, sample_size, simulate_passes
from neurocodes.interval import interval_order, is_circular_interval_code, is_interval_code
from neurocodes.threshold import canonical_margin, threshold_sweep

ROOT = Path(__file__).resolve().parents[3]


def header(title: str) -> None:
    print("\n" + "=" * 78 + "\n" + title + "\n" + "=" * 78)


def close(a: float, b: float, tol: float = 5e-4) -> bool:
    return abs(a - b) <= tol


def pm(sigma=(), tau=()) -> PseudoMonomial:
    return PseudoMonomial(frozenset(sigma), frozenset(tau))


def word(s) -> str:
    return "{" + ",".join(str(i) for i in sorted(s)) + "}" if s else "∅"


# ------------------------------------------------------------------------------------------
# The running example: four place fields on a 100 cm track, 1 cm resolution, uniform occupancy.
TRACK = np.arange(100)
FIELDS = {0: (0, 40), 1: (30, 70), 2: (60, 100), 3: (32, 38)}  # half-open [a, b) in cm


def track_fields() -> np.ndarray:
    """(100, 4) boolean: point x lies in field i."""
    return np.stack([(TRACK >= a) & (TRACK < b) for a, b in FIELDS.values()], axis=1)


def atoms(F: np.ndarray) -> dict[frozenset, float]:
    """Atom probabilities under uniform occupancy."""
    out: dict[frozenset, float] = {}
    for row in F:
        w = frozenset(np.flatnonzero(row).tolist())
        out[w] = out.get(w, 0.0) + 1 / len(F)
    return out


def m1_word_probs(F: np.ndarray, eps: float, delta: float) -> dict[frozenset, float]:
    """Exact law of the observed word under model M1 (uniform occupancy)."""
    n = F.shape[1]
    out: dict[frozenset, float] = {}
    for row in F:
        on = np.where(row, 1 - delta, eps)
        for bits in itertools.product((0, 1), repeat=n):
            pr = float(np.prod([on[i] if b else 1 - on[i] for i, b in enumerate(bits)]))
            w = frozenset(i for i, b in enumerate(bits) if b)
            out[w] = out.get(w, 0.0) + pr / len(F)
    return out


def sample_m1(F: np.ndarray, T: int, eps: float, delta, rng) -> np.ndarray:
    x = rng.integers(0, len(F), T)
    inside = F[x]
    delta = np.broadcast_to(np.asarray(delta, float), (F.shape[1],))
    p_on = np.where(inside, 1 - delta, eps)
    return (rng.random(inside.shape) < p_on).astype(np.int8)


# ------------------------------------------------------------------------------------------
def chapter1() -> None:
    header("Chapter 1. Codes, atoms, canonical form, convexity")
    F = track_fields()
    at = atoms(F)
    print("Example 1.A  fields (cm):", FIELDS)
    for w in sorted(at, key=lambda w: (min(w) if w else -1, len(w))):
        print(f"  atom {word(w):10s} probability {at[w]:.2f}")
    assert close(at[frozenset({0, 1, 3})], 0.06) and close(at[frozenset({0})], 0.30)
    code = NeuralCode(set(at))
    cf = canonical_form(code)
    print("  canonical form:")
    for f in sorted(cf, key=lambda f: (f.degree, sorted(f.sigma), sorted(f.tau))):
        print("   ", f.describe(), " type", f.relation_type)
    assert pm((0, 2)) in cf and pm((3,), (0,)) in cf and pm((3,), (1,)) in cf

    f = pm((3,), (0,))
    print("Example 1.B  f = x3(1-x0) on words:",
          {word(w): int(3 in w and 0 not in w) for w in [frozenset({3}), frozenset({0, 3}), frozenset({1, 3})]})

    words = [frozenset(s) for s in [(0, 1), (0, 2), (1,), (2,), ()]]
    obs = local_obstructions(words)
    print("Example 1.C  code {01, 02, 1, 2, ∅}: local obstructions:",
          [(word(o.word), [word(x) for x in o.link], o.status) for o in obs])
    assert obs and obs[0].word == frozenset({0}) and obs[0].status == "non-contractible"

    probs = m1_word_probs(F, eps=0.01, delta=0.1)
    q = probs[frozenset({0, 2})]
    print(f"Example 1.D  M1 with eps=0.01, delta=0.1: P(observed word = {{0,2}}) = {q:.5f} per bin;"
          f" expected wait {1 / q:.0f} bins = {0.05 / q / 60:.1f} min at 50 ms")
    print(f"  words with positive probability: {sum(p > 0 for p in probs.values())} of 16")
    assert close(q, 0.005424, 2e-6)


# ------------------------------------------------------------------------------------------
def chapter2() -> None:
    header("Chapter 2. Violation ratio, barrier, sample size, thresholds")
    F = track_fields()
    a = F.mean(0)
    eps, delta = 0.01, 0.1
    probs = m1_word_probs(F, eps, delta)
    p = np.array([sum(v for w, v in probs.items() if i in w) for i in range(4)])
    q02 = sum(v for w, v in probs.items() if {0, 2} <= w)
    kap = q02 / (p[0] * p[2])
    bound = eps / p[0] + eps / p[2]
    print(f"Example 2.A  field shares a = {a.round(2).tolist()}; p_i = {p.round(4).tolist()}")
    print(f"  disjoint pair 0,2: q = {q02:.5f}, pi = {p[0] * p[2]:.5f}, kappa = {kap:.4f},"
          f" Theorem 2.5 bound = {bound:.4f}")
    assert kap <= bound and close(kap, 0.0539)

    # containment U3 ⊆ U0 with no false positives
    print("Example 2.B  containment U3 ⊆ U0, eps = 0:")
    for d in (0.15, 0.30):
        pr = m1_word_probs(F, 0.0, d)
        p0 = sum(v for w, v in pr.items() if 0 in w)
        p3 = sum(v for w, v in pr.items() if 3 in w)
        qv = sum(v for w, v in pr.items() if 3 in w and 0 not in w)
        k = qv / (p3 * (1 - p0))
        print(f"  delta = {d:.2f}: p0 = {p0:.3f}, kappa = {k:.4f} = delta/(1-p0) = {d / (1 - p0):.4f};"
              f" barrier r(1-p0) = {barrier(p0, 0.3):.4f} -> {'certifiable' if k < 0.3 else 'never certified'}")
    d_star = 0.3 * (1 - 0.4) / (1 - 0.3 * 0.4)
    print(f"  with p0 = (1-delta)*0.4 the barrier solves to delta < r(1-a)/(1-r a) = {d_star:.4f}")
    assert close(d_star, 0.2045)

    print("Example 2.C  scan of simulated M1 data (r = 0.3, alpha = 1e-3), eps = 0.01:")
    rng = np.random.default_rng(1)
    for d in (0.1, 0.4):
        for T in (100, 500, 5000, 50000):
            A = sample_m1(F, T, 0.01, d, rng)
            acc = {s.pm for s in significant_relations(NeuralCode.from_binary_matrix(A), max_degree=2,
                                                       max_ratio=0.3, alpha=1e-3)}
            print(f"  delta={d:.1f} T={T:6d}: U0∩U2=∅ {'accepted' if pm((0, 2)) in acc else 'not accepted':12s}"
                  f" U3⊆U0 {'accepted' if pm((3,), (0,)) in acc else 'not accepted'}")
    T690 = math.log(1000) / 0.01
    print(f"Example 2.D  Proposition 2.4: ln(1/alpha)/pi = ln(1000)/0.01 = {T690:.1f} bins")
    assert close(T690, 690.8, 0.05)

    x = np.arange(100.0)
    g = lambda c, w: np.exp(-((x - c) ** 2) / (2 * w**2))  # noqa: E731
    th = float(np.max(np.minimum(g(40, 8), g(60, 8))))
    print(f"Example 2.E  Gaussian fields c=40,60 cm, w=8: theta* = max_x min = {th:.4f}"
          f" = exp(-20^2/(8*8^2)) = {math.exp(-400 / 512):.4f}")
    inc = math.exp(-(4**2) / (2 * (10 - 5) ** 2))
    print(f"  containment of (c=50,w=5) in (c=54,w=10) holds for theta <= exp(-4^2/(2*5^2)) = {inc:.4f}")
    xf = np.linspace(0, 100, 100_001)
    gi, gj = np.exp(-((xf - 50) ** 2) / 50), np.exp(-((xf - 54) ** 2) / 200)
    ok = [t for t in np.linspace(0.05, 1, 951) if np.all((gi < t) | (gj >= t))]
    print(f"  grid check: containment holds up to theta = {max(ok):.3f}")
    assert close(th, 0.4578) and close(inc, 0.7261) and abs(max(ok) - inc) < 0.01


# ------------------------------------------------------------------------------------------
def episodic(n: int, T: int, p_on: float, L: int, rng) -> np.ndarray:
    """Independent cells whose activity comes in episodes of L bins, stationary rate p_on."""
    A = np.zeros((T, n), np.int8)
    start = p_on / L / (1 - p_on + p_on / L)
    for i in range(n):
        t = 0
        on = rng.random() < p_on
        while t < T:
            if on:
                A[t:t + L, i] = 1
                t += L
                on = False
            else:
                t += 1
                on = rng.random() < start
    return A


def chapter3() -> None:
    header("Chapter 3. Dependence and calibrated tests")
    E, L = 10.0, 20
    p_bins = math.exp(-E)
    p_eps = math.exp(-E / L)
    print(f"Example 3.A  T=4000, p=0.05 per cell: E = T p^2 = {4000 * 0.05**2:.0f}; O = 0;"
          f" bin-level Poisson p = e^-10 = {p_bins:.2e}; with 20-bin episodes E/L = {E / L}, p = {p_eps:.3f};"
          f" ratio e^(E(1-1/L)) = {math.exp(E * (1 - 1 / L)):.0f}")
    assert close(p_eps, 0.6065)

    rng = np.random.default_rng(3)
    n_pairs = bin_acc = thin_acc = 0
    for _ in range(4):
        A = episodic(10, 4000, 0.05, 20, rng)
        sig = significant_relations(NeuralCode.from_binary_matrix(A), max_degree=2, max_ratio=0.3, alpha=1e-3)
        bin_acc += sum(1 for s in sig if s.pm.relation_type == 1 and s.pm.degree == 2)
        cal = relation_tests(A, max_degree=2, max_ratio=0.3, alpha=1e-3, method="thinned")
        thin_acc += sum(1 for c in cal if len(c.sigma) == 2 and not c.tau)
        n_pairs += 45
    print(f"Example 3.B  4 simulations x 45 independent pairs, 20-bin episodes: bin-level Poisson calls"
          f" {bin_acc} ({100 * bin_acc / n_pairs:.1f}%) disjoint; thinned exact test calls {thin_acc}")

    T, K, m, n_obs = 200, 40, 40, 1
    Ehat = K * m / T
    pois = math.exp(-Ehat) * (1 + Ehat)
    fisher = hyper_cdf(n_obs, T, K, m)
    print(f"Example 3.C  T={T}, both cells on in {K} bins, co-firing O={n_obs}: E = {Ehat:.0f};"
          f" Poisson P(X<=1) = {pois:.5f}; Fisher (hypergeometric) = {fisher:.6f}")
    assert fisher < pois and close(pois, 0.00302, 1e-5)

    g, T2 = 10, 2000
    print(f"Example 3.D  Proposition 3.4: gap g={g} bins, T={T2}: shift p >= (2g+1)/T = {(2 * g + 1) / T2:.4f}")

    T3, p = 10000, 0.1
    N12, N13, N23 = 5, 100, 100
    E_ind = T3 * p**3
    facet = {"x1x2 * p3": N12 * p, "x1x3 * p2": N13 * p, "x2x3 * p1": N23 * p}
    print(f"Example 3.E  triple, T={T3}, p=0.1 each, N12={N12}, N13=N23={N13}, N123=0:"
          f" independence E = {E_ind:.0f}, p = {math.exp(-E_ind):.1e};"
          f" facet E's = {facet}; max p = e^-0.5 = {math.exp(-0.5):.2f}")


# ------------------------------------------------------------------------------------------
def chapter4() -> None:
    header("Chapter 4. Containment under dropout")
    G = 20
    fields = np.zeros((2, G), bool)
    fields[0, 8:12] = True    # cell i, 4 of 20 points
    fields[1, 4:16] = True    # cell j, 12 of 20 points: U_i ⊆ U_j
    eps, delta = 0.01, 0.4
    ai, aj = fields.mean(1)
    # exact population values (each pass visits every point once)
    pi_ = ai * (1 - delta) + (1 - ai) * eps
    pj_ = aj * (1 - delta) + (1 - aj) * eps
    q_ = ai * (1 - delta) * delta + (aj - ai) * eps * delta + (1 - aj) * eps * (1 - eps)
    plain_pop = q_ / (pi_ * (1 - pj_))
    corr_pop = (q_ - delta * pi_) / (pi_ * (1 - pj_ - delta))
    print("Example 4.A  U_i = points 8-11, U_j = points 4-15 of 20; delta=0.4, eps=0.01 for both cells")
    print(f"  population: p_i={pi_:.4f} p_j={pj_:.4f} q={q_:.5f}; plain kappa = {plain_pop:.3f};"
          f" corrected kappa~ = {corr_pop:.4f}; eps/p_i = {eps / pi_:.4f} (Theorem 4.1)")
    for n_pass in (50, 1000, 20000):
        out = simulate_passes(fields, n_passes=n_pass, eps=eps, delta=delta, seed=4)
        A = np.asarray(out[0] if isinstance(out, tuple) else out)
        ref = np.tile(fields.T, (A.shape[0] // G, 1))
        dhat = estimate_dropout(A, ref)
        p = A.mean(0)
        q = np.mean((A[:, 0] == 1) & (A[:, 1] == 0))
        plain = q / (p[0] * (1 - p[1]))
        corr = corrected_ratio(A, [0], [1], dhat)
        print(f"  {n_pass} passes: q_obs={q:.4f}; delta_hat_j={dhat[1]:.3f}; plain kappa = {plain:.3f};"
              f" corrected kappa~ = {corr:.3f}")
    assert close(plain_pop, 0.658, 1e-3) and close(corr_pop, eps / pi_, 1e-9)
    lo, hi = sample_size(0.4, 0.3 * 0.6 * 0.9, 1e-3)
    print(f"Example 4.B  sample_size(delta=0.4, gap=r(1-delta)(1-a_j) with a_j=0.1, alpha=1e-3):"
          f" lower {lo:.1f}, upper {hi:.1f} units")
    d_lap, d_bin = 0.3, 0.1
    dj = d_lap + (1 - d_lap) * d_bin
    print(f"Example 4.C  shared lap skips 30% + bin dropout 10%: delta_j = {dj:.2f}, delta_j|i = {d_bin:.2f}")
    assert close(dj, 0.37)


# ------------------------------------------------------------------------------------------
def chapter5() -> None:
    header("Chapter 5. Thresholds, time scales, persistence")
    x = np.arange(100.0)
    g = lambda c, w: np.exp(-((x - c) ** 2) / (2 * w**2))  # noqa: E731
    V = np.stack([g(40, 8), g(60, 8), g(50, 20)], axis=1)
    thetas = np.array([0.3, 0.6])
    cm = canonical_margin(V[:, :2], pm((0, 1)), thetas)
    print(f"Example 5.A  c_f for f = x0 x1 (c=40,60, w=8): c(0.3) = {cm[0]:.3f}, c(0.6) = {cm[1]:.3f}")
    assert close(cm[0], 0.3 - 0.4578, 2e-3) and close(cm[1], 0.6 - 0.4578, 2e-3)
    xf = np.arange(0, 100, 0.02)
    gf = lambda c, w: np.exp(-((xf - c) ** 2) / (2 * w**2))  # noqa: E731
    sw = threshold_sweep(np.stack([gf(40, 8), gf(60, 8), gf(50, 20)], axis=1), max_degree=2)
    print("  threshold_sweep (0.02 cm grid) with a third, wide field (c=50, w=20);"
          f" closed forms: containment below exp(-10^2/(2*12^2)) = {math.exp(-100 / 288):.4f},"
          f" disjoint above exp(-10^2/(2*28^2)) = {math.exp(-100 / (2 * 28**2)):.4f}")
    for b in sw.bars:
        print(f"    {b.pm.describe():32s} canonical on {[(round(lo, 4), round(hi, 4)) for lo, hi in b.canonical]}")
    for w in (8, 12, 4):
        e = 1 + (0.4 * 0.2 * 100 / w) ** 2
        print(f"Example 5.B  v=0.4 m/s, s=0.2 s, w={w} cm: exponent {e:.3f}; 30% of peak in spikes ="
              f" {0.3**e:.3f} of peak on the map")
    M = 2 * math.log(2 * 50 * 32 / 0.05) / 0.1**2
    print(f"Example 5.C  margin 0.1, n=50, G=32, beta=0.05: M*o_min = 2 ln(64000)/0.01 = {M:.0f}")
    for wi, wj, D in ((8, 8, 20), (6, 10, 20), (5, 10, 4)):
        cont = f"{math.exp(-D**2 / (2 * (wj - wi) ** 2)):.2e}" if wj > wi else "never (equal widths)"
        th = math.exp(-D**2 / (2 * (wi + wj) ** 2))
        print(f"Example 5.D  pass model wi={wi}, wj={wj}, Delta={D}: theta*_ij = {th:.4f};"
              f" containment below {cont}")


# ------------------------------------------------------------------------------------------
def chapter6() -> None:
    header("Chapter 6. Convexity certificates")
    eta, T = 1e-6, 10_000
    print(f"Example 6.A  extra atom eta=1e-6, T=1e4 bins: P(ever seen) = {1 - (1 - eta) ** T:.5f}")
    for blk in (1, 4):
        lo, hi = binomial_lower(5, 1000, 0.05, block=blk), binomial_upper(5, 1000, 0.05, block=blk)
        print(f"Example 6.B  count 5 of T=1000, alpha=0.05, block {blk}: [{lo:.5f}, {hi:.5f}]")
    def floor(eps, dlt, atoms, word=frozenset({0}), star=(0, 1, 2)):
        """Exact max(P(word)/kappa_word, P(all of star on)/(1-dlt)^3) under independent bit flips."""

        def k(w, v):
            out = 1.0
            for i in star:
                if i in v:
                    out *= (1 - dlt) if i in w else dlt
                else:
                    out *= eps if i in w else (1 - eps)
            return out

        q_word = sum(m * k(word, v) for v, m in atoms.items())
        q_face = sum(m * k(frozenset(star), v) for v, m in atoms.items())
        return max(q_word / ((1 - dlt) * (1 - eps) ** 2), q_face / (1 - dlt) ** 3)

    mu = 0.05
    star_atoms = {frozenset({0, 1}): mu / 2, frozenset({0, 2}): mu / 2, frozenset(): 1 - mu}
    for eps, d in ((0.0, 0.1), (0.0, 0.7), (0.05, 0.7)):
        approx = d * mu / (1 - eps) + eps * (1 - mu) / (1 - d)
        print(f"Example 6.C  floor, mu={mu}, eps={eps}, delta={d}: exact {floor(eps, d, star_atoms):.4f};"
              f" delta*mu/(1-eps) + eps*mu(empty)/(1-delta) = {approx:.4f}")
    # the obstruction of Example 1.C, observed under dropout of cells 1 and 2 only (cell 0 noise-free, eps = 0)
    m01 = m02 = 0.1
    for d in (0.1, 0.7):
        q0 = m01 * d + m02 * d
        print(f"Example 6.D  code {{01,02,1,2,∅}}, atoms 01 and 02 of mass 0.1, dropout {d} on cells 1,2:"
              f" spurious word {{0}} appears with probability {q0:.3f} per bin;"
              f" keep factor of the word = 1 (cell 0 never drops), so floor = {q0:.4f}")


# ------------------------------------------------------------------------------------------
def chapter7() -> None:
    header("Chapter 7. Interval codes and dimension")
    F = track_fields()
    code = NeuralCode(set(atoms(F)))
    print(f"Example 7.A  track code is an interval code: {is_interval_code(code)}")
    tri = NeuralCode([frozenset(s) for s in [(0,), (1,), (2,), (0, 1), (1, 2), (0, 2)]])
    print(f"  empty triangle {{0,1,2,01,12,02}} is an interval code: {is_interval_code(tri)}")
    assert is_interval_code(code) and not is_interval_code(tri)
    row = np.array([0, 1, 1, 0, 1, 0, 0])
    cost, blk = interval_cost(row)
    print(f"Example 7.B  row {row.tolist()}: fewest flips {cost:.0f}, block {blk}")
    assert cost == 1
    ivs = [(0, 5), (3, 8), (4, 10)]
    trip = (max(a for a, _ in ivs), min(b for _, b in ivs))
    print(f"Example 7.C  intervals {ivs}: triple overlap {trip} = overlap of 1st and 3rd {(4, 5)}")
    cx = {
        "empty triangle": closure([(0, 1), (1, 2), (0, 2)]),
        "chordless 4-cycle": closure([(0, 1), (1, 2), (2, 3), (0, 3)]),
        "4-cycle with chord": closure([(0, 1, 2), (0, 2, 3)]),
        "hollow tetrahedron": closure([(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]),
    }
    for name, K in cx.items():
        lr = leray_number(K)
        print(f"Example 7.D  {name:20s} reduced Betti {reduced_betti(K)}  Leray number {lr.leray}")
    N, Ni, Nj, Nij = 4000, 200, 150, 30
    Eij = Ni * Nj / N
    print(f"Example 7.E  lift: N={N}, N_i={Ni}, N_j={Nj}, N_ij={Nij}: E_ij = {Eij}; log-lift"
          f" = log(31/8.5) = {math.log((Nij + 1) / (Eij + 1)):.3f}")


# ------------------------------------------------------------------------------------------
def chapter8() -> None:
    header("Chapter 8. Place cells: readings")
    a, d = 0.2, 0.5
    pj = (1 - d) * a
    print(f"Example 8.A  field share 0.2, dropout 0.5: p_j = {pj:.2f}; barrier r(1-p_j) = {barrier(pj, 0.3):.2f}")
    truth = [pm((0, 2)), pm((1, 3))]
    inferred = [pm((0, 2)), pm((1,))]
    lenient = sum(implied_by(t, inferred) for t in truth) / len(truth)
    good = [f for f in inferred if f in truth or any(f == t for t in truth)]
    strict = sum(implied_by(t, good) for t in truth) / len(truth)
    precision = len(good) / len(inferred)
    print(f"Example 8.B  truth {{x0x2, x1x3}}, inferred {{x0x2, x1}}: lenient recall {lenient:.2f},"
          f" strict recall {strict:.2f}, precision {precision:.2f}")
    assert lenient == 1 and strict == 0.5
    print(f"Example 8.C  shift null with 200 shuffles: smallest p = 1/201 = {1 / 201:.4f}")
    bins_per_lap = 1.6 / 0.4 / 0.05
    print(f"Example 8.D  1.6 m at 0.4 m/s in 50 ms bins: {bins_per_lap:.0f} bins per lap;"
          f" 690 bins = {690 / bins_per_lap:.1f} laps")


# ------------------------------------------------------------------------------------------
TASTES = ["NaCl", "sucrose", "citric", "quinine"]


def chapter9() -> None:
    header("Chapter 9. Taste")
    rows = [("NaCl", "sucrose"), ("sucrose", "citric"), ("citric", "quinine"), ("NaCl", "sucrose", "citric"),
            tuple(TASTES), ("sucrose",), ("quinine",)]
    M = np.array([[t in r for t in TASTES] for r in rows], int)
    print("Example 9.A  toy taste fields:", [list(r) for r in rows])
    seen = set()
    for perm in itertools.permutations(range(4)):
        if perm[::-1] in seen:
            continue
        seen.add(perm)
        bad = order_score(M, list(perm)).violations
        print(f"  order {'-'.join(TASTES[i] for i in perm):34s} non-interval rows {bad}")
    print(f"Example 9.B  sign-flip test with 12 trials: smallest p = 2^-12 = {2**-12:.2e}")
    R = np.array([[0, 1, 0, 0], [1, 0, 1, 1], [1, 0, 1, 1], [0, 1, 0, 0]])
    r2, _ = boolean_rank(R)
    R3 = np.vstack([R, [1, 1, 0, 0]])
    r3, _ = boolean_rank(R3)
    print(f"Example 9.C  rows {{S}},{{N,C,Q}}: Boolean rank {r2}; add row {{N,S}}: rank {r3}")
    assert r2 == 2 and r3 == 3
    for th in (0, math.pi / 2, 2 * math.pi / 3, math.pi):
        cov = (math.pi / 2 - th) / (2 * math.pi)
        print(f"Example 9.D  angle {th:.3f}: noise covariance (pi/2-theta)/(2pi) = {cov:+.4f}")
    V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / math.sqrt(3)
    gram = np.unique((V @ V.T).round(4)).tolist()
    print(f"Example 9.E  tetrahedron directions in R^3: pairwise inner products {gram}")


# ------------------------------------------------------------------------------------------
def chapter10() -> None:
    header("Chapter 10. Polarized ideal invariants")
    sys.path.insert(0, str(ROOT / "docs" / "theory"))
    import polarized_stability as ps  # noqa: E402

    n = 3
    onehot = frozenset({1, 2, 4})
    a = ps.invariants(onehot, n)[:2]
    b = ps.invariants(onehot | {0}, n)[:2]
    print(f"Example 10.A  one-hot code n=3 (pdim, reg) = {a}; with silent word added = {b}")
    v, vbar = 0b000, 0b111
    cube = frozenset(range(8)) - {v, vbar}
    c1 = ps.invariants(cube, n)[:2]
    c2 = ps.invariants(cube | {vbar}, n)[:2]
    print(f"Example 10.B  cube minus {{000,111}}: (pdim, reg) = {c1}; add 111: {c2}")
    assert a == (n - 1, n + 1) and b == (n - 2, 2) and c1[1] == 2 * n - 1 and c2[1] == n


# ------------------------------------------------------------------------------------------
def chapter11() -> None:
    header("Chapter 11. Open problems: small instances")
    rows = [("NaCl", "citric"), ("citric", "sucrose"), ("sucrose", "quinine"), ("quinine", "NaCl")]
    M = np.array([[t in r for t in TASTES] for r in rows], int)
    best = min((sum(interval_cost(M[k, list(p)])[0] for k in range(len(M))), p)
               for p in itertools.permutations(range(4)))
    a_i, a_j, overlap = 0.4, 0.4, 0.2
    print(f"Example 11.B  U_i=[0,40), U_j=[20,60) on 100 cm: violation {a_i - overlap:.2f}, baseline"
          f" {a_i * (1 - a_j):.2f}, ratio {(a_i - overlap) / (a_i * (1 - a_j)):.3f}")
    print(f"Example 11.A  fewest flips over all 24 orders for {[list(r) for r in rows]}: {best[0]:.0f}"
          f" (order {'-'.join(TASTES[i] for i in best[1])})")


def chapter12() -> None:
    header("Chapter 12. References: following a citation, and checking the bibliography")
    # Example 12.A: what the cited theorem (Rosen-Zhang, F3) decides, and why its hypotheses matter.
    codes = {
        "path": ([{0}, {0, 1}, {1}, {1, 2}, {2}], 3),
        "ring": ([{0, 1}, {1, 2}, {0, 2}], 3),
        "gap": ([{0}, {1}], 2),
        "gap + empty word": ([set(), {0}, {1}], 2),
    }
    res = {}
    for name, (c, n) in codes.items():
        sparse, dense, circ = is_interval_code(c, n), is_interval_code(c, n, dense=True), is_circular_interval_code(c, n)
        order = interval_order(c, n)
        res[name] = (sparse, dense, circ)
        print(f"Example 12.A  {name:17s} {', '.join(word(w) for w in c):28s} line (sampled) {sparse!s:5s}"
              f"  line (open, dense) {dense!s:5s}  circle {circ!s:5s}"
              f"  order {'-'.join(word(w) for w in order) if order else 'none'}")
    assert res["path"] == (True, True, True) and res["ring"] == (False, False, True)
    assert res["gap"] == (True, False, True) and res["gap + empty word"] == (True, True, True)

    # Example 12.B: the bibliography checker on a toy repository with three planted mistakes.
    import importlib.util
    import tempfile

    spec = importlib.util.spec_from_file_location("references_check", ROOT / "docs/manuscript/references_check.py")
    rc = importlib.util.module_from_spec(spec)
    sys.modules["references_check"] = rc
    spec.loader.exec_module(rc)
    bib = (
        "@article{rosen2017dimension,\n  author = {Rosen, Zvi and Zhang, Yan X.},\n"
        "  title = {Convex Neural Codes in Dimension 1},\n  year = {2017},\n  eprint = {1702.06907},\n"
        "  x-status = {verified},\n  x-checked = {OpenAlex W2590680805, 2026-12-04},\n"
        "  x-read = {statement: Theorem 3.11},\n  x-topic = {codes},\n}\n"
    )
    note = "Interval codes are decided by consecutive ones [@rosen2017dimension; @booth1976pq].\n"
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        (root / "docs/manuscript/textbook").mkdir(parents=True)
        (root / "docs/manuscript/references.bib").write_text(bib, encoding="utf-8")
        (root / "docs/manuscript/textbook/12-references.md").write_text("", encoding="utf-8")
        (root / "docs/note.md").write_text(note, encoding="utf-8")
        errors, info = rc.run_checks(root, root / "docs/manuscript/references.bib",
                                     root / "docs/manuscript/textbook/12-references.md")
    for e in errors:
        print("Example 12.B  ERROR", e)
    print(f"Example 12.B  {info['entries']} entry, {info['citations']} citations, {len(errors)} errors")
    assert len(errors) == 3


CHAPTERS = {1: chapter1, 2: chapter2, 3: chapter3, 4: chapter4, 5: chapter5, 6: chapter6,
            7: chapter7, 8: chapter8, 9: chapter9, 10: chapter10, 11: chapter11, 12: chapter12}

if __name__ == "__main__":
    wanted = [int(a) for a in sys.argv[1:]] or list(CHAPTERS)
    for k in wanted:
        CHAPTERS[k]()
