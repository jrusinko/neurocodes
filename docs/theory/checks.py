"""Numerical checks for docs/theory/statistical-canonical-form.md.

Run: python docs/theory/checks.py   (about a minute)
Each check prints PASS/FAIL with the numbers compared.
"""
import math
import numpy as np
from neurocodes import NeuralCode
from neurocodes.noise import significant_relations

rng = np.random.default_rng(0)


def words_from(active):
    from collections import Counter
    c = Counter(frozenset(np.flatnonzero(row).tolist()) for row in active)
    return c


# --- Check 1: Theorem 2 formulas (q_f, pi_f, kappa_f) against Monte Carlo -------------
# Stimulus space: 400 points on [0,1], uniform mu. Fields: intervals.
G = np.linspace(0, 1, 400, endpoint=False)
U = {0: (0.10, 0.30), 1: (0.40, 0.60), 2: (0.05, 0.65), 3: (0.25, 0.45)}
ind = np.array([[(a <= x < b) for (a, b) in U.values()] for x in G], dtype=float)  # 400 x 4
eps = np.array([0.02, 0.03, 0.01, 0.02])
dlt = np.array([0.30, 0.20, 0.40, 0.25])
s = ind * (1 - dlt) + (1 - ind) * eps  # s_i(x)
p = s.mean(axis=0)


def kappa(sigma, tau):
    q = np.mean(np.prod(s[:, sigma], axis=1) * np.prod(1 - s[:, tau], axis=1))
    pi = np.prod(p[sigma]) * np.prod(1 - p[tau])
    return q, pi, q / pi


T = 2_000_000
x = rng.integers(0, len(G), T)
obs = rng.random((T, 4)) < s[x]
ok = True
for sigma, tau, name in [([0, 1], [], "Type 1: U0∩U1=∅"), ([0], [2], "Type 2: U0⊆U2"), ([3], [0, 1], "Type 2: U3⊆U0∪U1")]:
    q, pi, k = kappa(sigma, tau)
    viol = obs[:, sigma].all(axis=1) & ~obs[:, tau].any(axis=1)
    phat = obs.mean(axis=0)
    k_mc = viol.mean() / (np.prod(phat[sigma]) * np.prod(1 - phat[tau]))
    good = abs(k - k_mc) < 0.01 + 0.02 * k
    ok &= good
    print(f"[{'PASS' if good else 'FAIL'}] check1 {name}: kappa formula {k:.4f}  Monte Carlo {k_mc:.4f}")

# closed forms of Corollary 3
a = ind.mean(axis=0)
# Type 1 pair 0,1, first order: eps1/((1-d0)... use exact pair formula
q_exact = a[0]*(1-dlt[0])*eps[1] + a[1]*(1-dlt[1])*eps[0] + (1-a[0]-a[1])*eps[0]*eps[1]
q, pi, k = kappa([0, 1], [])
good = abs(q - q_exact) < 1e-12
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] check1 Type-1 pair closed form q={q_exact:.6f} vs {q:.6f}")
# Type 2 single containment at eps=0: kappa = d_j/(1-a_j(1-d_j))
s0 = ind * (1 - dlt)
p0 = s0.mean(axis=0)
q0 = np.mean(s0[:, 0] * (1 - s0[:, 2]))
k0 = q0 / (p0[0] * (1 - p0[2]))
pred = dlt[2] / (1 - a[2] * (1 - dlt[2]))
good = abs(k0 - pred) < 1e-12
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] check1 Type-2 eps=0 closed form kappa={pred:.4f} vs {k0:.4f}")

# --- Check 2: clumped (autocorrelated) activity makes the Poisson test anti-conservative --
# n independent neurons -> every relation has kappa = 1 (no true relation).
def markov_activity(T, n, p_on, dwell):
    """Two-state chains with stationary P(on)=p_on and mean on-dwell `dwell` bins."""
    a_off = 1 / dwell                      # P(on -> off)
    a_on = a_off * p_on / (1 - p_on)       # P(off -> on)
    st = rng.random(n) < p_on
    out = np.empty((T, n), dtype=bool)
    for t in range(T):
        out[t] = st
        u = rng.random(n)
        st = np.where(st, u >= a_off, u < a_on)
    return out

results = {}
for dwell in (1, 5, 20):
    acc, tot = 0, 0
    for rep in range(20):
        act = markov_activity(4000, 10, 0.05, dwell)
        code = NeuralCode(words_from(act), n=10)
        rel = significant_relations(code, max_degree=2, max_ratio=0.3, alpha=1e-3)
        acc += sum(1 for r in rel if r.pm.relation_type == 1 and len(r.pm.sigma) == 2)
        tot += 45
    results[dwell] = acc / tot
    print(f"[info] check2 independent neurons (no true relation), on-dwell {dwell:>2} bins: "
          f"share of the 45 pairs falsely accepted as disjoint = {acc / tot:.3f}")
good = results[1] < 0.01 and results[20] > 10 * max(results[1], 1e-3)
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] check2 the Poisson test is calibrated for independent bins but not for autocorrelated ones")

# --- Check 3: threshold domination lemma (Theorem 5c) on random unimodal curves --------
viol = 0
for _ in range(2000):
    c1, c2 = rng.random(2); w1, w2 = 0.05 + 0.2 * rng.random(2)
    l1 = np.exp(-0.5 * ((G - c1) / w1) ** 2); l2 = np.exp(-0.5 * ((G - c2) / w2) ** 2)
    dominated = np.all(l1 <= l2 + 1e-12)
    all_theta = all(np.all((l2 >= th) | ~(l1 >= th)) for th in np.linspace(0.01, 0.99, 99))
    if dominated and not all_theta:
        viol += 1
    if all_theta and not np.all(l1 <= l2 + 0.02):  # converse up to grid resolution of theta
        viol += 1
good = viol == 0
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] check3 containment at all thresholds <=> normalized-rate domination ({viol} violations in 2000 pairs)")

# --- Check 4: critical threshold of a Type-1 relation = max_x min_i normalized rate --------
viol = 0
for _ in range(500):
    cs = rng.random(3); ws = 0.05 + 0.2 * rng.random(3)
    L = np.exp(-0.5 * ((G[:, None] - cs) / ws) ** 2)
    crit = L.min(axis=1).max()
    for th in np.linspace(0.01, 0.99, 50):
        nonempty = np.any((L >= th).all(axis=1))
        if nonempty != (th <= crit):
            viol += 1
good = viol == 0
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] check4 U_sigma(theta) nonempty iff theta <= max_x min_i rate ({viol} violations)")

# --- Check 5: Proposition 7, a spurious local obstruction from a convex 1-D code ---------
from itertools import combinations as _comb
h = 0.10
xs = rng.uniform(-1, 2, 200_000)
act = np.column_stack([(0 < xs) & (xs < 1), (-0.5 < xs) & (xs < 0.5 - h / 2), (0.5 + h / 2 < xs) & (xs < 1.5)])
code = NeuralCode(words_from(act), n=3)
rel = significant_relations(code, max_degree=3, max_ratio=0.3, alpha=1e-3)
allw = [frozenset(c) for k in range(4) for c in _comb(range(3), k)]
denoised = {w for w in allw if not any(r.pm(w) for r in rel)}
true_code = set(code.counts)
good = (frozenset({0}) in true_code and frozenset({0}) not in denoised
        and frozenset({0, 1}) in denoised and frozenset({0, 2}) in denoised and frozenset({1, 2}) not in denoised)
ok &= good
print(f"[{'PASS' if good else 'FAIL'}] check5 gap h={h}: true code has word {{1}}; denoised code drops it but keeps 12 and 13 "
      f"(accepted: {sorted(r.describe() for r in rel)})")
print("ALL PASS" if ok else "SOME CHECK FAILED")
