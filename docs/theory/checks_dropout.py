"""Numerical checks for docs/theory/dropout-containment.md (Theorems D1-D3, H1-H3).

Run: python docs/theory/checks_dropout.py   (about 20 seconds)
Each check prints PASS/FAIL with the numbers compared.
"""

import math

import numpy as np

from neurocodes import NeuralCode
from neurocodes.dropout import containment_test, corrected_ratio, estimate_dropout, sample_size, simulate_passes
from neurocodes.noise import significant_relations

rng = np.random.default_rng(1)
ok = True


def report(name, passed, detail):
    global ok
    ok &= bool(passed)
    print(f"{'PASS' if passed else 'FAIL'}  {name}: {detail}")


# --- Check 1: Theorem D1, exact population values on a grid -----------------------------
G = np.linspace(0, 1, 1000, endpoint=False)
U = {0: (0.10, 0.20), 1: (0.05, 0.30), 2: (0.15, 0.45), 3: (0.25, 0.40), 4: (0.60, 0.80)}
ind = np.array([[(a <= x < b) for (a, b) in U.values()] for x in G], dtype=float)
eps = np.array([0.02, 0.01, 0.03, 0.015, 0.02])
dlt = np.array([0.30, 0.55, 0.40, 0.70, 0.20])
s = ind * (1 - dlt) + (1 - ind) * eps
p = s.mean(axis=0)
a = ind.mean(axis=0)
worst = 0.0
for i in range(5):
    for j in range(5):
        if i == j:
            continue
        c = np.mean(s[:, i] * (1 - s[:, j])) / p[i]
        ktilde = (c - dlt[j]) / (1 - dlt[j] - p[j])
        b = np.mean(ind[:, i] * (1 - ind[:, j]))
        m = np.mean((1 - ind[:, i]) * (1 - ind[:, j]))
        formula = ((1 - dlt[i]) * b + eps[i] * m) / (p[i] * (1 - a[j]))
        worst = max(worst, abs(ktilde - formula))
report("D1 pairwise formula, all 20 ordered pairs", worst < 1e-12, f"max |difference| = {worst:.1e}")
k01 = (np.mean(s[:, 0] * (1 - s[:, 1])) / p[0] - dlt[1]) / (1 - dlt[1] - p[1])
report(
    "D1 containment U_0 ⊆ U_1 gives eps_0/p_0 (independent of delta_1 = 0.55)",
    abs(k01 - eps[0] / p[0]) < 1e-12,
    f"kappa~ = {k01:.4f}, eps_0/p_0 = {eps[0] / p[0]:.4f}, "
    f"plain kappa = {np.mean(s[:, 0] * (1 - s[:, 1])) / (p[0] * (1 - p[1])):.3f}",
)

# general f: sigma = {3}, tau = {1, 2}: U_3 ⊆ U_1 ∪ U_2 (true); with eps_sigma = 0 equals kappa0
s0 = s.copy()
s0[:, 3] = ind[:, 3] * (1 - dlt[3])
p0 = s0.mean(axis=0)
for sigma, tau in [((3,), (1, 2)), ((2,), (1, 3)), ((0, 2), (3,)), ((2,), (0, 4))]:
    num = np.mean(np.prod(s0[:, sigma], axis=1) * np.prod([(1 - s0[:, j]) - dlt[j] for j in tau], axis=0))
    den = np.prod(p0[list(sigma)]) * np.prod([1 - p0[j] - dlt[j] for j in tau])
    kt = num / den
    outside = np.prod([1 - ind[:, j] for j in tau], axis=0)
    formula = np.mean(np.prod(s0[:, sigma], axis=1) * outside) / (np.prod(p0[list(sigma)]) * np.prod(1 - a[list(tau)]))
    report(f"D1 general f, sigma={sigma}, tau={tau}", abs(kt - formula) < 1e-12, f"{kt:.4f} vs {formula:.4f}")
kappa0 = np.mean(ind[:, 3] * (1 - ind[:, 1]) * (1 - ind[:, 2])) / (a[3] * (1 - a[1]) * (1 - a[2]))
num = np.mean(s0[:, 3] * ((1 - s0[:, 1]) - dlt[1]) * ((1 - s0[:, 2]) - dlt[2]))
kt = num / (p0[3] * (1 - p0[1] - dlt[1]) * (1 - p0[2] - dlt[2]))
report("D1(b) eps_sigma = 0: corrected ratio = noise-free ratio (0 for U_3 ⊆ U_1 ∪ U_2)", abs(kt - kappa0) < 1e-12,
       f"{kt:.2e} vs {kappa0:.2e}")

# Monte Carlo: the plug-in estimator converges
T = 400_000
x = rng.integers(0, len(G), T)
obs = rng.random((T, 5)) < s0[x]
ref = ind[x].astype(bool)
dhat = estimate_dropout(obs, ref)
est = corrected_ratio(obs, (3,), (1, 2), dhat)
report("D1 plug-in estimate (T = 400k) of kappa~ for U_3 ⊆ U_1 ∪ U_2", abs(est - kappa0) < 0.03,
       f"estimate {est:.4f}, truth {kappa0:.4f}; delta-hat {np.round(dhat, 3)}")

# --- Check 2: the barrier is removed (Corollary D1.1) ------------------------------------
Gp = 100
xx = np.arange(Gp) / Gp
F = np.array([(xx >= 0.10) & (xx < 0.20), (xx >= 0.05) & (xx < 0.30), (xx >= 0.50) & (xx < 0.65)])
active, refb, groups = simulate_passes(F, n_passes=300, eps=0.0, delta=[0.1, 0.6, 0.1], seed=2)
pj = active[:, 1].mean()
plain = {r.pm.describe() for r in significant_relations(NeuralCode.from_binary_matrix(active), 2, 0.3, 1e-3)}
tab = containment_test(active, refb, groups, max_ratio=0.3, alpha=1e-3)
report(
    "Barrier: delta_1 = 0.6 > r(1-p_1); plain test rejects U_0 ⊆ U_1, corrected test accepts",
    ("U_0 ⊆ U_1" not in plain) and tab.accepted[0, 1] and not tab.accepted[0, 2],
    f"r(1-p_1) = {0.3 * (1 - pj):.2f}; kappa_raw = {tab.kappa_raw[0, 1]:.2f}, kappa~ = {tab.kappa[0, 1]:.3f} "
    f"(se {tab.se[0, 1]:.3f}); non-containment U_0 ⊆ U_2: kappa~ = {tab.kappa[0, 2]:.2f}",
)

# --- Check 3: Theorem D2 (sample size) ------------------------------------------------


def binom_logpmf(k, n, q):
    return (math.lgamma(n + 1) - np.vectorize(math.lgamma)(k + 1) - np.vectorize(math.lgamma)(n - k + 1)
            + k * math.log(q) + (n - k) * math.log1p(-q))


def diff_test_errors(n, m, delta, gap):
    """Exact error probabilities of 'declare containment iff c-hat - delta-hat < gap/2'."""
    kn, km = np.arange(n + 1), np.arange(m + 1)
    out = []
    for c in (delta, delta + gap):
        pv, pd = np.exp(binom_logpmf(kn, n, c)), np.exp(binom_logpmf(km, m, delta))
        diff = kn[:, None] / n - km[None, :] / m
        say_in = (diff < gap / 2)
        prob_in = float((pv[:, None] * pd[None, :] * say_in).sum())
        out.append(1 - prob_in if c == delta else prob_in)
    return out


worst = 0.0
for delta, gap, alpha in [(0.4, 0.16, 1e-2), (0.1, 0.2, 1e-2), (0.6, 0.1, 0.05)]:
    lo, up = sample_size(delta, gap, alpha)
    n = int(math.ceil(up))
    e_in, e_out = diff_test_errors(n, n, delta, gap)
    worst = max(worst, e_in / alpha, e_out / alpha)
report("D2 upper bound: difference test at n = m = bound has both errors <= alpha", worst <= 1.0,
       f"max error/alpha over 3 settings = {worst:.2e}")

ratio_ok = True
details = []
for delta, gap, alpha in [(0.4, 0.16, 1e-3), (0.1, 0.2, 1e-2), (0.05, 0.05, 1e-3)]:
    lo, _ = sample_size(delta, gap, alpha)
    n = int(math.floor(lo)) - 1
    # best test for the simple pair c = delta vs c = delta + gap with delta known (Neyman-Pearson:
    # thresholds on the count); its minimax error must exceed alpha below the lower bound
    k = np.arange(n + 1)
    p_in, p_out = np.exp(binom_logpmf(k, n, delta)), np.exp(binom_logpmf(k, n, delta + gap))
    best = min(max(p_in[k > t].sum(), p_out[k <= t].sum()) for t in range(-1, n + 1))
    ratio_ok &= best > alpha
    details.append(f"n={n}: {best:.1e} > {alpha:g}")
report("D2 lower bound: below it, even the Neyman-Pearson test has max error > alpha", ratio_ok, "; ".join(details))
qs = np.linspace(0.01, 0.98, 60)
kl_ok = all(
    (pp * math.log(pp / qq) + (1 - pp) * math.log((1 - pp) / (1 - qq))) <= (pp - qq) ** 2 / (qq * (1 - qq)) + 1e-15
    for pp in qs for qq in qs
)
report("D2 ingredient: kl(p||q) <= (p-q)^2 / (q(1-q)) on a grid", kl_ok, "3600 pairs")

# --- Check 4: Theorem D3 (shared dropout) ------------------------------------------------
Fs = np.array([(xx >= 0.10) & (xx < 0.20), (xx >= 0.05) & (xx < 0.30), (xx >= 0.50) & (xx < 0.60),
               (xx >= 0.55) & (xx < 0.75)])
eta, lap, sh = 0.1, 0.2, 0.3
a_sh, r_sh, g_sh = simulate_passes(Fs, n_passes=3000, delta=eta, lap_dropout=lap, shared_dropout=sh, seed=3)
a_in, r_in, g_in = simulate_passes(Fs, n_passes=3000, delta=eta, lap_dropout=1 - (1 - lap) * (1 - sh), seed=3)
gam = (1 - lap) * (1 - sh)  # P(G_j = 1), same marginal in both models
d_marg = 1 - (1 - eta) * gam
d_cond_shared = 1 - (1 - eta) * (1 - lap)  # P(G_j = 1 | G_i = 1) = 1 - lap with a shared factor
p1 = Fs[1].mean() * (1 - d_marg)


def raw_kappa(act, i, j):
    c = (act[:, i] & ~act[:, j]).sum() / act[:, i].sum()
    return c / (1 - act[:, j].mean())


k_sh, k_in = raw_kappa(a_sh, 0, 1), raw_kappa(a_in, 0, 1)
report(
    "D3(a) shared dropout lowers the plain ratio of a true containment (OP3 conjecture)",
    k_sh < k_in and abs(k_sh - d_cond_shared / (1 - p1)) < 0.03 and abs(k_in - d_marg / (1 - p1)) < 0.03,
    f"shared {k_sh:.3f} (theory {d_cond_shared / (1 - p1):.3f}) < "
    f"independent {k_in:.3f} (theory {d_marg / (1 - p1):.3f})",
)
t_marg = containment_test(a_sh, r_sh, g_sh, conditional=False, n_boot=50)
t_cond = containment_test(a_sh, r_sh, g_sh, conditional=True, n_boot=50)
a2, a3 = Fs[2].mean(), Fs[3].mean()
beta = (Fs[2] & ~Fs[3]).sum() / Fs[2].sum()
k0 = beta / (1 - a3)
bias = -(1 - beta) * (d_marg - d_cond_shared) / ((1 - d_marg) * (1 - a3))
report(
    "D3(b,c) non-containment U_2 ⊆ U_3: marginal correction biased low by the predicted amount; conditional exact",
    abs(t_marg.kappa[2, 3] - (k0 + bias)) < 0.04 and abs(t_cond.kappa[2, 3] - k0) < 0.04,
    f"kappa0 = {k0:.3f}; marginal {t_marg.kappa[2, 3]:.3f} (theory {k0 + bias:.3f}); "
    f"conditional {t_cond.kappa[2, 3]:.3f}",
)

# disjoint pair under shared dropout: T3(a) holds with marginal (lap-averaged) dropout
e = 0.02
a_d, _, _ = simulate_passes(Fs, n_passes=3000, eps=e, delta=eta, lap_dropout=lap, shared_dropout=sh, seed=4)
q01 = (a_d[:, 0] & a_d[:, 2]).mean()
aa0, aa2 = Fs[0].mean(), Fs[2].mean()
pred = aa0 * (1 - d_marg) * e + aa2 * (1 - d_marg) * e + (1 - aa0 - aa2) * e * e
report("D4 disjointness under shared dropout matches Theorem 3(a) with lap-averaged dropout", abs(q01 - pred) < 0.0015,
       f"q = {q01:.4f}, formula {pred:.4f}")

# --- Check 5: heterogeneous dropout (Section 7: H1, H2, H3) --------------------------------
# Exact population values on a grid, M1 with eps = 0 and position-dependent dropout delta_j(x).
Gh = 400
xh = (np.arange(Gh) + 0.5) / Gh
rng_h = np.random.default_rng(7)
h1_err, h2_ok, h2_min_gap = 0.0, True, np.inf
for _ in range(300):
    # random intervals for i and j, random smooth dropout profiles in [0, 0.95]
    ci, cj = rng_h.uniform(0.2, 0.8, 2)
    wi, wj = rng_h.uniform(0.03, 0.12), rng_h.uniform(0.08, 0.25)
    Ui, Uj = np.abs(xh - ci) < wi, np.abs(xh - cj) < wj
    if not Ui.any() or Uj.all():
        continue
    prof = lambda c, w, lo, hi: np.clip(lo + (hi - lo) * (1 - np.exp(-0.5 * ((xh - c) / w) ** 2)), 0, 0.95)  # noqa: E731
    di = prof(ci + rng_h.normal(0, wi), wi, rng_h.uniform(0, 0.3), rng_h.uniform(0.3, 0.95))
    dj = prof(cj + rng_h.normal(0, wj / 2), wj / 2, rng_h.uniform(0, 0.3), rng_h.uniform(0.3, 0.95))
    si, sj = Ui * (1 - di), Uj * (1 - dj)
    if si.sum() == 0 or sj.sum() == 0:
        continue
    pi_, pj_ = si.mean(), sj.mean()
    c = np.mean(si * (1 - sj)) / pi_
    aj = Uj.mean()
    dbar = 1 - pj_ / aj  # j's dropout averaged over its field (what reference bins estimate)
    w_in = si * Uj
    d_loc = np.sum(w_in * dj) / w_in.sum() if w_in.sum() > 0 else 0.0  # i-weighted local dropout
    beta = np.sum(si * ~Uj) / si.sum()
    k_prime = beta / (1 - aj)
    k_marg = (c - dbar) / (1 - dbar - pj_)
    h1 = k_prime + (1 - beta) * (d_loc - dbar) / ((1 - dbar) * (1 - aj))
    h1_err = max(h1_err, abs(k_marg - h1))
    dmin = dj[Uj].min()
    k_rob = (c - dmin) / ((1 - dmin) * (1 - aj))
    h2_ok &= k_rob >= k_prime - 1e-12
    h2_min_gap = min(h2_min_gap, k_rob - k_prime)
report("H1 bias formula for the marginal correction, 300 random heterogeneous configurations", h1_err < 1e-10,
       f"max |difference| = {h1_err:.1e}")
report("H2 robust correction (minimum zone dropout) never falls below kappa' (no false acceptances)", h2_ok,
       f"min(kappa_robust - kappa') = {h2_min_gap:.2e}")

# H3: two configurations with the same code law and the same rearrangement-invariant summaries,
# one a containment (kappa0 = 0), the other not (kappa0 = 2h).
h, m = 0.4, 0.1
X = (np.arange(1000) + 0.5) / 1000
Uj = X < 0.5
dj = np.where(X < 0.25, 0.0, h) * Uj  # reliable zone [0, .25), unreliable zone [.25, .5)
Ui_A = (X >= 0.30) & (X < 0.30 + m)  # inside the unreliable zone
Ui_B = ((X >= 0.05) & (X < 0.05 + m * (1 - h))) | ((X >= 0.7) & (X < 0.7 + m * h))  # reliable zone + outside
sj = Uj * (1 - dj)


def joint(Ui):
    si = Ui.astype(float)
    return np.array([np.mean(si * sj), np.mean(si * (1 - sj)), np.mean((1 - si) * sj), np.mean((1 - si) * (1 - sj))])


def k0(Ui):
    return np.mean(Ui & ~Uj) / (Ui.mean() * (1 - Uj.mean()))


same_law = np.allclose(joint(Ui_A), joint(Ui_B), atol=1e-12)
same_maps = np.isclose(Ui_A.mean(), Ui_B.mean())  # i has no dropout; j's map is the same function in both
report("H3 non-identifiability: same code law and per-cell summaries, kappa0 = 0 vs 2h",
       same_law and same_maps and k0(Ui_A) == 0 and abs(k0(Ui_B) - 2 * h) < 1e-9,
       f"joint law A {np.round(joint(Ui_A), 4)}, B {np.round(joint(Ui_B), 4)}; "
       f"kappa0 A {k0(Ui_A):.2f}, B {k0(Ui_B):.2f}")

# H4 refuted / H4' supported: interval fields, unimodal dropout profiles, i an interval with no dropout.
Gq = 20000
xq = (np.arange(Gq) + 0.5) / Gq
in_j = (xq >= 0.2) & (xq < 0.8)


def profile(peak, left_hi, right_hi):
    left = 0.05 + (left_hi - 0.05) * np.sqrt(np.clip((peak - xq) / (peak - 0.2), 0, None))
    right = 0.05 + (right_hi - 0.05) * np.clip((xq - peak) / (0.8 - peak), 0, None)
    return np.where(in_j, np.where(xq < peak, left, right), 1.0)


def overlaps(d, m=0.06, r=0.3, aj=0.6):
    cont = [d[(xq >= s0) & (xq < s0 + m)].mean() for s0 in np.linspace(0.2, 0.8 - m, 400)]
    lo_c, hi_c = min(cont), max(cont)
    n = 0
    for b in np.linspace(0.05, 0.9, 50):
        for lo in (0.8 - m * (1 - b), 0.2 - m * b):
            c = d[(xq >= lo) & (xq < lo + m)].mean()
            n += (b / (1 - aj) >= r) and lo_c <= c <= hi_c
    return n


n_asym, n_sym = overlaps(profile(0.65, 0.9, 0.4)), overlaps(profile(0.5, 0.6, 0.6))
report("H4 refuted: asymmetric unimodal profile, non-containments (kappa0 >= r) inside the contained c-range",
       n_asym > 0, f"{n_asym} such placements")
report("H4' example: symmetric unimodal profile separates contained and non-contained placements", n_sym == 0,
       f"{n_sym} overlapping placements")

# H5: symmetric unimodal dropout on interval fields; edge dropout separates contained and non-contained.
rng5 = np.random.default_rng(11)
Gx = 4000
x5 = (np.arange(Gx) + 0.5) / Gx
worst_in, worst_out, n_out = -np.inf, np.inf, 0
for _ in range(200):
    cen, L = 0.5, rng5.uniform(0.1, 0.3)
    knots = np.sort(rng5.uniform(0, 0.95, 6))  # nondecreasing g on [0, L] (piecewise linear)
    g = lambda u, k=knots, L=L: np.interp(u, np.linspace(0, L, len(k)), k)  # noqa: E731
    in_j = np.abs(x5 - cen) <= L
    dj5 = np.where(in_j, g(np.abs(x5 - cen)), 1.0)
    m = rng5.uniform(0.02, 1.0) * L
    end = (x5 >= cen + L - m) & (x5 <= cen + L)
    d_edge = dj5[end].mean()
    for s0 in np.linspace(cen - L, cen + L - m, 60):  # contained placements
        w = (x5 >= s0) & (x5 < s0 + m)
        worst_in = max(worst_in, dj5[w].mean() - d_edge)
    for b in np.linspace(0.05, 1.0, 20):  # sticking out by a share b, either side
        for lo in (cen + L - m * (1 - b), cen - L - m * b):
            w = (x5 >= lo) & (x5 < lo + m)
            beta = np.mean(~in_j[w])
            c = dj5[w].mean()
            worst_out = min(worst_out, c - (beta + (1 - beta) * d_edge))
            n_out += 1
report("H5(a) contained placements: c <= edge dropout (200 random symmetric profiles)", worst_in <= 2e-3,
       f"max(c - d_edge) = {worst_in:.1e} (grid discretisation)")
report("H5(b) non-contained placements: c >= beta + (1 - beta) d_edge", worst_out >= -2e-3,
       f"min over {n_out} placements = {worst_out:.1e}")

# _top_mean (software) agrees with the definition
from neurocodes.dropout import _top_mean  # noqa: E402

eta_t = rng5.uniform(0, 1, (1, 3, 10))
w_t = rng5.integers(1, 5, (1, 3, 10)).astype(float)
q_t = np.array([[[0.3, 0.6, 1.0]]])
got = _top_mean(eta_t, w_t, q_t)[0, 0]
exp = []
for j in range(3):
    o = np.argsort(-eta_t[0, j])
    vals = np.repeat(eta_t[0, j][o], w_t[0, j][o].astype(int))
    k = q_t[0, 0, j] * len(vals)
    full = int(np.floor(k))
    exp.append((vals[:full].sum() + (k - full) * (vals[full] if full < len(vals) else 0)) / k)
report("H5 software: weighted top-share mean matches the definition", np.allclose(got, exp), f"{np.round(got, 4)}")

print("ALL PASS" if ok else "SOME CHECKS FAILED")
