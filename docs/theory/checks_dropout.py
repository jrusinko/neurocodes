"""Numerical checks for docs/theory/dropout-containment.md (Theorems D1-D7, H1-H6, Proposition D2p).

Run: python docs/theory/checks_dropout.py   (about 15 seconds)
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

# --- H6: edge correction for a_j/2 < a_i <= a_j (Section 8.1) ----------------------------------
rng6 = np.random.default_rng(12)
x6 = (np.arange(4000) + 0.5) / 4000
w_in, w_out, w_sharp, n_strong, n6, old_bad, form_err = -np.inf, np.inf, np.inf, 0, 0, 0, 0.0
for _ in range(100):
    cen, L = 0.5, rng6.uniform(0.1, 0.3)
    knots = np.sort(rng6.uniform(0, 0.95, 6))
    g = lambda u, k=knots, L=L: np.interp(u, np.linspace(0, L, len(k)), k)  # noqa: E731
    in_j = np.abs(x6 - cen) <= L
    dj6 = np.where(in_j, g(np.abs(x6 - cen)), 1.0)
    rho = rng6.uniform(1.0, 2.0)
    m = rho * L
    end = (x6 >= cen + L - m) & (x6 <= cen + L)
    d_edge = dj6[end].mean()
    v = np.sort(dj6[in_j])[::-1]
    kq = int(round((2 - rho) * len(v)))
    d_form = (2 * v.mean() - (2 - rho) * (v[:kq].mean() if kq else 0.0)) / rho  # rearrangement-invariant form
    form_err = max(form_err, abs(d_form - d_edge))
    gstar = g(m - L)
    for s0 in np.linspace(cen - L, cen + L - m, 40):
        w = (x6 >= s0) & (x6 < s0 + m)
        w_in = max(w_in, dj6[w].mean() - d_edge)
    for b in np.linspace(0.02, 1.0, 40):
        for lo in (cen + L - m * (1 - b), cen - L - m * b):
            w = (x6 >= lo) & (x6 < lo + m)
            beta, c = np.mean(~in_j[w]), dj6[w].mean()
            n6 += 1
            w_out = min(w_out, c - d_edge - beta * (1 - knots[-1]))
            if beta <= 2 * (rho - 1) / rho:
                w_sharp = min(w_sharp, c - d_edge - beta * (1 - gstar))
            n_strong += c < beta + (1 - beta) * d_edge - 1e-9
            aj = 2 * L
            old_bad += (beta / (1 - aj) > 0.3) and ((c - v.mean()) / ((1 - v.mean()) * (1 - aj)) <= 0.3)
report("H6 edge dropout: rearrangement-invariant formula (2 mean - (2-rho) top(2-rho))/rho", form_err < 5e-3,
       f"max error {form_err:.1e} (grid)")
report("H6(a) contained windows of length L < m <= 2L: c <= edge dropout", w_in <= 2e-3, f"max {w_in:.1e}")
report("H6(b) non-contained: c >= d_edge + beta (1 - max dropout)", w_out >= -2e-3, f"min over {n6} = {w_out:.1e}")
report("H6(b') small overhang (beta <= 2(rho-1)/rho): c >= d_edge + beta (1 - g(m - L))", w_sharp >= -2e-3,
       f"min {w_sharp:.1e}")
report("H6(c) the H5(b) form c >= beta + (1-beta) d_edge fails past a_j/2", n_strong > 0,
       f"{n_strong} of {n6} placements violate it")
report("H6(c) the old field-mean fallback accepts some kappa0 > 0.3 at r = 0.3", old_bad > 0,
       f"{old_bad} of {n6} placements")

# H6 in the software: robust="edge" on a contained (rho = 1.5) and a straddling pair
Gs, c0, L6 = 400, 200, 80
xs = np.arange(Gs)
u6 = np.abs(xs + 0.5 - c0)
fj6 = u6 <= L6
m6 = int(1.5 * L6)
fi_in = (xs >= c0 + L6 - m6) & (xs < c0 + L6)
lo6 = c0 + L6 - int(m6 * 0.75)
fi_out = (xs >= lo6) & (xs < lo6 + m6)
dl6 = np.zeros((3, Gs))
dl6[2] = np.where(fj6, np.where(u6 < 0.6 * L6, 0.05, np.where(u6 < 0.85 * L6, 0.3, 0.85)), 0)
act6, ref6, grp6 = simulate_passes(np.array([fi_in, fi_out, fj6]), n_passes=600, delta=dl6, seed=3)
t6 = containment_test(act6, ref6, grp6, zones=np.tile(xs // 10, 600), robust="edge", n_boot=0)
k0_out = np.mean(~fj6[fi_out]) / (1 - fj6.mean())
report("H6 software: robust='edge' gives kappa ~ 0 (contained, rho = 1.5) and >= kappa0 (straddling)",
       abs(t6.kappa[0, 2]) < 0.05 and t6.kappa[1, 2] >= k0_out,
       f"{t6.kappa[0, 2]:.3f}; {t6.kappa[1, 2]:.2f} >= {k0_out:.3f}")

# --- D5: union containment under shared dropout, exact population values (Section 8.2) -----------
rngd = np.random.default_rng(21)
xg = (np.arange(400) + 0.5) / 400
worst5, worst_bias, n_biased = 0.0, 0.0, 0


def _iv():
    lo = rngd.uniform(0, 0.8)
    return (xg >= lo) & (xg < lo + rngd.uniform(0.05, 0.3))


for _ in range(200):
    Ui, Uj, Uk = _iv(), _iv(), _iv()
    eta = rngd.uniform(0, 0.6, 3)
    Pg = rngd.dirichlet(np.ones(8) * 0.5).reshape(2, 2, 2)  # joint law of (G_i, G_j, G_k)
    if Pg[1].sum() < 1e-3:
        continue
    Pc = Pg[1] / Pg[1].sum()  # law of (G_j, G_k) given G_i = 1

    def _on(U, gg, e):
        return np.where(U, gg * (1 - e), 0.0)

    def _joint(mask, Uj=Uj, Uk=Uk, eta=eta, Pc=Pc):
        out = {}
        for S in [(), (0,), (1,), (0, 1)]:
            tot = 0.0
            for gj in (0, 1):
                for gk in (0, 1):
                    pj, pk = _on(Uj[mask], gj, eta[1]), _on(Uk[mask], gk, eta[2])
                    tot += Pc[gj, gk] * np.mean((pj if 0 in S else 1 - pj) * (pk if 1 in S else 1 - pk))
            out[frozenset(S)] = tot
        return out

    q5 = _joint(Ui)
    on_j, on_k = Pc.sum(1)[1] * (1 - eta[1]), Pc.sum(0)[1] * (1 - eta[2])
    pis = {frozenset((0, 1)): _joint(Uj & Uk) if (Uj & Uk).any() else None,
           frozenset((0,)): {frozenset((0,)): on_j, frozenset(): 1 - on_j},
           frozenset((1,)): {frozenset((1,)): on_k, frozenset(): 1 - on_k}}
    w5 = {}
    for S in [frozenset((0, 1)), frozenset((0,)), frozenset((1,))]:
        rest = sum(w5[T] * pis[T][S] for T in w5 if S < T and pis[T] is not None)
        w5[S] = 0.0 if pis[S] is None else (q5[S] - rest) / pis[S][S]
    w_empty = q5[frozenset()] - sum(w5[T] * pis[T][frozenset()] for T in w5 if pis[T] is not None)
    true_share = np.mean(~(Uj | Uk)[Ui])
    worst5 = max(worst5, abs(w_empty - true_share))
    # the product formula (1.2) with conditional dropout: bias = share of U_i in U_j ∩ U_k times Cov / ((1-dj)(1-dk))
    dj, dk = 1 - on_j, 1 - on_k
    num = sum(Pc[gj, gk] * np.mean((1 - _on(Uj[Ui], gj, eta[1]) - dj) * (1 - _on(Uk[Ui], gk, eta[2]) - dk))
              for gj in (0, 1) for gk in (0, 1))
    prod = num / ((1 - dj) * (1 - dk))
    cov = (1 - eta[1]) * (1 - eta[2]) * (Pc[1, 1] - Pc.sum(1)[1] * Pc.sum(0)[1])
    pred = np.mean((Uj & Uk)[Ui]) * cov / ((1 - dj) * (1 - dk))
    worst_bias = max(worst_bias, abs((prod - true_share) - pred))
    n_biased += abs(prod - true_share) > 0.05
report("D5 back-substitution recovers the share of U_i outside U_j ∪ U_k (200 random joint gain laws)",
       worst5 < 1e-9, f"max error {worst5:.1e}")
report("D5 product formula (1.2) with conditional dropout: bias = share in U_j∩U_k x Cov/((1-dj)(1-dk))",
       worst_bias < 1e-9 and n_biased > 0, f"formula error {worst_bias:.1e}; {n_biased} of 200 cases biased > 0.05")

from neurocodes.dropout import paired_exact_test, paired_sample_size, union_violation_share  # noqa: E402

X5 = np.arange(200) / 200
F5 = np.array([(X5 >= lo) & (X5 < hi) for lo, hi in ((0.20, 0.40), (0.10, 0.32), (0.28, 0.50), (0.10, 0.36))])
a5, r5, g5 = simulate_passes(F5, n_passes=400, delta=0.2, lap_dropout=0.2, shared_dropout=0.4, seed=0)
sA = union_violation_share(a5, r5, g5, (0,), (1, 2))["share"]
sB = union_violation_share(a5, r5, g5, (0,), (1, 3))["share"]
report("D5 software: union_violation_share under 40% shared lap dropout", abs(sA) < 0.02 and abs(sB - 0.2) < 0.02,
       f"U_0 ⊆ U_1 ∪ U_2: {sA:.3f} (truth 0); U_0 vs U_1 ∪ U_3: {sB:.3f} (truth 0.2)")

# --- D6 / D2p: exact lap-paired tests (Section 8.3) -----------------------------------------------
Xp = np.arange(100) / 100
Fp = np.array([(Xp >= lo) & (Xp < hi) for lo, hi in ((0.10, 0.20), (0.05, 0.30), (0.12, 0.40), (0.24, 0.30))])
Gp = 100
up_ = np.abs(Xp + 0.005 - 0.175) / 0.125  # j = 1: dropout rising towards its edges; 3 sits at its right edge
dlp = np.zeros((4, Gp))
dlp[1] = np.where(Fp[1], 0.05 + 0.6 * up_**2, 0)
zp = np.tile(np.arange(Gp) // 2, 50)  # 2-bin zones: dropout changes by at most ~0.15 inside a zone
rej_h, rej_z, rej_nz, rej_far, cert_h, R6 = 0, 0, 0, 0, 0, 60
for sd in range(R6):
    a6, r6_, g6 = simulate_passes(Fp, n_passes=50, delta=0.3, lap_dropout=0.3, shared_dropout=0.2, seed=sd)
    tp = paired_exact_test(a6, r6_, g6, alpha=0.05)
    rej_h += tp.violated()[0, 1]
    rej_far += tp.violated()[2, 1]
    cert_h += tp.certified()[0, 1]
    a6, r6_, g6 = simulate_passes(Fp, n_passes=50, delta=dlp, lap_dropout=0.3, seed=100 + sd)
    rej_z += paired_exact_test(a6, r6_, g6, alpha=0.05, zones=zp).violated()[3, 1]
    rej_nz += paired_exact_test(a6, r6_, g6, alpha=0.05).violated()[3, 1]
report("D6 exact paired test, homogeneous dropout + shared lap gains: containment rejected at alpha = 0.05",
       rej_h / R6 <= 0.05 + 2 * math.sqrt(0.05 * 0.95 / R6), f"rate {rej_h / R6:.3f} over {R6} runs")
report("D6 zone-stratified test, containment at j's unreliable edge: rejected at alpha = 0.05",
       rej_z / R6 <= 0.05 + 2 * math.sqrt(0.05 * 0.95 / R6),
       f"rate {rej_z / R6:.3f} over {R6} runs (unstratified test: {rej_nz / R6:.2f})")
report("D6 power: overlapping pair (share 0.6 outside) rejected; true containment certified",
       rej_far / R6 > 0.9 and cert_h / R6 > 0.3, f"rejected {rej_far / R6:.2f}, certified {cert_h / R6:.2f}")
# certification null at its boundary: share 0.25 outside, b = 0.25
Fb = np.array([(Xp >= lo) & (Xp < hi) for lo, hi in ((0.25, 0.45), (0.30, 0.60))])
cert_b = sum(paired_exact_test(*simulate_passes(Fb, n_passes=60, delta=0.2, lap_dropout=0.3, seed=200 + sd),
                               alpha=0.05, share=0.25).certified()[0, 1] for sd in range(R6))
report("D6 certification at the null boundary (share outside = b = 0.25)", cert_b / R6 <= 0.05,
       f"rate {cert_b / R6:.3f}")
# D2p worked numbers: up = 0.5, eta = 0.37, a_j = 0.1, r = 0.3, alpha = 1e-3
eta_p, up_p, aj_p, r_p = 0.37, 0.5, 0.1, 0.3
dlt_p = 1 - up_p * (1 - eta_p)
unp = sample_size(dlt_p, r_p * (1 - dlt_p) * (1 - aj_p), 1e-3)[0]
par = paired_sample_size(eta_p, up_p, r_p * (1 - eta_p) * (1 - aj_p), 1e-3)
report("D2p worked numbers: unpaired vs paired lower bounds (i-on bins)", par < unp,
       f"unpaired {unp:.0f}, paired {par:.0f}, ratio {unp / par:.2f}")

# --- D7: disjointness of triples under shared dropout (Section 8.5) -------------------------------
import itertools  # noqa: E402

rng7 = np.random.default_rng(31)
x7 = (np.arange(600) + 0.5) / 600
gains7 = list(itertools.product((0, 1), repeat=3))


def _d7_config():
    """Three arcs of a ring that overlap pairwise with no common point, a random joint gain law."""
    c, wl, wr = rng7.uniform(0, 1), rng7.uniform(0.01, 0.12, 3), rng7.uniform(0.01, 0.12, 3)
    U7 = np.array([((x7 - (c + i / 3 - wl[i])) % 1) < 1 / 3 + wl[i] + wr[i] for i in range(3)])
    return U7, rng7.uniform(0, 0.6, 3), rng7.uniform(0.2, 1, 3), rng7.dirichlet(np.ones(8) * 0.7).reshape(2, 2, 2)


def _d7_kappas(U7, eta, eps, Pg):
    def s(i, g):
        return np.where(U7[i], g[i] * (1 - eta[i]), eps[i])

    def q(S):  # lap-averaged probability that all of S are on
        return sum(Pg[g] * np.mean(np.prod([s(i, g) for i in S], axis=0)) for g in gains7)

    p = [q((i,)) for i in range(3)]
    kap = q((0, 1, 2)) / np.prod(p)
    rest = [tuple(i for i in range(3) if i != k) for k in range(3)]
    bound = sum(eps[k] / p[k] * q(rest[k]) / np.prod([p[i] for i in rest[k]]) for k in range(3))
    gam = [sum(Pg[g] for g in gains7 if g[i]) for i in range(3)]
    first = 0.0
    for k in range(3):
        S = rest[k]
        lam = sum(Pg[g] for g in gains7 if all(g[i] for i in S)) / np.prod([gam[i] for i in S])
        k0 = np.mean(U7[list(S)].all(0)) / np.prod([U7[i].mean() for i in S])
        first += eps[k] / (U7[k].mean() * gam[k] * (1 - eta[k])) * k0 * lam
    return kap, bound, first


worst7 = -np.inf
for _ in range(60):
    U7, eta7, e7, Pg7 = _d7_config()
    assert U7.all(0).sum() == 0
    kap7, bound7, _ = _d7_kappas(U7, eta7, e7 * 10 ** rng7.uniform(-4, -1.5), Pg7)
    worst7 = max(worst7, kap7 - bound7)
report("D7(a) Theorem 3(b) bound with lap-averaged rates, 60 random joint gain laws", worst7 <= 1e-12,
       f"max(kappa - bound) = {worst7:.1e}")
ratios7 = []
for _ in range(20):
    U7, eta7, e7, Pg7 = _d7_config()
    errs = []
    for sc in (1e-2, 1e-3):
        kap7, _, first7 = _d7_kappas(U7, eta7, e7 * sc, Pg7)
        errs.append(abs(kap7 - first7))
    ratios7.append(errs[0] / errs[1])
report("D7(b) first-order formula with the gain lift: error shrinks like eps^2", min(ratios7) > 70,
       f"error ratio for eps x10: {min(ratios7):.0f}-{max(ratios7):.0f} (100 expected)")
G7 = 90
x7s = np.arange(G7)
U7s = np.array([((x7s - (i * 30 - 6)) % G7) < 42 for i in range(3)])  # pairwise overlaps of 12 points
k_sim = {}
for sh in (0.0, 0.4):
    ks = []
    for sd in range(4):
        a7, _, _ = simulate_passes(U7s, n_passes=6000, eps=0.005, delta=0.2, shared_dropout=sh, seed=sd)
        ks.append(a7.all(1).mean() / np.prod(a7.mean(0)))
    k_sim[sh] = float(np.mean(ks))
pred7 = {sh: sum(0.005 / ((42 / G7) * (1 - sh) * 0.8) * (12 / G7) / (42 / G7) ** 2 / (1 - sh) for _ in range(3))
         for sh in (0.0, 0.4)}
report("D7 simulation: triple disjointness kappa, independent vs 40% shared lap dropout (lift 1/(1-s))",
       all(abs(k_sim[sh] / pred7[sh] - 1) < 0.1 for sh in k_sim),
       f"observed {k_sim[0.0]:.4f} / {k_sim[0.4]:.4f}, first order {pred7[0.0]:.4f} / {pred7[0.4]:.4f}")

print("ALL PASS" if ok else "SOME CHECKS FAILED")
