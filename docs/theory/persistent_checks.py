"""Numerical checks for docs/theory/persistent-canonical-form.md.

Run: python docs/theory/persistent_checks.py   (a few seconds)
Each check prints PASS/FAIL with the numbers compared, and the script ends with ALL PASS.
"""

import math
from itertools import combinations

import numpy as np

from neurocodes.algebra import PseudoMonomial, in_neural_ideal
from neurocodes.binarize import count_spikes, interval_bins, smoothed_rates
from neurocodes.code import NeuralCode
from neurocodes.threshold import (
    bottleneck_distance,
    gaussian_pass_model,
    canonical_margin,
    contains,
    normalize_rates,
    pass_mixture_fit,
    pass_model_check,
    pass_time_scales,
    rescale_passes,
    rescale_values,
    scale_exponents,
    scale_profile,
    threshold_sweep,
    type1_persistence,
)

rng = np.random.default_rng(0)
ok_all = True


def report(name, good, msg):
    global ok_all
    ok_all &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}")


def gaussians(x, c, w):
    V = np.exp(-0.5 * ((x[:, None] - np.asarray(c)) / np.asarray(w)) ** 2)
    return V / V.max(axis=0)


def subset(a, b, tol=1e-9):
    return all(any(c - tol <= lo and hi <= d + tol for c, d in b) for lo, hi in a)


# --- Check 1: Lemma 2 (sign of c_f decides canonical-form membership) ------------------
n = 5
x = np.linspace(0, 1, 300)
mismatch = tested = 0
cands = [
    PseudoMonomial(s, t)
    for d in range(1, 4)
    for k in range(1, d + 1)
    for s in combinations(range(n), k)
    for t in combinations([j for j in range(n) if j not in s], d - k)
]
for rep in range(5):
    V = gaussians(x, rng.uniform(0.1, 0.9, n), rng.uniform(0.04, 0.2, n))
    thetas = rng.uniform(0.05, 1, 25)
    margins = {pm: canonical_margin(V, pm, thetas) for pm in cands}
    for k, th in enumerate(thetas):
        code = NeuralCode.from_binary_matrix(V >= th)
        J = {q for q in cands if in_neural_ideal(q, code)}
        cf = {q for q in J if not any(d != q and d.divides(q) for d in J)}
        for pm in cands:
            c = margins[pm][k]
            if abs(c) < 1e-12:
                continue
            tested += 1
            mismatch += (c > 0) != (pm in cf)
report("check1 Lemma 2", mismatch == 0, f"{tested} (relation, threshold) pairs, {mismatch} sign mismatches")

# --- Check 2: Theorem 1 (stability of margins and the bracket) --------------------------
worst_ratio, bracket_fail = 0.0, 0
for rep in range(20):
    V = gaussians(x, rng.uniform(0.1, 0.9, n), rng.uniform(0.04, 0.2, n))
    W = normalize_rates(np.clip(V + rng.uniform(-0.04, 0.04, V.shape), 0, None))
    eps = float(np.abs(W - V).max())
    sw, sw2 = threshold_sweep(V, 3, 0.05), threshold_sweep(W, 3, 0.05)
    grid = np.linspace(0.05, 1, 400)
    for pm in {b.pm for b in sw.bars} | {b.pm for b in sw2.bars}:
        d = np.max(np.abs(canonical_margin(V, pm, grid) - canonical_margin(W, pm, grid)))
        worst_ratio = max(worst_ratio, d / eps)
        new = sw2.relation(pm).canonical if sw2.relation(pm) else []
        bracket_fail += not (subset(sw.robust(pm, eps), new) and subset(new, sw.robust(pm, -eps)))
report(
    "check2 Theorem 1",
    worst_ratio <= 1 + 1e-9 and bracket_fail == 0,
    f"max |c_f - c'_f| / eps = {worst_ratio:.3f} (bound 1); bracket failures {bracket_fail}",
)

# --- Check 3: Type-1 persistence stability (Known theorem, applied) ---------------------
worst = 0.0
for rep in range(20):
    V = gaussians(x, rng.uniform(0.1, 0.9, 7), rng.uniform(0.04, 0.15, 7))
    W = normalize_rates(np.clip(V + rng.uniform(-0.06, 0.06, V.shape), 0, None))
    eps = float(np.abs(W - V).max())
    d = bottleneck_distance(type1_persistence(V, 1, 0.05), type1_persistence(W, 1, 0.05))
    worst = max(worst, d / eps)
report("check3 Type-1 persistence", worst <= 1 + 1e-9, f"max bottleneck / eps = {worst:.3f} (bound 1)")

# --- Check 4: Theorem 3 (time scale): smoothed rates along a trajectory ----------------
# Back-and-forth runs at speed v on [0, 1.6]; Gaussian tuning; noise-free expected counts in
# fine bins (5 ms), then the pipeline's Gaussian smoothing with width s (seconds), per lap.
v, length, peak = 0.4, 1.6, 15.0
c = np.array([0.3, 0.55, 0.8, 1.1, 1.3])
w = np.array([0.08, 0.1, 0.07, 0.12, 0.09])
Xgrid = np.linspace(0, length, 2001)
V_X = gaussians(Xgrid, c, w)
L = peak * math.exp(-0.5) / w  # Lipschitz constants of the rates (Hz per m)
b, fine = 0.005, 1e-4
k = int(round(b / fine))
t_lap = np.arange(0, length / v, fine)
pos, seg = [], []
for lap in range(4):
    xx = v * t_lap if lap % 2 == 0 else length - v * t_lap
    nb = len(xx) // k
    pos.append(xx[: nb * k].reshape(nb, k))
    seg.append(np.full(nb, lap))
pos, seg = np.vstack(pos), np.concatenate(seg)
counts = (peak * np.exp(-0.5 * ((pos[..., None] - c) / w) ** 2)).sum(axis=1) * fine  # expected counts
centre = pos.mean(axis=1)
eta = v * b / 2  # bin centres are this dense on the track
sw = threshold_sweep(V_X, 2, 0.05)
th = np.linspace(0.06, 0.99, 200)
rows, ok4 = [], True
for s in [0.01, 0.02, 0.05, 0.1, 0.2, 0.3]:
    raw = smoothed_rates(counts, b, s, seg)
    Vh = normalize_rates(raw)
    worst = max(np.max(np.abs(canonical_margin(Vh, bar.pm, th) - canonical_margin(V_X, bar.pm, th))) for bar in sw.bars)
    # (c) first-order bound, with the edge-corrected kernel's first moment at most 2 (s sqrt(2/pi) + b/2)
    delta = L * v * 2 * (s * math.sqrt(2 / math.pi) + b / 2)
    crude = np.max((2 * delta + L * eta) / (peak - delta - L * eta)) + np.max(L / peak) * eta
    crude = crude if np.all(peak - delta - L * eta > 0) else float("inf")
    ok4 &= worst <= crude
    # (a)+(d) interior bins: smoothing in time = widening each Gaussian field to sqrt(w^2 + (v s)^2)
    tsec = np.concatenate([np.arange((seg == g).sum()) for g in np.unique(seg)]) * b
    far = (tsec > 3 * s + b) & (tsec < length / v - 3 * s - b)
    w2 = np.sqrt(w**2 + (v * s) ** 2)  # convolution of two Gaussians (unnormalised rates)
    wide = peak * (w / w2) * np.exp(-0.5 * ((centre[far, None] - c) / w2) ** 2)
    err = float(np.max(np.abs(raw[far] - wide)) / peak)
    ok4 &= err < 0.01
    rows.append(f"s={s}: max|c_h - c| = {worst:.3f} (first-order bound {crude:.2f}); interior widening identity error / peak {err:.4f}")
report("check4 Theorem 3", ok4, "\n      " + "\n      ".join(rows))

# --- Check 5: Proposition 4 (plug-in max from spikes is inconsistent) -------------------
# Two cells with far-apart fields (theta* ~ 0); Poisson spikes; plug-in max over time bins.
c2, w2 = np.array([0.4, 1.2]), np.array([0.08, 0.08])
theta_true = float(gaussians(Xgrid, c2, w2).min(axis=1).max())
b, sig = 0.05, 0.2
plug = {}
for laps in [10, 40, 160]:
    vals = []
    for rep in range(5):
        pos, seg = [], []
        tt = np.arange(0, length / v, b)
        for lap in range(laps):
            pos.append(v * tt if lap % 2 == 0 else length - v * tt)
            seg.append(np.full(len(tt), lap))
        pos, seg = np.concatenate(pos), np.concatenate(seg)
        lam = peak * np.exp(-0.5 * ((pos[:, None] - c2) / w2) ** 2) + 0.5  # 0.5 Hz background
        counts = rng.poisson(lam * b)
        r = normalize_rates(smoothed_rates(counts, b, sig, seg))
        vals.append(r.min(axis=1).max())
    plug[laps] = float(np.mean(vals))
good5 = plug[160] > plug[10] and plug[160] > theta_true + 0.1
report(
    "check5 Proposition 4",
    good5,
    f"true theta* = {theta_true:.3f}; plug-in max at 10/40/160 laps = "
    + ", ".join(f"{plug[k]:.3f}" for k in (10, 40, 160)),
)

# --- Check 6: Proposition 5 (Type-1 bracket under a boundary-layer noise model) ---------
# s_i(x; theta) = logistic(k (lam_i(x) - theta)); population kappa by integration.
Xd = np.linspace(0, 1, 4000)
c3, w3 = np.array([0.4, 0.6]), np.array([0.08, 0.1])
Vd = gaussians(Xd, c3, w3)
mn = Vd.min(axis=1)
tstar = float(mn.max())
r_ratio, slope, fails = 0.3, 60.0, 0
for u in [0.05, 0.08, 0.12]:
    eta = 1 / (1 + math.exp(slope * u))  # s <= eta when lam <= theta - u, s >= 1 - eta when lam >= theta + u
    for th in np.linspace(0.05, 0.95, 91):
        s = 1 / (1 + np.exp(-slope * (Vd - th)))
        q = np.mean(s[:, 0] * s[:, 1])
        p = s.mean(axis=0)
        kap = q / np.prod(p)
        if th >= tstar + u and eta < r_ratio * np.prod(p):
            fails += not (kap < r_ratio)
        lhs = np.mean(mn >= th + u) * (1 - eta) ** 2
        rhs = r_ratio * np.prod([np.mean(Vd[:, i] > th - u) + eta for i in range(2)])
        if lhs > rhs:
            fails += not (kap > r_ratio)
report("check6 Proposition 5", fails == 0, f"theta* = {tstar:.3f}; bracket violations: {fails}")

# --- Check 7: Proposition 6 (rate-map sup-norm bound) -----------------------------------
G, ncell, beta = 32, 5, 0.05
centers = np.linspace(0, 1.6, G + 1)[:-1] + 0.025
lam_bar = peak * gaussians(centers, c, w)  # occupancy-averaged rates per bin (Hz)
cover = 0
for occ in [5.0, 20.0, 80.0]:
    ell = math.log(2 * ncell * G / beta)
    delta = 2 * ell / (3 * occ) + math.sqrt(2 * ell * peak / occ)
    bound = 2 * delta / (peak - delta) if delta < peak else float("inf")
    hits = 0
    for rep in range(200):
        N = rng.poisson(lam_bar * occ)
        est = normalize_rates(N / occ)
        hits += np.max(np.abs(est - lam_bar / lam_bar.max(axis=0))) <= bound
    cover = hits / 200
    report(
        f"check7 Proposition 6 (occupancy {occ:.0f} s/bin)",
        cover >= 1 - beta,
        f"bound eps_T = {bound:.3f}; held in {cover:.3f} of 200 runs (need >= {1 - beta})",
    )

# --- Check 8: Proposition 7 (mass-weighted margins: stability in tuning curves and in mu) ----
from neurocodes.threshold import bootstrap_band, mass_violation_margin, type1_critical_mass  # noqa: E402

worst_eps = worst_mu = worst_t1 = 0.0
for rep in range(20):
    V = gaussians(x, rng.uniform(0.1, 0.9, n), rng.uniform(0.04, 0.2, n))
    W = normalize_rates(np.clip(V + rng.uniform(-0.04, 0.04, V.shape), 0, None))
    eps = float(np.abs(W - V).max())
    mu = rng.dirichlet(np.ones(len(x)) * 5)
    mu2 = np.clip(mu + rng.normal(0, 2e-4, len(x)), 0, None)
    mu2 /= mu2.sum()
    rho = 0.5 * float(np.abs(mu - mu2).sum())  # total variation distance
    grid = np.linspace(0.05, 1, 120)
    for pm in cands[:40]:
        for m in (0.01, 0.05, 0.1):
            g = mass_violation_margin(V, mu, pm, grid, m)
            gW = mass_violation_margin(W, mu, pm, grid, m)
            fin = np.isfinite(g) & np.isfinite(gW)
            worst_eps = max(worst_eps, float(np.max(np.abs(g - gW)[fin], initial=0)) / eps)
            g2 = mass_violation_margin(V, mu2, pm, grid, m)
            lo = mass_violation_margin(V, mu, pm, grid, m + rho)
            hi = mass_violation_margin(V, mu, pm, grid, max(m - rho, 1e-12))
            worst_mu = max(worst_mu, float(np.max(np.maximum(lo - g2, g2 - hi))))
            if not pm.tau and len(pm.sigma) >= 2:
                t1 = type1_critical_mass(V, mu, pm.sigma, m)
                worst_t1 = max(worst_t1, float(np.max(np.abs(g - (t1 - grid)))))
report(
    "check8 Proposition 7",
    worst_eps <= 1 + 1e-9 and worst_mu <= 1e-12 and worst_t1 <= 1e-12,
    f"max |g - g'|/eps = {worst_eps:.3f} (bound 1); mu-bracket excess {worst_mu:.2e}; "
    f"Type-1 identity error {worst_t1:.1e}",
)

# --- Check 9: lap bootstrap band (coverage, checked numerically only) -------------------
b9, edges9 = 0.05, [np.linspace(0, length, 33)]
tt = np.arange(0, length / v, b9) + b9 / 2
from neurocodes.place import rate_maps  # noqa: E402

rows = []
cover_ok = True
for laps in (20, 40):
    pos9 = np.concatenate([v * tt if k % 2 == 0 else length - v * tt for k in range(laps)])
    seg9 = np.repeat(np.arange(laps), len(tt))
    mu9 = (peak * np.exp(-0.5 * ((pos9[:, None] - c) / w) ** 2) + 0.3) * b9  # expected counts
    pop = rate_maps(mu9, pos9, b9, edges9, 1.0)
    P = pop.rates.reshape(len(c), -1).T[pop.visited.ravel()]
    P = P / P.max(axis=0)
    hits, epss = 0, []
    reps = 30
    for r in range(reps):
        band = bootstrap_band(rng.poisson(mu9), pos9, b9, edges9, seg9, n_boot=60, level=0.9, seed=r)
        hits += np.abs(band.values - P).max() <= band.eps
        epss.append(band.eps)
    cover_ok &= hits / reps >= 0.75
    rows.append(f"{laps} laps: coverage {hits / reps:.2f} (nominal 0.90), mean band {np.mean(epss):.3f}")
report("check9 bootstrap band", cover_ok, "; ".join(rows))

# --- Check 10: Proposition 8 (containment across thresholds, dropout-corrected) -----------
# Population quantities by integration: s_k(x; theta) = (1 - delta_k) * logistic(slope (lam_k(x) - theta)).
Xc = np.linspace(0, 1, 6000)
d_i, d_j, r10, slope10 = 0.3, 0.35, 0.3, 80.0
viol = {"accept": 0, "reject": 0, "plain": 0}
n_acc = n_rej = 0
for c0 in (0.56, 0.64):  # U_0 inside U_1 at most thresholds / only at low thresholds
    Vc = gaussians(Xc, [c0, 0.5], [0.05, 0.11])
    for u in (0.04, 0.07, 0.1):
        eta = 1 / (1 + math.exp(slope10 * u))
        for th in np.linspace(0.08, 0.92, 85):
            sig = 1 / (1 + np.exp(-slope10 * (Vc - th)))
            si, sj = (1 - d_i) * sig[:, 0], (1 - d_j) * sig[:, 1]
            R = Vc[:, 1] >= th + u  # reference region of cell j
            if not R.any():
                continue
            dhat = np.mean(1 - sj[R])
            pi_, pj = si.mean(), sj.mean()
            den = pi_ * (1 - dhat - pj)
            kt = np.mean(si * (1 - sj - dhat)) / den
            plain = np.mean(si * (1 - sj)) / pi_ / (1 - pj)
            g = np.max(np.minimum(Vc[:, 0] - th, th - Vc[:, 1]))
            if g < -u:
                n_acc += 1
                viol["accept"] += not (kt <= eta * (1 + pi_) / den + 1e-12)
            M = np.mean((Vc[:, 0] >= th + u) & (Vc[:, 1] <= th - u))
            if M * (1 - d_i) * (1 - eta) * (1 - 2 * eta - d_j) > pi_ * (eta + r10 * (1 - dhat - pj)):
                n_rej += 1
                viol["reject"] += not (kt > r10)
            viol["plain"] += not (plain >= d_j / (1 - pj) - 1e-12)
report(
    "check10 Proposition 8",
    sum(viol.values()) == 0 and n_acc > 0 and n_rej > 0,
    f"acceptance bound tested at {n_acc} (u, theta) pairs, rejection bound at {n_rej}; violations {viol}",
)


# --- Check 11: Theorem 9 (bootstrap validity; tied peaks break the normalised band) -------
def lam11(pos, tie):
    cc, ww = np.array([0.3, 0.8, 1.3]), np.array([0.08, 0.1, 0.09])
    L = peak * np.exp(-0.5 * ((pos[:, None] - cc) / ww) ** 2) + 0.3
    if tie:  # cell 0 gets a second field of the same height: two bins tie for its peak
        L[:, 0] += peak * np.exp(-0.5 * ((pos - 1.0) / 0.08) ** 2)
    return L


laps11, reps11 = 40, 150
pos11 = np.concatenate([v * tt if k % 2 == 0 else length - v * tt for k in range(laps11)])
seg11 = np.repeat(np.arange(laps11), len(tt))
cov11 = {}
for tie in (False, True):
    mu11 = lam11(pos11, tie) * b9
    pop = rate_maps(mu11, pos11, b9, edges9, 1.0)
    P = pop.rates.reshape(3, -1).T[pop.visited.ravel()]
    P = P / P.max(axis=0)
    for method in ("normalized", "relative"):
        hits = 0
        for r in range(reps11):
            cnt = np.random.default_rng(5000 + r).poisson(mu11)
            band = bootstrap_band(cnt, pos11, b9, edges9, seg11, n_boot=60, level=0.9, seed=r, method=method)
            hits += np.abs(band.values - P).max() <= band.eps
        cov11[(tie, method)] = hits / reps11
good11 = (
    cov11[(False, "normalized")] >= 0.83
    and cov11[(True, "relative")] >= 0.9
    and cov11[(True, "normalized")] < cov11[(False, "normalized")] - 0.05
)
report(
    "check11 Theorem 9",
    good11,
    "coverage at nominal 0.90 (40 laps, 150 sessions): "
    + "; ".join(f"{'tied' if t else 'single'} peak, {m}: {c:.3f}" for (t, m), c in cov11.items()),
)

# --- Check 12: Proposition 8' (shared lap dropout, conditional dropout estimate) ----------
# Lap gains (g_i, g_j) with any joint law; on a lap, cell k fires with probability g_k * sigma_k(x).
viol12 = {"accept": 0, "reject": 0, "plain": 0}
n12a = n12r = 0
for joint in ([0.6, 0.05, 0.05, 0.3], [0.5, 0.2, 0.25, 0.05]):  # P(1,1), P(1,0), P(0,1), P(0,0) for (g_i, g_j)
    p11, p10, p01, p00 = joint
    d_cond = p10 / (p11 + p10)  # P(g_j = 0 | g_i = 1)
    pj_up = p11 + p01
    for c0 in (0.56, 0.64):
        Vc = gaussians(Xc, [c0, 0.5], [0.05, 0.11])
        for u in (0.04, 0.07, 0.1):
            eta = 1 / (1 + math.exp(slope10 * u))
            for th in np.linspace(0.08, 0.92, 43):
                sig = 1 / (1 + np.exp(-slope10 * (Vc - th)))
                R = Vc[:, 1] >= th + u
                if not R.any():
                    continue
                pti = sig[:, 0].mean()  # P(i on | g_i = 1)
                c = np.mean(sig[:, 0] * (1 - (1 - d_cond) * sig[:, 1])) / pti  # P(j off | i on)
                d = np.mean(1 - (1 - d_cond) * sig[R, 1])  # conditional reference estimate
                pj = pj_up * sig[:, 1].mean()
                d_marg = np.mean(1 - pj_up * sig[R, 1])
                D = (1 - d) * (1 - pj / (1 - d_marg))  # the software's denominator
                kt = (c - d) / D
                g = np.max(np.minimum(Vc[:, 0] - th, th - Vc[:, 1]))
                if g < -u:
                    n12a += 1
                    viol12["accept"] += not (c - d <= eta * (1 + 1 / pti) + 1e-12)
                M = np.mean((Vc[:, 0] >= th + u) & (Vc[:, 1] <= th - u))
                lower = M * (1 - eta) * (1 - 2 * eta - d_cond) / pti - eta
                if lower > r10 * D:
                    n12r += 1
                    viol12["reject"] += not (kt > r10)
                viol12["plain"] += not (c >= d_cond - 1e-12)
report(
    "check12 Proposition 8'",
    sum(viol12.values()) == 0 and n12a > 0 and n12r > 0,
    f"acceptance bound at {n12a} cases, rejection bound at {n12r}; violations {viol12}",
)

# ---------------------------------------------------------------- check 13
# Proposition 10 and Theorem 11: threshold x time scale.  Time smoothing at
# width s on a straight run is spatial smoothing at width v*s (Theorem 3(a)),
# done here by numerical convolution on a fine grid.
v13, dx13 = 0.4, 0.002
x13 = np.arange(-1, 2, dx13)
scales13 = np.array([0, 0.025, 0.05, 0.1, 0.15, 0.2, 0.3])


def smooth13(F, sd):
    if sd <= 0:
        return F.copy()
    r = int(np.ceil(5 * sd / dx13))
    k = np.exp(-0.5 * (np.arange(-r, r + 1) * dx13 / sd) ** 2)
    k /= k.sum()
    return np.stack([np.convolve(F[:, j], k, mode="same") for j in range(F.shape[1])], 1)


# (a) Gaussian fields of unequal widths: every profile is nondecreasing in s
gauss_mono = True
for _ in range(5):
    F = np.exp(-0.5 * ((x13[:, None] - rng.uniform(0.1, 0.9, 6)) / rng.uniform(0.03, 0.12, 6)) ** 2)
    vals = [S / S.max(0) for S in (smooth13(F, v13 * s) for s in scales13)]
    gauss_mono &= scale_profile([V[::5] for V in vals], scales13).is_bifiltration(tol=1e-6)
# (b) a field with a narrow secondary bump: the pair's profile decreases
F = np.stack(
    [
        np.exp(-0.5 * (x13 / 0.08) ** 2) + 0.8 * np.exp(-0.5 * ((x13 - 0.6) / 0.01) ** 2),
        np.exp(-0.5 * ((x13 - 0.6) / 0.05) ** 2),
    ],
    1,
)
bump = scale_profile([S / S.max(0) for S in (smooth13(F, v13 * s) for s in scales13)], scales13, max_size=2)
bp = bump.profile((0, 1))
# (c) Theorem 11 on random multi-bump fields, consecutive scales
n13, viol13, worst13 = 0, 0, 0.0
for _ in range(6):
    F = np.zeros((len(x13), 6))
    for j in range(6):
        for _ in range(rng.integers(1, 4)):
            F[:, j] += rng.uniform(0.3, 1) * np.exp(
                -0.5 * ((x13 - rng.uniform(0.1, 0.9)) / rng.uniform(0.01, 0.1)) ** 2
            )
    L = np.abs(np.diff(F, axis=0)).max(0) / dx13
    S = [smooth13(F, v13 * s) for s in scales13]
    Ms = [Si.max(0) for Si in S]
    P = scale_profile([(Si / Mi)[::5] for Si, Mi in zip(S, Ms)], scales13)
    for k in range(len(scales13) - 1):
        root = math.sqrt(scales13[k + 1] ** 2 - scales13[k] ** 2)
        eps = np.max(2 * L * v13 * math.sqrt(2 / math.pi) * root / Ms[k + 1])
        dprof = max(abs(p[k + 1] - p[k]) for p in P.profiles.values())
        db = bottleneck_distance(P.diagrams[k], P.diagrams[k + 1])
        n13 += 1
        viol13 += (dprof > eps + 1e-6) or (db > eps + 1e-6)
        worst13 = max(worst13, dprof / eps)
report(
    "check13 Proposition 10, Theorem 11",
    gauss_mono and not bump.is_bifiltration() and bp[0] - bp[-1] > 0.5 and viol13 == 0 and n13 > 0,
    f"Gaussian profiles monotone in s: {gauss_mono}; bump pair profile {np.round(bp, 2).tolist()}; "
    f"Theorem 11 bound held at {n13 - viol13}/{n13} scale steps (largest change / bound = {worst13:.2f})",
)

# ---------------------------------------------------------------- check 14
# Proposition 12: log-log coordinates and the per-cell scale correction.
x14 = np.linspace(-0.5, 1.5, 4001)
c14 = np.array([0.3, 0.4, 0.5, 0.6, 0.7])
w14 = np.array([0.05, 0.07, 0.09, 0.11, 0.06])
s14 = [0.0, 0.05, 0.1, 0.2, 0.3]


def gauss_at(w, s, v=0.4):
    return np.exp(-0.5 * ((x14[:, None] - c14) / np.sqrt(w**2 + (v * s) ** 2)) ** 2)


Peq = scale_profile([gauss_at(np.full(5, 0.08), s) for s in s14], s14)
eq_err = max(Peq.profile_distance(0, k, "loglog", align=True) for k in range(len(s14)))
Pun = scale_profile([gauss_at(w14, s) for s in s14], s14)
ok_b, gaps = True, []
for k, s in enumerate(s14):
    rho = 1 + (0.4 * s / w14) ** 2
    bound = 0.5 * math.log(rho.max() / rho.min())
    d = Pun.profile_distance(0, k, "loglog", align=True)
    ok_b &= d <= bound + 1e-9
    gaps.append((round(d, 3), round(bound, 3)))
# (c) tau from spike times alone, then the correction on lap-averaged maps
v, T14, laps14, b14 = 0.4, 2.5, 40, 0.01


def spikes14(rg, laps):
    st = []
    for i in range(5):
        ts = []
        for L in range(laps):
            t = rg.uniform(0, T14, rg.poisson(15.0 * T14))
            keep = rg.uniform(size=len(t)) < np.exp(-0.5 * ((v * t - c14[i]) / w14[i]) ** 2)
            ts.append(1.5 * T14 * L + np.sort(t[keep]))
        st.append(np.concatenate(ts))
    return st, [(1.5 * T14 * L, 1.5 * T14 * L + T14) for L in range(laps)]


tau_err = []
for r in range(10):
    st, iv = spikes14(np.random.default_rng(100 + r), 20)
    tau_err.append(np.abs(pass_time_scales(st, iv) / (w14 / v) - 1))
tau_med = float(np.median(tau_err))
st, iv = spikes14(np.random.default_rng(7), laps14)
tau = pass_time_scales(st, iv)
bins, seg = interval_bins(iv, b14, return_index=True)
counts = count_spikes(st, bins)
nb = len(bins) // laps14
lam0 = np.exp(-0.5 * (((v * (np.arange(nb) * b14 + b14 / 2))[:, None] - c14) / w14) ** 2)
corr = []
for s in (0.2, 0.3):
    R = smoothed_rates(counts, b14, s, seg).reshape(laps14, nb, -1).mean(0)
    V = R / R.max(0)
    P = scale_profile([lam0, V, rescale_values(V, scale_exponents(tau, s))], [0, s, s], max_size=2)
    corr.append((P.profile_distance(0, 1), P.profile_distance(0, 2)))
report(
    "check14 Proposition 12",
    eq_err < 1e-9 and ok_b and tau_med < 0.1 and all(raw > 0.25 and cor < 0.1 for raw, cor in corr),
    f"equal widths: aligned log-log change {eq_err:.1e}; unequal widths (change, bound) {gaps}; "
    f"tau from spike times: median relative error {tau_med:.3f} (20 laps); "
    f"lap-averaged maps vs s=0, (raw, corrected) at s=0.2, 0.3: {[tuple(round(a, 3) for a in p) for p in corr]}",
)

# ---------------------------------------------------------------- check 15
# Proposition 13: the Gaussian pass model gives theta* (and containment
# thresholds) from spike times alone, with no time scale.  Laps at a speed
# drawn per lap from [0.3, 0.5] m/s; 15 Hz peak; widths 5-11 cm.
pairs15 = [(0, 1), (1, 3), (0, 2), (2, 4), (3, 4)]
xg = np.linspace(0, 1, 4001)


def sim15(rg, laps, shape="gauss", c=c14, w=w14, bg=0.0):
    st, iv, t0 = [[] for _ in c], [], 0.0
    for _ in range(laps):
        vL = rg.uniform(0.3, 0.5)
        TL = 1 / vL
        for i in range(len(c)):
            t = rg.uniform(0, TL, rg.poisson(15.0 * TL))
            d = vL * t - c[i]
            if shape == "skew":  # twice as wide behind the centre as ahead of it
                lamb = np.exp(-0.5 * (d / np.where(d < 0, 1.5 * w[i], 0.75 * w[i])) ** 2)
            else:
                lamb = np.exp(-0.5 * (d / w[i]) ** 2)
            stray = rg.uniform(0, TL, rg.poisson(bg * TL))  # background spikes anywhere on the lap
            st[i].append(t0 + np.sort(np.concatenate([t[rg.uniform(size=len(t)) < lamb], stray])))
        iv.append((t0, t0 + TL))
        t0 += TL + 1.0
    return [np.concatenate(z) for z in st], iv


lamg = np.exp(-0.5 * ((xg[:, None] - c14) / w14) ** 2)
true15 = np.array([lamg[:, list(p)].min(1).max() for p in pairs15])
err15 = {}
for laps in (20, 40):
    E = []
    for r in range(30):
        G = gaussian_pass_model(*sim15(np.random.default_rng(200 + r), laps))
        E.append([G.type1_critical(p) for p in pairs15] - true15)
    E = np.array(E)
    err15[laps] = (float(np.abs(E.mean(0)).max()), float(E.std(0).max()))
# containment of a narrow field (5 cm) in a nearly concentric wide one (10 cm, 3 cm away)
cc, wc = np.array([0.5, 0.53]), np.array([0.05, 0.1])
lc = np.exp(-0.5 * ((xg[:, None] - cc) / wc) ** 2)
grid_cont = max([th for th in np.linspace(0.01, 0.99, 99) if np.all(lc[lc[:, 0] >= th, 1] >= th)] or [0.0])
G = gaussian_pass_model(*sim15(np.random.default_rng(7), 40, c=cc, w=wc))
model_cont = G.containment_threshold(0, 1)
# a skewed field breaks the model
dsk = np.where(xg[:, None] < c14, 1.5 * w14, 0.75 * w14)
lsk = np.exp(-0.5 * ((xg[:, None] - c14) / dsk) ** 2)
true_sk = np.array([lsk[:, list(p)].min(1).max() for p in pairs15])
Gs = gaussian_pass_model(*sim15(np.random.default_rng(8), 200, "skew"))
skew_err = float(np.abs(np.array([Gs.type1_critical(p) for p in pairs15]) - true_sk).max())
# robust version (Section 12.1): 0.5 Hz background spikes on every lap
rob15 = {}
for robust in (False, True):
    E = []
    for r in range(20):
        G = gaussian_pass_model(*sim15(np.random.default_rng(300 + r), 40, bg=0.5), robust=robust)
        E.append([G.type1_critical(p) for p in pairs15] - true15)
    rob15[robust] = float(np.abs(np.mean(E, 0)).max())
Gc = gaussian_pass_model(*sim15(np.random.default_rng(400), 40), robust=True)
rob_clean = float(np.abs(np.array([Gc.type1_critical(p) for p in pairs15]) - true15).max())
report(
    "check15b robust pass model",
    rob15[False] > 0.3 and rob15[True] < 0.1 and rob_clean < 0.1,
    f"0.5 Hz background, 40 laps, max |bias| of theta*: plain {rob15[False]:.3f}, robust {rob15[True]:.3f}; "
    f"robust on clean data, one session: max error {rob_clean:.3f}",
)
report(
    "check15 Proposition 13",
    err15[40][0] < 0.03 and err15[40][1] < 0.05 and abs(model_cont - grid_cont) < 0.05 and grid_cont > 0.5 and skew_err > 0.05,
    f"theta* from spike times, (max |bias|, max sd) over 5 pairs: 20 laps {tuple(round(a, 3) for a in err15[20])}, "
    f"40 laps {tuple(round(a, 3) for a in err15[40])}; containment threshold (40 laps) {model_cont:.3f} vs "
    f"{grid_cont:.2f} on a grid; skewed fields (200 laps): max error {skew_err:.3f}",
)

# ---------------------------------------------------------------- check 17
# Section 13 (C3'): the mixture fit (Gaussian field(s) + uniform background, EM),
# two-field cells, and the spike-only model check.  Same laps as check 15.
second17 = [None, None, (0.22, 0.06, 0.8), None, None]  # cell 2: second field 22 cm ahead, 6 cm wide, 0.8 high


def sim17(rg, laps, shape="gauss", bg=0.0, second=None):
    st, iv, t0 = [[] for _ in c14], [], 0.0
    for _ in range(laps):
        vL = rg.uniform(0.3, 0.5)
        TL = 1 / vL
        for i in range(len(c14)):
            t = rg.uniform(0, TL, rg.poisson(15.0 * TL))
            d = vL * t - c14[i]
            wd = np.where(d < 0, 1.5 * w14[i], 0.75 * w14[i]) if shape == "skew" else w14[i]
            lamb = np.exp(-0.5 * (d / wd) ** 2)
            if second is not None and second[i] is not None:
                dc, ww, h = second[i]
                lamb = np.maximum(lamb, h * np.exp(-0.5 * ((d - dc) / ww) ** 2))
            stray = rg.uniform(0, TL, rg.poisson(bg * TL))
            st[i].append(t0 + np.sort(np.concatenate([t[rg.uniform(size=len(t)) < lamb], stray])))
        iv.append((t0, t0 + TL))
        t0 += TL + 1.0
    return [np.concatenate(z) for z in st], iv


# (a) background: trimmed (robust=True) vs mixture, max |bias| of theta* over the five pairs
bias17 = {}
for bg in (0.0, 0.5, 1.0, 2.0):
    for mode in (True, "mixture"):
        E = []
        for r in range(20):
            G = gaussian_pass_model(*sim17(np.random.default_rng(300 + r), 40, bg=bg), robust=mode)
            E.append([G.type1_critical(p) for p in pairs15] - true15)
        bias17[bg, mode] = float(np.abs(np.mean(E, 0)).max())
report(
    "check17a mixture fit vs trimming",
    all(bias17[bg, "mixture"] <= bias17[bg, True] + 0.01 for bg in (0.0, 0.5, 1.0, 2.0))
    and bias17[2.0, "mixture"] < 0.15
    and bias17[2.0, True] > 0.3,
    "40 laps, max |bias| of theta*, trimmed / mixture: "
    + "; ".join(f"{bg} Hz {bias17[bg, True]:.3f} / {bias17[bg, 'mixture']:.3f}" for bg in (0.0, 0.5, 1.0, 2.0)),
)

# (b) a cell with two fields: detection by BIC, false detections, and theta* of the pair it creates
xs = np.linspace(0, 1.2, 4801)
lam2 = np.exp(-0.5 * ((xs[:, None] - c14) / w14) ** 2)
lam2[:, 2] = np.maximum(lam2[:, 2], 0.8 * np.exp(-0.5 * ((xs - c14[2] - 0.22) / 0.06) ** 2))
pairs17 = [(0, 2), (2, 4), (1, 2)]
true17 = np.array([lam2[:, list(p)].min(1).max() for p in pairs17])
det17, fp17, e1, e2 = {}, {}, {}, {}
for bg in (0.0, 0.5):
    d, fp, E1, E2 = [], 0, [], []
    for r in range(20):
        st, iv = sim17(np.random.default_rng(600 + r), 40, bg=bg, second=second17)
        G2 = gaussian_pass_model(st, iv, robust="mixture", max_fields=2)
        G1 = gaussian_pass_model(st, iv, robust="mixture")
        d.append(2 in G2.extra)
        fp += sum(i in G2.extra for i in (0, 1, 3, 4))
        E1.append([G1.type1_critical(p) for p in pairs17] - true17)
        E2.append([G2.type1_critical(p) for p in pairs17] - true17)
    det17[bg], fp17[bg] = float(np.mean(d)), fp
    e1[bg], e2[bg] = np.abs(np.mean(E1, 0)), np.abs(np.mean(E2, 0))
report(
    "check17b two-field cells",
    all(det17[bg] >= 0.7 and fp17[bg] <= 10 for bg in det17) and max(e2[0.0].max(), e2[0.5].max()) < 0.1,
    "40 laps, second field detected in "
    + ", ".join(f"{det17[bg]:.0%} ({bg} Hz)" for bg in det17)
    + "; false second fields "
    + ", ".join(f"{fp17[bg]}/80" for bg in fp17)
    + f"; |bias| of theta* for pairs {pairs17} (true {np.round(true17, 2).tolist()}): one field "
    + ", ".join(f"{np.round(e1[bg], 3).tolist()}" for bg in e1)
    + "; up to two fields "
    + ", ".join(f"{np.round(e2[bg], 3).tolist()}" for bg in e2),
)


# (c) the model check: false flags on Gaussian fields, power on skewed and two-field cells
def flag_rate(shape, laps, n, seed, second=None, max_fields=1):
    F = []
    for r in range(n):
        st, iv = sim17(np.random.default_rng(seed + r), laps, shape=shape, second=second)
        F.append(pass_model_check(st, iv, n_boot=49, seed=r, max_fields=max_fields).flagged())
    return np.mean(F, 0)


size17 = flag_rate("gauss", 40, 10, 700)
pow40 = flag_rate("skew", 40, 10, 720)
pow100 = flag_rate("skew", 100, 5, 800)
two17 = flag_rate("gauss", 40, 10, 900, second=second17)
report(
    "check17c model check",
    size17.mean() <= 0.12 and pow100.min() >= 0.8 and two17[2] >= 0.8,
    f"flag rate at alpha 0.05 (49 bootstrap fits): Gaussian fields, 40 laps {np.round(size17, 2).tolist()}; "
    f"skewed fields (2:1), 40 laps {np.round(pow40, 2).tolist()}, 100 laps {np.round(pow100, 2).tolist()}; "
    f"two-field cell 2 under a one-field fit, 40 laps {two17[2]:.2f} (other cells {np.round(np.delete(two17, 2), 2).tolist()})",
)

# ---------------------------------------------------------------- check 18
# Section 14: speed-aware passes.  Speeds per lap uniform on [0.2, 0.6] m/s (a
# threefold range); cell 2 has the second field of check 17.  Each pass covers
# the whole track, so stretching passes to the mean duration removes speed.
pairs18 = [(0, 2), (2, 4), (1, 2), (1, 3)]
true18 = np.array([lam2[:, list(p)].min(1).max() for p in pairs18])


def sim18(rg, laps, second=None):
    st, iv, t0 = [[] for _ in c14], [], 0.0
    for _ in range(laps):
        vL = rg.uniform(0.2, 0.6)
        TL = 1 / vL
        for i in range(len(c14)):
            t = rg.uniform(0, TL, rg.poisson(15.0 * TL))
            d = vL * t - c14[i]
            lamb = np.exp(-0.5 * (d / w14[i]) ** 2)
            if second is not None and second[i] is not None:
                dc, ww, h = second[i]
                lamb = np.maximum(lamb, h * np.exp(-0.5 * ((d - dc) / ww) ** 2))
            st[i].append(t0 + np.sort(t[rg.uniform(size=len(t)) < lamb]))
        iv.append((t0, t0 + TL))
        t0 += TL + 1.0
    return [np.concatenate(z) for z in st], iv


# the stretch is exact: a noise-free field crossed at any speed lands at the same stretched time
_st, _iv = rescale_passes([np.array([0.5 / 0.2, 10 + 0.5 / 0.6])], [(0.0, 1 / 0.2), (10.0, 10 + 1 / 0.6)])
exact18 = np.allclose(_st[0] - np.array([_iv[0][0], _iv[1][0]]), 0.5 * (1 / 0.2 + 1 / 0.6) / 2)
b18, d18, f18 = {}, {}, {}
for resc in (False, True):
    E, D = [], []
    for r in range(10):
        G = gaussian_pass_model(*sim18(np.random.default_rng(1000 + r), 40, second17), robust="mixture", max_fields=2, rescale=resc)
        E.append([G.type1_critical(p) for p in pairs18] - true18)
        D.append(2 in G.extra)
    b18[resc], d18[resc] = np.abs(np.mean(E, 0)), float(np.mean(D))
    F = []
    for r in range(5):
        st, iv = sim18(np.random.default_rng(1100 + r), 40)
        F.append(pass_model_check(st, iv, n_boot=49, seed=r, rescale=resc).flagged())
    f18[resc] = float(np.mean(F))
report(
    "check18 speed-aware passes",
    exact18 and b18[True].max() < 0.05 and b18[False].max() > 0.1 and d18[True] >= 0.9 and f18[True] <= 0.12 and f18[False] > f18[True],
    f"speeds 0.2-0.6 m/s, 40 laps; |bias| of theta* for pairs {pairs18} (true {np.round(true18, 2).tolist()}), "
    f"two-field fit: plain {np.round(b18[False], 3).tolist()}, stretched {np.round(b18[True], 3).tolist()}; "
    f"second field found {d18[False]:.0%} / {d18[True]:.0%}; model check flags on one-field Gaussian cells "
    f"{f18[False]:.2f} / {f18[True]:.2f}",
)

# ---------------------------------------------------------------- check 16
# Proposition 14: the large-sample limit of the plug-in spike onset depends on
# the time scale, even after the per-cell correction of Proposition 12.
laps16 = 300
st16, iv16 = spikes14(np.random.default_rng(9), laps16)
tau16 = pass_time_scales(st16, iv16)
bins16, seg16 = interval_bins(iv16, b14, return_index=True)
counts16 = count_spikes(st16, bins16)
th16 = np.round(np.arange(0.05, 0.96, 0.05), 2)


def onset16(A_of_theta, p):
    ok = []
    for th in th16:
        A = A_of_theta(th)
        mi, mj = A[:, p[0]].mean(), A[:, p[1]].mean()
        ok.append((A[:, p[0]] & A[:, p[1]]).mean() < 0.3 * mi * mj)
    ok = np.array(ok)
    if not ok[-1]:
        return float("nan")
    k = len(ok) - 1
    while k > 0 and ok[k - 1]:
        k -= 1
    return float(th16[k])


lam16 = np.exp(-0.5 * ((xg[:, None] - c14) / w14) ** 2)
target16 = {p: onset16(lambda th: lam16 >= th, p) for p in pairs15}
lim16 = {p: [] for p in pairs15}
for s in (0.05, 0.1, 0.2, 0.3):
    R = smoothed_rates(counts16, b14, s, seg16)
    pk = np.percentile(R, 99, axis=0)
    kap = scale_exponents(tau16, s)
    for p in pairs15:
        lim16[p].append(onset16(lambda th: R >= (pk * th ** (1 / kap))[None, :], p))
moved = sum(
    1
    for p in pairs15
    if np.isnan(target16[p]) != any(np.isnan(lim16[p])) or np.nanmax(lim16[p]) - np.nanmin(lim16[p]) >= 0.1
    or (not np.isnan(target16[p]) and np.nanmax(np.abs(np.array(lim16[p]) - target16[p])) >= 0.1)
)
report(
    "check16 Proposition 14",
    moved >= 2,
    f"{laps16} laps, corrected plug-in ratio onsets at s = 0.05, 0.1, 0.2, 0.3 vs noise-free target: "
    + "; ".join(f"{p}: {lim16[p]} vs {target16[p]}" for p in pairs15),
)

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
