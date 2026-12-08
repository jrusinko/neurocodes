"""Numerical checks for docs/theory/interval-codes.md.

Run: python docs/theory/interval_checks.py   (about 20 seconds)
Each check prints PASS/FAIL with the numbers compared, and the script ends with ALL PASS.
"""

import itertools
import math

import numpy as np

from neurocodes import NeuralCode
from neurocodes.interval import (
    consecutive_ones_order,
    greedy_interval_subcode,
    has_c1p_bruteforce,
    is_interval_code,
    max_subarray,
    order_agreement,
)

rng = np.random.default_rng(0)
ok_all = True


def report(name, good, detail):
    global ok_all
    ok_all &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {detail}")


# --- Check 1: the PQ-tree represents exactly the consecutive-ones orders (exhaustive, small) -----------------
bad = 0
n_cases = 0
for k in range(1, 6):
    for _ in range(300):
        subsets = [set(np.flatnonzero(rng.random(k) < 0.5).tolist()) for _ in range(int(rng.integers(1, 5)))]
        t = consecutive_ones_order(list(range(k)), subsets)
        brute = has_c1p_bruteforce(list(range(k)), subsets)
        bad += (t is None) != (not brute) or (t is not None and t.all_frontiers() != brute)
        n_cases += 1
report("check1 PQ-tree = brute force", bad == 0, f"{n_cases} random families on <= 5 items, {bad} mismatches")


# --- Model for checks 2-4: m positions on a track, interval fields, bit-flip noise --------------------------
def make_track(m, fields):
    """True word at each position."""
    return [frozenset(i for i, (a, b) in enumerate(fields) if a <= x < b) for x in range(m)]


def sample(words_at, n, N, eps, dlt, rng):
    x = rng.integers(0, len(words_at), N)
    W = np.zeros((len(words_at), n), dtype=bool)
    for k, w in enumerate(words_at):
        W[k, list(w)] = True
    truth = W[x]
    flip = np.where(truth, rng.random((N, n)) < dlt, rng.random((N, n)) < eps)
    return x, truth ^ flip


m, n = 40, 6
fields = [(0, 9), (6, 15), (12, 22), (20, 30), (27, 36), (33, 40)]
words_at = make_track(m, fields)
C0 = set(words_at)
eps = dlt = 0.01


# --- Check 2: Theorem 5 (plug-in consistency) — empirical success rate vs the bound --------------------------
def q_of(w):
    """Exact observation probability q(w) under the model."""
    tot = 0.0
    for v in words_at:
        pr = 1.0
        for i in range(n):
            on_true, on_obs = i in v, i in w
            if on_true:
                pr *= (1 - dlt) if on_obs else dlt
            else:
                pr *= eps if on_obs else (1 - eps)
        tot += pr / m
    return tot


q_true = {w: q_of(w) for w in C0}
gamma = min(q_true.values())
beta = max(eps, dlt)
eta = 1 - sum(q_true.values())
tau = 0.035
assert math.e * beta < tau < gamma, (beta, tau, gamma)
for N in (5000, 20000):
    hits = 0
    reps = 100
    for _ in range(reps):
        _, B = sample(words_at, n, N, eps, dlt, rng)
        code = NeuralCode.from_binary_matrix(B)
        C_tau = {w for w, k in code.counts.items() if k >= tau * N}
        hits += C_tau == C0
    k = math.ceil(tau * N)
    bound = sum(math.exp(-2 * N * (q - tau) ** 2) for q in q_true.values()) + (eta / beta) * (math.e * beta / tau) ** k
    report(
        f"check2 Theorem 5 at N={N}",
        1 - hits / reps <= min(bound, 1.0) + 3 * math.sqrt(0.25 / reps),
        f"P(C_tau != C0) observed {1 - hits / reps:.3f} <= bound {min(bound, 1.0):.3f} "
        f"(gamma={gamma:.3f}, tau={tau}, e*beta={math.e * beta:.3f})",
    )

# --- Check 3: Proposition 7 — the interval threshold theta_hat separates interval and non-interval truths ----
N = 8000
_, B = sample(words_at, n, N, eps, dlt, rng)
code = NeuralCode.from_binary_matrix(B)
g = greedy_interval_subcode(code)
theta = g.first_rejected_count / N
report(
    "check3a interval truth: theta_hat < tau and C0 kept",
    theta < tau and (C0 - {frozenset()}) <= set(g.kept),
    f"theta_hat={theta:.4f}, kept {len(g.kept)} words, all {len(C0) - 1} true nonempty words kept",
)
# thresholded codes are interval exactly above theta_hat
levels = sorted({k for k in code.counts.values()})
consistent = all(
    is_interval_code({w for w, k in code.counts.items() if k >= lv}, n=n) == (lv > g.first_rejected_count)
    for lv in levels
)
report("check3b C_theta is interval iff theta > theta_hat", consistent, f"{len(levels)} thresholds tested")
# a truth that is not an interval code: cell 2 has a second field component (positions 30-34)
words_bad = [w | ({2} if 30 <= x < 35 else set()) for x, w in enumerate(words_at)]
words_bad = [frozenset(w) for w in words_bad]
assert not is_interval_code(set(words_bad), n=n)
_, B = sample(words_bad, n, N, eps, dlt, rng)
code_bad = NeuralCode.from_binary_matrix(B)
g_bad = greedy_interval_subcode(code_bad)
theta_bad = g_bad.first_rejected_count / N
report(
    "check3c non-interval truth: theta_hat >= tau",
    theta_bad >= tau,
    f"theta_hat={theta_bad:.4f}; a true word was rejected: {bool(set(g_bad.rejected) & set(words_bad))}",
)


# --- Check 4: Theorem 9 — fewest-flip and likelihood intervals along the true order recover the fields --------
def position_fit(x, B, w_on, w_off):
    """Theorem 9's estimator: scores summed per position (the true order), then a maximum-subarray per neuron."""
    out = []
    for i in range(B.shape[1]):
        on = np.bincount(x, weights=B[:, i].astype(float), minlength=m)
        tot = np.bincount(x, minlength=m)
        lo, hi, _ = max_subarray(w_on[i] * on + w_off[i] * (tot - on))
        out.append((lo, hi) if hi > lo else (0, 0))
    return out


for e_, d_, use_ll in [(0.05, 0.3, False), (0.05, 0.6, True)]:
    x, B = sample(words_at, n, 20000, e_, d_, rng)
    if use_ll:
        w_on, w_off = [math.log((1 - d_) / e_)] * n, [math.log(d_ / (1 - e_))] * n
    else:
        w_on, w_off = [1.0] * n, [-1.0] * n
    got = position_fit(x, B, w_on, w_off)
    report(
        f"check4 Theorem 9 ({'likelihood' if use_ll else 'fewest flips'}, eps={e_}, delta={d_})",
        got == fields,
        f"fitted {got}",
    )
# and the fewest-flip version fails when delta > 1/2, as the theorem says it may
x, B = sample(words_at, n, 20000, 0.05, 0.6, rng)
lens = [b - a for a, b in position_fit(x, B, [1.0] * n, [-1.0] * n)]
true_lens = [b - a for a, b in fields]
report(
    "check4b fewest flips with delta=0.6 loses the fields (as Theorem 9 allows)",
    all(L < 0.5 * T for L, T in zip(lens, true_lens)),
    f"positions covered by fitted intervals {lens} vs true field lengths {true_lens}",
)

# --- Check 5: simulated place cells, order recovered from spikes alone -----------------------------------------
from neurocodes.pipeline import analyze_place_cells  # noqa: E402
from neurocodes.simulate import simulate_linear_track  # noqa: E402

rhos = []
for seed in range(3):
    s = simulate_linear_track(n_cells=12, noise_rate=0.5, seed=seed)
    laps = s.laps[::2]
    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, [np.linspace(0, 1.6, 33)], min_info=0.3)
    gg = greedy_interval_subcode(r.code, min_count=2)
    rhos.append(order_agreement(gg, r.code.n, s.centers[r.params["cells"]])["order_rho"])
report("check5 simulated track: field order recovered", min(rhos) > 0.8, f"|rho| per seed {np.round(rhos, 2).tolist()}")


# --- Checks 6-8: Theorem H, the Helly-type test ----------------------------------------------------------------
from neurocodes.interval import helly_test  # noqa: E402
from neurocodes.simulate import simulate_open_field  # noqa: E402


def arcs(cfg, m):
    xx = np.arange(m)
    return np.array([[(a <= x < b) if a < b else (x >= a or x < b) for (a, b) in cfg] for x in xx])


def rejection_rate(W, N, e, d, reps, rng, est_d=None):
    rej = 0
    for _ in range(reps):
        T = W[rng.integers(0, len(W), N)]
        B = np.where(T, rng.random(T.shape) >= d, rng.random(T.shape) < e)
        h = helly_test(NeuralCode.from_binary_matrix(B), false_positive=e, dropout=d if est_d is None else est_d)
        rej += any(t.rejects for t in h)
    return rej / reps


# check 6: level at the equality case of (H): three identical intervals, no false positives
r6 = rejection_rate(arcs([(10, 40)] * 3, 60), 5000, 0.0, 0.5, 100, rng)
report("check6 Theorem H level, identical intervals (delta=0.5)", r6 <= 0.05, f"rejection rate {r6:.2f} <= 0.05")
# dropout varying along the track (0.2 to 0.7), bound delta=0.7
Wl = arcs([(0, 30), (20, 45), (25, 60)], 60)
rej = 0
for _ in range(50):
    x = rng.integers(0, 60, 5000)
    T = Wl[x]
    dx = (0.2 + 0.5 * x / 59)[:, None]
    B = np.where(T, rng.random(T.shape) >= dx, rng.random(T.shape) < 0.02)
    rej += any(t.rejects for t in helly_test(NeuralCode.from_binary_matrix(B), false_positive=0.02, dropout=0.7))
report("check6b Theorem H level, dropout varying 0.2-0.7", rej / 50 <= 0.05, f"rejection rate {rej / 50:.2f}")
# check 7: power for three arcs of a circle (pairwise overlapping, empty triple)
Wc = arcs([(0, 25), (20, 45), (40, 5)], 60)
p_lo = rejection_rate(Wc, 5000, 0.02, 0.3, 30, rng)
p_hi = rejection_rate(Wc, 20000, 0.02, 0.6, 30, rng)
report(
    "check7 Theorem H power, circle",
    p_lo >= 0.9 and p_hi >= 0.9,
    f"delta 0.3, N 5000: {p_lo:.2f}; delta 0.6, N 20000: {p_hi:.2f}",
)
# check 8: simulated place cells: no false rejections on a track, many in a 2-D arena
s = simulate_linear_track(n_cells=30, noise_rate=0.5, n_laps=80, lap_dropout=0.3, seed=0)
r = analyze_place_cells(s.spike_times, s.times, s.positions, s.laps[::2], [np.linspace(0, 1.6, 33)], min_info=0.3)
h1 = helly_test(r.code, false_positive=0.01, dropout=0.5)
s2 = simulate_open_field(n_cells=20, duration=2400, noise_rate=0.3, seed=0)
r2 = analyze_place_cells(
    s2.spike_times, s2.times, s2.positions, [(0, s2.times[-1])], [np.linspace(0, 1, 21)] * 2, min_info=0.3
)
h2 = helly_test(r2.code, false_positive=0.01, dropout=0.5)
n1, n2 = sum(t.rejects for t in h1), sum(t.rejects for t in h2)
report(
    "check8 simulated place cells: track vs 2-D arena",
    n1 == 0 and n2 >= 20,
    f"track: {n1} of {len(h1)} triples rejected; arena: {n2} of {len(h2)}",
)


# --- Checks 9-10: at most k intervals per cell (section 3c) ------------------------------------------------------
from neurocodes.interval import fit_piecewise_rate, max_k_subarrays  # noqa: E402


def brute_k(sc, k):
    best = 0.0
    for mask in itertools.product([0, 1], repeat=len(sc)):
        nb = sum(1 for t in range(len(sc)) if mask[t] and (t == 0 or not mask[t - 1]))
        if nb <= k:
            best = max(best, float(sum(v for v, c in zip(sc, mask) if c)))
    return best


bad9 = 0
for _ in range(500):
    m_, k_ = int(rng.integers(1, 12)), int(rng.integers(1, 4))
    sc = rng.integers(-3, 4, m_).astype(float)
    bad9 += abs(max_k_subarrays(sc, k_)[1] - brute_k(sc, k_)) > 1e-9
report("check9 Proposition 12: DP for <= k blocks equals brute force", bad9 == 0, f"{bad9} mismatches in 500 cases")

# two-field cells on a 60-position track; Theorem 13 along the true order
fields2 = [[(5, 15), (35, 45)], [(10, 25)], [(20, 28), (48, 58)], [(0, 8), (30, 40), (50, 55)]]
M2 = np.zeros((60, len(fields2)), dtype=bool)
for i, bl in enumerate(fields2):
    for a, b in bl:
        M2[a:b, i] = True


def sample_track(N, eps, delta):
    x = np.sort(rng.integers(0, 60, N))
    T = M2[x]
    Bs = np.where(T, rng.random(T.shape) >= delta, rng.random(T.shape) < eps)
    on = np.array([Bs[x == p_].sum(axis=0) for p_ in range(60)])
    tot = np.bincount(x, minlength=60)[:, None] * np.ones((1, len(fields2)))
    return on, tot


for eps_, delta_, use_ll in [(0.05, 0.3, False), (0.05, 0.6, True)]:
    on, tot = sample_track(20000, eps_, delta_)
    if use_ll:
        a_, b_ = math.log((1 - delta_) / eps_), math.log(delta_ / (1 - eps_))
    else:
        a_, b_ = 1.0, -1.0
    scores = on * a_ + (tot - on) * b_
    got3 = [max_k_subarrays(scores[:, i], 3)[0] for i in range(len(fields2))]
    got1 = [max_k_subarrays(scores[:, i], 1)[0] for i in range(len(fields2))]
    report(
        f"check10 Theorem 13 ({'likelihood' if use_ll else 'fewest flips'}, eps={eps_}, delta={delta_}), k=3",
        got3 == fields2,
        f"k=3 fit equals the true fields ({[len(g) for g in got3]} components); "
        f"k=1 keeps one block per cell: {[g for g in got1]}",
    )
# fewest flips at delta = 0.6 loses them, as for Theorem 9
on, tot = sample_track(20000, 0.05, 0.6)
lost = np.array([len(max_k_subarrays(on[:, i] - (tot[:, i] - on[:, i]), 3)[0]) for i in range(len(fields2))])
report("check10b fewest flips, delta=0.6: fields lost", lost.sum() == 0, f"components found {lost.tolist()}")
# unknown rates: the alternating fit (fit_piecewise_rate) recovers the fields at delta=0.6
on, tot = sample_track(20000, 0.05, 0.6)
pr = [fit_piecewise_rate(on[:, i], tot[:, i], 3)[0] for i in range(len(fields2))]
report("check10c unknown rates, delta=0.6: alternating fit", pr == fields2, f"fitted {pr}")

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
