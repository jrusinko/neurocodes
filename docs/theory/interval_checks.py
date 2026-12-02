"""Numerical checks for docs/theory/interval-codes.md.

Run: python docs/theory/interval_checks.py   (about 20 seconds)
Each check prints PASS/FAIL with the numbers compared, and the script ends with ALL PASS.
"""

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

print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
