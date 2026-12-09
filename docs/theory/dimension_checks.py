"""Numerical checks for docs/theory/embedding-dimension.md.

Run: python docs/theory/dimension_checks.py   (about a minute and a half)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS.
"""

import random
from itertools import combinations

import numpy as np

from neurocodes import NeuralCode
from neurocodes.dimension import (
    _face_e_value,
    _face_p,
    closure,
    dimension_lower_bound,
    estimate_complex,
    leray_number,
    leray_number_bruteforce,
    multi_field_cells,
)
from neurocodes.pipeline import spike_code
from neurocodes.simulate import simulate_linear_track, simulate_open_field

F = frozenset
ok = True


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}")


def nu(q, p, s):
    """Population ratio ν_σ = q_σ / mean_i p_i q_{σ-i}."""
    return q[s] / (sum(p[i] * q[s - {i}] for i in s) / len(s))


def population_complex(q, p, verts, r, max_size):
    """Δ_r: sets all of whose subsets of size >= 2 have ν > r (q given for every set needed)."""
    out = {F()} | {F([i]) for i in verts}
    for k in range(2, max_size + 1):
        for s in combinations(verts, k):
            s = F(s)
            if all(s - {i} in out for i in s) and nu(q, p, s) > r:
                out.add(s)
    return out


# --- Check 1: Leray number from links (Kalai–Meshulam criterion) equals the definition ---------------
rnd = random.Random(1)
bad = 0
for _ in range(400):
    n = rnd.randint(3, 7)
    cx = closure([set(rnd.sample(range(n), rnd.randint(1, min(n, 5)))) for _ in range(rnd.randint(1, 8))])
    bad += leray_number(cx).leray != leray_number_bruteforce(cx)
report("C1 Leray via links = brute force", bad == 0, f"{bad} mismatches in 400 random complexes")

# --- Check 2: Theorem E2(a), q_σ <= Σ ε_i q_{σ-i} for non-faces, under bit-flip noise ------------------
rng = np.random.default_rng(0)
xs = (np.arange(120) + 0.5) / 120
P = np.stack(np.meshgrid(xs, xs), -1).reshape(-1, 2)
worst = 0.0
n_nonfaces = 0
for _ in range(60):
    n = 5
    c = rng.uniform(0, 1, (n, 2))
    rad = rng.uniform(0.15, 0.45, n)
    ind = (((P[:, None, :] - c[None]) ** 2).sum(-1) < rad**2).astype(float)  # grid x n
    eps = rng.uniform(0, 0.1, n)
    dlt = rng.uniform(0, 0.5, n)
    s = ind * (1 - dlt) + (1 - ind) * eps
    for k in (2, 3, 4):
        for sg in combinations(range(n), k):
            if ind[:, list(sg)].all(axis=1).any():
                continue  # a face
            n_nonfaces += 1
            q = s[:, list(sg)].prod(1).mean()
            bound = sum(eps[i] * s[:, [j for j in sg if j != i]].prod(1).mean() for i in sg)
            worst = max(worst, q / bound)
report("C2 Theorem E2(a) bound", worst <= 1 + 1e-12, f"max q/bound = {worst:.3f} over {n_nonfaces} non-faces")

# --- Check 3: Theorem E1, consistency of the estimated complex and of the witness bound --------------
# Five disks around a hole (an annulus of fields): Δ has a chordless 5-cycle, so the bound is 2.
ang = 2 * np.pi * np.arange(5) / 5
cent = 0.5 + 0.3 * np.stack([np.cos(ang), np.sin(ang)], 1)
ind = ((((P[:, None, :] - cent[None]) ** 2).sum(-1)) < 0.2**2).astype(float)
eps, dlt = 0.01, 0.2
s = ind * (1 - dlt) + (1 - ind) * eps
p = s.mean(0)
q = {F(sg): s[:, list(sg)].prod(1).mean() for k in range(1, 5) for sg in combinations(range(5), k)}
q[F()] = 1.0
r = 0.3
pop = population_complex(q, p, range(5), r, 4)
truth = {F(sg) for sg in q if sg and ind[:, list(sg)].all(axis=1).any()} | {F()}
frac = []
for T in (300, 3000, 30000):
    hits = 0
    for rep in range(20):
        g = np.random.default_rng(100 * T + rep)
        x = g.integers(0, len(P), T)
        W = g.random((T, 5)) < s[x]
        code = NeuralCode.from_binary_matrix(W)
        est = estimate_complex(code, r, max_size=4)
        b = dimension_lower_bound(code, (r,))[0].bound
        hits += (est.faces == pop) and b == 2
    frac.append(hits / 20)
report(
    "C3 Theorem E1 consistency",
    pop == truth and frac[-1] == 1.0 and frac[0] <= frac[-1],
    f"Δ_r = Δ: {pop == truth}; P(estimate = Δ_r and bound = 2) at T = 300, 3000, 30000: {frac}",
)

# --- Check 4: Proposition E4, thresholding can create a chordless cycle from intervals -----------------
iv = {0: (0.582, 0.608), 1: (0.022, 0.654), 2: (0.614, 0.673), 3: (0.555, 0.882)}  # on X = [0, 1], μ uniform


def overlap(*ids):
    lo = max(iv[i][0] for i in ids)
    hi = min(iv[i][1] for i in ids)
    return max(0.0, hi - lo)


pp = {i: iv[i][1] - iv[i][0] for i in iv}
qq = {F(sg): overlap(*sg) for k in range(1, 5) for sg in combinations(iv, k)}
qq[F()] = 1.0
d5 = population_complex(qq, pp, range(4), 0.5, 4)
d4 = population_complex(qq, pp, range(4), 0.4, 4)
edges5 = sorted(tuple(sorted(f)) for f in d5 if len(f) == 2)
cycle = edges5 == [(0, 1), (0, 3), (1, 2), (2, 3)] and leray_number(d5).leray == 2
report(
    "C4 Proposition E4 (intervals, r = 0.5)",
    cycle and leray_number(d4).leray == 1,
    f"ν(1,3) = {nu(qq, pp, F((1, 3))):.3f}; edges at r = 0.5: {edges5}; L(Δ_0.5) = {leray_number(d5).leray}, "
    f"L(Δ_0.4) = {leray_number(d4).leray}",
)

# --- Check 5: Remark E3, the independence baseline κ misses higher-order non-faces ------------------
# Three nearly coincident disks (a face ρ) and a distant fourth disk j; false positives ε = 0.003.
# σ = ρ ∪ {j} is a minimal non-face.  κ_σ = q_σ/∏p is far above any usual r, ν_σ is below r.
cent = np.array([[0.30, 0.30], [0.32, 0.30], [0.30, 0.32], [0.75, 0.75]])
ind = ((((P[:, None, :] - cent[None]) ** 2).sum(-1)) < 0.15**2).astype(float)
eps, dlt, r = 0.003, 0.2, 0.3
s = ind * (1 - dlt) + (1 - ind) * eps
p = s.mean(0)
sg = F(range(4))
q4 = s.prod(1).mean()
kap = q4 / np.prod(p)
nu4 = q4 / (sum(p[i] * s[:, list(sg - {i})].prod(1).mean() for i in sg) / 4)
report(
    "C5 Remark E3 (κ vs ν)",
    kap > 1 and nu4 < r and nu4 <= 4 * eps / p.min(),
    f"p ≈ {p.mean():.3f}; κ_σ = {kap:.2f}, ν_σ = {nu4:.3f} (r = {r}); "
    f"Theorem E2(a) bound 4ε/min p = {4 * eps / p.min():.3f}",
)

# --- Check 6: simulations, linear track -> 1, open field -> 2 ----------------------------------------
res = {}
for name, sim in (
    ("track", simulate_linear_track(n_cells=30, seed=0)),
    ("open", simulate_open_field(n_cells=30, duration=1800, width=0.1, seed=0, speed_scale=2)),
):
    _, _, act = spike_code(sim.spike_times, sim.laps, 0.05, 0.2, 0.3)
    rep = dimension_lower_bound(NeuralCode.from_binary_matrix(act), (0.2, 0.3, 0.5))
    res[name] = [x.bound for x in rep]
report("C6 simulated track 1, open field 2", res["track"] == [1, 1, 1] and res["open"] == [2, 2, 2], str(res))

# --- Check 7: Proposition E6, the betting e-value face test -------------------------------------------
# Two cells driven by i.i.d. latent "starts"; a cell is active for w bins after a start, so the bins are
# (w-1)-dependent.  Null: cell 1's starts are suppressed near cell 0's starts (exclusion window 2w-2)
# except with probability theta; that pushes nu below r and makes the process (5w-5)-dependent.


def _win_or(x, w):
    c = np.concatenate([[0], np.cumsum(x)])
    return c[w:] - c[:-w] > 0  # out[t] = any(x[t : t + w])


def _excl_null(T, w, pa, pb, theta, rng):
    L = T + 4 * w
    al, be, ign = rng.random(L) < pa, rng.random(L) < pb, rng.random(L) < theta
    pad = np.zeros(2 * w - 2, bool)
    near = _win_or(np.concatenate([pad, al, pad]), 4 * w - 3)[:L]
    bs = be & (ign | ~near)
    return np.stack([_win_or(al, w)[: T + 2 * w], _win_or(bs, w)[: T + 2 * w]], 1)[2 * w : 2 * w + T]


def _overlap_alt(T, w, pa, pb, p11, rng):
    u, v = rng.random(T + w), rng.random(T + w)
    a = (u < p11) | ((v >= p11) & (v < pa))
    b = (u < p11) | ((v >= pa) & (v < pa + pb - p11))
    return np.stack([_win_or(a, w)[:T], _win_or(b, w)[:T]], 1)


def _nu2(M):
    return (M[:, 0] & M[:, 1]).mean() / (M[:, 0].mean() * M[:, 1].mean())


rng7 = np.random.default_rng(7)
r7, pair = 0.3, F((0, 1))
w7, th7 = 4, 0.2
nu_null = _nu2(_excl_null(2_000_000, w7, 0.02, 0.02, th7, rng7))
m7 = 5 * w7 - 5  # dependence range of the null process
rej_ok = np.mean(
    [_face_e_value(_excl_null(20000, w7, 0.02, 0.02, th7, rng7), pair, r7, m7 + 1) <= 0.05 for _ in range(400)]
)
rej_bad = np.mean(
    [_face_e_value(_excl_null(20000, w7, 0.02, 0.02, th7, rng7), pair, r7, 1) <= 0.05 for _ in range(400)]
)
alt = [_overlap_alt(10000, 20, 0.004, 0.004, 0.0005, rng7) for _ in range(100)]
nu_alt = _nu2(_overlap_alt(2_000_000, 20, 0.004, 0.004, 0.0005, rng7))
pe = np.median([_face_e_value(M, pair, r7, 20) for M in alt])
pk = np.median(
    [
        _face_p(
            int((M[:, 0] & M[:, 1]).sum()),
            len(M),
            [(int(M[:, 0].sum()), int(M[:, 1].sum())), (int(M[:, 1].sum()), int(M[:, 0].sum()))],
            r7,
            20,
        )
        for M in alt
    ]
)
report(
    "C7 Proposition E6 (e-value face test)",
    nu_null <= r7 and rej_ok <= 0.05 + 3 * (0.05 * 0.95 / 400) ** 0.5 and rej_bad > 0.05 and pe < 0.05 and pe < pk,
    f"null ν = {nu_null:.3f} ≤ r = {r7}: rejection at 5% with spacing = m+1 = {m7 + 1}: {rej_ok:.3f}; "
    f"with spacing 1 (assumption broken): {rej_bad:.3f}; alternative ν = {nu_alt:.2f}, T = 10000, spacing 20: "
    f"median p e-value {pe:.3g} vs KL bounds {pk:.3g}",
)

# --- Check 8: Lemma E7, the link test for cells with two fields ------------------------------------------
# Simulated tracks (30 cells, 40 laps).  Single-field cells only: no cell may be flagged.  Then the spike
# trains of two cells with far-apart fields are merged into one unit (a cell with two fields): that unit,
# and no other cell, should be flagged.
flags_single, flags_merged = [], []
for seed in range(5):
    sim8 = simulate_linear_track(n_cells=30, n_laps=40, seed=seed)
    o8 = np.argsort(sim8.centers)
    a8, b8 = o8[3], o8[25]
    trains8 = [np.sort(np.concatenate([sim8.spike_times[a8], sim8.spike_times[b8]]))]
    trains8 += [sim8.spike_times[c] for c in range(30) if c not in (a8, b8)]
    _, _, act0 = spike_code(sim8.spike_times, sim8.laps, 0.05, 0.2, 0.3)
    _, _, act1 = spike_code(trains8, sim8.laps, 0.05, 0.2, 0.3)
    flags_single.append(sorted(multi_field_cells(NeuralCode.from_binary_matrix(act0))))
    flags_merged.append(sorted(multi_field_cells(NeuralCode.from_binary_matrix(act1))))
report(
    "C8 Lemma E7 (link test for two-field cells)",
    all(f == [] for f in flags_single) and all(f == [0] for f in flags_merged),
    f"flags with single-field cells only: {flags_single}; with one merged two-field unit (column 0): {flags_merged}",
)

print("ALL PASS" if ok else "SOME CHECKS FAILED")
