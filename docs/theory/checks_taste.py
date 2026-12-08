"""Run the numerical checks behind docs/theory/taste-boolean-structure.md.

Each check prints PASS or FAIL; the script ends with ALL PASS when all pass
(tests/test_theory_checks.py runs it in CI).
"""

from itertools import combinations, permutations

import numpy as np

from neurocodes.algebra import canonical_form
from neurocodes.boolean import (
    best_factorization,
    boolean_rank,
    column_orders,
    interval_cost,
    is_interval,
    join_irreducible_count,
    noninterval_probability,
    order_score,
    random_same_sizes,
    rank_orders,
    violation_null_pvalue,
)
from neurocodes.taste import truth_code, truth_relations

rng = np.random.default_rng(2026)
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


# --- Check 1: Proposition 1, relations of the truth code read off M ---------------------
ok = True
for _ in range(60):
    n = int(rng.integers(2, 8))
    M = rng.random((n, 4)) < rng.uniform(0.2, 0.7)
    ok &= truth_relations(M) == {p for p in canonical_form(truth_code(M)) if p.degree <= 2}
check("Prop 1: degree<=2 canonical form of the taste code equals the containments/disjointness of M", ok)

# --- Check 2: Proposition 3, fixed-order flip cost = max-subarray formula ---------------
ok = True
for _ in range(2000):
    m = int(rng.integers(1, 9))
    row = rng.random(m) < 0.5
    w = rng.random(m) + 1e-3
    brute = min(
        [w[row].sum()]
        + [sum(w[t] for t in range(m) if row[t] != (a <= t < b)) for a in range(m) for b in range(a + 1, m + 1)]
    )
    ok &= abs(interval_cost(row, w)[0] - brute) < 1e-9
check("Prop 3: weighted interval cost by maximum subarray (2000 random rows, m <= 8)", ok)

# --- Check 3: Proposition 4, null probabilities and the averaging identity --------------
ok = True
for m in range(2, 7):
    perms = list(permutations(range(m)))
    for k in range(m + 1):
        row = np.zeros(m, dtype=bool)
        row[:k] = True
        frac_non = np.mean([not is_interval(row[list(p)]) for p in perms])
        ok &= abs(frac_non - noninterval_probability(k, m)) < 1e-12
check("Prop 4a: P(random k-set is not an interval) = 1 - (m-k+1)/C(m,k), m <= 6", ok)
ok = True
for _ in range(50):
    M = rng.random((int(rng.integers(1, 30)), 4)) < 0.5
    mean_over_orders = np.mean([order_score(M, o).violations for o in column_orders(4)])
    _, expected, _ = violation_null_pvalue(M, (0, 1, 2, 3))
    ok &= abs(mean_over_orders - expected) < 1e-9
check("Prop 4b: mean violations over all orders = expected violations under the same-sizes null", ok)
ok = True
M = rng.random((25, 4)) < 0.5
v, e, p = violation_null_pvalue(M, (0, 1, 2, 3))
sims = np.array([order_score(random_same_sizes(M, rng), (0, 1, 2, 3)).violations for _ in range(4000)])
ok = abs(sims.mean() - e) < 0.25 and abs((sims <= v).mean() - p) < 0.03
check("Prop 4c: exact Poisson-binomial null matches Monte Carlo", ok, f"E={e:.2f} sim={sims.mean():.2f}")

# --- Check 4: Proposition 5 and Boolean rank vs row rank, all families on 4 columns -----
subsets = list(range(1, 16))
counts = {}
smallest = None
ok5 = True
strict = 0
for fam in range(1, 1 << 15):
    rows = [s for i, s in enumerate(subsets) if (fam >> i) & 1]
    Mf = np.array([[(r >> j) & 1 for j in range(4)] for r in rows], dtype=bool)
    r, _ = boolean_rank(Mf)  # searches intersections of rows only (Prop 5)
    irr = join_irreducible_count(Mf)
    counts[r] = counts.get(r, 0) + 1
    ok5 &= r <= irr
    strict += r < irr
    if r < irr and (smallest is None or len(rows) < len(smallest)):
        smallest = rows
check(
    "Prop 5: Boolean rank <= row rank for all 32767 row families on 4 columns",
    ok5 and strict == 22118,
    f"strict in {strict}",
)


def _or_below(gens, r):
    u = 0
    for g in gens:
        if g & ~r == 0:
            u |= g
    return u


ok = True
for _ in range(300):
    Mr = rng.random((int(rng.integers(1, 7)), 4)) < 0.5
    rows = {int(sum(1 << j for j in np.flatnonzero(x))) for x in Mr} - {0}
    brute = 0
    if rows:
        for k in range(1, 5):
            if any(all(_or_below(g, r) == r for r in rows) for g in combinations(range(1, 16), k)):
                brute = k
                break
    ok &= boolean_rank(Mr)[0] == brute
check("Prop 5: restricting generators to intersections of rows loses nothing (300 random matrices)", ok)
share4 = counts.get(4, 0) / sum(counts.values())
check(
    "Remark: Boolean rank 4 is generic on 4 columns",
    share4 > 0.9 and smallest is not None and len(smallest) == 4,
    f"rank distribution {dict(sorted(counts.items()))}; smallest family with rank < row rank: "
    + str([sorted(j for j in range(4) if (s >> j) & 1) for s in smallest]),
)

# --- Check 5: Proposition 6, margin condition for recovering the order -------------------
# Planted interval matrix with order (0,1,2,3); flip F entries; the best order is unchanged
# whenever F < (least cost of any other order)/2.
order = (0, 1, 2, 3)
base = []
for a in range(4):
    for b in range(a + 1, 5):
        r = np.zeros(4, dtype=bool)
        r[a:b] = True
        base.append(r)
Mtrue = np.array(base * 6)  # 60 rows, all intervals in `order`
scores = rank_orders(Mtrue)
assert scores[0].order == order and scores[0].cost == 0
gap = min(s.cost for s in scores[1:])
ok = True
for F in range(0, int(gap // 2) + 1):
    if 2 * F >= gap:
        break
    for _ in range(200):
        Mn = Mtrue.copy()
        idx = rng.choice(Mn.size, size=F, replace=False)
        Mn.flat[idx] ^= True
        ok &= rank_orders(Mn)[0].order == order
check("Prop 6: best order recovered whenever flips < gap/2", ok, f"gap={gap:.0f}")

# --- Check 6: Proposition 7, statistical rank recovers the true rank under its margin ----
two = np.array([[1, 0, 0, 0], [0, 1, 1, 1], [1, 1, 1, 1]] * 10, dtype=bool)  # rank 2, palatable vs aversive
c1, _, _ = best_factorization(two, 1)
ok = True
for F in range(0, int((c1 - 1) // 2) + 1):
    for _ in range(8):
        Mn = two.copy()
        idx = rng.choice(Mn.size, size=F, replace=False)
        Mn.flat[idx] ^= True
        prof = [best_factorization(Mn, k)[0] for k in range(0, 4)] + [0.0]
        tau = F
        k_hat = min(k for k in range(5) if prof[k] <= tau)
        ok &= (k_hat == 2) if 2 * F < c1 else True
check("Prop 7: k_hat(tau) = true rank when flips <= tau < (distance to rank r-1) - flips", ok, f"Delta_1={c1:.0f}")
exact_ranks = []
for _ in range(50):
    Mn = two.copy()
    Mn.flat[rng.choice(Mn.size, size=3, replace=False)] ^= True
    exact_ranks.append(boolean_rank(Mn)[0])
check(
    "Remark: three random flips usually push the exact rank of a rank-2 matrix up",
    np.mean(np.array(exact_ranks) > 2) > 0.5,
    f"share with exact rank > 2: {np.mean(np.array(exact_ranks) > 2):.2f}",
)

# --- Check 7: Proposition 8, exact test + dropout-corrected ratio --------------------------
from neurocodes.taste import exact_corrected_containments  # noqa: E402

T, n = 48, 10
acc, tot = 0, 0
for _ in range(200):
    A = rng.random((T, n)) < rng.uniform(0.15, 0.6, n)
    R = rng.random((T, n)) < 0.5
    res = exact_corrected_containments(A, R, alpha=0.01, max_ratio=1.0, min_on=1, min_ref=1)
    acc += int(res.accepted.sum())
    tot += n * (n - 1)
check(
    "Prop 8a: false acceptance of independent pairs <= alpha (alpha = 0.01, max_ratio = 1)",
    acc / tot <= 0.01,
    f"rate {acc / tot:.4f}",
)
wins, plain_wins = 0, 0
for _ in range(100):
    T = 200
    field = rng.random(T) < 0.5
    A = np.column_stack([field & (rng.random(T) < 0.7), field & (rng.random(T) < 0.5)])  # delta_1 = 0.5
    res = exact_corrected_containments(A, np.column_stack([field, field]), alpha=1e-3, max_ratio=0.3)
    wins += bool(res.accepted[0, 1])
    plain_wins += bool(res.kappa_raw[0, 1] <= 0.3)
check(
    "Prop 8b: containment with dropout 0.5 > r(1 - p_j) accepted; plain ratio rejects it",
    wins >= 95 and plain_wins == 0,
    f"combined {wins}/100, plain ratio <= r in {plain_wins}/100",
)

# --- Check 8: Proposition 9, composite null kappa >= r: level at the boundary, power at containment ---
from neurocodes.taste import boundary_odds, composite_containments  # noqa: E402

rng9 = np.random.default_rng(9)


def _boundary_trials(T, pi, qj, d, kap):
    """Latent pair with latent ratio kap (= dropout-corrected ratio), j observed with dropout d."""
    a = kap * pi * (1 - qj)
    c = pi - a
    e = qj - c
    z = rng9.choice(4, size=T, p=[a, c, e, 1 - pi - e])
    Li, Lj = z <= 1, (z == 1) | (z == 2)
    A = np.column_stack([Li, Lj & (rng9.random(T) > d)])
    R = np.column_stack([np.ones(T, bool), Lj])
    return A, R


reps, alpha9 = 300, 0.05
worst = 0.0
for T, pi, qj, d in ((80, 0.2, 0.5, 0.3), (160, 0.3, 0.6, 0.5), (160, 0.15, 0.3, 0.0)):
    rej = sum(
        composite_containments(*_boundary_trials(T, pi, qj, d, 0.3), r=0.3, alpha=alpha9).accepted[0, 1]
        for _ in range(reps)
    )
    worst = max(worst, rej / reps)
check(
    "Prop 9d: plug-in composite test at the boundary kappa = r rejects at most alpha (+ 2 MC sd)",
    worst <= alpha9 + 2 * np.sqrt(alpha9 * (1 - alpha9) / reps),
    f"worst rate {worst:.3f} at alpha {alpha9}",
)
pw = np.mean(
    [
        composite_containments(*_boundary_trials(160, 0.3, 0.6, 0.0, 0.0), r=0.3, alpha=alpha9).accepted[0, 1]
        for _ in range(100)
    ]
)
w = [boundary_odds(0.3, 0.5, 0.2, r) for r in (0.2, 0.5, 0.8, 0.99)]
check(
    "Prop 9b-c: boundary odds increase with r and stay below 1 for r < 1; power at containment (T = 160)",
    all(x < y for x, y in zip(w, w[1:])) and w[-1] < 1 and pw >= 0.9,
    f"omega_r {np.round(w, 3).tolist()}, power {pw:.2f}",
)

# --- Check 9: P4d, column-permutation test is exact under relabelling and keeps dependent rows ----
from neurocodes.boolean import order_permutation_null  # noqa: E402

hits, sims = 0, 400
base = [rng9.random((12, 4)) < 0.5 for _ in range(4)]
base = [np.vstack([M, M[:4]]) for M in base]  # duplicated rows: strongly dependent neurons
for _ in range(sims):
    Ms = [M[:, rng9.permutation(4)] for M in base]
    hits += order_permutation_null(Ms, [[0, 1, 2, 3]] * 4)["p_value"] <= 0.1
check(
    "P4d: under random column relabelling P(p <= 0.1) <= 0.1 (+ 2 MC sd), dependent rows",
    hits / sims <= 0.1 + 2 * np.sqrt(0.09 / sims),
    f"rate {hits / sims:.3f}",
)

print("ALL PASS" if all(results) else "SOME FAILED")
