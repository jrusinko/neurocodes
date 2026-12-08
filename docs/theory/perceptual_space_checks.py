"""Numerical checks behind docs/theory/perceptual-space.md (workstream W10).

Each check prints PASS or FAIL, and each has a failure control: a deliberately
wrong input that the same comparison must reject. The script ends with ALL PASS
and exit code 0 only when every check passes and every control fails
(tests/test_theory_checks.py runs it in CI). Pure numpy.
"""

import sys
from itertools import combinations

import numpy as np

rng = np.random.default_rng(20261203)
results = []


def check(name, ok, detail=""):
    results.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


# ---------------------------------------------------------------------------
# S1. Any field family on m sampled points is realisable by convex sets in R^2
# when the points are in convex position: U = conv(A) (slightly thickened)
# contains no other sampled point. Exact integer arithmetic.
# ---------------------------------------------------------------------------


def orient(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def in_hull_closed(p, pts):
    """Is integer point p in the closed convex hull of integer points pts (2-D)?"""
    pts = [tuple(q) for q in pts]
    if not pts:
        return False
    if len(pts) == 1:
        return tuple(p) == pts[0]
    # p in hull iff p lies on a segment or in a triangle of hull points (Caratheodory)
    for a, b in combinations(pts, 2):
        if orient(a, b, p) == 0 and min(a[0], b[0]) <= p[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= p[1] <= max(a[1], b[1]):
            return True
    for a, b, c in combinations(pts, 3):
        o1, o2, o3 = orient(a, b, p), orient(b, c, p), orient(c, a, p)
        if (o1 >= 0 and o2 >= 0 and o3 >= 0) or (o1 <= 0 and o2 <= 0 and o3 <= 0):
            if orient(a, b, c) != 0:
                return True
    return False


def every_subset_cut_out(points):
    m = len(points)
    for k in range(1, m + 1):
        for A in combinations(range(m), k):
            hull = [points[i] for i in A]
            if any(in_hull_closed(points[j], hull) for j in range(m) if j not in A):
                return False
    return True


square = [(0, 0), (4, 0), (4, 4), (0, 4)]
pentagon = [(0, 0), (6, 0), (8, 5), (3, 9), (-2, 5)]
check("S1 every taste field on 4 (and 5) points in convex position is cut out by a convex set",
      every_subset_cut_out(square) and every_subset_cut_out(pentagon))
inner = [(0, 0), (8, 0), (0, 8), (2, 2)]  # (2,2) inside the triangle of the others
check("S1 control: a point inside the hull of the others cannot be excluded", not every_subset_cut_out(inner))

# ---------------------------------------------------------------------------
# S2. Betweenness: convex fields, mixture points on the segment [a, b].
# A field containing both endpoints contains every mixture point.
# ---------------------------------------------------------------------------


def convex_polygon(rng):
    pts = rng.normal(size=(8, 2)) * rng.uniform(0.3, 2.0) + rng.normal(size=2)
    # half-plane description of the hull via all supporting lines through point pairs
    hull = []
    for i, j in combinations(range(len(pts)), 2):
        d = pts[j] - pts[i]
        nrm = np.array([d[1], -d[0]])
        s = (pts - pts[i]) @ nrm
        if np.all(s <= 1e-12):
            hull.append((nrm, nrm @ pts[i]))
        elif np.all(s >= -1e-12):
            hull.append((-nrm, -nrm @ pts[i]))
    return lambda x: all(n @ x <= c + 1e-12 for n, c in hull)


def annulus(rng):
    c, r = rng.normal(size=2), rng.uniform(0.8, 1.5)
    return lambda x: r <= np.linalg.norm(x - c) <= 2 * r


def hole_count(field_maker, trials=400):
    a, b = np.array([-1.0, 0.0]), np.array([1.0, 0.0])
    mixes = [a + t * (b - a) for t in (0.25, 0.5, 0.75)]
    holes = 0
    for _ in range(trials):
        f = field_maker(rng)
        if f(a) and f(b) and not all(f(x) for x in mixes):
            holes += 1
    return holes


h_convex, h_annulus = hole_count(convex_polygon), hole_count(annulus)
check("S2 convex fields: no field contains both endpoints and misses a mixture", h_convex == 0, f"holes {h_convex}/400")
check("S2 control: annulus (non-convex) fields do produce holes", h_annulus > 0, f"holes {h_annulus}/400")

# ---------------------------------------------------------------------------
# S3. Jitter model. Perceived point Y = phi(s) + Z; neuron i active iff
# <n_i, Y - phi(s)> > b_i. (a) Isotropic Z, b = 0: Cov = (pi/2 - theta)/(2 pi).
# (b) Gaussian Z with any covariance and any offsets: sign Cov = sign n_i' S n_j.
# ---------------------------------------------------------------------------


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def cov_binary(Y, n1, n2, b1=0.0, b2=0.0):
    x1 = (Y @ n1 > b1).astype(float)
    x2 = (Y @ n2 > b2).astype(float)
    return np.mean(x1 * x2) - x1.mean() * x2.mean()


N = 400_000
worst = 0.0
for d in (2, 3):
    for law in ("gauss", "ball"):
        Z = rng.normal(size=(N, d))
        if law == "ball":  # uniform in the unit ball: isotropic, not Gaussian
            Z = unit(Z) * rng.random((N, 1)) ** (1 / d)
        for _ in range(6):
            n1, n2 = unit(rng.normal(size=d)), unit(rng.normal(size=d))
            theta = np.arccos(np.clip(n1 @ n2, -1, 1))
            pred = (np.pi / 2 - theta) / (2 * np.pi)
            worst = max(worst, abs(cov_binary(Z, n1, n2) - pred) / (0.25 / np.sqrt(N)))
check("S3a isotropic jitter, boundaries through the point: Cov = (pi/2 - theta)/(2 pi)", worst < 6,
      f"worst error {worst:.1f} SE")

# control: anisotropic noise breaks the formula (it is a hypothesis, not a free fact)
Z = rng.normal(size=(N, 2)) * np.array([1.0, 6.0])
n1, n2 = unit(np.array([1.0, 0.6])), unit(np.array([-1.0, 0.6]))
theta = np.arccos(n1 @ n2)
err = abs(cov_binary(Z, n1, n2) - (np.pi / 2 - theta) / (2 * np.pi)) / (0.25 / np.sqrt(N))
check("S3a control: anisotropic noise violates the isotropic formula", err > 20, f"error {err:.0f} SE")

mismatch_sigma, mismatch_euclid, used = 0, 0, 0
for _ in range(60):
    d = int(rng.integers(2, 5))
    A = rng.normal(size=(d, d))
    S = A @ A.T + 0.1 * np.eye(d)
    L = np.linalg.cholesky(S)
    Z = rng.normal(size=(N // 2, d)) @ L.T
    n1, n2 = rng.normal(size=d), rng.normal(size=d)
    sd1, sd2 = np.sqrt(n1 @ S @ n1), np.sqrt(n2 @ S @ n2)
    rho = (n1 @ S @ n2) / (sd1 * sd2)
    if abs(rho) < 0.15:  # keep cases whose sign Monte Carlo can resolve
        continue
    used += 1
    b1, b2 = rng.uniform(-1, 1) * sd1, rng.uniform(-1, 1) * sd2
    c = cov_binary(Z, n1, n2, b1, b2)
    mismatch_sigma += np.sign(c) != np.sign(rho)
    mismatch_euclid += np.sign(c) != np.sign(n1 @ n2)
check("S3b Gaussian jitter, any covariance and offsets: sign Cov = sign n1' S n2", mismatch_sigma == 0,
      f"{mismatch_sigma} mismatches in {used}")
check("S3b control: the Euclidean cosine (ignoring S) gets signs wrong", mismatch_euclid > 0,
      f"{mismatch_euclid} mismatches in {used}")

# ---------------------------------------------------------------------------
# S4. At most d+1 vectors in R^d have pairwise negative inner products (Known).
# Tight: the d+1 simplex directions. Numerical: minimising the largest inner
# product of d+2 unit vectors in R^d never goes below 0.
# ---------------------------------------------------------------------------


def simplex_dirs(d):
    E = np.eye(d + 1) - 1.0 / (d + 1)
    U, s, Vt = np.linalg.svd(E)
    V = E @ Vt[:d].T  # d+1 points in R^d
    return unit(V)


def min_max_inner(k, d, steps=3000, restarts=6):
    best = np.inf
    for _ in range(restarts):
        V = unit(rng.normal(size=(k, d)))
        for t in range(steps):
            G = V @ V.T
            np.fill_diagonal(G, -np.inf)
            # soft-max gradient step on the largest inner products
            beta = 40.0
            W = np.exp(beta * (G - G.max()))
            np.fill_diagonal(W, 0.0)
            V = unit(V - 0.05 * (W @ V) / W.sum())
        G = V @ V.T
        np.fill_diagonal(G, -np.inf)
        best = min(best, G.max())
    return best


ok_tight = all((lambda G: np.all(G[~np.eye(d + 1, dtype=bool)] < 0))(simplex_dirs(d) @ simplex_dirs(d).T) for d in (1, 2, 3, 4))
check("S4 d+1 pairwise-obtuse directions exist in R^d (d = 1..4)", ok_tight)
vals = {d: min_max_inner(d + 2, d) for d in (1, 2, 3)}
check("S4 numerical: d+2 unit vectors in R^d always have a pair with inner product >= 0",
      all(v > -1e-3 for v in vals.values()), ", ".join(f"d={d}: {v:.4f}" for d, v in vals.items()))
check("S4 control: d+1 vectors in R^d do reach a negative maximum",
      min_max_inner(3, 2) < -0.4)

# ---------------------------------------------------------------------------
# S5. A shared gain (an extra latent factor with loadings of one sign) adds
# c_i c_j >= 0 to every inner product: it can hide negative pairs, never create them.
# ---------------------------------------------------------------------------
created = 0
hidden = 0
for _ in range(2000):
    d = int(rng.integers(1, 4))
    n = rng.normal(size=(2, d))
    c = np.abs(rng.normal(size=2)) * rng.uniform(0, 2)
    base, with_gain = n[0] @ n[1], n[0] @ n[1] + c[0] * c[1]
    created += (base >= 0) and (with_gain < 0)
    hidden += (base < 0) and (with_gain >= 0)
check("S5 shared gain never turns a non-negative pair negative", created == 0, f"hidden {hidden}/2000")
c_bad = np.array([1.0, -1.0])  # control: loadings of opposite sign
n = np.array([[0.2], [0.3]])
check("S5 control: loadings of opposite sign can create a negative pair", n[0] @ n[1] + c_bad[0] * c_bad[1] < 0)

# ---------------------------------------------------------------------------
# S6. Power of the pre-specified betweenness test (W10 analysis B), simulated.
# 1-D map N=-1, S=0, C=1. Group G1: fields [-2, u1] with u1 near 0 (contain N and S,
# right edge at S); G2: fields [l2, 2] with l2 near 0 (contain S and C, left edge at S).
# Sucrose trials: Y = 0 + sigma Z + shared gain; flips eps (false positive) and
# dropout delta. Statistic: mean cross-group correlation; one-sided permutation p.
# Null model (labelled lines): no jitter, independent flips, same shared gain.
# ---------------------------------------------------------------------------


def simulate(T, g, jitter, sides=(-1, +1), sigma=0.4, eps=0.1, delta=0.3, gain_sd=0.3):
    """Sucrose trials of two groups of g neurons. side -1: field [-2, u] (edge at S, extends to N);
    side +1: field [l, 2] (edge at S, extends to C)."""
    Y = sigma * rng.normal(size=T)
    gain = gain_sd * rng.normal(size=T)  # shared excitability: widens every field
    groups = []
    for side in sides:
        edge = rng.normal(0, 0.15, size=g)
        if jitter:
            A = (side * (Y[:, None] - edge[None, :]) > -gain[:, None])
        else:  # labelled lines: each neuron fires with its own probability, shared gain only
            A = rng.random((T, g)) < np.clip(0.5 + 0.5 * gain[:, None], 0, 1)
        flip_on = rng.random(A.shape) < eps
        drop = rng.random(A.shape) < delta
        groups.append(np.where(A, ~drop, flip_on).astype(float))
    return groups


def cross_corr(X1, X2):
    Z1 = (X1 - X1.mean(0)) / (X1.std(0) + 1e-12)
    Z2 = (X2 - X2.mean(0)) / (X2.std(0) + 1e-12)
    keep1, keep2 = X1.std(0) > 0, X2.std(0) > 0
    C = Z1[:, keep1].T @ Z2[:, keep2] / len(X1)
    return C.mean() if C.size else 0.0


def perm_p(X1, X2, B=200):
    obs = cross_corr(X1, X2)
    null = np.empty(B)
    for b in range(B):
        P1 = np.column_stack([rng.permutation(col) for col in X1.T])
        P2 = np.column_stack([rng.permutation(col) for col in X2.T])
        null[b] = cross_corr(P1, P2)
    return (1 + np.sum(null <= obs)) / (B + 1)


def rejection_rate(T, g, jitter, reps=150, alpha=0.05):
    return np.mean([perm_p(*simulate(T, g, jitter)) <= alpha for _ in range(reps)])


def perm_p_pooled(sessions, B=200):
    """Pooled statistic: mean of per-session cross-group correlations; permutation within sessions."""
    obs = np.mean([cross_corr(X1, X2) for X1, X2 in sessions])
    null = np.empty(B)
    for b in range(B):
        vals = []
        for X1, X2 in sessions:
            P1 = np.column_stack([rng.permutation(col) for col in X1.T])
            P2 = np.column_stack([rng.permutation(col) for col in X2.T])
            vals.append(cross_corr(P1, P2))
        null[b] = np.mean(vals)
    return (1 + np.sum(null <= obs)) / (B + 1)


power = {(T, g): rejection_rate(T, g, True) for T in (12, 24) for g in (5, 10)}
size = rejection_rate(24, 10, False)
print("     power, one session (numerical, not a gate):", {f"T={T},g={g}": round(float(v), 2) for (T, g), v in power.items()})
check("S6 labelled-line null with shared gain: rejection rate <= alpha (+MC error)", size <= 0.05 + 0.05,
      f"rate {size:.3f}")
pooled5 = np.mean([perm_p_pooled([simulate(24, 5, True) for _ in range(5)]) <= 0.05 for _ in range(60)])
print(f"     power pooled over 5 sessions (24 trials, 5 neurons per group; numerical): {pooled5:.2f}")
pooled_power = np.mean([perm_p_pooled([simulate(24, 5, True) for _ in range(10)]) <= 0.05 for _ in range(60)])
pooled_size = np.mean([perm_p_pooled([simulate(24, 5, False) for _ in range(10)]) <= 0.05 for _ in range(60)])
check("S6 map model pooled over 10 sessions (24 trials, 5 neurons per group): power >= 0.8", pooled_power >= 0.8,
      f"power {pooled_power:.2f}")
check("S6 pooled test under the labelled-line null: rejection rate <= alpha (+MC error)", pooled_size <= 0.05 + 0.07,
      f"rate {pooled_size:.2f}")
# control: two groups on the SAME side of S (both extend toward N) must not be called negative
same_side = np.mean([perm_p(*simulate(24, 10, True, sides=(-1, -1))) <= 0.05 for _ in range(100)])
check("S6 control: same-side groups are not called negative", same_side <= 0.05 + 0.05,
      f"rate {same_side:.2f}")


# ---------------------------------------------------------------------------
# S5b. Gain correction by a reference pool of other neurons. Linear-Gaussian
# model r_i = a_i' L + e_i with latent L = (G, Z), Cov(L) = K; reference
# estimate g = b' L + e_ref with Var(e_ref) = tau. Partial covariance given g
# equals a_i' K' a_j with K' = K - K b b' K / (b' K b + tau), positive
# semidefinite (Cov(L | g)).
# ---------------------------------------------------------------------------


def kprime(K, b, tau):
    Kb = K @ b
    return K - np.outer(Kb, Kb) / (b @ Kb + tau)


worst_se, n_cases = 0.0, 0
for _ in range(20):
    d = int(rng.integers(1, 4))
    A = rng.normal(size=(d, d))
    K = np.zeros((d + 1, d + 1))
    K[0, 0] = rng.uniform(0.2, 1.0)
    K[1:, 1:] = A @ A.T + 0.1 * np.eye(d)
    ai, aj, b = rng.normal(size=d + 1), rng.normal(size=d + 1), rng.normal(size=d + 1)
    tau = rng.uniform(0.05, 1.0)
    n = 200_000
    Lat = rng.normal(size=(n, d + 1)) @ np.linalg.cholesky(K).T
    ri = Lat @ ai + rng.normal(size=n)
    rj = Lat @ aj + rng.normal(size=n)
    g = Lat @ b + np.sqrt(tau) * rng.normal(size=n)
    X = np.column_stack([ri, rj, g])
    X -= X.mean(0)
    C = X.T @ X / n
    pc = C[0, 1] - C[0, 2] * C[1, 2] / C[2, 2]
    res_i = X[:, 0] - C[0, 2] / C[2, 2] * X[:, 2]
    res_j = X[:, 1] - C[1, 2] / C[2, 2] * X[:, 2]
    se = np.std(res_i * res_j) / np.sqrt(n)
    worst_se = max(worst_se, abs(pc - ai @ kprime(K, b, tau) @ aj) / se)
    n_cases += 1
check("S5b partial covariance given the reference estimate = a_i' K' a_j", worst_se < 4.5,
      f"largest error {worst_se:.1f} MC SE in {n_cases} cases")

# Null (labelled lines): a_i = (c_i, 0), loadings c of one sign -> partial cov >= 0
neg_null = 0
for _ in range(2000):
    d = int(rng.integers(1, 4))
    K = np.diag(np.r_[rng.uniform(0.1, 2.0), rng.uniform(0.1, 2.0, size=d)])
    ci, cj = rng.uniform(0, 2, size=2)
    b = np.r_[rng.uniform(0, 2), rng.normal(size=d)]
    tau = rng.uniform(0, 1.0)
    neg_null += (np.r_[ci, np.zeros(d)] @ kprime(K, b, tau) @ np.r_[cj, np.zeros(d)]) < -1e-12
check("S5b labelled-line null: the corrected covariance is never negative", neg_null == 0,
      f"{neg_null} negatives in 2000 random cases")
# eigenvalues of K' are >= 0 (conditional covariance)
mins = []
for _ in range(500):
    d = int(rng.integers(1, 4))
    A = rng.normal(size=(d + 1, d + 1))
    K = A @ A.T
    mins.append(np.linalg.eigvalsh(kprime(K, rng.normal(size=d + 1), rng.uniform(0, 1))).min())
check("S5b K' is positive semidefinite", min(mins) > -1e-9, f"smallest eigenvalue {min(mins):.2e}")
# exact recovery: reference loads only on the gain (m = 0) and tau = 0 -> K' = K without the gain
d = 2
K = np.diag([0.7, 1.0, 0.5])
ai, aj = np.r_[0.8, 1.0, 0.2], np.r_[0.6, -1.0, 0.1]
rec = ai @ kprime(K, np.r_[1.0, 0.0, 0.0], 0.0) @ aj
check("S5b balanced reference without private noise recovers the map term n_i' S n_j exactly",
      abs(rec - ai[1:] @ K[1:, 1:] @ aj[1:]) < 1e-12, f"{rec:.6f}")
# control: subtracting a population mean that INCLUDES the two neurons creates negatives under the null
T_big, N_pool = 50_000, 6
Xn = rng.normal(size=(T_big, N_pool)) + 0.0 * rng.normal(size=(T_big, 1))
Xc = Xn - Xn.mean(1, keepdims=True)
ctrl = np.corrcoef(Xc[:, 0], Xc[:, 1])[0, 1]
check("S5b control: subtracting a mean that includes the pair makes independent neurons negative",
      ctrl < -0.1, f"corr {ctrl:.3f}, -1/(N-1) = {-1 / (N_pool - 1):.3f}")


def sim_gain_session(T, g, n_ref, mapped, gain_sd=1.0, map_sd=0.5, noise_sd=1.0):
    """Continuous responses on one taste: two camps of g neurons (normals -1, +1 on a 1-D map),
    a reference pool of n_ref neurons (random normals +-1, balanced on average), shared gain with
    positive loadings. mapped=False: labelled lines (no map term)."""
    G = gain_sd * rng.normal(size=T)
    Z = map_sd * rng.normal(size=T) if mapped else np.zeros(T)
    def block(normals):
        c = rng.uniform(0.5, 1.5, size=len(normals))
        return G[:, None] * c + Z[:, None] * normals + noise_sd * rng.normal(size=(T, len(normals)))
    X1 = block(-np.ones(g))
    X2 = block(np.ones(g))
    R = block(rng.choice([-1.0, 1.0], size=n_ref))
    return X1, X2, R


def corrected(X, ref):
    """Residuals of each column after least-squares regression on the reference mean (z-scored)."""
    Rz = (ref - ref.mean(0)) / ref.std(0)
    gh = Rz.mean(1)
    gh = gh - gh.mean()
    Xc = X - X.mean(0)
    beta = Xc.T @ gh / (gh @ gh)
    return Xc - np.outer(gh, beta)


def pooled_p(sessions, correct, B=200):
    def stat(ss):
        return np.mean([cross_corr(corrected(a, r) if correct else a, corrected(b, r) if correct else b)
                        for a, b, r in ss])
    obs = stat(sessions)
    null = np.empty(B)
    for k in range(B):
        perm = []
        for a, b, r in sessions:
            pa = np.column_stack([rng.permutation(c) for c in a.T])
            pb = np.column_stack([rng.permutation(c) for c in b.T])
            pr = np.column_stack([rng.permutation(c) for c in r.T])
            perm.append((pa, pb, pr))
        null[k] = stat(perm)
    return (1 + np.sum(null <= obs)) / (B + 1)


reps, S = 40, 10
pw_raw = np.mean([pooled_p([sim_gain_session(24, 8, 60, True) for _ in range(S)], False) <= 0.05 for _ in range(reps)])
pw_cor = np.mean([pooled_p([sim_gain_session(24, 8, 60, True) for _ in range(S)], True) <= 0.05 for _ in range(reps)])
sz_cor = np.mean([pooled_p([sim_gain_session(24, 8, 60, False) for _ in range(S)], True) <= 0.05 for _ in range(reps)])
print(f"     S5b simulation (24 trials, 8 neurons per camp, 60 reference neurons, 10 sessions; numerical):"
      f" power uncorrected {pw_raw:.2f}, corrected {pw_cor:.2f}; corrected size under labelled lines {sz_cor:.2f}")
check("S5b corrected pooled test under labelled lines with gain: rejection rate <= alpha (+MC error)",
      sz_cor <= 0.05 + 0.08, f"rate {sz_cor:.2f}")
check("S5b corrected test recovers the negative sign that the gain hides", pw_cor >= 0.8 and pw_raw <= 0.2,
      f"corrected {pw_cor:.2f}, uncorrected {pw_raw:.2f}")

print("ALL PASS" if all(results) else "SOME FAILED")
sys.exit(0 if all(results) else 1)
