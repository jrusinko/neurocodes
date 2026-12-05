"""Numerical checks for docs/theory/loop-recovery.md (Math track: T1 loop recovery, P3 dropout invariance).

Run: python docs/theory/loop_recovery_checks.py   (about 40 seconds)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS (or SOME FAILED, exit code 1).

Every check compares a prediction of the note with an independent computation, and the
negative controls (marked "control") check that the comparison does fail when a hypothesis
of the note is removed, so that a pass is informative.

K1  good-cover lemmas (arcs, torus discs, sphere caps), with controls where the hypothesis fails
K2  exact nerves and Betti numbers: ring, 9-disc torus (Section 6 of the framing note), 4x4 torus, octahedral sphere
K3  P3: nu and the pairwise lift are unchanged by independent dropout (exact, random joint laws); controls
K4  P3': bit-flip noise (eps, delta) has the same ratios as (eps/(1-delta), 0)
K5  T1 at the population level: conditions (i)-(ii) hold and Delta_r = nerve (ring, torus, sphere);
    9-disc torus: (ii) fails and Delta_r has Betti (1, 10, 0) for every dropout level
K6  T1 with data: estimate_complex on simulated M1 codes recovers the Betti numbers; controls
"""

import sys
from itertools import combinations

import numpy as np

from neurocodes import NeuralCode
from neurocodes.dimension import closure, estimate_complex, reduced_betti

F = frozenset
ok = True


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}", flush=True)


def betti(faces, top):
    """Unreduced GF(2) Betti numbers (b_0, ..., b_top) of a nonempty complex."""
    rb = reduced_betti(faces, max_degree=top)
    b = [rb.get(k, 0) for k in range(top + 1)]
    b[0] += 1
    return tuple(b)


def skeleton(faces, m):
    return {f for f in faces if len(f) <= m}


# ------------------------------------------------------------------ geometry
def arc_member(x, centres, length):
    """x: (K,) points of the circle R/Z; arcs (c - L/2, c + L/2). Returns K x n 0/1."""
    d = x[:, None] - np.asarray(centres)[None]
    d -= np.round(d)
    return (np.abs(d) < np.asarray(length)[None] / 2).astype(float)


def torus_member(P, centres, rad):
    """P: (K, 2) points of R^2/Z^2; open discs of radius rad (< 1/2)."""
    d = P[:, None, :] - np.asarray(centres)[None]
    d -= np.round(d)
    return ((d**2).sum(-1) < np.asarray(rad)[None] ** 2).astype(float)


def cap_member(P, centres, theta):
    """P: (K, 3) unit vectors; open caps {x : <x, c> > cos theta}."""
    return (P @ np.asarray(centres).T > np.cos(np.asarray(theta))[None]).astype(float)


def torus_grid(K):
    xs = (np.arange(K) + 0.5) / K
    return np.stack(np.meshgrid(xs, xs, indexing="ij"), -1).reshape(-1, 2)


def sphere_points(N):
    """Fibonacci lattice: nearly uniform points on S^2 (equal-area cells)."""
    k = np.arange(N) + 0.5
    z = 1 - 2 * k / N
    phi = np.pi * (1 + 5**0.5) * k
    rr = np.sqrt(1 - z**2)
    return np.stack([rr * np.cos(phi), rr * np.sin(phi), z], -1)


def lattice(nside):
    return np.array([(i / nside, j / nside) for i in range(nside) for j in range(nside)])


OCTA = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)


def circle_components(mask):
    """Number of connected runs of True on a cyclic 1-D grid."""
    if mask.all():
        return 1
    return int((mask & ~np.roll(mask, 1)).sum())


def torus_components(mask):
    """Connected components (8-neighbour, wrapping) of a boolean K x K grid, by min-label propagation."""
    lab = np.where(mask, np.arange(mask.size).reshape(mask.shape), mask.size)
    while True:
        new = lab.copy()
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                if a or b:
                    new = np.minimum(new, np.where(mask, np.roll(lab, (a, b), (0, 1)), mask.size))
        new = np.where(mask, new, mask.size)
        if (new == lab).all():
            break
        lab = new
    return len(np.unique(lab[mask]))


def torus_nerve_exact(centres, rad, m):
    """Nerve of equal open discs of radius rad < 1/4 on R^2/Z^2, faces of size <= m.

    A set meets iff, with every centre lifted to the copy nearest the first one, the
    smallest circle enclosing the lifted centres has radius < rad (note, Lemma 2)."""
    c = np.asarray(centres)
    n = len(c)

    def mec(pts):
        best = np.inf
        cands = []
        for a, b in combinations(range(len(pts)), 2):
            cands.append(((pts[a] + pts[b]) / 2, np.linalg.norm(pts[a] - pts[b]) / 2))
        for a, b, d in combinations(range(len(pts)), 3):
            A, B, C = pts[a], pts[b], pts[d]
            D = 2 * (A[0] * (B[1] - C[1]) + B[0] * (C[1] - A[1]) + C[0] * (A[1] - B[1]))
            if abs(D) < 1e-15:
                continue
            ux = ((A @ A) * (B[1] - C[1]) + (B @ B) * (C[1] - A[1]) + (C @ C) * (A[1] - B[1])) / D
            uy = ((A @ A) * (C[0] - B[0]) + (B @ B) * (A[0] - C[0]) + (C @ C) * (B[0] - A[0])) / D
            u = np.array([ux, uy])
            cands.append((u, np.linalg.norm(A - u)))
        for u, rr in cands:
            if np.all(np.linalg.norm(pts - u, axis=1) <= rr + 1e-12):
                best = min(best, rr)
        return best

    faces = {F()} | {F([i]) for i in range(n)}
    for k in range(2, m + 1):
        for s in combinations(range(n), k):
            if not all(F(s) - {i} in faces for i in s):
                continue
            base = c[s[0]]
            pts = []
            for i in s:
                d = c[i] - base
                d -= np.round(d)
                pts.append(base + d)
            if mec(np.array(pts)) < rad:
                faces.add(F(s))
    return faces


# ------------------------------------------------------------- population side
class Population:
    """Population quantities of M1 on a grid of stimulus points (uniform weights)."""

    def __init__(self, S):
        self.S = np.asarray(S, float)  # K x n firing probabilities s_i(x_k)
        self.n = self.S.shape[1]
        self._q = {F(): 1.0}

    def q(self, s):
        s = F(s)
        if s not in self._q:
            self._q[s] = float(self.S[:, sorted(s)].prod(1).mean())
        return self._q[s]

    def p(self, i):
        return self.q([i])

    def nu(self, s):
        s = F(s)
        e = sum(self.p(i) * self.q(s - {i}) for i in s) / len(s)
        return self.q(s) / e

    def lift(self, i, j):
        return self.q([i, j]) / (self.p(i) * self.p(j))

    def delta_r(self, r, m):
        """Delta_r^{<=m} (all p_i > 0 here) and the smallest |nu - r| over its faces and minimal non-faces."""
        faces = {F()} | {F([i]) for i in range(self.n) if self.p(i) > 0}
        margin = np.inf
        for k in range(2, m + 1):
            for s in combinations(range(self.n), k):
                s = F(s)
                if not all(s - {i} in faces for i in s):
                    continue
                v = self.nu(s)
                margin = min(margin, abs(v - r))
                if v > r:
                    faces.add(s)
        return faces, margin


def window(pop, nerve, m):
    """(largest nu over minimal non-faces, smallest nu over faces) of the nerve, sizes 2..m.

    Lemma W of the note: Delta_r^{<=m} = nerve^{<=m} iff upper <= r < lower (strict on both sides for E1)."""
    lo, hi = 0.0, np.inf
    for k in range(2, m + 1):
        for s in combinations(range(pop.n), k):
            s = F(s)
            if s in nerve:
                hi = min(hi, pop.nu(s))
            elif all(s - {i} in nerve for i in s):
                lo = max(lo, pop.nu(s))
    return lo, hi


def nerve_from_membership(ind, m):
    """{sigma : the grid has a point in every U_i, i in sigma}, faces of size <= m (from codewords)."""
    words = {F(np.flatnonzero(row).tolist()) for row in ind.astype(bool)}
    return skeleton(closure(words), m)


def conditions(ind, eps, dlt, r, m):
    """Check E2's conditions (i) and (ii) for fields `ind` (K x n 0/1) under bit-flip noise.

    Returns (holds_i, holds_ii, worst_i, worst_ii, failing faces of (ii)) where worst_* is
    the largest left/right ratio (must be < 1)."""
    eps = np.broadcast_to(np.asarray(eps, float), (ind.shape[1],))
    dlt = np.broadcast_to(np.asarray(dlt, float), (ind.shape[1],))
    S = ind * (1 - dlt) + (1 - ind) * eps
    pop = Population(S)
    zero = Population(ind)  # mu(U_sigma) = q of the noise-free indicators
    nerve = nerve_from_membership(ind, m)
    n = ind.shape[1]
    worst_i, worst_ii, failing = 0.0, 0.0, []
    for k in range(2, m + 1):
        for s in combinations(range(n), k):
            s = F(s)
            if s in nerve:
                rhs = r * max(pop.p(i) * pop.q(s - {i}) for i in s)
                lhs = zero.q(s) * float(np.prod(1 - dlt[sorted(s)]))
                worst_ii = max(worst_ii, rhs / lhs)
                if rhs >= lhs:
                    failing.append(tuple(sorted(s)))
            elif all(s - {i} in nerve for i in s):  # minimal non-face of the nerve
                worst_i = max(worst_i, len(s) * max(eps[i] / pop.p(i) for i in s) / r)
    return worst_i < 1, worst_ii < 1, worst_i, worst_ii, failing


rng = np.random.default_rng(20261204)

# ============================================================ K1: good-cover lemmas
# Lemma 1 (arcs of length <= 1/2 on R/Z): every nonempty intersection is one arc.
K = 4000
x = (np.arange(K) + 0.5) / K
bad = 0
n_int = 0
for _ in range(400):
    n = 5
    cen = rng.uniform(0, 1, n)
    L = rng.uniform(0.05, 0.5, n)
    ind = arc_member(x, cen, L).astype(bool)
    for k in (2, 3, 4):
        for s in combinations(range(n), k):
            m_ = ind[:, list(s)].all(1)
            if m_.any():
                n_int += 1
                bad += circle_components(m_) != 1
report("K1a arcs <= 1/2: intersections connected", bad == 0, f"{bad} disconnected of {n_int} nonempty intersections")
# control: two arcs of length 0.7 with opposite centres meet in two pieces; nerve (an edge) has b_1 = 0, the circle 1
ind = arc_member(x, [0.0, 0.5], [0.7, 0.7]).astype(bool)
two = circle_components(ind.all(1))
cover = ind.any(1).all()
b_n = betti(closure([{0, 1}]), 1)
report(
    "K1a control: arcs of length 0.7",
    two == 2 and cover and b_n == (1, 0),
    f"intersection has {two} pieces, arcs cover the circle (b_1 = 1) but the nerve has Betti {b_n}",
)

# Lemma 2 (discs of radius < 1/4 on the flat torus R^2/Z^2): every nonempty intersection is connected.
Kt = 300
P = torus_grid(Kt)
# A thin lens can fall apart on a grid although it is connected in the plane, so only intersections
# covering at least 50 grid points are tested (thinner ones are a discretisation artefact).
bad = 0
n_int = 0
for _ in range(60):
    n = 4
    cen = rng.uniform(0, 1, (n, 2))
    rad = rng.uniform(0.1, 0.249, n)
    ind = torus_member(P, cen, rad).astype(bool)
    for k in (2, 3, 4):
        for s in combinations(range(n), k):
            m_ = ind[:, list(s)].all(1)
            if m_.sum() >= 50:
                n_int += 1
                bad += torus_components(m_.reshape(Kt, Kt)) != 1
report("K1b torus discs r < 1/4: intersections connected", bad == 0, f"{bad} disconnected of {n_int} intersections")
ind = torus_member(P, [[0.0, 0.0], [0.5, 0.0]], [0.3, 0.3]).astype(bool)
pieces = torus_components(ind.all(1).reshape(Kt, Kt))
report("K1b control: torus discs of radius 0.3 half a turn apart", pieces == 2, f"intersection has {pieces} pieces")

# Lemma 3 (caps of angular radius < pi/2): C_sigma is convex in the gnomonic chart of any of its caps.
Ps = sphere_points(60000)


def gnomonic_convex(ind_s, centres_s, theta_s, P, trials=400):
    """Sample pairs in the intersection, map by x -> x/<x,c_0>, test the chart midpoint (pulled back)."""
    pts = P[ind_s]
    if len(pts) < 2:
        return True
    c0 = centres_s[0]
    a = pts[rng.integers(0, len(pts), trials)]
    b = pts[rng.integers(0, len(pts), trials)]
    ga = a / (a @ c0)[:, None]
    gb = b / (b @ c0)[:, None]
    mid = (ga + gb) / 2
    mid /= np.linalg.norm(mid, axis=1)[:, None]
    return bool(np.all(mid @ centres_s.T > np.cos(theta_s)[None] - 1e-12))


bad = 0
n_int = 0
for _ in range(150):
    n = 3
    cen = rng.normal(size=(n, 3))
    cen /= np.linalg.norm(cen, axis=1)[:, None]
    th = rng.uniform(0.3, np.pi / 2 - 0.01, n)
    ind = cap_member(Ps, cen, th).astype(bool)
    for k in (1, 2, 3):
        for s in combinations(range(n), k):
            m_ = ind[:, list(s)].all(1)
            if m_.sum() >= 2:
                n_int += 1
                bad += not gnomonic_convex(m_, cen[list(s)], th[list(s)], Ps)
report("K1c caps < 90 deg: intersections convex in a gnomonic chart", bad == 0, f"{bad} non-convex of {n_int}")
# control: two caps of 120 deg at the poles meet in the band |z| < 1/2, an annulus (not contractible);
# its part in the upper hemisphere is not convex in the chart at the north pole
cc = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]])
th2 = np.full(2, 2 * np.pi / 3)
band = cap_member(Ps, cc, th2).astype(bool).all(1) & (Ps[:, 2] > 0.05)
conv = gnomonic_convex(band, cc, th2, Ps)
report("K1c control: two 120-deg caps meet in a band", not conv, "midpoint test fails, as it must for an annulus")

# ============================================================ K2: exact nerves
ring_c = np.arange(8) / 8
ring_L = np.full(8, 0.3)
xr = (np.arange(8000) + 0.5) / 8000
ring_ind = arc_member(xr, ring_c, ring_L)
ring_nerve = nerve_from_membership(ring_ind, 3)
b = betti(ring_nerve, 1)
report("K2a ring, 8 arcs of length 0.3", b == (1, 1), f"Betti {b} (circle: (1, 1))")

t9 = lattice(3)
nerve9 = torus_nerve_exact(t9, 0.24, 5)
sizes = [sum(len(f) == k for f in nerve9) for k in range(1, 6)]
b = betti(nerve9, 2)
report(
    "K2b 9 discs r = 0.24 on the 3x3 torus lattice (exact)",
    b == (1, 2, 1) and sizes == [9, 36, 36, 9, 0],
    f"faces by size {sizes}, Betti {b} (torus: (1, 2, 1))",
)
nerve9s = torus_nerve_exact(t9, 0.20, 5)
b = betti(nerve9s, 2)
report("K2b r = 0.20 leaves gaps: false loops", b == (1, 10, 0), f"Betti {b}")
ind200 = torus_member(torus_grid(200), t9, np.full(9, 0.24))
g = nerve_from_membership(ind200, 5)
gb = betti(g, 2)
gsizes = [sum(len(f) == k for f in g) for k in range(1, 6)]
report(
    "K2b same from codewords of a 200x200 grid (framing note, Sec. 6)",
    gb == (1, 2, 1) and g == skeleton(nerve9, 5),
    f"faces by size {gsizes}, Betti {gb}, equals exact nerve: {g == skeleton(nerve9, 5)}",
)

t16 = lattice(4)
nerve16 = torus_nerve_exact(t16, 0.22, 5)
b = betti(nerve16, 2)
report("K2c 16 discs r = 0.22 on the 4x4 lattice", b == (1, 2, 1), f"Betti {b}, max face size {max(map(len, nerve16))}")

sph_theta = np.full(6, np.deg2rad(70))
sph_ind = cap_member(Ps, OCTA, sph_theta)
sph_nerve = nerve_from_membership(sph_ind, 4)
b = betti(sph_nerve, 2)
report("K2d 6 caps of 70 deg at +-e_k (octahedral sphere)", b == (1, 0, 1), f"Betti {b} (sphere: (1, 0, 1))")

# ============================================================ K3: P3 exact
worst = 0.0
for _ in range(300):
    n = 4
    probs = rng.dirichlet(np.full(2**n, 0.3))  # an arbitrary (dependent) law for Y on {0,1}^4
    Y = np.array([[(w >> i) & 1 for i in range(n)] for w in range(2**n)], float)
    dl = rng.uniform(0, 0.9, n)
    keep = 1 - dl
    # law of X = Y * Z: P(X_sigma = 1) = sum_y P(y) prod_{i in sigma} y_i keep_i, computed by enumerating Z
    Zs = np.array([[(z >> i) & 1 for i in range(n)] for z in range(2**n)], float)
    pz = np.prod(np.where(Zs == 1, keep, 1 - keep), axis=1)
    Xw = (Y[:, None, :] * Zs[None, :, :]).reshape(-1, n)
    wx = (probs[:, None] * pz[None, :]).reshape(-1)
    qY = {F(s): float(probs @ Y[:, list(s)].prod(1)) for k in range(0, n + 1) for s in combinations(range(n), k)}
    qX = {F(s): float(wx @ Xw[:, list(s)].prod(1)) for k in range(0, n + 1) for s in combinations(range(n), k)}

    def nu_(q, s):
        return q[s] / (sum(q[F([i])] * q[s - {i}] for i in s) / len(s))

    for k in (2, 3, 4):
        for s in combinations(range(n), k):
            s = F(s)
            if qY[s] > 1e-12:
                worst = max(worst, abs(nu_(qX, s) / nu_(qY, s) - 1))
    for i, j in combinations(range(n), 2):
        lY = qY[F([i, j])] / (qY[F([i])] * qY[F([j])])
        lX = qX[F([i, j])] / (qX[F([i])] * qX[F([j])])
        worst = max(worst, abs(lX / lY - 1))
report(
    "K3 P3 exact: nu and lift unchanged by independent dropout",
    worst < 1e-10,
    f"max relative change {worst:.1e} over 300 random laws",
)

# controls on the ring population (Y = noise-free arcs)
popY = Population(ring_ind)
s2, s3 = F([0, 2]), F([0, 1, 2])
base = (popY.nu(s2), popY.nu(s3), popY.lift(0, 2))
# (a) shared dropout: one keep variable Z for all cells (a silent lap), P(Z = 1) = 0.5.  Then
#     P(X_sigma = 1) = 0.5 q_sigma for every nonempty sigma, computed here from the joint law directly.
Zs = np.array([0.0, 1.0])
shared = Population(np.concatenate([ring_ind * 0.0, ring_ind]))  # half the bins silent: same as Z ~ Bernoulli(0.5)
c_shared = (shared.nu(s2), shared.nu(s3), shared.lift(0, 2))
# (b) stimulus-dependent dropout: cell 0 drops 90% of spikes in the overlap with cell 2 only
ovl = ring_ind[:, 0] * ring_ind[:, 2]
S_b = ring_ind.copy()
S_b[:, 0] = ring_ind[:, 0] * np.where(ovl > 0, 0.1, 1.0)
c_stim = (Population(S_b).nu(s2), Population(S_b).nu(s3), Population(S_b).lift(0, 2))
# (c) false positives eps = 0.05 (no dropout)
c_fp = (
    Population(ring_ind + (1 - ring_ind) * 0.05).nu(s2),
    None,
    Population(ring_ind + (1 - ring_ind) * 0.05).lift(0, 2),
)
moved = [abs(c_shared[0] / base[0] - 1), abs(c_stim[0] / base[0] - 1), abs(c_fp[0] / base[0] - 1)]
report(
    "K3 controls: shared / stimulus-dependent dropout and false positives do move nu",
    min(moved) > 0.05,
    f"nu_02 = {base[0]:.3f}; shared {c_shared[0]:.3f}, stimulus-dependent {c_stim[0]:.3f}, eps=0.05 {c_fp[0]:.3f}",
)

# ============================================================ K4: P3' reduction
Pt = torus_grid(120)
ind16 = torus_member(Pt, t16, np.full(16, 0.22))
eps16 = rng.uniform(0.001, 0.01, 16)
dl16 = rng.uniform(0.0, 0.7, 16)
A = Population(ind16 * (1 - dl16) + (1 - ind16) * eps16)
B = Population(ind16 + (1 - ind16) * eps16 / (1 - dl16))
worst = 0.0
for k in (2, 3, 4):
    for s in combinations(range(16), k):
        if k == 4 and rng.random() > 0.2:
            continue
        worst = max(worst, abs(A.nu(s) / B.nu(s) - 1))
report(
    "K4 P3': (eps, delta) and (eps/(1-delta), 0) give the same nu",
    worst < 1e-10,
    f"max relative difference {worst:.1e}",
)

# ============================================================ K5: T1 at the population level
r = 0.3


def population_case(name, ind, eps, dl, m, top, want):
    eps = np.broadcast_to(np.asarray(eps, float), (ind.shape[1],))
    dl = np.broadcast_to(np.asarray(dl, float), (ind.shape[1],))
    hi, hii, wi, wii, failing = conditions(ind, eps, dl, r, m)
    pop = Population(ind * (1 - dl) + (1 - ind) * eps)
    dr, margin = pop.delta_r(r, m)
    nerve = nerve_from_membership(ind, m)
    b = betti(dr, top)
    report(
        f"K5 {name}",
        hi and hii and dr == nerve and b == want,
        f"(i) worst {wi:.2f} < 1: {hi}; (ii) worst {wii:.2f} < 1: {hii}; Delta_r = nerve: {dr == nerve}; "
        f"Betti {b}; min |nu - r| = {margin:.3f}",
    )


dl8 = rng.uniform(0, 0.6, 8)
population_case("ring, eps = 0.01, delta in [0, 0.6]", ring_ind, 0.01, dl8, 3, 1, (1, 1))
population_case("4x4 torus, eps = 0.003, delta in [0, 0.5]", ind16, 0.003, rng.uniform(0, 0.5, 16), 4, 2, (1, 2, 1))
sph_ind_c = cap_member(sphere_points(40000), OCTA, sph_theta)
population_case(
    "octahedral sphere, eps = 0.01, delta in [0, 0.5]", sph_ind_c, 0.01, rng.uniform(0, 0.5, 6), 4, 2, (1, 0, 1)
)

# 9-disc torus: condition (ii) fails at r = 0.3 for the 18 diagonal pairs and the 36 triples; Delta_r is the
# 3x3 torus grid graph (Betti (1, 10, 0)) whatever the dropout (P3), noise-free or not.
ind9 = torus_member(torus_grid(600), t9, np.full(9, 0.24))
res = []
for dl in (0.0, 0.5):
    hi, hii, wi, wii, failing = conditions(ind9, 0.0, np.full(9, dl), r, 4)
    dr, margin = Population(ind9 * (1 - dl)).delta_r(r, 4)
    res.append((hii, len(failing), betti(dr, 2), sum(len(f) == 2 for f in dr)))
ok9 = all((not h) and nf == 54 and b == (1, 10, 0) and ne == 18 for h, nf, b, ne in res)
report(
    "K5 9-disc torus, r = 0.3: (ii) fails, Delta_r = grid graph",
    ok9,
    f"(delta = 0, 0.5): (ii) holds {[x[0] for x in res]}, failing faces {[x[1] for x in res]}, "
    f"Betti {[x[2] for x in res]}, edges {[x[3] for x in res]}",
)
nus = Population(ind9)
nu_diag = nus.nu([0, 4])
nu_orth = nus.nu([0, 1])
nu_tri = nus.nu([0, 1, 4])
nu_tet = nus.nu([0, 1, 3, 4])
dr_lo, margin_lo = Population(ind9).delta_r(0.01, 4)
report(
    "K5 9-disc torus, r = 0.01, eps = 0: Delta_r = nerve",
    dr_lo == skeleton(nerve9, 4) and betti(dr_lo, 2) == (1, 2, 1),
    f"nu: orthogonal pair {nu_orth:.3f}, diagonal pair {nu_diag:.3f}, triple {nu_tri:.3f}, quadruple {nu_tet:.3f}; "
    f"Betti {betti(dr_lo, 2)}",
)
hi, hii, wi, wii, _ = conditions(ind9, 0.001, np.zeros(9), 0.01, 4)
dr_e, _ = Population(ind9 + (1 - ind9) * 0.001).delta_r(0.01, 4)
report(
    "K5 9-disc torus, r = 0.01, eps = 0.001: (i) fails, homology lost",
    (not hi) and betti(dr_e, 2) != (1, 2, 1),
    f"(i) worst {wi:.2f}; Betti of Delta_r {betti(dr_e, 2)}",
)


wins = []
for e in (0.0, 0.0005, 0.001, 0.003):
    lo, hi = window(Population(ind9 + (1 - ind9) * e), skeleton(nerve9, 4), 4)
    wins.append((e, lo, hi))
txt = "; ".join(f"eps = {e}: ({lo:.4f}, {hi:.4f})" for e, lo, hi in wins)
report(
    "K5 9-disc torus: window of thresholds that recover the torus (Lemma W) closes as eps grows",
    wins[0][1] < wins[0][2] and wins[-1][1] >= wins[-1][2],
    f"(max nu over minimal non-faces, min nu over faces): {txt}",
)
lo, hi = window(Population(ind16 * 0.5 + (1 - ind16) * 0.003), skeleton(nerve16, 4), 4)
report("K5 4x4 torus: window at eps = 0.003, delta = 0.5", lo < 0.3 < hi, f"({lo:.4f}, {hi:.4f}) contains r = 0.3")

# ============================================================ K7: worked examples of the note (exact arithmetic)
# three arcs (0,150), (120,270), (240,30) degrees; uniform occupancy
xa = (np.arange(36000) + 0.5) / 36000
ind3 = arc_member(xa, [75 / 360, 195 / 360, 315 / 360], np.full(3, 150 / 360))
p0 = Population(ind3)
d3 = np.array([0.5, 0.2, 0.0])
pd = Population(ind3 * (1 - d3))
pe = Population(ind3 * 0.8 + (1 - ind3) * 0.01)
cond = conditions(ind3, 0.01, 0.2, 0.3, 3)
ex = dict(
    nu12=p0.nu([0, 1]),
    nu12_drop=pd.nu([0, 1]),
    q12_drop=pd.q([0, 1]),
    p1_drop=pd.p(0),
    p2_drop=pd.p(1),
    nu123=p0.nu([0, 1, 2]),
    p_noisy=pe.p(0),
    nu12_noisy=pe.nu([0, 1]),
    nu123_noisy=pe.nu([0, 1, 2]),
)
good = (
    abs(ex["nu12"] - 12 / 25) < 1e-9
    and abs(ex["nu12_drop"] - 12 / 25) < 1e-9
    and abs(ex["q12_drop"] - 1 / 30) < 1e-9
    and abs(ex["p1_drop"] - 5 / 24) < 1e-9
    and abs(ex["p2_drop"] - 1 / 3) < 1e-9
    and ex["nu123"] == 0
    and abs(ex["p_noisy"] - (5 / 12 * 0.8 + 7 / 12 * 0.01)) < 1e-9
    and round(ex["nu12_noisy"], 3) == 0.510
    and round(ex["nu123_noisy"], 3) == 0.083
    and cond[0]
    and cond[1]
)
report(
    "K7 worked example (three arcs)",
    good,
    ", ".join(f"{k} = {v:.6f}" for k, v in ex.items()) + f"; (i) worst {cond[2]:.4f}, (ii) worst {cond[3]:.4f}",
)


# ============================================================ K6: T1 with data
def simulate(sampler, member, eps, dl, T, seed):
    g = np.random.default_rng(seed)
    X = sampler(g, T)
    ind = member(X)
    s = ind * (1 - dl) + (1 - ind) * eps
    return NeuralCode.from_binary_matrix(g.random(s.shape) < s)


def data_case(name, sampler, member, eps, dl, T, runs, m, top, want, target, min_frac):
    hits = 0
    eq = 0
    und = 0
    for k in range(runs):
        code = simulate(sampler, member, eps, dl, T, 1000 + k)
        est = estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=m)
        hits += betti(est.faces, top) == want
        eq += est.faces == target
        und += len(est.undetermined)
    frac = hits / runs
    report(
        f"K6 {name}",
        frac >= min_frac and eq / runs >= min_frac,
        f"T = {T}: Betti {want} in {hits}/{runs} runs, estimate = target complex in {eq}/{runs}, "
        f"undetermined sets {und / runs:.1f} per run",
    )
    return hits, eq


def ring_sampler(g, T):
    return g.uniform(0, 1, T)


def ring_member(X):
    return arc_member(X, ring_c, ring_L)


data_case(
    "ring, eps = 0.01, delta in [0, 0.6]",
    ring_sampler,
    ring_member,
    0.01,
    dl8,
    20000,
    20,
    3,
    1,
    (1, 1),
    ring_nerve,
    0.9,
)
dl_heavy = np.full(8, 0.7)
data_case(
    "ring, heavy dropout delta = 0.7",
    ring_sampler,
    ring_member,
    0.01,
    dl_heavy,
    60000,
    10,
    3,
    1,
    (1, 1),
    ring_nerve,
    0.9,
)
# control: false positives eps = 0.08 violate (i); the estimate follows Delta_r, which fills the loop
hi, *_ = conditions(ring_ind, np.full(8, 0.08), dl8, r, 3)
dr_fp, _ = Population(ring_ind * (1 - dl8) + (1 - ring_ind) * 0.08).delta_r(r, 3)
print(f"      control setup: (i) holds {hi}; Delta_r Betti {betti(dr_fp, 1)}")
hits, eq = data_case(
    "control: ring with eps = 0.08 (condition (i) fails) - loop is NOT recovered",
    ring_sampler,
    ring_member,
    0.08,
    dl8,
    20000,
    10,
    3,
    1,
    betti(dr_fp, 1),
    skeleton(dr_fp, 3),
    0.9,
)
report(
    "K6 control: with eps = 0.08 the nerve's loop is lost",
    (not hi) and betti(dr_fp, 1) != (1, 1),
    "as predicted by (i)",
)


def torus_sampler(g, T):
    return g.uniform(0, 1, (T, 2))


def t16_member(X):
    return torus_member(X, t16, np.full(16, 0.22))


dl16b = rng.uniform(0, 0.5, 16)
data_case(
    "4x4 torus, eps = 0.003, delta in [0, 0.5]",
    torus_sampler,
    t16_member,
    0.003,
    dl16b,
    40000,
    8,
    4,
    2,
    (1, 2, 1),
    skeleton(nerve16, 4),
    0.85,
)


def t9_member(X):
    return torus_member(X, t9, np.full(9, 0.24))


dr9, _ = Population(ind9).delta_r(r, 4)
data_case(
    "control: 9-disc torus at r = 0.3 shows (1, 10, 0), as Delta_r predicts",
    torus_sampler,
    t9_member,
    0.0,
    np.full(9, 0.3),
    30000,
    8,
    4,
    2,
    (1, 10, 0),
    dr9,
    0.85,
)


def sph_sampler(g, T):
    v = g.normal(size=(T, 3))
    return v / np.linalg.norm(v, axis=1)[:, None]


def sph_member(X):
    return cap_member(X, OCTA, sph_theta)


data_case(
    "octahedral sphere, eps = 0.01, delta = 0.3",
    sph_sampler,
    sph_member,
    0.01,
    np.full(6, 0.3),
    20000,
    10,
    4,
    2,
    (1, 0, 1),
    sph_nerve,
    0.9,
)

print("ALL PASS" if ok else "SOME FAILED")
sys.exit(0 if ok else 1)
