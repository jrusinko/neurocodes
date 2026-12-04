"""Numerical checks for docs/theory/intrinsic-dimension.md (Math track: T2, intrinsic dimension from codes).

Run: python docs/theory/intrinsic_dimension_checks.py   (about one minute)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS (or SOME FAILED, exit code 1).

The statistic under test is the truncated local dimension of a complex K (note, Definition 2.3):

    dhat_m(K) = 1 + max{ k <= m-3 : H~_k( lk_K(i)[V_i - tau] ) != 0 for a vertex i and a face tau of K containing i },

(0 if there is no such k), where V_i is the vertex set of the link of i.  Theorem T2 says: for the nerve
Delta of a good cover of a d-manifold, dhat_m(Delta^{<=m}) <= d always, and = d when m >= d+2 and the
enclosure condition (E) holds.  Corollary T2' carries this to estimate_complex on noisy codes.

D1  exact nerves of product covers (ring, annulus = cylinder, thin annulus, 2-torus, 3-torus): dhat equals the
    dimension; exhaustive local Leray (all W) never exceeds it; enclosure (E2) verified from the atoms
D2  random good covers (jittered arcs on the circle, boxes on T^2 and T^3, discs on the cylinder): dhat = d
D3  controls that must fail: (G) removed (a long arc on the circle gives 2); (E) removed (thin annulus,
    three sectors of a disc); truncation m < d+2 (3-sphere = boundary of the 4-simplex gives dhat_4 = 0)
D4  worked examples of the note (three arcs; the 3 x 3 annulus with its chordless 4-cycle; the disc example)
D5  T2' with data: estimate_complex on simulated M1 codes; ring -> 1, annulus -> 2, torus -> 2;
    controls: thin annulus -> 1 (as Delta predicts), ring with false positives outside the window
"""

import sys
from itertools import combinations, product

import numpy as np

from neurocodes import NeuralCode
from neurocodes.dimension import estimate_complex, reduced_betti

F = frozenset
ok = True


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}", flush=True)


# ------------------------------------------------------------------ complexes and the statistic
def closure_upto(codewords, m):
    """All nonempty subsets of size <= m of the codewords, plus the empty face."""
    out = {F()}
    for c in codewords:
        c = sorted(c)
        for k in range(1, min(m, len(c)) + 1):
            out.update(F(s) for s in combinations(c, k))
    return out


def betti(faces, top):
    rb = reduced_betti(faces, max_degree=top)
    b = [rb.get(k, 0) for k in range(top + 1)]
    b[0] += 1
    return tuple(b)


def links_of(faces):
    verts = sorted(set().union(*faces))
    lk = {i: set() for i in verts}
    for f in faces:
        for i in f:
            lk[i].add(f - {i})
    return lk


def top_degree(sub, kmax):
    """Largest k in [0, kmax] with H~_k(sub) != 0 over GF(2), or -1."""
    b = reduced_betti(sub, max_degree=kmax)
    ks = [k for k in b if 0 <= k <= kmax]
    return max(ks) if ks else -1


def dhat(faces, m):
    """Truncated local dimension (Definition 2.3) of the (m-skeleton of the) complex, with a witness."""
    faces = {f for f in faces if len(f) <= m} | {F()}
    lks = links_of(faces)
    best, wit, seen = 0, None, set()
    for tau in sorted(faces, key=len):
        for i in tau:
            lk = lks[i]
            W = F(set().union(*lk) - tau)
            if (i, W) in seen:
                continue
            seen.add((i, W))
            k = top_degree({f for f in lk if f <= W}, m - 3)
            if k + 1 > best:
                best, wit = k + 1, (i, W, k)
                if best == m - 2:  # the largest value the truncation can show
                    return best, wit
    return best, wit


def local_leray_all_w(faces, m, cap=13, samples=400, seed=0):
    """1 + max k <= m-3 with H~_k(lk(i)[W]) != 0 over ALL W (exhaustive when the link has <= cap vertices,
    otherwise `samples` random W per vertex plus the dhat family).  Used to test the upper bound."""
    faces = {f for f in faces if len(f) <= m} | {F()}
    lks = links_of(faces)
    g = np.random.default_rng(seed)
    best = 0
    exhaustive = True
    for lk in lks.values():
        V = sorted(set().union(*lk))
        if len(V) <= cap:
            Ws = (F(w) for k in range(1, len(V) + 1) for w in combinations(V, k))
        else:
            exhaustive = False
            Ws = (F(np.array(V)[g.random(len(V)) < g.uniform(0.2, 0.9)].tolist()) for _ in range(samples))
        for W in Ws:
            k = top_degree({f for f in lk if f <= W}, m - 3)
            best = max(best, k + 1)
    return best, exhaustive


# ------------------------------------------------------------------ 1-D pieces and product covers
# A 1-D factor is (a, b, periodic): the open arc {x in R/Z : 0 < (x - a) mod 1 < b - a} (b - a <= 1/2), or the
# open interval (a, b) of the open unit interval (0, 1) (a may be <= 0 and b >= 1: then it touches the edge).
def member1(x, s):
    a, b, per = s
    if per:
        return (0 < (x - a) % 1.0) & ((x - a) % 1.0 < b - a)
    return (a < x) & (x < b)


def atoms1(sets, per):
    """Midpoints of the 1-D atoms (one point per open interval between consecutive endpoints) and lengths."""
    if per:
        e = sorted({a % 1.0 for a, b, _ in sets} | {b % 1.0 for a, b, _ in sets})
        pts = [(e[k] + e[k + 1]) / 2 for k in range(len(e) - 1)] + [((e[-1] + e[0] + 1) / 2) % 1.0]
        lens = [e[k + 1] - e[k] for k in range(len(e) - 1)] + [e[0] + 1 - e[-1]]
    else:
        ends = {a for a, b, _ in sets} | {b for a, b, _ in sets}
        e = sorted({0.0, 1.0} | {min(max(v, 0.0), 1.0) for v in ends})
        pts = [(e[k] + e[k + 1]) / 2 for k in range(len(e) - 1)]
        lens = [e[k + 1] - e[k] for k in range(len(e) - 1)]
    return np.array(pts), np.array(lens)


class ProductCover:
    """Cells are products of one 1-D set per coordinate; uniform occupancy on the product domain.

    The atoms of the cover are products of 1-D atoms, so codewords, the nerve and all population
    quantities are exact (no grid)."""

    def __init__(self, factors, cells):
        self.factors = factors  # list over coordinates of lists of 1-D sets
        self.cells = cells  # list of index tuples, one per neuron
        self.d = len(factors)
        pts, lens, mem = [], [], []
        for fac in factors:
            per = fac[0][2]
            p, ln = atoms1(fac, per)
            pts.append(p)
            lens.append(ln)
            mem.append(np.stack([member1(p, s) for s in fac], 1))  # atoms x sets
        self.ind = np.ones((int(np.prod([len(p) for p in pts])), len(cells)), bool)
        w = np.ones(1)
        for c in range(self.d):
            w = np.outer(w, lens[c]).ravel()
        self.w = w / w.sum()
        grids = np.meshgrid(*[np.arange(len(p)) for p in pts], indexing="ij")
        idx = [g.ravel() for g in grids]
        for j, cell in enumerate(cells):
            for c in range(self.d):
                self.ind[:, j] &= mem[c][idx[c], cell[c]]
        self.codewords = {F(np.flatnonzero(r).tolist()) for r in self.ind if r.any()}
        self.interior = [
            all(fac[cell[c]][2] or (fac[cell[c]][0] > 0 and fac[cell[c]][1] < 1) for c, fac in enumerate(factors))
            for cell in cells
        ]

    def nerve(self, m):
        return closure_upto(self.codewords, m)

    def enclosure(self):
        """(E2): some atom is covered only by interior cells (closure of the visited field compact in R).
        Returns the minimum size of such a codeword, or None."""
        sizes = [len(c) for c in self.codewords if all(self.interior[j] for j in c)]
        return min(sizes) if sizes else None

    def sample(self, g, T):
        """Membership of T stimuli drawn uniformly from the domain (continuous)."""
        X = g.uniform(0, 1, (T, self.d))
        ind = np.ones((T, len(self.cells)), bool)
        for j, cell in enumerate(self.cells):
            for c, fac in enumerate(self.factors):
                ind[:, j] &= member1(X[:, c], fac[cell[c]])
        return ind


def arcs(n, L, jitter=0.0, g=None, Lmax=None):
    cs = (np.arange(n) + 0.5) / n
    if jitter:
        cs = cs + g.uniform(-jitter, jitter, n)
    Ls = np.full(n, L) if Lmax is None else g.uniform(L, Lmax, n)
    return [(c - h / 2, c + h / 2, True) for c, h in zip(cs, Ls)]


def intervals(n, L, jitter=0.0, g=None):
    cs = (np.arange(n) + 0.5) / n
    if jitter:
        cs = cs + g.uniform(-jitter, jitter, n)
    return [(c - L / 2, c + L / 2, False) for c in cs]


def product_cells(factors):
    return list(product(*[range(len(f)) for f in factors]))


def pc(factors):
    return ProductCover(factors, product_cells(factors))


# ------------------------------------------------------------------ population quantities (exact atoms or grid)
class Population:
    def __init__(self, S, w=None):
        self.S = np.asarray(S, float)
        self.w = np.full(len(self.S), 1 / len(self.S)) if w is None else np.asarray(w)
        self._q = {F(): 1.0}

    def q(self, s):
        s = F(s)
        if s not in self._q:
            self._q[s] = float(self.w @ self.S[:, sorted(s)].prod(1))
        return self._q[s]

    def nu(self, s):
        s = F(s)
        e = sum(self.q([i]) * self.q(s - {i}) for i in s) / len(s)
        return self.q(s) / e

    def delta_r(self, r, m):
        n = self.S.shape[1]
        faces = {F()} | {F([i]) for i in range(n) if self.q([i]) > 0}
        level = [F([i]) for i in range(n) if self.q([i]) > 0]
        for k in range(2, m + 1):
            cand = {a | b for a, b in combinations(level, 2) if len(a | b) == k}
            level = [c for c in cand if all(c - {v} in faces for v in c) and self.nu(c) > r]
            faces.update(level)
        return faces


def noisy(ind, eps, dl):
    return ind * (1 - dl) + (1 - ind) * eps


def window(pop, K, m):
    """(max nu over minimal non-faces of K of size <= m, min nu over faces of size 2..m) (Lemma W of T1)."""
    n = pop.S.shape[1]
    inn = min((pop.nu(f) for f in K if 2 <= len(f) <= m), default=np.inf)
    out = 0.0
    for k in range(2, m + 1):
        for c in combinations(range(n), k):
            c = F(c)
            if c not in K and all(c - {v} in K for v in c):
                out = max(out, pop.nu(c))
    return out, inn


# ============================================================ D1: exact nerves of product covers
RADIAL3 = [(-0.1, 0.4, False), (0.3, 0.7, False), (0.6, 1.1, False)]  # inner, middle, outer radial intervals
print("D1  exact nerves (product covers; codewords from the exact atoms)")
cases = [
    # name, factors, d, (E) expected
    ("ring: 8 arcs of length 0.3", [arcs(8, 0.3)], 1),
    ("annulus = cylinder: 8 arcs x 3 intervals (0.42 long)", [arcs(8, 0.3), intervals(3, 0.42)], 2),
    ("annulus 3 x 3 (worked example 3)", [arcs(3, 150 / 360), RADIAL3], 2),
    ("2-torus: 4 x 4 boxes of side 0.3", [arcs(4, 0.3), arcs(4, 0.3)], 2),
    ("arena = open square: 4 x 4 boxes", [intervals(4, 0.32), intervals(4, 0.32)], 2),
    ("3-torus: 4 x 4 x 4 boxes of side 0.3", [arcs(4, 0.3), arcs(4, 0.3), arcs(4, 0.3)], 3),
]
for name, factors, d in cases:
    C = pc(factors)
    m = d + 2
    nerve = C.nerve(d + 3)
    b = betti(nerve, min(d + 1, 3))
    dh, wit = dhat(nerve, m)
    ub, exh = local_leray_all_w(nerve, d + 3, cap=12 if d < 3 else 0, samples=150 if d < 3 else 25)
    enc = C.enclosure()
    good = dh == d and ub <= d and enc is not None and enc <= m
    report(
        f"D1 {name}",
        good,
        f"n = {len(C.cells)}, Betti {b}; (E2) min interior codeword size {enc}; dhat_{m} = {dh} "
        f"(witness: cell {wit[0]}, |W| = {len(wit[1])}, H~_{wit[2]}); local Leray over "
        f"{'all' if exh else 'sampled'} W at m = {d + 3}: {ub} (theorem: <= {d})",
    )
    if d == 2 and "8 arcs" in name:
        ring_like = dhat(nerve, 3)[0]
        report(
            "D1 annulus seen with m = 3 (< d + 2): reads 0, below the ring's 1 (a lower bound only)",
            ring_like == 0,
            f"dhat_3 = {ring_like}",
        )

# ============================================================ D2: random good covers
print("D2  random good covers (jittered, guaranteed to cover; arcs <= 1/2)")
g = np.random.default_rng(7)
tally = {}
for trial in range(60):
    kind = trial % 4
    if kind == 0:  # circle: n arcs, length in (1/n + 2j, 1/2)
        n = int(g.integers(3, 12))
        j = 0.2 / n
        fac = [arcs(n, 1 / n + 2 * j + 0.01, jitter=j, g=g, Lmax=min(0.5, 2.2 / n + 2 * j))]
        d, label = 1, "circle"
    elif kind == 1:  # 2-torus boxes
        k = int(g.integers(3, 6))
        j = 0.15 / k
        fac = [arcs(k, 1 / k + 2 * j + 0.01, jitter=j, g=g, Lmax=min(0.5, 1.8 / k)) for _ in range(2)]
        d, label = 2, "2-torus"
    elif kind == 2:  # cylinder (annulus) with an interior row: arcs x intervals in (0, 1)
        k = int(g.integers(4, 7))
        j = 0.15 / k
        fac = [
            arcs(k, 1 / k + 2 * j + 0.01, jitter=j, g=g, Lmax=min(0.5, 1.8 / k)),
            intervals(3, 0.4, jitter=0.02, g=g),
        ]
        d, label = 2, "annulus"
    else:  # 3-torus boxes
        fac = [arcs(3, 0.40, jitter=0.02, g=g) for _ in range(3)]
        d, label = 3, "3-torus"
    C = pc(fac)
    nerve = C.nerve(d + 3)
    dh, _ = dhat(nerve, d + 2)
    ub, _ = local_leray_all_w(nerve, d + 3, cap=10 if d < 3 else 0, samples=60 if d < 3 else 10, seed=trial)
    enc = C.enclosure()
    t = tally.setdefault(label, [0, 0, 0, 0])
    t[0] += 1
    t[1] += dh == d
    t[2] += ub <= d
    t[3] += enc is not None and enc <= d + 2
report(
    "D2 random covers: dhat_{d+2} = d and local Leray <= d",
    all(t[0] == t[1] == t[2] == t[3] for t in tally.values()),
    "; ".join(
        f"{k}: dhat = d in {t[1]}/{t[0]}, upper bound in {t[2]}/{t[0]}, (E2) in {t[3]}/{t[0]}" for k, t in tally.items()
    ),
)


# discs on the cylinder S^1 x (0, 1) (convex in the lift, diameter < 1/2): grid codewords
def cyl_disc_codewords(centres, rad, K=500):
    xs = (np.arange(K) + 0.5) / K
    P = np.stack(np.meshgrid(xs, xs, indexing="ij"), -1).reshape(-1, 2)
    d = P[:, None, :] - centres[None]
    d[..., 0] -= np.round(d[..., 0])
    ind = (d**2).sum(-1) < rad**2
    return {F(np.flatnonzero(r).tolist()) for r in ind if r.any()}, ind


cd = np.array([((a + 0.5 * (b % 2)) / 6, (b + 0.5) / 5) for a in range(6) for b in range(5)])
cw, cyl_ind = cyl_disc_codewords(cd, 0.16)
cyl_nerve = closure_upto(cw, 5)
covered = cyl_ind.any(1).all()
dh_cyl, _ = dhat(cyl_nerve, 4)
report(
    "D2 cylinder covered by 30 discs of radius 0.16 (grid codewords, 500 x 500)",
    covered and dh_cyl == 2 and betti(cyl_nerve, 2)[:2] == (1, 1),
    f"covered {covered}, Betti {betti(cyl_nerve, 2)}, dhat_4 = {dh_cyl}",
)

# ============================================================ D3: controls (each must break the conclusion)
print("D3  controls")
# (G) removed: one arc of length 0.9 (> 1/2) plus three arcs covering the circle, the long arc missing a point
# outside every pairwise overlap.  Its intersection with an arc containing the gap point has two pieces.
long_arc = [(0.075, 0.975, True)] + arcs(3, 150 / 360)  # three arcs centred 1/6, 1/2, 5/6; gap at 0.025 in arc 3
Cg = pc([long_arc])
ng = Cg.nerve(5)
dh_g, wit_g = dhat(ng, 4)
report(
    "D3 (G) fails (long arc on the circle): dhat exceeds the dimension 1",
    dh_g == 2,
    f"Betti {betti(ng, 2)}, dhat_4 = {dh_g} (witness cell {wit_g[0]}, W = {sorted(wit_g[1])}, H~_{wit_g[2]})",
)
# (E) removed: an annulus thinner than the fields (one interval in the radial direction): same code as a ring
Ct = pc([arcs(8, 0.3), [(-0.1, 1.1, False)]])
dh_t, _ = dhat(Ct.nerve(5), 4)
report(
    "D3 (E) fails (thin annulus, every cell touches both edges): dhat = 1 < 2",
    dh_t == 1 and Ct.enclosure() is None,
    f"(E2) interior codeword: {Ct.enclosure()}; dhat_4 = {dh_t}",
)
# (E) removed: three sectors of a disc meeting at the centre (every field touches the wall)
sect = {F([0, 1, 2])}
dh_s, _ = dhat(closure_upto(sect, 4), 4)
report("D3 (E) fails (three sectors of a disc): dhat = 0 < 2", dh_s == 0, f"nerve = full triangle, dhat_4 = {dh_s}")
# truncation: the 3-sphere as the boundary of the 4-simplex (open stars of the vertices are a good cover)
s3 = {F(c) for k in range(0, 5) for c in combinations(range(5), k)}
d4, d5 = dhat(s3, 4)[0], dhat(s3, 5)[0]
report(
    "D3 truncation m < d + 2 (3-sphere, 5 cells): dhat_4 = 0, dhat_5 = 3",
    d4 == 0 and d5 == 3,
    f"Betti {betti(s3, 3)}, dhat_4 = {d4}, dhat_5 = {d5}",
)

# ============================================================ D4: worked examples
print("D4  worked examples")
ring3 = closure_upto([{0, 1}, {1, 2}, {0, 2}], 4)
dh1, w1 = dhat(ring3, 3)
report("D4 three arcs: lk(1) is two points, dhat_3 = 1", dh1 == 1 and len(w1[1]) == 2, f"dhat_3 = {dh1}, witness {w1}")
A = pc([arcs(3, 150 / 360), RADIAL3])
idx = {c: j for j, c in enumerate(A.cells)}  # cell (a, b): arc a in {0,1,2}, radial interval b in {0,1,2}
nA = A.nerve(6)
centre = idx[(0, 1)]
W4 = F([idx[(1, 1)], idx[(2, 1)], idx[(0, 0)], idx[(0, 2)]])
lkA = {f - {centre} for f in nA if centre in f}
sub = {f for f in lkA if f <= W4}
edges = sorted(tuple(sorted(A.cells[j] for j in f)) for f in sub if len(f) == 2)
cyc = len(edges) == 4 and not any(len(f) == 3 for f in sub) and top_degree(sub, 2) == 1
report(
    "D4 annulus 3 x 3: link of the middle cell (0, 1) on its 4 neighbours is a chordless 4-cycle",
    cyc and dhat(nA, 4)[0] == 2 and betti(nA, 2) == (1, 1, 0) and len(lkA - {F()}) > 0,
    f"edges {edges}; Betti of the nerve {betti(nA, 2)}; |V(lk)| = {len(set().union(*lkA))}; "
    f"atom of (0,1) alone: {A.enclosure()} cell",
)
# disc example: cell 0 = disc of radius 1.2, cells 1-3 = half-planes <x, u_j> > 1/2 inside the disc of radius 2
K = 801
xs = np.linspace(-2, 2, K)
P = np.stack(np.meshgrid(xs, xs, indexing="ij"), -1).reshape(-1, 2)
P = P[(P**2).sum(1) < 4]
U = np.array([[np.cos(t), np.sin(t)] for t in (np.pi / 2, np.pi / 2 + 2 * np.pi / 3, np.pi / 2 + 4 * np.pi / 3)])
ind = np.column_stack([(P**2).sum(1) < 1.44] + [P @ u > 0.5 for u in U])
cw = {F(np.flatnonzero(r).tolist()) for r in ind if r.any()}
nD = closure_upto(cw, 4)
report(
    "D4 disc example: nerve = cone over the hollow triangle 123, dhat_4 = 2",
    {F([0, 1, 2]), F([0, 2, 3]), F([0, 1, 3])} <= nD
    and F([1, 2, 3]) not in nD
    and F([0]) in cw
    and dhat(nD, 4)[0] == 2,
    f"maximal codewords {sorted(sorted(c) for c in cw if not any(c < e for e in cw))}, "
    f"{{0}} is a codeword: {F([0]) in cw}, dhat_4 = {dhat(nD, 4)[0]}",
)

# ============================================================ D5: T2' with data
print("D5  estimate_complex on simulated M1 codes (r = 0.3, alpha = 1e-3, max_size = 4)")
r, m = 0.3, 4


def data_case(name, C, eps, dl, T, runs, want_d, check_window=True):
    S = noisy(C.ind.astype(float), eps, dl)
    pop = Population(S, C.w)
    K = C.nerve(m)
    dr = pop.delta_r(r, m)
    lo, hi = window(pop, K, m)
    in_window = lo < r < hi and dr == K
    hits, eqs = 0, 0
    vals = []
    for k in range(runs):
        gg = np.random.default_rng(2000 + k)
        ind = C.sample(gg, T)
        s = noisy(ind, eps, dl)
        code = NeuralCode.from_binary_matrix(gg.random(s.shape) < s)
        est = estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=m)
        dv = dhat(est.faces, m)[0]
        vals.append(dv)
        hits += dv == want_d
        eqs += {f for f in est.faces if len(f) <= m} | {F()} == dr
    good = hits == runs and (in_window or not check_window)
    report(
        f"D5 {name}",
        good,
        f"window ({lo:.3f}, {hi:.3f}) contains r and Delta_r = nerve: {in_window}; dhat of Delta_r = {dhat(dr, m)[0]}; "
        f"T = {T}: dhat = {want_d} in {hits}/{runs} runs (values {sorted(set(vals))}), "
        f"estimate = Delta_r in {eqs}/{runs}",
    )
    return in_window, dhat(dr, m)[0]


g = np.random.default_rng(11)
ring = pc([arcs(8, 0.3)])
data_case("ring, 8 arcs, eps = 0.01, delta in [0, 0.5]", ring, 0.01, g.uniform(0, 0.5, 8), 20000, 10, 1)
data_case("ring, heavy dropout delta = 0.7", ring, 0.01, np.full(8, 0.7), 60000, 6, 1)
ann = pc([arcs(6, 0.3), intervals(3, 0.45)])
data_case("annulus, 6 arcs x 3 intervals, eps = 0.01, delta in [0, 0.5]", ann, 0.01, g.uniform(0, 0.5, 18), 40000, 6, 2)
tor = pc([arcs(4, 0.3), arcs(4, 0.3)])
data_case("2-torus, 4 x 4 boxes, eps = 0.005, delta in [0, 0.5]", tor, 0.005, g.uniform(0, 0.5, 16), 40000, 6, 2)
thin = pc([arcs(6, 0.3), [(-0.1, 1.1, False)]])
data_case("control: thin annulus (E fails) reads 1, as its nerve does", thin, 0.01, g.uniform(0, 0.5, 6), 20000, 6, 1)
iw, dr_d = data_case(
    "control: ring with eps = 0.12 (outside the window) - dhat follows Delta_r, not the circle",
    ring,
    0.12,
    np.full(8, 0.3),
    20000,
    6,
    dhat({f for f in Population(noisy(ring.ind.astype(float), 0.12, np.full(8, 0.3)), ring.w).delta_r(r, m)}, m)[0],
    check_window=False,
)
report("D5 control: with eps = 0.12 the window fails", not iw, f"window holds: {iw}; dhat of Delta_r = {dr_d}")

print("ALL PASS" if ok else "SOME FAILED")
sys.exit(0 if ok else 1)
