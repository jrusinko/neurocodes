"""Numerical checks for docs/theory/barcode-band.md (Math track: T4, a confidence band for the co-firing barcode).

Run: python docs/theory/barcode_band_checks.py   (about one minute)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS (or SOME FAILED, exit code 1).

Objects (note, Section 1).  For neurons 0..n-1 and sets rho of size 2..m:
    nu_rho = q_rho / e_rho,  e_rho = (1/|rho|) sum_{i in rho} p_i q_{rho - i}      (W8's facet ratio; 0 if e_rho = 0)
    g(sigma) = min{ nu_rho : rho subset of sigma, |rho| >= 2 }                     (the entry level of sigma)
    phi(x) = log(min(max(x, c), C))                                               (log scale, clipped to [c, C])
The co-firing filtration is the superlevel filtration of phi(g) on the sets of size <= m (vertices at log C).
A band of half-width eta is an event { |phi(g_hat) - phi(g)| <= eta for every sigma }.

B1  Lemma S / Theorem B1 (deterministic): the sandwich K_hat(t + eta) <= K(t) <= K_hat(t - eta), the persistent-rank
    sandwich, and the bottleneck bound d_B <= eta on random filtrations; controls: eta/2 is violated.
B2  Theorem B2 (finite-sample KL box, i.i.d. bins): simultaneous coverage of the population box on ring and
    four-interval codes with dropout and false positives; the box always contains the plug-in estimate;
    control: a box computed as if there were 20x more bins misses.  B2': empirical Bernstein box for i.i.d. laps.
B3  Proposition B3 (lap bootstrap band): coverage near nominal on ring and torus lap data with lap-level and
    bin-level dropout and false positives; control: the bin bootstrap on the same lap data undercovers.
B4  Theorem B4 (window reading, with T1): ring and torus population barcodes have exactly beta_k(R) bars across
    the window; data with the band recover them (ring H1 = 1; torus H1 = 2, H2 = 1).
B5  Proposition P5 (certified is not true): the four-interval code has the false H1 bar [0.479, 1.073) in the
    population; with enough data the band certifies it, and it lies outside the window (0, 0.479).
B6  Dropout: the population barcode is identical with and without independent dropout (P3), the band is wider.
B7  Worked examples of the note (numbers quoted there).
"""

import sys
from itertools import combinations

import numpy as np

from neurocodes.threshold import persistence_diagram

FAILED = []


def report(name, good, msg):
    print(f"{'PASS' if good else 'FAIL'}  {name}: {msg}")
    if not good:
        FAILED.append(name)


# =============================================================== the set family and the ratios
class Family:
    """All sets of size 1..m on n vertices, with index arrays for the ratio nu."""

    def __init__(self, n, m):
        self.n, self.m = n, m
        self.sets = [s for k in range(1, m + 1) for s in combinations(range(n), k)]
        self.index = {s: j for j, s in enumerate(self.sets)}
        self.N = len(self.sets)
        self.size = np.array([len(s) for s in self.sets])
        # for sets of size k >= 2: indices of singletons {i} and of rho - {i}
        self.groups = {}
        for k in range(2, m + 1):
            ids = np.array([j for j, s in enumerate(self.sets) if len(s) == k])
            sing = np.array([[self.index[(i,)] for i in self.sets[j]] for j in ids])
            sub = np.array([[self.index[tuple(x for x in self.sets[j] if x != i)] for i in self.sets[j]] for j in ids])
            self.groups[k] = (ids, sing, sub)
        # facets of each set (for the propagated box)
        self.facets = [[self.index[f] for f in combinations(s, len(s) - 1)] if len(s) > 1 else [] for s in self.sets]
        # bitmask of each set, for counting codewords
        self.mask = np.array([sum(1 << i for i in s) for s in self.sets], dtype=np.int64)

    def nu(self, q):
        """nu for every set (NaN for singletons). q: (..., N) array of co-firing frequencies."""
        q = np.asarray(q, float)
        out = np.full(q.shape, np.nan)
        for ids, sing, sub in self.groups.values():
            e = (q[..., sing] * q[..., sub]).mean(-1)
            num = q[..., ids]
            with np.errstate(divide="ignore", invalid="ignore"):
                out[..., ids] = np.where(e > 0, num / np.where(e > 0, e, 1.0), 0.0)
        return out

    def entry(self, nu):
        """g(sigma) = min of nu over subsets of size >= 2 (vertices: +inf). nu: (N,) array."""
        g = np.empty(self.N)
        for j, s in enumerate(self.sets):  # sets are ordered by size, so facets come first
            if len(s) == 1:
                g[j] = np.inf
            else:
                g[j] = min(nu[j], min(g[f] for f in self.facets[j]))
        return g

    def entry_box(self, lo, hi):
        """Propagated box [g_lo, g_hi] for g from boxes [lo, hi] for nu (min is monotone)."""
        return self.entry(lo), self.entry(hi)


def phi(x, c, C):
    return np.log(np.clip(x, c, C))


def filtration(fam, g, c, C):
    v = phi(g, c, C)
    return {s: float(v[j]) for j, s in enumerate(fam.sets)}


def barcode(fam, g, c, C, top=None):
    """Bars (dim, birth, death) in the log-clipped scale, superlevel filtration of phi(g)."""
    top = fam.m - 2 if top is None else top
    pairs = persistence_diagram(filtration(fam, g, c, C), theta_min=np.log(c), max_dim=top)
    return [(p.dim, p.birth, p.death) for p in pairs]


def bars(code_bars, dim):
    return [(b, d) for k, b, d in code_bars if k == dim]


def long_bars(code_bars, dim, length):
    return [(b, d) for b, d in bars(code_bars, dim) if b - d > length]


# =============================================================== homology of superlevel sets (for the sandwich)
def rank_gf2(rows):
    pivots = {}
    r = 0
    for row in rows:
        x = row
        while x:
            h = x.bit_length() - 1
            if h in pivots:
                x ^= pivots[h]
            else:
                pivots[h] = x
                r += 1
                break
    return r


def persistent_rank(fam, vals, s, t, k):
    """rank of H_k(K_s) -> H_k(K_t), K_u = {sigma : vals(sigma) > u}, s >= t; GF(2)."""
    Ks = [x for j, x in enumerate(fam.sets) if vals[j] > s]
    Kt = [x for j, x in enumerate(fam.sets) if vals[j] > t]
    # rank(H_k(Ks) -> H_k(Kt)) = dim (Z_k(Ks) + B_k(Kt)) - dim B_k(Kt)
    kk = [x for x in Kt if len(x) == k + 1]
    idx = {x: i for i, x in enumerate(kk)}
    bnd = [sum(1 << idx[f] for f in combinations(x, k + 1)) for x in Kt if len(x) == k + 2]
    zs = cycles(Ks, k, idx)
    return rank_gf2(zs + bnd) - rank_gf2(bnd)


def cycles(K, k, idx):
    """A basis of Z_k(K) as bit vectors over the k-simplices indexed by idx."""
    ks = [x for x in K if len(x) == k + 1]
    if k == 0:
        return [1 << idx[x] for x in ks]
    lower = sorted({f for x in ks for f in combinations(x, k)})
    lidx = {f: i for i, f in enumerate(lower)}
    # Gaussian elimination on [boundary | identity] to read the kernel
    rows = [(sum(1 << lidx[f] for f in combinations(x, k)), 1 << idx[x]) for x in ks]
    pivots = {}
    kernel = []
    for b, tag in rows:
        while b:
            h = b.bit_length() - 1
            if h in pivots:
                pb, pt = pivots[h]
                b ^= pb
                tag ^= pt
            else:
                pivots[h] = (b, tag)
                break
        if not b:
            kernel.append(tag)
    return kernel


# =============================================================== bottleneck distance
def bottleneck(A, B):
    """Bottleneck distance between two finite diagrams (lists of (birth, death)); diagonal cost (b - d)/2."""
    A = [(b, d) for b, d in A if b > d]
    B = [(b, d) for b, d in B if b > d]
    cand = {0.0} | {(b - d) / 2 for b, d in A + B}
    cand |= {max(abs(a[0] - b[0]), abs(a[1] - b[1])) for a in A for b in B}
    for eps in sorted(cand):
        if _matchable(A, B, eps + 1e-12):
            return eps
    return max(cand)


def _matchable(A, B, eps):
    # bipartite graph: left = A + diagonal copies of B, right = B + diagonal copies of A
    nA, nB = len(A), len(B)
    adj = []
    for i in range(nA + nB):
        row = []
        for j in range(nB + nA):
            if i < nA and j < nB:
                ok = max(abs(A[i][0] - B[j][0]), abs(A[i][1] - B[j][1])) <= eps
            elif i < nA:  # A[i] to the diagonal (its own copy only)
                ok = j - nB == i and (A[i][0] - A[i][1]) / 2 <= eps
            elif j < nB:  # diagonal copy of B[j'] to B[j]
                ok = i - nA == j and (B[j][0] - B[j][1]) / 2 <= eps
            else:  # diagonal to diagonal
                ok = True
            if ok:
                row.append(j)
        adj.append(row)
    match = [-1] * (nB + nA)

    def aug(i, seen):
        for j in adj[i]:
            if not seen[j]:
                seen[j] = True
                if match[j] < 0 or aug(match[j], seen):
                    match[j] = i
                    return True
        return False

    sys.setrecursionlimit(10000)
    return all(aug(i, [False] * (nB + nA)) for i in range(nA + nB))


# =============================================================== bands
def kl(a, q):
    a = np.clip(a, 1e-300, 1 - 1e-16)
    q = np.clip(q, 1e-300, 1 - 1e-16)
    return a * np.log(a / q) + (1 - a) * np.log((1 - a) / (1 - q))


def kl_interval(cnt_, T, level):
    """Chernoff (KL) interval for a binomial proportion: {q : T * KL(qhat || q) <= log(2/level)} (Theorem B2)."""
    cnt_ = np.asarray(cnt_, float)
    qh = cnt_ / T
    t = np.log(2.0 / level) / T
    lo = np.zeros_like(qh)
    hi = np.ones_like(qh)
    a, b = np.zeros_like(qh), qh.copy()  # lower end in [0, qh]
    for _ in range(80):
        mid = (a + b) / 2
        bad = kl(qh, mid) > t
        a = np.where(bad, mid, a)
        b = np.where(bad, b, mid)
    lo = np.where(qh > 0, a, 0.0)
    a, b = qh.copy(), np.ones_like(qh)  # upper end in [qh, 1]
    for _ in range(80):
        mid = (a + b) / 2
        bad = kl(qh, mid) > t
        b = np.where(bad, mid, b)
        a = np.where(bad, a, mid)
    hi = np.where(qh < 1, b, 1.0)
    return lo, hi


def eb_interval(Y, level):
    """Empirical Bernstein interval for the mean of i.i.d. values in [0, 1] (Maurer and Pontil 2009, Theorem 4,
    applied to Y and to 1 - Y, each at level/2).  Y: (laps, N) array of per-lap fractions.  Theorem B2'."""
    n = len(Y)
    m = Y.mean(0)
    v = Y.var(0, ddof=1)  # equals V_n of Maurer and Pontil: sum_{i<j} (Y_i - Y_j)^2 / (n (n - 1))
    lg = np.log(4.0 / level)
    w = np.sqrt(2 * v * lg / n) + 7 * lg / (3 * (n - 1))
    return np.clip(m - w, 0, 1), np.clip(m + w, 0, 1)


def box_from_q(fam, qlo, qhi, q_hat):
    """Box [g_lo, g_hi] for every entry level, and the plug-in g_hat, from simultaneous boxes for every q."""
    lo, hi = nu_box(fam, qlo, qhi)
    glo, ghi = fam.entry_box(lo, hi)
    return glo, ghi, fam.entry(fam.nu(q_hat))


def uniform_eta(glo, ghi, gh, c, C):
    """Half-width of the uniform band around phi(g_hat) implied by a box (Corollary B1')."""
    p, plo, phh = phi(gh, c, C), phi(glo, c, C), phi(ghi, c, C)
    return float(np.max(np.maximum(phh - p, p - plo)))


def eb_box(fam, lap_counts, lap_len, alpha):
    """Theorem B2': simultaneous box from i.i.d. laps of equal length (per-lap fractions, union bound)."""
    Y = lap_counts / lap_len
    qlo, qhi = eb_interval(Y, alpha / fam.N)
    return box_from_q(fam, qlo, qhi, lap_counts.sum(0) / (lap_len * len(lap_counts)))


def nu_box(fam, qlo, qhi):
    """Box for nu from boxes for every q (interval arithmetic; e uses products of nonnegative bounds)."""
    lo = np.full(fam.N, np.nan)
    hi = np.full(fam.N, np.nan)
    for ids, sing, sub in fam.groups.values():
        elo = (qlo[sing] * qlo[sub]).mean(-1)
        ehi = (qhi[sing] * qhi[sub]).mean(-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            lo[ids] = np.where(ehi > 0, qlo[ids] / np.where(ehi > 0, ehi, 1), 0.0)
            hi[ids] = np.where(elo > 0, qhi[ids] / np.where(elo > 0, elo, 1), np.inf)
    return lo, hi


def kl_band(fam, cnt_, T, alpha, c, C):
    """Theorem B2: half-width eta of the simultaneous band around phi(g_hat), level 1 - alpha, i.i.d. bins."""
    qlo, qhi = kl_interval(cnt_, T, alpha / fam.N)
    lo, hi = nu_box(fam, qlo, qhi)
    glo, ghi = fam.entry_box(lo, hi)
    gh = fam.entry(fam.nu(cnt_ / T))
    p, plo, phh = phi(gh, c, C), phi(glo, c, C), phi(ghi, c, C)
    eta = float(np.max(np.maximum(phh - p, p - plo)))
    return eta, (glo, ghi), gh


def bootstrap_band(fam, lap_counts, lap_len, alpha, c, C, B=400, rng=None, unit_prob=None, draws=None):
    """Proposition B3: (1 - alpha) quantile of max_rho |phi(nu*_rho) - phi(nu_hat_rho)| under resampling of units.

    Units are laps (rows of lap_counts, lengths lap_len), resampled with replacement.  For the bin bootstrap
    pass the distinct codewords as units, unit_prob = their frequencies and draws = T.
    """
    rng = np.random.default_rng(rng)
    U = len(lap_counts)
    prob = np.full(U, 1.0 / U) if unit_prob is None else unit_prob
    draws = U if draws is None else draws
    nu_hat = fam.nu((prob @ lap_counts) / (prob @ lap_len))
    pos = fam.size >= 2
    W = rng.multinomial(draws, prob, size=B).astype(float)
    qs = (W @ lap_counts) / (W @ lap_len)[:, None]
    nus = fam.nu(qs)
    dev = np.abs(phi(nus[:, pos], c, C) - phi(nu_hat[pos], c, C)).max(1)
    return float(np.quantile(dev, 1 - alpha)), nu_hat


def word_units(X, fam):
    """Distinct codewords of X as bootstrap units: (containment matrix, frequencies)."""
    words = X.astype(np.int64) @ (1 << np.arange(X.shape[1], dtype=np.int64))
    u, cnt = np.unique(words, return_counts=True)
    contain = ((u[:, None] & fam.mask[None, :]) == fam.mask[None, :]).astype(float)
    return contain, cnt / cnt.sum()


# =============================================================== models
def word_counts(X, fam):
    """O_rho for every set from a binary (T, n) array, via codeword histogram."""
    words = X.astype(np.int64) @ (1 << np.arange(X.shape[1], dtype=np.int64))
    u, cnt = np.unique(words, return_counts=True)
    contain = (u[:, None] & fam.mask[None, :]) == fam.mask[None, :]
    return cnt @ contain


def lap_word_counts(X, fam, lap_len):
    """(laps, N) counts per lap; X rows are consecutive laps of length lap_len."""
    L = len(X) // lap_len
    words = X[: L * lap_len].astype(np.int64) @ (1 << np.arange(X.shape[1], dtype=np.int64))
    words = words.reshape(L, lap_len)
    u, inv = np.unique(words, return_inverse=True)
    H = np.zeros((L, len(u)))
    np.add.at(H, (np.repeat(np.arange(L), lap_len), inv.ravel()), 1)
    contain = (u[:, None] & fam.mask[None, :]) == fam.mask[None, :]
    return H @ contain


class Model:
    """M1 bit-flip code on a finite stimulus grid with uniform occupancy (population quantities are exact)."""

    def __init__(self, member, eps=0.0, dlt=0.0, lap_drop=0.0):
        self.member = np.asarray(member, bool)  # (G, n)
        self.G, self.n = self.member.shape
        self.eps, self.dlt, self.lap_drop = eps, dlt, lap_drop
        self.s = np.where(self.member, 1 - dlt, eps)  # firing probability given the stimulus

    def population_q(self, fam):
        # each cell is also silent on a whole lap with probability lap_drop, independently: factor per cell
        keep = (1 - self.lap_drop)
        q = np.empty(fam.N)
        for j, s in enumerate(fam.sets):
            q[j] = self.s[:, list(s)].prod(1).mean() * keep ** len(s)
        return q

    def iid(self, T, rng):
        x = rng.integers(0, self.G, T)
        X = rng.random((T, self.n)) < self.s[x]
        if self.lap_drop:
            X &= rng.random((T, self.n)) >= self.lap_drop
        return X

    def laps(self, n_laps, path, rng):
        """Laps: path(rng) gives the grid indices of one lap; each cell silent on a whole lap w.p. lap_drop."""
        Xs = []
        for _ in range(n_laps):
            x = path(rng)
            X = rng.random((len(x), self.n)) < self.s[x]
            X &= (rng.random(self.n) >= self.lap_drop)[None, :]
            Xs.append(X)
        return np.vstack(Xs)


def ring_member(G, centres, lengths):
    x = (np.arange(G) + 0.5) / G
    d = np.abs((x[:, None] - np.asarray(centres)[None, :] + 0.5) % 1.0 - 0.5)
    return d < np.asarray(lengths)[None, :] / 2


def torus_member(G, centres, rad):
    g = (np.arange(G) + 0.5) / G
    P = np.stack(np.meshgrid(g, g, indexing="ij"), -1).reshape(-1, 2)
    D = np.abs((P[:, None, :] - np.asarray(centres)[None, :, :] + 0.5) % 1.0 - 0.5)
    return np.sqrt((D**2).sum(-1)) < rad


def interval_member(G, ivs):
    x = (np.arange(G) + 0.5) / G
    return np.stack([(x > a) & (x < b) for a, b in ivs], 1)


def ring_path(G, step, length=None):
    """A lap: from a uniform random start, move step grid points per bin, length bins (default: once round)."""
    length = G // step if length is None else length

    def path(rng):
        return (rng.integers(G) + step * np.arange(length)) % G
    return path


def torus_path(G, length):
    dirs = np.array([[1, 0], [0, 1], [1, 1], [1, -1], [-1, 0], [0, -1], [-1, -1], [-1, 1]])

    def path(rng):
        s = rng.integers(0, G, 2)
        v = dirs[rng.integers(len(dirs))]
        pts = (s[None, :] + np.arange(length)[:, None] * v[None, :]) % G
        return pts[:, 0] * G + pts[:, 1]
    return path


def wilson(k, n, z=1.96):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def persistent_rank_pair(fam, a_vals, s, b_vals, t, k):
    """rank of H_k(A) -> H_k(B), A = {a_vals > s} contained in B = {b_vals > t}; GF(2)."""
    A = [x for j, x in enumerate(fam.sets) if a_vals[j] > s]
    Bc = [x for j, x in enumerate(fam.sets) if b_vals[j] > t]
    assert set(A) <= set(Bc), "A must be a subcomplex of B"
    kk = [x for x in Bc if len(x) == k + 1]
    idx = {x: i for i, x in enumerate(kk)}
    bnd = [sum(1 << idx[f] for f in combinations(x, k + 1)) for x in Bc if len(x) == k + 2]
    zs = cycles(A, k, idx)
    return rank_gf2(zs + bnd) - rank_gf2(bnd)


def certified_rank(fam, glo, ghi, s, t, k):
    """Theorem B1(b): lower confidence bound for the population persistent Betti number beta_k^{s -> t} (s >= t),
    rank H_k({g_lo > s}) -> H_k({g_hi > t}); levels s, t on the nu scale."""
    return persistent_rank_pair(fam, glo, s, ghi, t, k)


def possible_rank(fam, glo, ghi, s, t, k):
    """Theorem B1(c): upper bound rank H_k({g_hi > s}) -> H_k({g_lo > t}); needs {g_hi > s} inside {g_lo > t}."""
    A = ghi > s
    Bm = glo > t
    if np.any(A & ~Bm):
        return None
    return persistent_rank_pair(fam, ghi, s, glo, t, k)


def window_of(fam, nu, face):
    """(nu_out, nu_in) of T1's window for the complex given by the boolean mask face (sizes 2..m)."""
    nin = min(nu[j] for j in range(fam.N) if face[j] and fam.size[j] >= 2)
    mnf = [nu[j] for j in range(fam.N) if not face[j] and fam.size[j] >= 2 and all(face[f] for f in fam.facets[j])]
    return max(mnf + [0.0]), nin


def spanning(code_bars, dim, lo, hi):
    """Number of bars of dimension dim alive on the whole log-level interval [lo, hi] (birth >= hi, death <= lo)."""
    return sum(1 for b, d in bars(code_bars, dim) if b >= hi - 1e-12 and d <= lo + 1e-12)


# =============================================================== the checks
if __name__ == "__main__":
    import time

    T0 = time.time()
    c, C = 0.2, 20.0  # floor and cap of the log scale (note, Definition 1.4)
    rng = np.random.default_rng(20261204)

    # ------------------------------------------------------------------ models used throughout
    r0 = np.random.default_rng(1)
    ring_c = (np.arange(8) + r0.uniform(-0.15, 0.15, 8)) / 8
    ring_l = r0.uniform(0.2, 0.33, 8)
    fam_ring = Family(8, 3)
    ring_mem = ring_member(360, ring_c, ring_l)
    t16 = np.array([[(i + 0.5) / 4, (j + 0.5) / 4] for i in range(4) for j in range(4)])
    fam_tor = Family(16, 4)
    tor_mem = torus_member(60, t16, 0.22)
    IVS = [(0.582, 0.608), (0.022, 0.654), (0.614, 0.673), (0.555, 0.882)]
    fam4 = Family(4, 3)
    iv_mem = interval_member(1000, IVS)

    # ------------------------------------------------------------------ B1 deterministic sandwich and stability
    worst_ratio, viol_half, n_cases, sandwich_ok, rank_ok, rank_tight = 0.0, 0, 0, True, True, 0
    for _trial in range(60):
        n = int(rng.integers(5, 8))
        fam = Family(n, 3)
        nu = np.exp(rng.uniform(np.log(0.05), np.log(30), fam.N))
        nu[rng.random(fam.N) < 0.2] = 0.0
        eta = float(rng.uniform(0.05, 0.8))
        nu2 = nu * np.exp(rng.uniform(-eta, eta, fam.N))  # |log nu2 - log nu| <= eta; zeros stay zero
        g, g2 = fam.entry(nu), fam.entry(nu2)
        e_sup = float(np.max(np.abs(phi(g2, c, C) - phi(g, c, C))))
        sandwich_ok &= e_sup <= eta + 1e-12
        D1, D2 = barcode(fam, g, c, C, top=1), barcode(fam, g2, c, C, top=1)
        for k in (0, 1):
            dB = bottleneck(bars(D1, k), bars(D2, k))
            n_cases += 1
            worst_ratio = max(worst_ratio, dB / eta)
            viol_half += dB > eta / 2 + 1e-12
        # persistent-rank sandwich at random levels (log scale)
        v, v2 = phi(g, c, C), phi(g2, c, C)
        for _ in range(4):
            s = float(rng.uniform(np.log(c), np.log(C)))
            t = float(rng.uniform(np.log(c), s))
            for k in (0, 1):
                mid = persistent_rank(fam, v, s, t, k)
                low = persistent_rank_pair(fam, v2, s + eta, v2, t - eta, k)
                rank_ok &= low <= mid
                if s - eta >= t + eta:
                    up = persistent_rank_pair(fam, v2, s - eta, v2, t + eta, k)
                    rank_ok &= mid <= up
                    rank_tight += low == mid == up
    report("B1a Lemma S: |phi(g') - phi(g)| <= eta when |log nu' - log nu| <= eta (60 random filtrations)",
           sandwich_ok, "sup error never exceeded eta")
    report("B1b Theorem B1(b,c): rank sandwich low <= population rank <= up at shifted levels", rank_ok,
           f"all cases; low = mid = up in {rank_tight} of them")
    report("B1c Corollary B1': bottleneck <= eta (stability); control: eta/2 fails somewhere",
           worst_ratio <= 1 + 1e-9 and viol_half > 0,
           f"max d_B/eta = {worst_ratio:.3f} over {n_cases} diagrams; d_B > eta/2 in {viol_half}")

    # ------------------------------------------------------------------ B2 finite-sample KL box, i.i.d. bins
    def kl_box(fam, X, alpha):
        T = len(X)
        cnt_ = word_counts(X, fam)
        qlo, qhi = kl_interval(cnt_, T, alpha / fam.N)
        return box_from_q(fam, qlo, qhi, cnt_ / T)

    def inside(glo, ghi, g):
        tol = 1e-9
        return bool(np.all((glo <= g * (1 + tol) + 1e-15) & (g <= ghi * (1 + tol) + 1e-15)))

    for name, fam, mem, eps, dl, T in [("ring of 8 arcs, eps 0.01, dropout 0.5", fam_ring, ring_mem, 0.01, 0.5, 20000),
                                       ("four intervals, dropout 0.3", fam4, iv_mem, 0.0, 0.3, 20000)]:
        M = Model(mem, eps, dl)
        g = fam.entry(fam.nu(M.population_q(fam)))
        miss, plug_in, miss_ctrl, R = 0, True, 0, 200
        for _ in range(R):
            X = M.iid(T, rng)
            glo, ghi, gh = kl_box(fam, X, 0.05)
            miss += not inside(glo, ghi, g)
            plug_in &= inside(glo, ghi, gh)
            # control: the same box computed as if there were 20x more bins (too narrow)
            cnt_ = word_counts(X, fam)
            qlo, qhi = kl_interval(cnt_, T, 0.05 / fam.N)
            w = np.log(2 / (0.05 / fam.N))
            qlo2, qhi2 = kl_interval(cnt_ * 20, T * 20, 2 / np.exp(w))
            a, b, _ = box_from_q(fam, qlo2, qhi2, cnt_ / T)
            miss_ctrl += not inside(a, b, g)
        report(f"B2 Theorem B2 (KL box, i.i.d. bins), {name}, T = {T}",
               miss <= 0.05 * R and plug_in and miss_ctrl > 0.05 * R,
               f"box missed the population in {miss}/{R} runs (allowed {0.05 * R:.0f}); plug-in always inside: "
               f"{plug_in}; control (box as if 20x the bins) missed {miss_ctrl}/{R}")

    # ------------------------------------------------------------------ B2' empirical Bernstein box, i.i.d. laps
    M = Model(ring_mem, 0.01, 0.5, lap_drop=0.3)
    g = fam_ring.entry(fam_ring.nu(M.population_q(fam_ring)))
    miss, etas_eb, R = 0, [], 30
    for _ in range(R):
        X = M.laps(2222, ring_path(360, 4, 90), rng)
        glo, ghi, gh = eb_box(fam_ring, lap_word_counts(X, fam_ring, 90), 90.0, 0.05)
        miss += not inside(glo, ghi, g)
        etas_eb.append(uniform_eta(glo, ghi, gh, c, C))
    report("B2' Theorem B2' (empirical Bernstein box, i.i.d. laps), ring, 2222 laps of 90 bins (T = 199980)",
           miss <= 0.05 * R,
           f"missed {miss}/{R}; median uniform eta {np.median(etas_eb):.3f} (max possible log(C/c) = "
           f"{np.log(C / c):.3f}): valid but very conservative")

    # ------------------------------------------------------------------ B3 lap bootstrap, dependent bins
    alpha = 0.1

    def coverage(fam, M, n_laps, path, L, R, B=300, bin_control=False):
        nut = fam.nu(M.population_q(fam))
        pos = fam.size >= 2
        hit_lap = hit_bin = 0
        etas = []
        for _ in range(R):
            X = M.laps(n_laps, path, rng)
            LC = lap_word_counts(X, fam, L)
            eta, nuh = bootstrap_band(fam, LC, np.full(n_laps, float(L)), alpha, c, C, B=B, rng=rng)
            dev = np.abs(phi(nuh[pos], c, C) - phi(nut[pos], c, C)).max()
            hit_lap += dev <= eta
            etas.append(eta)
            if bin_control:
                Wc, pr = word_units(X, fam)
                eb, _ = bootstrap_band(fam, Wc, np.ones(len(pr)), alpha, c, C, B=B, rng=rng, unit_prob=pr, draws=len(X))
                hit_bin += dev <= eb
        return hit_lap / R, hit_bin / R, float(np.median(etas))

    M = Model(ring_mem, 0.01, 0.5, lap_drop=0.3)
    cov, _, eta_med = coverage(fam_ring, M, 444, ring_path(360, 4, 90), 90, 300)
    lo95, hi95 = wilson(cov * 300, 300)
    report("B3a Prop. B3 lap bootstrap, ring laps (90 bins, whole-lap dropout 0.3, bin dropout 0.5, eps 0.01)",
           cov >= 1 - 2 * alpha,
           f"coverage {cov:.3f} (95% CI {lo95:.2f}-{hi95:.2f}, 300 runs) at nominal {1 - alpha:.2f}, tolerance "
           f">= {1 - 2 * alpha:.2f}; median eta {eta_med:.3f}")
    M = Model(ring_mem, 0.01, 0.5, lap_drop=0.5)
    cov, cov_bin, eta_med = coverage(fam_ring, M, 666, ring_path(360, 1, 60), 60, 300, bin_control=True)
    lo95, hi95 = wilson(cov * 300, 300)
    report("B3b same, slow runs over 1/6 of the ring (60 bins), whole-lap dropout 0.5; control: bin bootstrap",
           cov >= 1 - 2 * alpha and cov_bin < 1 - 2 * alpha and cov_bin <= cov - 0.15,
           f"lap bootstrap coverage {cov:.3f} (95% CI {lo95:.2f}-{hi95:.2f}, 300 runs); bin bootstrap {cov_bin:.3f} "
           f"(ignores dependence); median eta {eta_med:.3f}")
    M = Model(tor_mem, 0.005, 0.5, lap_drop=0.3)
    cov, _, eta_med = coverage(fam_tor, M, 1000, torus_path(60, 40), 40, 40, B=200)
    lo95, hi95 = wilson(cov * 40, 40)
    report("B3c same on the torus (16 discs, m = 4), straight runs of 40 bins, eps 0.005, dropout 0.5 + lap 0.3",
           cov >= 1 - 2 * alpha,
           f"coverage {cov:.2f} (95% CI {lo95:.2f}-{hi95:.2f}) over 40 runs; median eta {eta_med:.3f} (near the "
           f"maximum {np.log(C / c):.3f}: the uniform band is nearly vacuous here)")

    # ------------------------------------------------------------------ B4 window reading with T1
    for name, fam, mem, eps, dl, T, want in [
        ("ring (8 equal arcs of length 0.3)", fam_ring, ring_member(360, np.arange(8) / 8, [0.3] * 8), 0.01, 0.5,
         100000, {1: 1}),
        ("torus (16 discs)", fam_tor, tor_mem, 0.005, 0.5, 500000, {1: 2, 2: 1}),
    ]:
        M = Model(mem, eps, dl)
        nu = fam.nu(M.population_q(fam))
        g = fam.entry(nu)
        face = Model(mem).population_q(fam) > 0  # the nerve Delta (sets with mu(U_sigma) > 0)
        nout, nin = window_of(fam, nu, face)
        lo_w, hi_w = np.log(max(nout, c)), np.log(nin)  # window on the clipped scale
        D = barcode(fam, g, c, C)
        pop = {k: spanning(D, k, lo_w + 1e-9, hi_w - 1e-9) for k in want}
        lo_r = max(nout, 1e-3)
        t, s = lo_r * (nin / lo_r) ** (1 / 3), lo_r * (nin / lo_r) ** (2 / 3)  # inner third of the window
        X = M.iid(T, rng)
        glo, ghi, gh = kl_box(fam, X, 0.05)
        cert = {k: certified_rank(fam, glo, ghi, s, t, k) for k in want}
        poss = {k: possible_rank(fam, glo, ghi, s, t, k) for k in want}
        report(f"B4 Theorem B4 + T1, {name}: population bars across the window = beta_k(R); data bounds pin it",
               pop == want and cert == want and poss == want,
               f"window ({nout:.3f}, {nin:.3f}); population spanning {pop}; certified (lower) {cert}, "
               f"possible (upper) {poss} on [{t:.3f}, {s:.3f}], KL box, T = {T}")

    # ------------------------------------------------------------------ B5 certified is not true
    M = Model(iv_mem, 0.0, 0.3)
    nu4 = fam4.nu(M.population_q(fam4))
    g4 = fam4.entry(nu4)
    D4 = barcode(fam4, g4, c, C)
    h1 = [(float(np.exp(d)), float(np.exp(b))) for b, d in bars(D4, 1)]
    face4 = Model(iv_mem).population_q(fam4) > 0
    nout4, nin4 = window_of(fam4, nu4, face4)
    X = M.iid(1000000, rng)
    glo, ghi, gh = kl_box(fam4, X, 0.05)
    eta4 = uniform_eta(glo, ghi, gh, c, C)
    cert4 = certified_rank(fam4, glo, ghi, 0.95, 0.55, 1)
    poss4 = possible_rank(fam4, glo, ghi, 0.95, 0.55, 1)
    inwin = persistent_rank(fam4, g4, 0.45, 0.25, 1)
    report("B5a Prop. P5: four intervals on a line; the false H1 bar is certified and lies outside the window",
           len(h1) == 1 and abs(h1[0][0] - 0.479) < 5e-4 and abs(h1[0][1] - 1.073) < 5e-4 and cert4 == 1
           and poss4 == 1 and nout4 == 0.0 and abs(nin4 - 0.479) < 5e-4 and inwin == 0,
           f"population H1 bars {[(round(a, 3), round(b, 3)) for a, b in h1]}; window ({nout4:.3f}, {nin4:.3f}); "
           f"population rank inside the window 0.45 -> 0.25: {inwin}; data (T = 1000000, dropout 0.3): eta = "
           f"{eta4:.3f}, certified rank 0.95 -> 0.55 = {cert4}, possible = {poss4}")
    M = Model(tor_mem, 0.0, 0.5)
    gt = fam_tor.entry(fam_tor.nu(M.population_q(fam_tor)))
    Dt = barcode(fam_tor, gt, c, C)
    n_false = sum(1 for b, d in bars(Dt, 1) if np.exp(b) > 1.5 and 0.5 < np.exp(d) < 0.8)
    X = M.iid(200000, rng)
    glo, ghi, gh = kl_box(fam_tor, X, 0.05)
    cert_t = certified_rank(fam_tor, glo, ghi, 1.6, 1.0, 1)
    pop_t = persistent_rank(fam_tor, gt, 1.6, 1.0, 1)
    report("B5b torus, 16 discs: thin diagonal overlaps give certified false loops above the window",
           n_false >= 1 and cert_t == pop_t == 2 + n_false,
           f"{n_false} population H1 bars die at the diagonal level (~0.66); population rank 1.6 -> 1.0 = {pop_t}, "
           f"certified = {cert_t}, true beta_1 = 2")

    # ------------------------------------------------------------------ B6 dropout
    same = True
    for fam, mem in [(fam_ring, ring_mem), (fam_tor, tor_mem)]:
        g0 = fam.entry(fam.nu(Model(mem, 0.0, 0.0).population_q(fam)))
        g7 = fam.entry(fam.nu(Model(mem, 0.0, 0.7).population_q(fam)))
        ga = fam.entry(fam.nu(Model(mem, 0.01, 0.5).population_q(fam)))
        gb = fam.entry(fam.nu(Model(mem, 0.02, 0.0).population_q(fam)))
        same &= np.allclose(g0, g7, rtol=1e-10, atol=0) and np.allclose(ga, gb, rtol=1e-10, atol=0)
    etas = {}
    for dl in (0.0, 0.7):
        M = Model(ring_mem, 0.01 * (1 - dl), dl)  # same ratios for both (P3'): eps/(1 - delta) = 0.01
        etas[dl] = np.mean([uniform_eta(*kl_box(fam_ring, M.iid(50000, rng), 0.05), c, C) for _ in range(5)])
    report("B6 P3: population barcode unchanged by dropout (also P3'); the band widens",
           same and etas[0.7] > etas[0.0],
           f"entry levels identical for delta 0 vs 0.7 and (0.01, 0.5) vs (0.02, 0) on ring and torus: {same}; "
           f"mean KL eta at T = 50000: {etas[0.0]:.3f} (no dropout) vs {etas[0.7]:.3f} (dropout 0.7)")

    # ------------------------------------------------------------------ B7 worked examples
    fam3 = Family(3, 3)
    arcs = ring_member(360, [75 / 360, 195 / 360, 315 / 360], [150 / 360] * 3)
    nu3 = fam3.nu(Model(arcs).population_q(fam3))
    g3 = fam3.entry(nu3)
    D3 = barcode(fam3, g3, c, C)
    b1 = bars(D3, 1)
    report("B7a worked example 1 (three head-direction arcs): nu_12 = 0.48, nu_123 = 0, H1 bar [c, 0.48)",
           abs(nu3[fam3.index[(0, 1)]] - 0.48) < 1e-12 and nu3[fam3.index[(0, 1, 2)]] == 0 and len(b1) == 1
           and abs(np.exp(b1[0][0]) - 0.48) < 1e-12 and abs(b1[0][0] - b1[0][1] - np.log(0.48 / c)) < 1e-12,
           f"bars {[(round(float(np.exp(d)), 3), round(float(np.exp(b)), 3)) for b, d in b1]}, log-length "
           f"{b1[0][0] - b1[0][1]:.3f}")
    print(f"     worked example 2 numbers: four-interval eta (T = 1000000, dropout 0.3, alpha 0.05) = {eta4:.3f}; "
          f"false bar log-length = {np.log(1.073 / 0.479):.3f}; certified when eta < {np.log(1.073 / 0.479) / 2:.3f}")

    print(f"\n({time.time() - T0:.0f} s)")
    print("ALL PASS" if not FAILED else f"SOME FAILED: {FAILED}")
    sys.exit(1 if FAILED else 0)
