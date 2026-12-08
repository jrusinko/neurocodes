"""Loop counts with confidence for the co-firing barcode: both options of ``docs/theory/barcode-band.md`` (T4).

The report shows two ways of saying how many loops of the co-firing barcode are real (Joe's decision of
7 December 2026: show both until the mathematics of each is better understood):

1. **Exact counts** (Theorem B2 with Theorem B1): Chernoff (KL) intervals for every co-firing frequency, joined by a
   union bound into a box that holds for every group of cells at once with probability at least ``level``. From the
   box, for two thresholds ``s > t``, a *certified* count (at least this many loops of the population barcode live
   from ``s`` down to ``t``) and a *possible* count (at most this many). Exact at any recording length **if time
   bins are independent**; binned spike trains are not (smoothing, laps), so here the counts are optimistic.
2. **Lap bootstrap** (Proposition B3): resample laps (or blocks of time) with replacement; the ``level`` quantile of
   the largest change of any log-ratio is a uniform band half-width ``eta``. It allows for dependence within a lap
   and is approximate (asymptotic; coverage 0.86-0.91 at nominal 0.90 on simulated rings). The same certified and
   possible counts are computed from the band's box, and every bar longer than ``2 eta`` (log scale) is matched to a
   population bar (Corollary B1').

Both are computed for the filtration the note covers, **not** for the lift barcode drawn in the map figure: the
co-firing ratio ``nu_rho = q_rho / e_rho`` of every group of up to ``max_size = 3`` cells (W8's facet ratio; for a
pair, ``q_ij / (p_i p_j)``), counted over all analysed bins, entry level ``g(sigma) = min`` of ``nu`` over the
subgroups of ``sigma``, on the log scale clipped to ``[c, C] = [0.2, 20]``. With groups of three cells the complex
is the co-firing complex of T1, so loops (H1) are counted as in the nerve, not in a flag complex.

Every statement here is **provisional**: the note's proofs are informal and not yet independently reviewed, and a
certified loop is a loop of the recorded population, which need not be a loop of the stimulus space (Proposition P5;
Theorem B4 needs the thresholds to lie in T1's window, which the barcode does not show).

The computations follow the reference code ``docs/theory/barcode_band_checks.py``; ``tests/test_report_bands.py``
compares them on random data.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from ..threshold import persistence_diagram

FLOOR, CAP = 0.2, 20.0  # the note's c and C (Definition 1.4)


# --------------------------------------------------------------------------- groups of cells and their ratios
class Family:
    """All groups of 1..m of the n cells, sorted by size, with index arrays for ratios and entry levels."""

    def __init__(self, n: int, m: int = 3):
        self.n, self.m = n, m
        self.sets = [s for k in range(1, m + 1) for s in combinations(range(n), k)]
        self.index = {s: j for j, s in enumerate(self.sets)}
        self.N = len(self.sets)
        self.size = np.array([len(s) for s in self.sets])
        self.groups = {}  # size k >= 2 -> (ids, singletons {i}, complements rho - {i}), each (n_k, k)
        self.facets = {}  # size k >= 2 -> (ids, facet ids (n_k, k))
        for k in range(2, m + 1):
            ids = np.flatnonzero(self.size == k)
            sing = np.array([[self.index[(i,)] for i in self.sets[j]] for j in ids])
            sub = np.array([[self.index[tuple(x for x in self.sets[j] if x != i)] for i in self.sets[j]] for j in ids])
            self.groups[k] = (ids, sing, sub)
            self.facets[k] = (ids, sub)

    def nu(self, q: np.ndarray) -> np.ndarray:
        """Ratio ``nu_rho = q_rho / e_rho`` for every group of size >= 2 (NaN for single cells; 0 when e = 0)."""
        q = np.asarray(q, float)
        out = np.full(q.shape, np.nan)
        for ids, sing, sub in self.groups.values():
            e = (q[..., sing] * q[..., sub]).mean(-1)
            with np.errstate(divide="ignore", invalid="ignore"):
                out[..., ids] = np.where(e > 0, q[..., ids] / np.where(e > 0, e, 1.0), 0.0)
        return out

    def entry(self, nu: np.ndarray) -> np.ndarray:
        """Entry level ``g(sigma) = min nu`` over subgroups of size >= 2; single cells: +inf (Definition 1.2)."""
        g = np.where(self.size == 1, np.inf, np.asarray(nu, float))
        for ids, sub in self.facets.values():  # sizes in increasing order, so facets are final when used
            if len(ids) and self.size[ids[0]] > 2:
                g[ids] = np.minimum(g[ids], g[sub].min(axis=1))
        return g

    def flag_entry(self, pair_vals: np.ndarray) -> np.ndarray:
        """Flag entry level (note, Definition 10.3): ``g(sigma) = min`` of a pair score over the pairs in ``sigma``.

        ``pair_vals`` lists the pairs in the order of ``combinations(range(n), 2)``; single cells get +inf.
        """
        g = np.full(self.N, np.inf)
        g[self.size == 2] = np.asarray(pair_vals, float)
        for k, (ids, sub) in self.facets.items():
            if k > 2 and len(ids):
                g[ids] = g[sub].min(axis=1)  # the facets of a triple are its pairs; larger sets use their facets
        return g

    def nu_box(self, qlo: np.ndarray, qhi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Box for every ratio from boxes for every frequency (interval arithmetic, Theorem B2 step 3)."""
        lo = np.full(self.N, np.nan)
        hi = np.full(self.N, np.nan)
        for ids, sing, sub in self.groups.values():
            elo = (qlo[sing] * qlo[sub]).mean(-1)
            ehi = (qhi[sing] * qhi[sub]).mean(-1)
            with np.errstate(divide="ignore", invalid="ignore"):
                lo[ids] = np.where(ehi > 0, qlo[ids] / np.where(ehi > 0, ehi, 1), 0.0)
                hi[ids] = np.where(elo > 0, qhi[ids] / np.where(elo > 0, elo, 1), np.inf)
        return lo, hi


def unit_counts(active: np.ndarray, units: np.ndarray, fam: Family) -> tuple[np.ndarray, np.ndarray]:
    """Co-firing counts ``O_rho`` of every group in every resampling unit (lap or block): ``(U, N)`` and lengths."""
    A = np.asarray(active, dtype=np.float32)
    labels = np.unique(units)
    C = np.zeros((len(labels), fam.N))
    lens = np.zeros(len(labels))
    pairs = np.array([s for s in fam.sets if len(s) == 2], dtype=int).reshape(-1, 2)
    triples = np.array([s for s in fam.sets if len(s) == 3], dtype=int).reshape(-1, 3)
    i1 = fam.size == 1
    i2 = fam.size == 2
    i3 = fam.size == 3
    for u, lab in enumerate(labels):
        a = A[units == lab]
        lens[u] = len(a)
        C[u, i1] = a.sum(0)
        P = a.T @ a
        if len(pairs):
            C[u, i2] = P[pairs[:, 0], pairs[:, 1]]
        if len(triples):
            T3 = np.einsum("ti,tj,tk->ijk", a, a, a, optimize=True) if fam.n <= 40 else None
            if T3 is None:
                T3 = np.stack([(a * a[:, [i]]).T @ a for i in range(fam.n)])
            C[u, i3] = T3[triples[:, 0], triples[:, 1], triples[:, 2]]
    return C, lens


# --------------------------------------------------------------------------- the two boxes
def phi(x, c: float = FLOOR, C: float = CAP):
    """The note's log scale, clipped to ``[log c, log C]`` (Definition 1.4)."""
    return np.log(np.clip(x, c, C))


def _kl(a, q):
    a = np.clip(a, 1e-300, 1 - 1e-16)
    q = np.clip(q, 1e-300, 1 - 1e-16)
    return a * np.log(a / q) + (1 - a) * np.log((1 - a) / (1 - q))


def kl_interval(counts: np.ndarray, T: int, level: float) -> tuple[np.ndarray, np.ndarray]:
    """``{q : T KL(q_hat || q) <= log(2 / level)}`` for each count (Theorem B2, one set; ``level`` is that set's share)."""
    qh = np.asarray(counts, float) / T
    t = np.log(2.0 / level) / T
    a, b = np.zeros_like(qh), qh.copy()
    for _ in range(80):
        mid = (a + b) / 2
        bad = _kl(qh, mid) > t
        a, b = np.where(bad, mid, a), np.where(bad, b, mid)
    lo = np.where(qh > 0, a, 0.0)
    a, b = qh.copy(), np.ones_like(qh)
    for _ in range(80):
        mid = (a + b) / 2
        bad = _kl(qh, mid) > t
        b, a = np.where(bad, mid, b), np.where(bad, a, mid)
    hi = np.where(qh < 1, b, 1.0)
    return lo, hi


def kl_box(fam: Family, counts: np.ndarray, T: int, alpha: float) -> tuple[np.ndarray, np.ndarray]:
    """Theorem B2: box ``(g_lo, g_hi)`` for every entry level, simultaneous at level ``1 - alpha`` (i.i.d. bins)."""
    qlo, qhi = kl_interval(counts, T, alpha / fam.N)
    lo, hi = fam.nu_box(qlo, qhi)
    return fam.entry(lo), fam.entry(hi)


def bootstrap_eta(fam: Family, C: np.ndarray, lens: np.ndarray, alpha: float, B: int, rng) -> float:
    """Proposition B3: ``1 - alpha`` quantile of ``max_rho |phi(nu*_rho) - phi(nu_hat_rho)|`` over unit resamples."""
    U = len(C)
    nu_hat = fam.nu(C.sum(0) / lens.sum())
    pos = fam.size >= 2
    W = rng.multinomial(U, np.full(U, 1.0 / U), size=B).astype(float)
    nus = fam.nu((W @ C) / (W @ lens)[:, None])
    dev = np.abs(phi(nus[:, pos]) - phi(nu_hat[pos])).max(1)
    return float(np.quantile(dev, 1 - alpha))


# --------------------------------------------------------------------------- barcode and ranks
def _filtration(fam: Family, vals: np.ndarray, floor: float) -> dict:
    """Simplices with value above the floor (vertices at the cap and above): sets entering at the floor are left out,
    so classes alive at the floor are reported as essential."""
    top = np.log(CAP) + 1.0
    return {s: (top if fam.size[j] == 1 else float(vals[j])) for j, s in enumerate(fam.sets) if vals[j] > floor}


def barcode(fam: Family, g: np.ndarray, bar_floor: float = FLOOR) -> list[tuple[int, float, float]]:
    """Bars ``(dim, birth, death)`` of the superlevel filtration of ``phi(g)`` down to ``bar_floor`` (ratio scale);
    death ``log bar_floor`` = alive at the floor."""
    floor = np.log(bar_floor)
    v = phi(g)
    v[fam.size == 1] = np.log(CAP)
    pairs = persistence_diagram(_filtration(fam, v, floor), theta_min=floor, max_dim=fam.m - 2)
    return [(p.dim, min(p.birth, np.log(CAP)), p.death) for p in pairs if min(p.birth, np.log(CAP)) > p.death]


def rank_between(fam: Family, a_vals: np.ndarray, s: float, b_vals: np.ndarray, t: float, k: int = 1) -> int:
    """Rank of ``H_k({a > s}) -> H_k({b > t})`` over GF(2), for ``{a > s}`` inside ``{b > t}`` (log-scale values).

    Computed as a two-step filtration (``{a > s}`` at level 2, the rest of ``{b > t}`` at level 1): the rank is the
    number of k-classes born at level 2 that are still alive at level 1.
    """
    A = (a_vals > s) | (fam.size == 1)
    Bm = (b_vals > t) | (fam.size == 1)
    if np.any(A & ~Bm):
        raise ValueError("the first complex is not inside the second")
    filt = {s_: (2.0 if A[j] else 1.0) for j, s_ in enumerate(fam.sets) if Bm[j]}
    pairs = persistence_diagram(filt, theta_min=0.0, max_dim=k)
    return sum(1 for p in pairs if p.dim == k and p.birth == 2.0 and p.essential)


def counts_between(fam: Family, lo: np.ndarray, hi: np.ndarray, s: float, t: float, k: int = 1):
    """(certified, possible) counts of Definition 1.6 on the log scale; possible is None when it is undefined."""
    cert = rank_between(fam, lo, s, hi, t, k)
    if np.any((hi > s) & ~(lo > t) & (fam.size > 1)):
        return cert, None
    return cert, rank_between(fam, hi, s, lo, t, k)


def _matched(b: float, d: float, eta: float) -> list | None:
    """Corollary B1': a bar longer than ``2 eta`` is matched to a population bar alive at least from ``b - eta`` down
    to ``d + eta``; returned on the ratio scale ``[from, to]``, or None for a shorter bar."""
    if not (np.isfinite(eta) and b - d > 2 * eta):
        return None
    return [float(np.exp(b - eta)), float(np.exp(d + eta))]


# --------------------------------------------------------------------------- one call for the report
@dataclass
class LoopBands:
    """Both loop-count options for one run (JSON-able through ``as_dict``)."""

    status: str  # ok | skipped
    reason: str = ""
    n_cells: int = 0
    n_bins: int = 0
    n_units: int = 0
    unit: str = "lap"
    level: float = 0.95
    max_size: int = 3
    floor: float = FLOOR
    cap: float = CAP
    resamples: int = 0
    kl_eta: float = float("nan")  # uniform half-width implied by the KL box (Corollary B1')
    boot_eta: float = float("nan")  # lap-bootstrap half-width
    h1_bars: list = field(default_factory=list)  # [[birth, death]] on the log scale, longest first
    intervals: list = field(default_factory=list)  # per examined bar: levels and both pairs of counts
    score: str = "ratio"  # ratio: W8's nu, groups <= 3 cells (Sections 1-5); lift: the map's lap-conditioned lift (10)
    bar_floor: float = FLOOR  # the barcode stops here (ratio scale): c for nu, 1 (log-lift 0) for the map's lift
    prior: float = 0.0  # lift only: the report's prior; the bands are for the prior-free score
    prior_gap: float = float("nan")  # lift only: max over pairs above the floor of prior / min(N, E) (Lemma, 10.4)
    lap_max: int = 0  # lift only: longest unit in bins (L_max of Theorem B6)
    never_cofire_above_floor: int = 0  # lift only: pairs with no co-firing that the report's prior lifts above the floor

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def loop_bands(
    active: np.ndarray,
    units: np.ndarray,
    level: float = 0.95,
    resamples: int = 400,
    max_cells: int = 60,
    n_bars: int = 3,
    unit: str = "lap",
    seed: int = 0,
) -> LoopBands:
    """Both options of the theory note for one binary code ``active`` (bins x cells) with resampling ``units``.

    For each of the ``n_bars`` longest H1 bars of the estimated barcode, the levels ``s > t`` are the inner third of
    the bar on the log scale (as in the note's check B4), and both options give (certified, possible) counts of the
    loops of the population barcode alive from ``s`` down to ``t``.
    """
    A = np.asarray(active) > 0
    keep = A.sum(0) > 0
    A = A[:, keep]
    n, T = A.shape[1], A.shape[0]
    units = np.asarray(units)
    base = dict(n_cells=n, n_bins=T, n_units=int(len(np.unique(units))), unit=unit, level=level)
    if n < 3:
        return LoopBands("skipped", f"only {n} active cells", **base)
    if n > max_cells:
        return LoopBands(
            "skipped", f"{n} cells; the bands are computed up to {max_cells} (option band_max_cells)", **base
        )
    if base["n_units"] < 2:
        return LoopBands("skipped", f"one {unit} only; the bootstrap needs several", **base)
    alpha = 1 - level
    fam = Family(n, 3)
    C, lens = unit_counts(A, units, fam)
    counts = C.sum(0)
    g_hat = fam.entry(fam.nu(counts / T))
    bars = barcode(fam, g_hat)
    h1 = sorted([(float(b), float(d)) for k, b, d in bars if k == 1], key=lambda x: -(x[0] - x[1]))

    glo, ghi = kl_box(fam, counts, T, alpha)
    v_hat, v_lo, v_hi = phi(g_hat), phi(glo), phi(ghi)
    multi = fam.size > 1
    kl_eta = float(np.max(np.maximum(v_hi - v_hat, v_hat - v_lo)[multi]))
    eta = bootstrap_eta(fam, C, lens, alpha, resamples, np.random.default_rng(seed))
    lo_b = np.clip(v_hat - eta, np.log(FLOOR), np.log(CAP))
    hi_b = np.clip(v_hat + eta, np.log(FLOOR), np.log(CAP))

    rows = []
    for b, d in h1[:n_bars]:
        s, t = b - (b - d) / 3, d + (b - d) / 3
        kc, kp = counts_between(fam, v_lo, v_hi, s, t)
        bc, bp = counts_between(fam, lo_b, hi_b, s, t)
        rows.append(dict(birth=b, death=d, log_length=b - d, s=s, t=t, s_ratio=float(np.exp(s)),
                         t_ratio=float(np.exp(t)), kl_certified=kc, kl_possible=kp, boot_certified=bc,
                         boot_possible=bp, longer_than_boot_band=bool(b - d > 2 * eta),
                         kl_matched=_matched(b, d, kl_eta), boot_matched=_matched(b, d, eta)))  # fmt: skip
    return LoopBands(
        "ok", **base, resamples=resamples, kl_eta=kl_eta, boot_eta=eta,
        h1_bars=[[b, d] for b, d in h1], intervals=rows,
    )  # fmt: skip


# --------------------------------------------------------------------------- the map's own score (note, Section 10)
def lap_pair_sums(active: np.ndarray, units: np.ndarray) -> tuple[np.ndarray, ...]:
    """Per-unit sums of the lap-conditioned lift for every pair ``i < j`` (note, Definition 10.1).

    Returns ``(Y1, Y2, Y3, Y4)``, each ``(units, pairs)``: ``N_ij 1_B``, ``N_i 1_B``, ``N_j 1_B`` and ``n 1_B``, where
    ``B`` = both cells active at least once in the unit and ``n`` is its length in bins.
    """
    A = np.asarray(active, dtype=np.float32)
    units = np.asarray(units)
    n = A.shape[1]
    Ii, Jj = np.triu_indices(n, 1)
    labels = np.unique(units)
    Y = np.zeros((4, len(labels), len(Ii)))
    for u, lab in enumerate(labels):
        a = A[units == lab]
        s_ = a.sum(0)
        B = (s_[Ii] > 0) & (s_[Jj] > 0)
        co = (a.T @ a)[Ii, Jj]
        Y[0, u], Y[1, u], Y[2, u], Y[3, u] = co * B, s_[Ii] * B, s_[Jj] * B, len(a) * B
    return tuple(Y)


def _lift(a, b, c, d):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b * c > 0, a * d / np.where(b * c > 0, b * c, 1), 0.0)


def lift_from_sums(Y) -> np.ndarray:
    """Prior-free lap-conditioned lift ``lambda_hat`` of every pair (0 when a denominator is 0)."""
    return _lift(*(y.sum(0) for y in Y))


def lap_lift_box(Y, lap_max: int, alpha: float) -> tuple[np.ndarray, np.ndarray]:
    """Theorem B6: box for the lift of every pair at once, level ``1 - alpha``, from i.i.d. units of length <= lap_max.

    Each of the four per-unit quantities, divided by ``lap_max``, lies in [0, 1]; a KL (Hoeffding) interval for each
    mean at level ``alpha / (4 P)``, then monotonicity of ``lambda`` in the four means.
    """
    Ys = [y / lap_max for y in Y]
    U, P = Ys[0].shape
    lev = alpha / (4 * P)
    (l1, h1), (l2, h2), (l3, h3), (l4, h4) = (kl_interval(y.mean(0) * U, U, lev) for y in Ys)
    with np.errstate(divide="ignore", invalid="ignore"):
        lo = np.where(h2 * h3 > 0, l1 * l4 / np.where(h2 * h3 > 0, h2 * h3, 1), 0.0)
        hi = np.where(l2 * l3 > 0, h1 * h4 / np.where(l2 * l3 > 0, l2 * l3, 1), np.inf)
    return lo, hi


def lift_bootstrap_eta(Y, alpha: float, B: int, rng) -> float:
    """Proposition B7: ``1 - alpha`` quantile of ``max_pairs |phi(lambda*) - phi(lambda_hat)|`` over unit resamples."""
    U = len(Y[0])
    W = rng.multinomial(U, np.full(U, 1.0 / U), size=B).astype(float)
    ls = _lift(*(W @ y for y in Y))
    dev = np.abs(phi(ls) - phi(lift_from_sums(Y))[None, :]).max(1)
    return float(np.quantile(dev, 1 - alpha))


def lift_bands(
    active: np.ndarray,
    units: np.ndarray,
    prior: float = 1.0,
    bar_floor: float = 1.0,
    level: float = 0.95,
    resamples: int = 400,
    max_cells: int = 60,
    n_bars: int = 3,
    unit: str = "lap",
    seed: int = 0,
) -> LoopBands:
    """Both options for the barcode the map figure draws: the flag complex of the lap-conditioned lift (note, Section 10).

    The bands are computed for the prior-free score ``lambda_hat`` (``prior = 0``) filtered down to the lift
    ``bar_floor`` (the map's floor: 1 = independence; at least the clip ``c = 0.2``); the report's own score (``prior``, default 1) differs from it on each pair by at most
    ``prior / min(N_ij, E_ij)`` (Lemma of 10.4), reported as ``prior_gap``. Exact option: Theorem B6 (i.i.d. units of
    bounded length; valid but uninformative below about 10^4 units, Proposition L). Bootstrap: Proposition B7.
    """
    A = np.asarray(active) > 0
    A = A[:, A.sum(0) > 0]
    n, T = A.shape[1], A.shape[0]
    units = np.asarray(units)
    labels, lens = np.unique(units, return_counts=True)
    base = dict(n_cells=n, n_bins=T, n_units=int(len(labels)), unit=unit, level=level, score="lift", bar_floor=bar_floor,
                prior=prior, max_size=3)  # fmt: skip
    if n < 3:
        return LoopBands("skipped", f"only {n} active cells", **base)
    if n > max_cells:
        return LoopBands("skipped", f"{n} cells; the bands are computed up to {max_cells} (option band_max_cells)", **base)
    if len(labels) < 2:
        return LoopBands("skipped", f"one {unit} only; the bootstrap needs several", **base)
    alpha = 1 - level
    fam = Family(n, 3)
    Y = lap_pair_sums(A, units)
    lam = lift_from_sums(Y)
    g_hat = fam.flag_entry(lam)
    bars = barcode(fam, g_hat, bar_floor=bar_floor)
    h1 = sorted([(float(b), float(d)) for k, b, d in bars if k == 1], key=lambda x: -(x[0] - x[1]))

    N = Y[0].sum(0)
    E = Y[1].sum(0) * Y[2].sum(0) / np.maximum(Y[3].sum(0), 1)
    above = lam > bar_floor
    with np.errstate(divide="ignore"):
        gap = float(np.max(prior / np.minimum(N[above], E[above]))) if above.any() else 0.0
    # pairs that never co-fire: lambda_hat = 0, never in the bands' barcode; the report's prior gives them the score
    # log(prior / (E + prior)), which is above the floor when E < prior (1 / bar_floor - 1)
    never = int(((N == 0) & (np.log(prior / (E + prior)) > np.log(bar_floor))).sum()) if prior > 0 else 0

    lap_max = int(lens.max())
    lo, hi = lap_lift_box(Y, lap_max, alpha)
    v_hat, v_lo, v_hi = phi(g_hat), phi(fam.flag_entry(lo)), phi(fam.flag_entry(hi))
    multi = fam.size > 1
    kl_eta = float(np.max(np.maximum(v_hi - v_hat, v_hat - v_lo)[multi]))
    eta = lift_bootstrap_eta(Y, alpha, resamples, np.random.default_rng(seed))
    lo_b = np.clip(v_hat - eta, np.log(FLOOR), np.log(CAP))
    hi_b = np.clip(v_hat + eta, np.log(FLOOR), np.log(CAP))

    rows = []
    for b, d in h1[:n_bars]:
        s_, t = b - (b - d) / 3, d + (b - d) / 3
        kc, kp = counts_between(fam, v_lo, v_hi, s_, t)
        bc, bp = counts_between(fam, lo_b, hi_b, s_, t)
        rows.append(dict(birth=b, death=d, log_length=b - d, s=s_, t=t, s_ratio=float(np.exp(s_)),
                         t_ratio=float(np.exp(t)), kl_certified=kc, kl_possible=kp, boot_certified=bc,
                         boot_possible=bp, longer_than_boot_band=bool(b - d > 2 * eta),
                         kl_matched=_matched(b, d, kl_eta), boot_matched=_matched(b, d, eta)))  # fmt: skip
    return LoopBands(
        "ok", **base, resamples=resamples, kl_eta=kl_eta, boot_eta=eta, h1_bars=[[b, d] for b, d in h1],
        intervals=rows, prior_gap=gap, lap_max=lap_max, never_cofire_above_floor=never,
    )  # fmt: skip
