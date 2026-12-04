r"""Relation tests whose p-values stay valid when activity is autocorrelated.

:func:`neurocodes.noise.significant_relations` compares the number ``O`` of
bins violating a relation with a Poisson law of mean ``E`` (the number
expected if the cells fired independently).  That treats bins as
independent.  Real activity comes in episodes of many bins, and then the
Poisson p-value is far too small (``docs/theory/checks.py``, check 2).

:func:`relation_tests` scans the same candidates and accepts a relation when
its violation ratio ``kappa = O / E`` is at most ``max_ratio`` *and* a
p-value computed by one of these methods is at most ``alpha``:

``"thinned"``
    Keep every ``s``-th bin, with ``s`` beyond the autocorrelation time of the
    cells involved, and apply the Poisson test to the kept bins.  Level at
    most ``alpha`` when activity is stationary and ``(s-1)``-dependent and the
    spacing is fixed in advance (``docs/theory/calibration.md``, Theorems 10
    and 11; the default data-chosen spacing is checked numerically only).
``"shift"``
    Circularly shift the cells' time series against each other and use the
    shifted violation counts as the null distribution.  Level at most
    ``alpha`` when the cells' series are independent and the shifted cells'
    laws are invariant under rotation, and
    close to it for stationary activity (Theorem 12 and the checks).  Uses
    all the data, and needs no choice of spacing.
``"episodes"``
    Count episodes (runs of consecutive violating bins) instead of bins, and
    compare with the number of episodes expected under independence.  A
    heuristic (Poisson clumping); its calibration is only checked
    numerically.
``"poisson"``
    The original bin-level test, for comparison.  Valid only for
    independent bins.

Each accepted relation is reported with ``kappa``, its p-value, the number of
violation episodes observed and expected (``expected_episodes`` is the number
of independent chances to see a violation, which is what decides whether a
relation is detectable at all), the effective number of independent bins
``n_eff = T / spacing``, and a ``fragile`` flag.

The null hypothesis throughout is that the cells in the relation fire
independently (``kappa = 1``); see the theory note for the exact hypotheses
of each method.  For relations of degree 3 or more the default
``baseline="facets"`` instead compares each factor with the others jointly
(leave-one-out), which keeps "these cells never fire together" detectable
when cells have false positives (theory note, Theorem 14).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .algebra import PseudoMonomial
from .code import NeuralCode
from .noise import _poisson_cdf, scan_relations

METHODS = ("thinned", "episodes", "shift", "poisson")


@dataclass(frozen=True)
class CalibratedRelation:
    pm: PseudoMonomial
    observed: float  # violating bins
    expected: float  # violating bins expected if the cells fired independently
    p_value: float
    method: str
    episodes: int  # violation episodes (runs of violating bins) observed
    expected_episodes: float  # ... and expected under independence
    spacing: int  # bins between (approximately) independent observations
    n_bins: int
    fragile: bool

    @property
    def kappa(self) -> float:
        """Violation ratio O / E (0 for an exact relation, 1 for independent cells)."""
        return self.observed / self.expected if self.expected else float("nan")

    @property
    def n_eff(self) -> float:
        """Effective number of independent bins, T / spacing."""
        return self.n_bins / self.spacing

    def describe(self, labels=None) -> str:
        return self.pm.describe(labels)

    def as_dict(self, labels=None) -> dict:
        return dict(
            relation=self.describe(labels),
            type=self.pm.relation_type,
            kappa=self.kappa,
            p_value=self.p_value,
            method=self.method,
            observed=self.observed,
            expected=self.expected,
            episodes=self.episodes,
            expected_episodes=self.expected_episodes,
            spacing=self.spacing,
            n_eff=self.n_eff,
            fragile=self.fragile,
        )


# --------------------------------------------------------------------- helpers
def autocorrelation_times(active: np.ndarray, rho0: float = 0.1, max_lag: int | None = None) -> np.ndarray:
    """For each cell, the first lag at which its activity's autocorrelation drops to ``rho0`` or below.

    Computed with an FFT on the whole series (lap boundaries are ignored).
    A cell that never changes state gets 1.  Lags are capped at ``max_lag``
    (default ``T // 4``).
    """
    A = np.asarray(active, dtype=float)
    T, n = A.shape
    max_lag = max(1, min(max_lag or T // 4, T - 1))
    X = A - A.mean(axis=0)
    var = (X**2).sum(axis=0)
    size = 1 << int(math.ceil(math.log2(2 * T)))
    F = np.fft.rfft(X, n=size, axis=0)
    ac = np.fft.irfft(F * np.conj(F), n=size, axis=0)[: max_lag + 1]
    out = np.ones(n, dtype=int)
    for i in range(n):
        if var[i] <= 0:
            continue
        r = ac[1:, i] / var[i]
        below = np.flatnonzero(r <= rho0)
        out[i] = int(below[0]) + 1 if len(below) else max_lag
    return out


def _segments_mask(T: int, segments) -> np.ndarray:
    """cont[t] is True when bin t directly follows bin t-1 in the same segment."""
    cont = np.ones(T, dtype=bool)
    cont[0] = False
    if segments is not None:
        seg = np.asarray(segments)
        if len(seg) != T:
            raise ValueError("segments must have one label per bin")
        cont[1:] &= seg[1:] == seg[:-1]
    return cont


def _columns(A: np.ndarray, sigma, tau) -> list[np.ndarray]:
    """The factors x_i (i in sigma) and 1 - x_j (j in tau) as boolean columns."""
    return [A[:, i] for i in sigma] + [~A[:, j] for j in tau]


def _poisson_p(k: float, E: float) -> float:
    """Poisson lower tail P(Poisson(E) <= k), used only where k <= E - 1 (Theorem 10); 1 otherwise."""
    if E <= 0 or k > E - 1:
        return 1.0
    return _poisson_cdf(k, E)


# ------------------------------------------------- exact conditional laws (Theorem 15)
def _log_factorials(n: int) -> np.ndarray:
    return np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, n + 1)))])


def _hyper_pmf(T: int, K: int, n: int, lf: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Support and pmf of |S cap B| for a uniform n-subset S of [T] and a fixed K-subset B."""
    ks = np.arange(max(0, n + K - T), min(K, n) + 1)
    logp = (lf[K] - lf[ks] - lf[K - ks]) + (lf[T - K] - lf[n - ks] - lf[T - K - n + ks]) - (lf[T] - lf[n] - lf[T - n])
    return ks, np.exp(logp)


def hyper_cdf(k: float, T: int, K: int, n: int, lf: np.ndarray | None = None) -> float:
    """P(Hypergeometric <= k): |S cap B| <= k for a uniform n-subset S of [T] and |B| = K (Fisher's exact tail)."""
    lf = _log_factorials(T) if lf is None else lf
    ks, pm = _hyper_pmf(int(T), int(K), int(n), lf)
    return float(min(1.0, pm[ks <= k].sum()))


def intersection_cdf(k: float, T: int, sizes) -> float:
    """P(|S_1 cap ... cap S_d| <= k) for independent uniform subsets of [T] with the given sizes.

    This is the law of the violation count given the margins under i.i.d.
    bins and independent factors (Theorem 10, Step 1).  Computed by the
    recursion of Step 2: |X_{j+1}| given |X_j| = M is hypergeometric.
    """
    sizes = sorted(int(x) for x in sizes)
    T = int(T)
    if sizes[0] == 0:
        return 1.0
    lf = _log_factorials(T)
    dist = np.zeros(sizes[0] + 1)
    dist[sizes[0]] = 1.0
    for n in sizes[1:-1]:
        new = np.zeros(sizes[0] + 1)
        for M in np.flatnonzero(dist > 1e-300):
            ks, pm = _hyper_pmf(T, int(M), n, lf)
            new[ks] += dist[M] * pm
        dist = new
    n = sizes[-1]
    total = 0.0
    for M in np.flatnonzero(dist > 1e-300):
        ks, pm = _hyper_pmf(T, int(M), n, lf)
        total += dist[M] * pm[ks <= k].sum()
    return float(min(1.0, total))


def thinned_p(
    A: np.ndarray, sigma, tau, spacing: int, offset: int = 0, exact: bool = True
) -> tuple[float, float, float]:
    """p-value on every ``spacing``-th bin; returns (p, O_thin, E_thin).

    ``exact``: the exact conditional tail given the margins (Fisher's exact
    test for two factors; Theorem 15), otherwise the Poisson bound of Theorem 10.
    """
    B = A[offset::spacing]
    Tt = len(B)
    if Tt == 0:
        return 1.0, 0.0, 0.0
    cols = _columns(B, sigma, tau)
    k = float(np.logical_and.reduce(cols).sum())
    E = Tt * float(np.prod([c.mean() for c in cols]))
    if exact:
        return intersection_cdf(k, Tt, [int(c.sum()) for c in cols]), k, E
    return _poisson_p(k, E), k, E


def episode_counts(A: np.ndarray, sigma, tau, cont: np.ndarray) -> tuple[int, float]:
    """(observed, expected-under-independence) number of violation episodes.

    An episode starts at bin t when t violates the relation and t-1 does not
    (or t starts a segment).  Under independence of the cells, with each
    cell's own process stationary, the expected number of starts is
    ``T * pi - n_pairs * pi11``, where ``pi11`` is the probability that two
    consecutive bins both violate, a product over cells of their lag-1 joint
    frequencies.
    """
    cols = _columns(A, sigma, tau)
    Y = np.logical_and.reduce(cols)
    starts = Y & ~(cont & np.roll(Y, 1))
    T = len(Y)
    n_pairs = int(cont.sum())
    pi = float(np.prod([c.mean() for c in cols]))
    if n_pairs:
        pi11 = float(np.prod([(c & np.roll(c, 1))[cont].mean() for c in cols]))
    else:
        pi11 = 0.0
    return int(starts.sum()), max(0.0, T * pi - n_pairs * pi11)


def _circ_corr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """c[k] = sum_t a[t] * b[(t + k) % T] for all k."""
    T = len(a)
    return np.rint(np.fft.irfft(np.conj(np.fft.rfft(a)) * np.fft.rfft(b), n=T)).astype(np.int64)


def shift_p(A: np.ndarray, sigma, tau, n_cosets: int = 20, rng=None) -> float:
    """Circular-shift p-value: share of shifted configurations with at most the observed violations.

    The first factor stays fixed and the others are rotated.  With two
    factors all ``T`` rotations are used (the exact randomisation
    distribution).  With more, the middle factors get ``n_cosets`` random
    rotations (plus the identity) and the last factor all ``T`` rotations for
    each, which is still an exact randomisation test (Theorem 12).
    """
    cols = [c.astype(float) for c in _columns(A, sigma, tau)]
    if len(cols) < 2:
        return 1.0
    T = len(cols[0])
    O0 = int(round(float(np.prod(cols, axis=0).sum())))
    if len(cols) == 2:
        vals = _circ_corr(cols[0], cols[1])
        return float(np.mean(vals <= O0))
    rng = np.random.default_rng(rng)
    count, total = 0, 0
    for b in range(n_cosets + 1):
        prod = cols[0].copy()
        for c in cols[1:-1]:
            prod *= c if b == 0 else np.roll(c, int(rng.integers(T)))
        vals = _circ_corr(prod, cols[-1])
        count += int((vals <= O0).sum())
        total += T
    return count / total


# ----------------------------------------------------- leave-one-out baseline
def loo_expected(A: np.ndarray, sigma, tau, weights=None) -> tuple[float, list[float]]:
    """Leave-one-out ("facets") baseline: (mean of lambda_c, [lambda_c]) with lambda_c = p_c * O_rest(c).

    ``O_rest(c)`` counts the bins where every factor except ``c`` holds, and
    ``p_c`` is the frequency of factor ``c``; ``lambda_c`` is the number of
    violations expected if factor ``c`` were independent of the others.  For
    Type-1 relations the mean is the facet baseline of
    ``docs/theory/embedding-dimension.md``; for degree 2 every ``lambda_c``
    equals the independence baseline.  ``weights`` (optional) gives a count
    for each row, so ``A`` can be the distinct words of the data.
    """
    w = np.ones(len(A)) if weights is None else np.asarray(weights, dtype=float)
    T = w.sum()
    cols = _columns(A, sigma, tau)
    lams = []
    for c in range(len(cols)):
        rest = np.logical_and.reduce([cols[j] for j in range(len(cols)) if j != c])
        lams.append(float(w[cols[c]].sum() / T) * float(w[rest].sum()))
    return float(np.mean(lams)), lams


def loo_p(
    A: np.ndarray, sigma, tau, method: str, spacing: int = 1, cont=None, exact: bool = True
) -> tuple[float, float]:
    """Largest over factors c of the p-value for "factor c fires independently of the others".

    Returns (p, expected violation episodes averaged over c).  Valid when at
    least one factor is independent of the rest (calibration.md, Theorem 14).
    ``method`` is "poisson", "thinned" (rows ``0, spacing, 2*spacing, ...``),
    "episodes" or "shift" (factor c rotated against the product of the others).
    """
    T = len(A)
    cont = _segments_mask(T, None) if cont is None else cont
    cols = _columns(A, sigma, tau)
    d = len(cols)
    ps, eeps = [], []
    n_pairs = int(cont.sum())
    for c in range(d):
        rest = np.logical_and.reduce([cols[j] for j in range(d) if j != c])
        z = cols[c]
        Y = rest & z
        q_rest = rest.mean()
        q11 = float((rest & np.roll(rest, 1))[cont].mean()) if n_pairs else 0.0
        z11 = float((z & np.roll(z, 1))[cont].mean()) if n_pairs else 0.0
        eep = max(0.0, T * float(z.mean()) * float(q_rest) - n_pairs * z11 * q11)
        eeps.append(eep)
        if method in ("poisson", "thinned"):
            step = spacing if method == "thinned" else 1
            r, zz = rest[::step], z[::step]
            k = float((r & zz).sum())
            if method == "thinned" and exact:
                ps.append(hyper_cdf(k, len(zz), int(r.sum()), int(zz.sum())))
            else:
                ps.append(_poisson_p(k, float(zz.mean()) * float(r.sum())))
        elif method == "episodes":
            k = int((Y & ~(cont & np.roll(Y, 1))).sum())
            ps.append(_poisson_p(k, eep))
        else:
            vals = _circ_corr(rest.astype(float), z.astype(float))
            ps.append(float(np.mean(vals <= int(Y.sum()))))
    return max(ps), float(np.mean(eeps))


# ------------------------------------------------------------------------ main
def relation_tests(
    active: np.ndarray,
    max_degree: int = 2,
    max_ratio: float = 0.3,
    alpha: float = 1e-3,
    method: str = "thinned",
    segments=None,
    spacing: int | None = None,
    rho0: float = 0.1,
    n_cosets: int = 20,
    include_type3: bool = False,
    seed: int = 0,
    baseline: str = "facets",
    exact: bool = True,
) -> list[CalibratedRelation]:
    """Minimal RF relations violated significantly less often than chance, with calibrated p-values.

    Parameters
    ----------
    active: (T, n) boolean activity, rows in time order (bins of all laps or
        trials concatenated).
    max_degree, max_ratio, alpha, include_type3: as in
        :func:`neurocodes.noise.significant_relations`.  ``alpha`` must be at
        most ``exp(-1 / (1 - max_ratio))`` for the validity results to apply
        (0.24 for the default ratio).
    method: ``"thinned"`` (default; the one with a validity proof),
        ``"episodes"``, ``"shift"`` or ``"poisson"``.
    segments: one label per bin (lap or trial); episodes do not run across
        segment boundaries.  Rotations and thinning ignore boundaries.
    spacing: bins between kept bins for ``"thinned"``, and the divisor in
        ``n_eff``.  Default: per relation, the largest
        :func:`autocorrelation_times` of the cells involved.
    rho0: autocorrelation level that defines that default spacing.
    n_cosets: random rotations of the middle factors for ``"shift"`` with
        three or more factors.
    seed: for the random rotations.
    baseline: what a relation of degree >= 3 is compared with.  ``"facets"``
        (default): for each factor, the count expected if that factor fired
        independently of the others, averaged over factors for ``kappa`` (the
        ratio nu of the embedding-dimension note); the p-value is the largest
        of the per-factor p-values (Theorem 14).  ``"independent"``: the
        product of all marginals, as in ``significant_relations``; with any
        false positives it cannot certify that three or more sparse cells
        never fire together (embedding-dimension note, Remark E3).  The two
        agree for degree <= 2.

    exact: for ``"thinned"``, use the exact conditional law of the violation
        count given the margins (Fisher's exact test for pairs; Theorem 15)
        instead of the Poisson bound.  Valid under the same hypotheses and
        more powerful.

    Returns the accepted minimal relations, sorted by type, degree and kappa.
    """
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}")
    if baseline not in ("facets", "independent"):
        raise ValueError('baseline must be "facets" or "independent"')
    A = np.asarray(active).astype(bool)
    if A.ndim != 2:
        raise ValueError("active must be (bins x neurons)")
    T, n = A.shape
    if T == 0:
        return []
    cont = _segments_mask(T, segments)
    tau_cells = autocorrelation_times(A, rho0) if spacing is None else np.full(n, int(spacing))
    rng = np.random.default_rng(seed)
    code = NeuralCode.from_binary_matrix(A)
    # Distinct words and their counts: the leave-one-out baseline is computed on these (fast screen).
    Wu, wts = np.unique(A, axis=0, return_counts=True)
    details: dict = {}

    def spacing_for(sigma, tau):
        cells = list(sigma) + list(tau)
        return max(1, int(max(tau_cells[c] for c in cells)))

    def use_loo(sigma, tau):
        return baseline == "facets" and len(sigma) + len(tau) >= 3

    def accept(obs, E, sigma, taus):
        out = np.zeros(len(obs), dtype=bool)
        for idx in range(len(obs)):
            tau = taus[idx]
            k_obs, Ei = float(obs[idx]), float(E[idx])
            if use_loo(sigma, tau):
                Ei = loo_expected(Wu, sigma, tau, wts)[0]
            if not (Ei > 0 and k_obs <= max_ratio * Ei):
                continue
            if use_loo(sigma, tau):
                p = loo_p(A, sigma, tau, method, spacing_for(sigma, tau), cont, exact)[0]
            elif method == "poisson":
                p = _poisson_p(k_obs, Ei)
            elif method == "thinned":
                p = thinned_p(A, sigma, tau, spacing_for(sigma, tau), exact=exact)[0]
            elif method == "episodes":
                k, Eep = episode_counts(A, sigma, tau, cont)
                p = _poisson_p(k, Eep)
            else:
                p = shift_p(A, sigma, tau, n_cosets, rng)
            if p <= alpha:
                out[idx] = True
                details[(tuple(sigma), tuple(tau))] = (p, Ei)
        return out

    found = scan_relations(code, max_degree, accept, min_sigma=0 if include_type3 else 1, with_candidates=True)
    res = []
    for pm, k_obs, E in found:
        sigma, tau = tuple(sorted(pm.sigma)), tuple(sorted(pm.tau))
        p, E = details[(sigma, tau)]
        k, Eep = episode_counts(A, sigma, tau, cont)
        if use_loo(sigma, tau):
            Eep = loo_p(A, sigma, tau, "episodes", 1, cont)[1]
        kappa = k_obs / E if E else float("nan")
        res.append(
            CalibratedRelation(
                pm=pm,
                observed=k_obs,
                expected=E,
                p_value=p,
                method=method,
                episodes=k,
                expected_episodes=Eep,
                spacing=spacing_for(sigma, tau),
                n_bins=T,
                fragile=bool(kappa > max_ratio / 2 or p > alpha / 10),
            )
        )
    res.sort(key=lambda r: (r.pm.relation_type, r.pm.degree, r.kappa))
    return res
