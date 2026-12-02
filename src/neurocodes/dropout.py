r"""Containment relations that survive dropout.

The plain relation test (:mod:`neurocodes.noise`) compares the violations of
``U_i ⊆ U_j`` (bins with *i* on and *j* off) with what independence predicts.
When cell *j* skips a fraction ``δ_j`` of its field passes, a true containment
still shows violations at rate ``P(j off | i on) = δ_j``, so its violation
ratio is ``κ = δ_j / (1 - p_j)`` and the relation is never accepted once
``δ_j > r (1 - p_j)``, however much data there is (theory notes, Corollary 3.1).

Here each cell's dropout is estimated from *reference bins*, bins known to lie
in its receptive field (field passes on a track, trials of a stimulus the cell
responds to), and subtracted.  The **dropout-corrected ratio**

.. math::  \tilde\kappa_{ij} = \frac{P(j\ \mathrm{off} \mid i\ \mathrm{on}) - \delta_j}{(1 - \delta_j)(1 - a_j)},
           \qquad a_j = \frac{p_j}{1 - \delta_j},

is 0 for a true containment, 1 under independence, and, under the bit-flip
noise model, equals the noise-free violation ratio of ``U_i ⊆ U_j`` computed
for cell *i*'s observed activity (docs/theory/dropout-containment.md,
Theorem D1).  Cell *j*'s noise drops out of it completely.

With ``groups`` (one id per bin: lap, trial or block), two things change.
Dropout may be shared across cells (a lap where the animal is inattentive), so
``δ_j`` is estimated only from the passes in which cell *i* was active, which
removes the bias shared dropout would otherwise cause (Theorem D3).  And
uncertainty is computed by resampling whole groups (cluster bootstrap), which
respects the dependence between bins of the same pass.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from statistics import NormalDist

import numpy as np

from .algebra import PseudoMonomial


def _as_bool(a, name):
    a = np.asarray(a, dtype=bool)
    if a.ndim != 2:
        raise ValueError(f"{name} must be 2-D (bins x cells)")
    return a


def estimate_dropout(active, reference) -> np.ndarray:
    """Marginal dropout ``δ̂_j``: the share of cell *j*'s reference bins in which it is off.

    ``reference[t, j]`` says bin *t* lies in cell *j*'s receptive field.  Cells
    without reference bins get NaN.
    """
    active, reference = _as_bool(active, "active"), _as_bool(reference, "reference")
    n_ref = reference.sum(axis=0)
    off = (reference & ~active).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n_ref > 0, off / np.maximum(n_ref, 1), np.nan)


def corrected_ratio(active, sigma, tau, delta) -> float:
    r"""Dropout-corrected violation ratio of ``x_sigma prod_tau (1 - x_j)`` (point estimate).

    .. math:: \hat\kappa = \frac{\overline{\prod_{\sigma} 1[i\ \mathrm{on}]\prod_{\tau}(1[j\ \mathrm{off}]-\delta_j)}}
                               {\prod_\sigma \hat p_i \prod_\tau (1-\hat p_j-\delta_j)}

    This is Theorem D1 of the dropout note for general ``sigma`` and ``tau``.  It
    assumes dropout independent across cells given the stimulus (no shared
    dropout) and uses the marginal ``delta``.
    """
    active = _as_bool(active, "active")
    sigma, tau = list(sigma), list(tau)
    if not sigma or not tau:
        raise ValueError("sigma and tau must be non-empty")
    delta = np.asarray(delta, dtype=float)
    p = active.mean(axis=0)
    num = active[:, sigma].all(axis=1).astype(float)
    for j in tau:
        num = num * ((~active[:, j]).astype(float) - delta[j])
    den = float(np.prod(p[sigma])) * float(np.prod([1 - p[j] - delta[j] for j in tau]))
    return float(num.mean() / den) if den > 0 else float("nan")


@dataclass
class _UnitStats:
    """Per-group sufficient statistics (K groups, n cells)."""

    N: np.ndarray  # (K, n) bins with i on
    V: np.ndarray  # (K, n, n) bins with i on and j off
    P: np.ndarray  # (K, n) bins with j on (same as N, kept for clarity)
    T: np.ndarray  # (K,) bins
    R: np.ndarray  # (K, n) reference bins of j
    D: np.ndarray  # (K, n) reference bins of j with j off
    A: np.ndarray  # (K, n) 1 if i is on in one of its own reference bins in the group (its gain was up)


def _unit_stats(active, reference, groups) -> _UnitStats:
    ids, inv = np.unique(groups, return_inverse=True)
    K, n = len(ids), active.shape[1]
    order = np.argsort(inv, kind="stable")
    bounds = np.searchsorted(inv[order], np.arange(K + 1))
    a = active[order].astype(np.float64)
    ref = reference[order]
    N = np.zeros((K, n))
    V = np.zeros((K, n, n))
    R = np.zeros((K, n))
    D = np.zeros((K, n))
    T = np.diff(bounds).astype(float)
    for k in range(K):
        w = a[bounds[k] : bounds[k + 1]]
        rk = ref[bounds[k] : bounds[k + 1]]
        N[k] = w.sum(axis=0)
        V[k] = N[k][:, None] - w.T @ w
        R[k] = rk.sum(axis=0)
        D[k] = (rk & (w == 0)).sum(axis=0)
    # A cell's pass state is read from its own field: activity elsewhere may be
    # a false positive and says nothing about whether its gain was up.
    up = (R - D) > 0
    no_ref = R.sum(axis=0) == 0
    up[:, no_ref] = N[:, no_ref] > 0
    return _UnitStats(N=N, V=V, P=N, T=T, R=R, D=D, A=up.astype(float))


def _kappa_from_sums(N, V, P, T, R, D, Rc, Dc, conditional):
    """Corrected and raw ratios from summed statistics; leading axes broadcast (e.g. bootstrap)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        c = V / N[..., :, None]  # P(j off | i on)
        p = P / T[..., None]  # P(j on)
        d_marg = D / R  # (.., n)
        a = p / (1 - d_marg)  # field size a_j
        d = Dc / Rc if conditional else np.broadcast_to(d_marg[..., None, :], c.shape)
        kappa = (c - d) / ((1 - d) * (1 - a[..., None, :]))
        raw = c / (1 - p[..., None, :])
    return kappa, raw, d


@dataclass
class ContainmentTable:
    """Dropout-aware test of every pairwise containment ``U_i ⊆ U_j`` (row *i*, column *j*).

    All matrices are (n, n); the diagonal is NaN / False.
    """

    kappa: np.ndarray  # dropout-corrected ratio κ̃ (0: containment, 1: independence)
    kappa_raw: np.ndarray  # uncorrected ratio, as in significant_relations
    delta: np.ndarray  # dropout of j used for the pair (conditional on i's groups if conditional)
    se: np.ndarray  # bootstrap standard error of κ̃ (resampling groups)
    z: np.ndarray  # (1 - κ̃) / se: evidence against independence
    p_value: np.ndarray  # one-sided normal p-value for κ̃ < 1
    upper: np.ndarray  # upper confidence bound κ̃ + z_{1-α} se
    n_units: np.ndarray  # (n,) groups in which i is active in its own field
    accepted: np.ndarray  # κ̃ <= max_ratio, p <= alpha, enough groups
    certified: np.ndarray  # accepted and upper < max_ratio (strong form)
    params: dict = field(default_factory=dict)

    def relations(self, which: str = "accepted") -> list[PseudoMonomial]:
        """Accepted (or certified) containments as pseudo-monomials ``x_i (1 - x_j)``."""
        m = self.accepted if which == "accepted" else self.certified
        return [PseudoMonomial((int(i),), (int(j),)) for i, j in zip(*np.nonzero(m))]

    def rows(self, labels=None) -> list[dict]:
        """One dict per accepted pair, for reports."""
        lab = labels if labels is not None else list(range(self.kappa.shape[0]))
        out = []
        for i, j in zip(*np.nonzero(self.accepted)):
            out.append(
                dict(
                    relation=f"U_{lab[i]} ⊆ U_{lab[j]}",
                    kappa=round(float(self.kappa[i, j]), 3),
                    kappa_raw=round(float(self.kappa_raw[i, j]), 3),
                    delta=round(float(self.delta[i, j]), 3),
                    se=round(float(self.se[i, j]), 3),
                    p=float(self.p_value[i, j]),
                    certified=bool(self.certified[i, j]),
                )
            )
        return out


def containment_test(
    active,
    reference,
    groups=None,
    max_ratio: float = 0.3,
    alpha: float = 1e-3,
    conditional: bool | None = None,
    block: int = 20,
    n_boot: int = 400,
    min_units: int = 8,
    seed: int = 0,
) -> ContainmentTable:
    """Dropout-aware test of all pairwise containments ``U_i ⊆ U_j``.

    Parameters
    ----------
    active: (T, n) binary activity.
    reference: (T, n); ``reference[t, j]`` marks bins known to lie in *j*'s field
        (e.g. the animal is inside *j*'s measured place field, or a trial of a
        stimulus *j* responds to).  Only used to estimate dropout.
    groups: (T,) group id per bin: laps or trials.  Groups are resampled as
        units in the bootstrap.  If omitted, consecutive blocks of ``block``
        bins are used.
    max_ratio: accept when κ̃ <= ``max_ratio`` (the ``r`` of the plain test).
    alpha: and the one-sided test of κ̃ < 1 (independence) has p <= ``alpha``.
    conditional: estimate *j*'s dropout only from groups where *i* is active in
        its own reference bins (robust to dropout shared across cells, Theorem D3).  Default: True
        when ``groups`` is given, False otherwise.
    min_units: require *i* to be active in its own field in at least this many groups.

    The p-values use a normal approximation with a cluster-bootstrap standard
    error.  They are asymptotic (theory note, Proposition D2), not exact.
    """
    active, reference = _as_bool(active, "active"), _as_bool(reference, "reference")
    if active.shape != reference.shape:
        raise ValueError("active and reference must have the same shape")
    T, n = active.shape
    if groups is None:
        groups = np.arange(T) // block
        conditional = False if conditional is None else conditional
    else:
        groups = np.asarray(groups)
        if groups.shape != (T,):
            raise ValueError("groups must have one entry per bin")
        conditional = True if conditional is None else conditional
    st = _unit_stats(active, reference, groups)
    K = len(st.T)

    def sums(w):
        """Weighted sums over groups; w is (K,) or (B, K)."""
        N = w @ st.N
        P = w @ st.P
        Tt = w @ st.T
        R = w @ st.R
        D = w @ st.D
        V = (w @ st.V.reshape(K, -1)).reshape(*w.shape[:-1], n, n)
        wa = w[..., :, None] * st.A  # (.., K, n): weight of group k for cell i
        Rc = np.einsum("...ki,kj->...ij", wa, st.R)
        Dc = np.einsum("...ki,kj->...ij", wa, st.D)
        return N, V, P, Tt, R, D, Rc, Dc

    kappa, raw, d = (np.array(m, dtype=float) for m in _kappa_from_sums(*sums(np.ones(K)), conditional))
    rng = np.random.default_rng(seed)
    se = np.full((n, n), np.nan)
    if K >= 2 and n_boot > 0:
        draws = []
        for start in range(0, n_boot, 100):  # chunks keep memory bounded
            b = min(100, n_boot - start)
            w = rng.multinomial(K, np.full(K, 1 / K), size=b).astype(float)
            draws.append(_kappa_from_sums(*sums(w), conditional)[0])
        kb = np.concatenate(draws)
        fin = np.isfinite(kb)
        good = fin.sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            mu = np.where(fin, kb, 0).sum(axis=0) / good
            se = np.sqrt(np.where(fin, (kb - mu) ** 2, 0).sum(axis=0) / (good - 1))
        se[good < 0.9 * n_boot] = np.nan  # too many degenerate resamples: no reliable error bar
    eye = np.eye(n, dtype=bool)
    with np.errstate(invalid="ignore", divide="ignore"):
        # se == 0 happens only when every resample gives the same ratio (e.g. no
        # violations and no dropout); se NaN means resamples were degenerate.
        z = np.where(se > 0, (1 - kappa) / se, np.where(se == 0, np.where(kappa < 1, np.inf, -np.inf), np.nan))
    nd = NormalDist()
    zq = nd.inv_cdf(1 - alpha)

    def _p(v):
        if np.isnan(v):
            return np.nan
        if np.isinf(v):
            return 0.0 if v > 0 else 1.0
        return 1 - nd.cdf(v)

    pval = np.vectorize(_p, otypes=[float])(z)
    upper = kappa + zq * np.nan_to_num(se, nan=np.inf)
    n_units = st.A.sum(axis=0)
    valid = np.isfinite(kappa) & ~eye & ~np.isnan(pval)
    accepted = valid & (kappa <= max_ratio) & (np.nan_to_num(pval, nan=1.0) <= alpha) & (n_units[:, None] >= min_units)
    certified = accepted & (upper < max_ratio)
    for m in (kappa, raw, d, se, z, upper):
        m[eye] = np.nan
    pval = np.where(eye, np.nan, pval)
    return ContainmentTable(
        kappa=kappa,
        kappa_raw=raw,
        delta=d,
        se=se,
        z=z,
        p_value=pval,
        upper=upper,
        n_units=n_units,
        accepted=accepted,
        certified=certified,
        params=dict(
            max_ratio=max_ratio, alpha=alpha, conditional=conditional, n_groups=K, n_boot=n_boot, min_units=min_units
        ),
    )


def barrier(p_j: float, max_ratio: float) -> float:
    """Largest dropout of *j* at which the plain test can still accept ``U_i ⊆ U_j`` (Corollary 3.1)."""
    return max_ratio * (1 - p_j)


def sample_size(delta: float, gap: float, alpha: float) -> tuple[float, float]:
    """(lower, upper) bounds on the units needed to tell κ⁰ = 0 from an excess ``gap`` (Theorem D2).

    ``gap`` is the excess of ``P(j off | i on)`` over ``δ_j`` to be detected:
    ``gap = r (1 - δ_j)(1 - a_j)`` for separating a true containment from a
    relation with corrected ratio ``r``.  Both the number of *i*-on units and
    the number of reference units must exceed the lower bound for any test to
    have both error probabilities <= ``alpha``; the upper bound suffices for the
    simple difference test of the note.
    """
    if not (0 < gap and delta + gap <= 1 and 0 < alpha < 0.25):
        raise ValueError("need gap > 0, delta + gap <= 1 and 0 < alpha < 1/4")
    lower = math.log(1 / (4 * alpha)) * (delta + gap) * (1 - delta - gap) / gap**2
    upper = 32 * (delta + gap) * math.log(2 / alpha) / gap**2
    return lower, upper


def simulate_passes(
    fields,
    n_passes: int = 40,
    eps=0.0,
    delta=0.0,
    lap_dropout=0.0,
    shared_dropout: float = 0.0,
    seed: int = 0,
):
    """Bit-flip codes along repeated passes through a 1-D (or any discrete) stimulus.

    ``fields`` is (n, G) boolean: cell *i*'s receptive field on G stimulus points,
    each pass visits every point once.  Per bin, a cell in its field is off with
    probability ``delta`` (bin-level dropout); outside, on with probability
    ``eps``.  Per pass, each cell is silenced in its field with probability
    ``lap_dropout`` (independent across cells), and all cells together with
    probability ``shared_dropout`` (a shared, lap-wide gain).

    Returns ``(active, reference, groups)`` with ``reference = fields`` at the
    visited point.
    """
    rng = np.random.default_rng(seed)
    F = np.asarray(fields, dtype=bool)
    n, G = F.shape
    eps, delta, lap = (np.broadcast_to(np.asarray(v, dtype=float), (n,)) for v in (eps, delta, lap_dropout))
    ref = np.tile(F.T, (n_passes, 1))  # (n_passes*G, n)
    groups = np.repeat(np.arange(n_passes), G)
    gain = rng.random((n_passes, n)) >= lap
    shared = rng.random(n_passes) < shared_dropout
    gain &= ~shared[:, None]
    g = np.repeat(gain, G, axis=0)
    u = rng.random(ref.shape)
    active = np.where(ref, g & (u >= delta), u < eps)
    return active, ref, groups
