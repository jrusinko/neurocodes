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

import functools
import math
import warnings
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
    Rz: np.ndarray | None = None  # (K, n, Z) reference bins of j in zone z
    Dz: np.ndarray | None = None  # (K, n, Z) of those, bins with j off


def _unit_stats(active, reference, groups, zones=None) -> _UnitStats:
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
    if zones is not None:
        _, zinv = np.unique(np.asarray(zones), return_inverse=True)
        zinv = zinv[order]
        Z = int(zinv.max()) + 1 if len(zinv) else 0
        Rz = np.zeros((K, n, Z))
        Dz = np.zeros((K, n, Z))
    for k in range(K):
        w = a[bounds[k] : bounds[k + 1]]
        rk = ref[bounds[k] : bounds[k + 1]]
        N[k] = w.sum(axis=0)
        V[k] = N[k][:, None] - w.T @ w
        R[k] = rk.sum(axis=0)
        D[k] = (rk & (w == 0)).sum(axis=0)
        if zones is not None:
            onehot = np.eye(Z)[zinv[bounds[k] : bounds[k + 1]]]  # (bins, Z)
            Rz[k] = rk.T.astype(float) @ onehot
            Dz[k] = (rk & (w == 0)).T.astype(float) @ onehot
    # A cell's pass state is read from its own field: activity elsewhere may be
    # a false positive and says nothing about whether its gain was up.
    up = (R - D) > 0
    no_ref = R.sum(axis=0) == 0
    up[:, no_ref] = N[:, no_ref] > 0
    st = _UnitStats(N=N, V=V, P=N, T=T, R=R, D=D, A=up.astype(float))
    if zones is not None:
        st.Rz, st.Dz = Rz, Dz
    return st


def _top_mean(eta, w, q):
    """Weighted mean of the largest values of ``eta`` making up a fraction ``q`` of weight ``w``.

    eta, w: (..., n, Z); q: (..., m, n) fractions; returns (..., m, n).
    """
    lead = eta.shape[:-2]
    n, Z = eta.shape[-2:]
    e = np.where(np.isfinite(eta) & (w > 0), eta, -np.inf)
    order = np.argsort(-e, axis=-1)
    es = np.take_along_axis(np.where(np.isfinite(e), e, 0.0), order, -1)
    ws = np.take_along_axis(np.where(np.isfinite(e), w, 0.0), order, -1)
    tot = ws.sum(-1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        cw = np.concatenate([np.zeros((*lead, n, 1)), np.cumsum(ws, -1) / tot], -1)
        cs = np.concatenate([np.zeros((*lead, n, 1)), np.cumsum(ws * es, -1) / tot], -1)
    qq = np.broadcast_to(q, (*lead, q.shape[-2], n))
    out = np.full(qq.shape, np.nan)
    flat_cw, flat_cs = cw.reshape(-1, n, Z + 1), cs.reshape(-1, n, Z + 1)
    flat_q, flat_out = qq.reshape(-1, q.shape[-2], n), out.reshape(-1, q.shape[-2], n)
    for b in range(flat_q.shape[0]):
        for j in range(n):
            if not np.isfinite(flat_cw[b, j, -1]):
                continue
            x = np.clip(flat_q[b, :, j], 1e-12, 1.0)
            flat_out[b, :, j] = np.interp(x, flat_cw[b, j], flat_cs[b, j]) / x
    return flat_out.reshape(qq.shape)


def profile_asymmetry(eta_zone, min_pairs: float = 0.25) -> tuple[np.ndarray, np.ndarray]:
    """How far each cell's dropout profile is from symmetric about its best mirror axis.

    ``eta_zone`` is (n, Z) dropout per zone, zones in spatial order (NaN for
    unusable zones), e.g. ``dropout_profile(...)["eta_zone"]`` on a 1-D track.
    For every candidate axis (at a zone or between two zones) whose mirrored
    pairs cover at least ``min_pairs`` of the usable zones (and at least two
    pairs), the profile is compared with its mirror image; the best axis is
    kept.  Returns ``(asym, skew)``: ``asym`` is the mean of
    ``|η(axis+k) - η(axis-k)|`` at the best axis and ``skew`` the signed mean
    (positive: less reliable towards higher zone labels).  NaN when no axis
    qualifies.
    """
    eta_zone = np.asarray(eta_zone, dtype=float)
    asym = np.full(len(eta_zone), np.nan)
    skew = np.full(len(eta_zone), np.nan)
    for j, row in enumerate(eta_zone):
        v = row[np.isfinite(row)]
        n = len(v)
        need = max(2, int(np.ceil(min_pairs * n / 2)))
        best = (np.inf, np.nan)
        for twice in range(1, 2 * n - 2):  # axis at twice/2
            lo, hi = (twice - 1) // 2, twice // 2 + 1  # first pair around the axis
            h = min(lo + 1, n - hi)
            if h < need:
                continue
            diff = v[hi : hi + h] - v[lo::-1][:h]
            m = float(np.mean(np.abs(diff)))
            if m < best[0]:
                best = (m, float(np.mean(diff)))
        if np.isfinite(best[0]):
            asym[j], skew[j] = best
    return asym, skew


def _robust_kappa(N, V, P, T, R, Ai, AA, Rz_up, Dz_up, zone_ok, quantile, conditional, mode="min", symmetric=None):
    """Corrected ratio for dropout that varies across the field (Section 7 of the dropout note).

    ``d_ij = 1 - P(j up | i up) (1 - η_ij)``, where ``η_j(z)`` is j's dropout in
    zone z on passes where j is up.  ``mode="min"`` (Theorem H2): η_ij is the
    ``quantile`` of η_j over zones (0: the minimum), conservative under any
    profile.  ``mode="edge"``: with ``ρ = 2 a_i / a_j``, for ρ <= 1 (Theorem H5)
    η_ij is the mean of j's least reliable zones making up a share ρ of its
    field; for 1 < ρ <= 2 (Theorem H6) it is ``(2 η̄_j - (2 - ρ) top_j(2 - ρ)) / ρ``
    (top_j(q): mean of the least reliable share q) and the denominator uses j's
    least reliable zone, so that κ̃ <= 0 for containments and κ̃ >= κ⁰ otherwise
    on 1-D interval fields with symmetric unimodal reliability.  For ρ > 2 the
    field mean is used (no containment is possible there).  Field sizes from the
    reference bins.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        c = V / N[..., :, None]
        p = P / T[..., None]
        a = R / T[..., None]
        eta = np.where(zone_ok, Dz_up / Rz_up, np.nan)
        all_nan = ~zone_ok.any(axis=-1)
        eta = np.where(all_nan[..., None], 0.0, eta)  # placeholder, masked below
        rho = 2 * a[..., :, None] / a[..., None, :]  # (.., i, j)
        if mode in ("edge", "auto"):
            eta_m = np.where(zone_ok, eta, np.nan)
            w_m = np.where(zone_ok, Rz_up, 0.0)
            top_rho = _top_mean(eta_m, w_m, np.minimum(1.0, rho))  # H5 (rho <= 1); field mean for rho >= 1
            top_rest = _top_mean(eta_m, w_m, np.clip(2 - rho, 1e-12, 1.0))  # least reliable share 2 - rho
            eta_bar = top_rho  # equals the field mean wherever rho >= 1
            h6 = (rho > 1) & (rho <= 2)
            eta_h6 = (2 * eta_bar - np.clip(2 - rho, 0, 1) * top_rest) / rho
            eta_edge = np.where(h6, eta_h6, top_rho)
            eta_edge = np.where(all_nan[..., None, :], np.nan, eta_edge)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                eta_max = np.where(all_nan, np.nan, np.nanmax(eta, axis=-1))[..., None, :]
        if mode in ("min", "auto"):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                eta_min = np.nanquantile(eta, quantile, axis=-1)
            eta_min = np.where(all_nan, np.nan, eta_min)[..., None, :]
        if mode == "edge":
            eta_ij = eta_edge
            use_h6 = h6
        elif mode == "min":
            eta_ij = eta_min
            use_h6 = np.zeros(c.shape, dtype=bool)
        else:  # edge where H5/H6's hypotheses hold (j symmetric, a_i <= a_j), min elsewhere
            sym = symmetric[None, :] & (rho <= 2)
            eta_ij = np.where(sym, eta_edge, eta_min)
            use_h6 = sym & h6
        if conditional:
            up = AA / Ai[..., :, None]  # P(j up | i up)
        else:
            up = np.broadcast_to(Ai[..., None, :], c.shape)  # Ai holds P(j up) here
        d = 1 - up * (1 - eta_ij)
        denom = 1 - d
        if mode in ("edge", "auto"):
            denom = np.where(use_h6, up * (1 - eta_max), denom)  # H6(b): 1 - (largest dropout in the field)
        kappa = (c - d) / (denom * (1 - a[..., None, :]))
        raw = c / (1 - p[..., None, :])
    return kappa, raw, d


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
    zones=None,
    robust: bool | str = False,
    zone_min_bins: int = 20,
    zone_quantile: float = 0.0,
    sym_tol: float = 0.05,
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
    zones: (T,) stimulus label per bin (spatial bin, tastant).  Needed for
        ``robust``; only used to split each cell's own reference bins.
    robust: conservative correction for dropout that varies across the field
        (Theorem H2 of the dropout note): *j*'s dropout is taken from its most
        reliable zone (on passes where it is up), so heterogeneity can only
        make κ̃ too large, never too small.  Costs recall when dropout varies a lot.
        ``robust="edge"`` (Theorems H5, H6) instead uses an *edge dropout*
        computed from *j*'s zone profile and ``ρ = 2 a_i / a_j``: for ρ <= 1 the
        mean of *j*'s least reliable zones covering a share ρ of its field; for
        1 < ρ <= 2 the field mean plus the most reliable share ρ - 1, divided by
        ρ, with the least reliable zone in the denominator.  When fields are
        intervals on a line and each cell's reliability is symmetric and
        unimodal (as for Gaussian tuning) containments get κ̃ <= 0 and every
        other pair κ̃ >= κ⁰.
        ``robust="auto"`` uses the edge dropout for pairs where *j*'s profile
        passes the symmetry check (:func:`profile_asymmetry` <= ``sym_tol``,
        zones in spatial order) and ``a_i <= a_j``, and the minimum elsewhere.
    zone_min_bins: zones with fewer reference bins (on up passes) are ignored.
    zone_quantile: use this quantile of the zone dropouts instead of the minimum.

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
    mode = {True: "min", "min": "min", "edge": "edge", "auto": "auto", False: None}.get(robust, "bad")
    if mode == "bad":
        raise ValueError("robust must be False, True, 'min', 'edge' or 'auto'")
    if robust and zones is None:
        raise ValueError("robust mode needs zones")
    st = _unit_stats(active, reference, groups, zones if robust else None)
    K = len(st.T)
    if robust:
        rz_full = np.einsum("kj,kjz->jz", st.A, st.Rz)
        zone_ok = rz_full >= zone_min_bins
        dz_full = np.einsum("kj,kjz->jz", st.A, st.Dz)
        with np.errstate(invalid="ignore", divide="ignore"):
            asym, _ = profile_asymmetry(np.where(zone_ok, dz_full / rz_full, np.nan))
        symmetric = np.nan_to_num(asym, nan=np.inf) <= sym_tol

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

    def ratios(w):
        if not robust:
            return _kappa_from_sums(*sums(w), conditional)
        N, V, P, Tt, R, _, _, _ = sums(w)
        wa = w[..., :, None] * st.A
        Ai = wa.sum(axis=-2)
        AA = np.einsum("...ki,kj->...ij", wa, st.A)
        Rz_up = np.einsum("...kj,kjz->...jz", wa, st.Rz)
        Dz_up = np.einsum("...kj,kjz->...jz", wa, st.Dz)
        if not conditional:
            Ai = Ai / w.sum(axis=-1)[..., None]  # marginal P(j up)
        return _robust_kappa(
            N, V, P, Tt, R, Ai, AA, Rz_up, Dz_up, zone_ok, zone_quantile, conditional, mode, symmetric
        )

    kappa, raw, d = (np.array(m, dtype=float) for m in ratios(np.ones(K)))
    rng = np.random.default_rng(seed)
    se = np.full((n, n), np.nan)
    if K >= 2 and n_boot > 0:
        draws = []
        for start in range(0, n_boot, 100):  # chunks keep memory bounded
            b = min(100, n_boot - start)
            w = rng.multinomial(K, np.full(K, 1 / K), size=b).astype(float)
            draws.append(ratios(w)[0])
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
            max_ratio=max_ratio,
            alpha=alpha,
            conditional=conditional,
            n_groups=K,
            n_boot=n_boot,
            min_units=min_units,
            robust=robust,
            zone_quantile=zone_quantile,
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
    probability ``delta`` (bin-level dropout; a scalar, one value per cell, or
    an (n, G) array for dropout that depends on the stimulus point); outside, on
    with probability ``eps``.  Per pass, each cell is silenced in its field with probability
    ``lap_dropout`` (independent across cells), and all cells together with
    probability ``shared_dropout`` (a shared, lap-wide gain).

    Returns ``(active, reference, groups)`` with ``reference = fields`` at the
    visited point.
    """
    rng = np.random.default_rng(seed)
    F = np.asarray(fields, dtype=bool)
    n, G = F.shape
    eps, lap = (np.broadcast_to(np.asarray(v, dtype=float), (n,)) for v in (eps, lap_dropout))
    dl = np.asarray(delta, dtype=float)
    dl = np.broadcast_to(dl[:, None] if dl.ndim == 1 else dl, (n, G))
    ref = np.tile(F.T, (n_passes, 1))  # (n_passes*G, n)
    groups = np.repeat(np.arange(n_passes), G)
    gain = rng.random((n_passes, n)) >= lap
    shared = rng.random(n_passes) < shared_dropout
    gain &= ~shared[:, None]
    g = np.repeat(gain, G, axis=0)
    u = rng.random(ref.shape)
    d_bin = np.tile(dl.T, (n_passes, 1))
    active = np.where(ref, g & (u >= d_bin), u < eps)
    return active, ref, groups


def dropout_profile(active, reference, groups, zones, zone_min_bins: int = 20) -> dict:
    """How each cell's dropout splits into skipped passes and within-pass, zone-dependent misses.

    A pass counts as *up* for cell *j* when *j* is on in at least one of its
    reference bins in that pass.  Returns a dict of arrays (n = cells, Z = zones):

    ``delta`` (n,) overall dropout in reference bins; ``skip`` (n,) share of
    passes with reference bins in which *j* is not up; ``eta`` (n,) dropout in
    reference bins on up passes; ``eta_zone`` (n, Z) the same per zone (NaN for
    zones with fewer than ``zone_min_bins`` bins); ``eta_min``, ``eta_median``,
    ``eta_max`` (n,) over the usable zones.  ``delta ≈ 1 - (1 - skip)(1 - eta)``
    (exact when every pass has the same number of reference bins).
    """
    active, reference = _as_bool(active, "active"), _as_bool(reference, "reference")
    st = _unit_stats(active, reference, np.asarray(groups), zones)
    has = st.R > 0
    up = st.A * has
    with np.errstate(invalid="ignore", divide="ignore"):
        delta = st.D.sum(0) / st.R.sum(0)
        skip = 1 - up.sum(0) / has.sum(0)
        eta = (up * st.D).sum(0) / (up * st.R).sum(0)
        rz = np.einsum("kj,kjz->jz", up, st.Rz)
        dz = np.einsum("kj,kjz->jz", up, st.Dz)
        eta_zone = np.where(rz >= zone_min_bins, dz / rz, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        stats = {k: f(eta_zone, axis=1) for k, f in (("eta_min", np.nanmin), ("eta_median", np.nanmedian),
                                                        ("eta_max", np.nanmax))}
    return dict(delta=delta, skip=skip, eta=eta, eta_zone=eta_zone, **stats)


# --- Paired (lap-level) exact tests: Section 8 of the dropout note --------------------------------


_lgam = np.vectorize(math.lgamma, otypes=[float])


def _binom_cdf(k, n, q):
    """P(Bin(n, q) <= k) for scalar n, q, k (exact sum)."""
    if k < 0:
        return 0.0
    if k >= n or q <= 0:
        return 1.0
    if q >= 1:
        return 0.0
    ks = np.arange(0, int(k) + 1, dtype=float)
    lp = _lgam(n + 1) - _lgam(ks + 1) - _lgam(n - ks + 1) + ks * math.log(q) + (n - ks) * math.log1p(-q)
    return float(min(1.0, np.exp(lp).sum()))


@functools.lru_cache(maxsize=200_000)
def _cp_lower(x, m, level):
    """One-sided Clopper-Pearson lower bound for a binomial proportion: P(bound > q) <= level."""
    if m <= 0 or x <= 0:
        return 0.0
    lo, hi = 0.0, x / m
    for _ in range(40):  # bisection on P(Bin(m, q) >= x) = level
        mid = (lo + hi) / 2
        tail = 1 - _binom_cdf(x - 1, m, mid)
        if tail < level:
            lo = mid
        else:
            hi = mid
    return lo


@functools.lru_cache(maxsize=200_000)
def _cp_upper(x, m, level):
    """One-sided Clopper-Pearson upper bound for a binomial proportion: P(bound < q) <= level."""
    if m <= 0 or x >= m:
        return 1.0
    return 1 - _cp_lower(m - x, m, level)


def _hypergeom_pmf(N, K, n):
    """pmf over k = 0..n of the number of successes in n draws from N items, K of them successes."""
    k = np.arange(n + 1, dtype=float)
    ok = (k <= K) & (n - k <= N - K)
    kk = k[ok]
    out = np.zeros(n + 1)
    lg = _lgam
    out[ok] = np.exp(
        lg(K + 1) - lg(kk + 1) - lg(K - kk + 1) + lg(N - K + 1) - lg(n - kk + 1) - lg(N - K - n + kk + 1)
        - (math.lgamma(N + 1) - math.lgamma(n + 1) - math.lgamma(N - n + 1))
    )
    return out


@dataclass
class PairedExactTable:
    """Exact lap-paired tests of every pairwise containment ``U_i ⊆ U_j`` (row *i*, column *j*).

    All matrices are (n, n); the diagonal is NaN.  Counts are over *j*-up passes only.
    """

    p_violation: np.ndarray  # exact p-value against containment (large: data consistent with U_i ⊆ U_j)
    p_certify: np.ndarray  # conservative p-value against "a share >= b of i's on-bins lies outside U_j"
    share_bound: np.ndarray  # b used for p_certify (max_ratio (1 - a_j) unless given)
    n_on: np.ndarray  # i-on bins on j-up passes
    off_on: np.ndarray  # of those, bins with j off
    n_ref: np.ndarray  # j's estimation reference bins on j-up passes (i off there)
    off_ref: np.ndarray  # of those, bins with j off
    eta_lower: np.ndarray  # lower confidence bound on j's within-field dropout used for p_certify
    params: dict = field(default_factory=dict)

    def certified(self, alpha: float | None = None) -> np.ndarray:
        a = self.params["alpha"] if alpha is None else alpha
        return np.nan_to_num(self.p_certify, nan=1.0) <= a

    def violated(self, alpha: float | None = None) -> np.ndarray:
        a = self.params["alpha"] if alpha is None else alpha
        return np.nan_to_num(self.p_violation, nan=1.0) <= a


def paired_exact_test(
    active,
    reference,
    groups,
    max_ratio: float = 0.3,
    alpha: float = 0.05,
    gamma: float | None = None,
    zones=None,
    share=None,
    zone_min_bins: int = 20,
    seed: int = 0,
) -> PairedExactTable:
    """Finite-sample tests of ``U_i ⊆ U_j`` that use the lap (or trial) pairing (dropout note, Section 8).

    *j*'s reference bins are split at random (each with probability 1/2,
    independently of the data, ``seed``) into *selection* bins and
    *estimation* bins; estimation bins where *i* is on are left out.  (A
    fixed alternating split ties estimation bins to fixed positions inside a
    zone, which biases the test when dropout varies inside the zone; note
    8.6.)  A group counts as *j*-up for the pair when *j* is on in one of its
    selection bins; only *j*-up groups are used.  There, under Model M3 with
    within-field dropout ``η_j`` that is constant inside each zone, *j*'s state
    at *i*-on bins inside ``U_j`` and at its estimation bins are independent
    Bernoulli(``η_j(z)``) draws, whatever the stimulus path (Theorem D6).

    ``p_violation``: p-value of "U_i ⊆ U_j" against more *j*-off at *i*-on
    bins than at *j*'s estimation bins.  Without ``zones``: Fisher's exact
    conditional test (exact level when ``η_j`` is constant in the field).
    With ``zones``: the exact test stratified by zone over zones where *j* has
    estimation bins (exact level when ``η_j`` is constant inside each zone),
    and, for *i*-on bins in zones without them, a binomial test against the
    largest Clopper-Pearson upper bound (level ``gamma``) of *j*'s zone
    dropout over zones with at least ``zone_min_bins`` estimation bins (valid
    if *j*'s dropout there is no larger); the two are combined by Bonferroni.

    ``p_certify``: conservative p-value of the null "a share >= b of the
    *i*-on bins (on *j*-up groups) lies outside U_j", with ``b = max_ratio (1 -
    a_j)`` (``a_j``: share of bins that are *j*-reference) unless ``share`` is
    given.  Uses the least favourable count ``ceil(b n)`` and a one-sided
    Clopper-Pearson lower bound on *j*'s dropout at level ``gamma`` (the minimum
    over the zones where *i* fires, when ``zones`` is given), and adds
    ``gamma`` (Berger-Boos).  Valid when *j*'s dropout is constant inside each
    zone (or at least the zone's estimated level everywhere in it).  ``gamma`` defaults to ``alpha / 10``.
    """
    active, reference = _as_bool(active, "active"), _as_bool(reference, "reference")
    if active.shape != reference.shape:
        raise ValueError("active and reference must have the same shape")
    T, n = active.shape
    groups = np.asarray(groups)
    if groups.shape != (T,):
        raise ValueError("groups must have one entry per bin")
    gamma = alpha / 10 if gamma is None else gamma
    if zones is None:
        zinv, Z = np.zeros(T, dtype=int), 1
    else:
        _, zinv = np.unique(np.asarray(zones), return_inverse=True)
        Z = int(zinv.max()) + 1
    _, ginv = np.unique(groups, return_inverse=True)
    order = np.argsort(ginv, kind="stable")
    bounds = np.searchsorted(ginv[order], np.arange(ginv.max() + 2))
    a_all, r_all, z_all = active[order], reference[order], zinv[order]
    split_all = np.random.default_rng(seed).random(r_all.shape) < 0.5  # True: selection bin
    Non = np.zeros((n, n, Z))
    Yon = np.zeros((n, n, Z))
    Mref = np.zeros((n, n, Z))
    Oref = np.zeros((n, n, Z))
    for k in range(len(bounds) - 1):
        sl = slice(bounds[k], bounds[k + 1])
        a = a_all[sl].astype(float)
        r = r_all[sl]
        if not r.any():
            continue
        oh = np.eye(Z)[z_all[sl]]  # (t, Z)
        sp = split_all[sl]
        sel = (r & sp).astype(float)
        est = (r & ~sp).astype(float)
        off_i = 1 - a
        up = (off_i.T @ (sel * a)) > 0  # (i, j): j on in a selection bin where i is off
        if not up.any():
            continue
        t = a.shape[0]
        Nz = a.T @ oh  # (i, Z)
        Yz = (a.T @ (((1 - a)[:, :, None]) * oh[:, None, :]).reshape(t, n * Z)).reshape(n, n, Z)
        Ez = (off_i.T @ (est[:, :, None] * oh[:, None, :]).reshape(t, n * Z)).reshape(n, n, Z)
        Oz = (off_i.T @ ((est * (1 - a))[:, :, None] * oh[:, None, :]).reshape(t, n * Z)).reshape(n, n, Z)
        u = up[:, :, None]
        Non += u * Nz[:, None, :]
        Yon += u * Yz
        Mref += u * Ez
        Oref += u * Oz
    a_share = reference.mean(axis=0)
    b = np.broadcast_to(max_ratio * (1 - a_share)[None, :] if share is None else np.asarray(share, float), (n, n))
    pv = np.full((n, n), np.nan)
    pc = np.full((n, n), np.nan)
    etaL = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            nn, yy, mm, oo = (np.rint(x[i, j]).astype(int) for x in (Non, Yon, Mref, Oref))
            if nn.sum() == 0 or mm.sum() == 0:
                continue
            # exact stratified conditional test (sum of hypergeometrics) over zones with estimation bins
            dist = np.array([1.0])
            obs = 0
            for z in range(Z):
                if nn[z] > 0 and mm[z] > 0:
                    dist = np.convolve(dist, _hypergeom_pmf(nn[z] + mm[z], yy[z] + oo[z], nn[z]))
                    obs += int(yy[z])
            p_strat = float(min(1.0, dist[obs:].sum())) if len(dist) > 1 else np.nan
            # i-on bins in zones where j has no estimation bins: compare with an upper bound on j's
            # dropout (largest upper bound over well-sampled zones); Bonferroni with the strata
            out = (nn > 0) & (mm == 0)
            p_out = np.nan
            if out.any():
                ups = [_cp_upper(int(oo[z]), int(mm[z]), gamma) for z in range(Z) if mm[z] >= zone_min_bins]
                eta_u = max(ups) if ups else 1.0
                n_out, y_out = int(nn[out].sum()), int(yy[out].sum())
                p_out = min(1.0, 1 - _binom_cdf(y_out - 1, n_out, eta_u) + gamma)
            ps = [v for v in (p_strat, p_out) if np.isfinite(v)]
            pv[i, j] = min(1.0, len(ps) * min(ps)) if ps else np.nan
            obs = int(yy.sum())
            # certification: least favourable share and a lower bound on j's dropout in the
            # zones where i fires (no estimation bins there: no bound, use 0)
            lows = [_cp_lower(int(oo[z]), int(mm[z]), gamma) if mm[z] > 0 else 0.0 for z in range(Z) if nn[z] > 0]
            eta_l = min(lows)
            etaL[i, j] = eta_l
            N = int(nn.sum())
            o_r = int(math.ceil(b[i, j] * N - 1e-12))
            pc[i, j] = min(1.0, _binom_cdf(obs - o_r, N - o_r, eta_l) + gamma)
    eye = np.eye(n, dtype=bool)
    tot = [np.where(eye, np.nan, x.sum(-1)) for x in (Non, Yon, Mref, Oref)]
    return PairedExactTable(
        p_violation=pv,
        p_certify=pc,
        share_bound=np.where(eye, np.nan, b),
        n_on=tot[0],
        off_on=tot[1],
        n_ref=tot[2],
        off_ref=tot[3],
        eta_lower=etaL,
        params=dict(
            max_ratio=max_ratio, alpha=alpha, gamma=gamma, zones=zones is not None,
            zone_min_bins=zone_min_bins, seed=seed,
        ),
    )


def paired_sample_size(eta: float, up: float, gap: float, alpha: float) -> float:
    """Lower bound on the *i*-on bins needed under lap-level dropout when the design is paired (Prop. D2p).

    ``eta`` is *j*'s within-pass dropout, ``up`` the share of passes in which
    *j* is up, ``gap = r (1 - η_j)(1 - a_j)``.  Counts all *i*-on bins: only the
    share ``up`` of them carries information.  Compare :func:`sample_size` with
    ``delta = 1 - up (1 - eta)``.
    """
    if not (0 < gap and eta + gap <= 1 and 0 < alpha < 0.25 and 0 < up <= 1):
        raise ValueError("need gap > 0, eta + gap <= 1, 0 < up <= 1 and 0 < alpha < 1/4")
    return math.log(1 / (4 * alpha)) * (eta + gap) * (1 - eta - gap) / gap**2 / up


# --- Containment in a union under shared dropout: Theorem D5 -------------------------------------


def union_violation_share(active, reference, groups, sigma, tau) -> dict:
    """Share of the bins where all of ``sigma`` fire that lie outside ``U_tau = ∪_{j∈tau} U_j`` (Theorem D5).

    Under Model M3 (lap gains with any joint law, constant within-field dropout,
    no false positives), the pattern of ``tau`` at bins where all of ``sigma``
    are on is a mixture over ``T ⊆ tau`` (the cells of ``tau`` whose fields
    cover the bin) of known laws: *j* ∉ T off, and ``T`` distributed as in its
    joint reference bins on passes where every cell of ``sigma`` is up.  The
    mixture weights are found by back-substitution; the weight of ``T = ∅`` is
    the violation share (0 iff ``U_sigma ⊆ U_tau`` in *sigma*'s activity).

    Returns ``dict(share=w_empty, weights={T: w_T}, kappa=w_empty / Π(1 - a_j))``;
    ``kappa`` is the corrected ratio for a single ``sigma`` cell.
    """
    from itertools import combinations

    active, reference = _as_bool(active, "active"), _as_bool(reference, "reference")
    groups = np.asarray(groups)
    sigma, tau = tuple(int(s) for s in sigma), tuple(int(t) for t in tau)
    on_s = active[:, sigma].all(axis=1)
    # passes where every cell of sigma is up in its own reference bins
    gid, ginv = np.unique(groups, return_inverse=True)
    up_s = np.ones(len(gid), dtype=bool)
    for i in sigma:
        hit = np.zeros(len(gid), dtype=bool)
        np.logical_or.at(hit, ginv, active[:, i] & reference[:, i])
        up_s &= hit
    in_up = up_s[ginv]
    m = len(tau)
    subsets = [frozenset(c) for k in range(m, -1, -1) for c in combinations(range(m), k)]
    pat = active[:, tau]

    def law(mask, T):
        """P(on-set ∩ T = S) for S ⊆ T over the bins in mask, as a dict."""
        sub = pat[mask][:, sorted(T)] if T else np.zeros((int(mask.sum()), 0), dtype=bool)
        tot = len(sub)
        out = {}
        for k in range(len(T), -1, -1):
            for S in combinations(sorted(T), k):
                want = np.array([t in S for t in sorted(T)], dtype=bool)
                out[frozenset(S)] = np.mean((sub == want).all(axis=1)) if tot else np.nan
        return out

    q = law(on_s, frozenset(range(m)))
    pi = {}
    for T in subsets:
        if not T:
            pi[T] = {frozenset(): 1.0}
            continue
        mask = in_up & reference[:, [tau[t] for t in sorted(T)]].all(axis=1)
        pi[T] = law(mask, T) if mask.any() else None
    w = {}
    for S in subsets:  # largest first
        rest = sum(w[T] * pi[T][S] for T in w if S < T and pi[T] is not None)
        if pi[S] is None or not np.isfinite(pi[S][S]) or pi[S][S] <= 0:
            w[S] = 0.0
            continue
        w[S] = (q[S] - rest) / pi[S][S]
    a = reference.mean(axis=0)
    share = w[frozenset()]
    return dict(
        share=float(share),
        weights={tuple(tau[t] for t in sorted(T)): float(v) for T, v in w.items()},
        kappa=float(share / np.prod([1 - a[t] for t in tau])),
    )
