r"""Taste fields, the truth code they define, and single-trial codes.

With a finite stimulus set (here 4 tastants) the receptive field of a neuron
is the set of tastes it responds to, its *taste field*.  Stacking taste fields
gives a 0/1 **neurons x tastes matrix** ``M``.  The *truth code* has one
codeword per taste, the neurons that respond to it (a column of ``M``), plus
the empty word for "no taste".  Its receptive-field relations can be read
straight off ``M`` (docs/theory/taste-boolean-structure.md, Proposition 1):

* ``U_i ∩ U_j = ∅``  iff no taste drives both i and j;
* ``U_i ⊆ U_j``      iff every taste that drives i also drives j.

Taste fields are measured from trial-averaged responses: for each trial, the
response is the mean activity in a response window minus the mean in a
pre-delivery baseline window, and neuron i responds to taste t when these
differences are significantly positive over the trials of t.  The test is an
exact one-sided sign-flip permutation test (valid when, without a response,
the per-trial differences are symmetric about 0 and independent across
trials), with Benjamini-Hochberg control of the false discovery rate over all
neuron x taste pairs of the session.

The *single-trial code* has one codeword per trial: the neurons whose
response on that trial exceeds a threshold.  Inferring relations from it and
comparing with the truth code is the taste analogue of the place-cell check.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product

import numpy as np

from .algebra import PseudoMonomial
from .code import NeuralCode

# Windows in seconds relative to tastant delivery.  The baseline ends 1 s
# before delivery because phasic LC stimulation starts ~0.5-1 s before it
# and depresses activity (see docs/results/taste.md).
BASELINE = (-3.0, -1.0)
EPOCHS = {
    "early": (0.0, 0.5),  # nominal epochs from the spiking literature
    "late": (0.5, 2.0),
    "whole": (0.0, 2.0),
}
# Calcium lags spiking by roughly 0.3-0.5 s; these shift the nominal epochs.
CALCIUM_EPOCHS = {
    "early": (0.5, 1.0),
    "late": (1.0, 2.5),
    "whole": (0.5, 2.5),
}


# ------------------------------------------------------------------ responses
def trial_responses(session, window, baseline=BASELINE) -> np.ndarray:
    """Per-trial response (window mean minus baseline mean): trials x neurons."""
    return session.window_mean(window) - session.window_mean(baseline)


def _sign_matrix(n: int, n_random: int, rng) -> tuple[np.ndarray, bool]:
    if n <= 16:
        return np.array(list(product((1.0, -1.0), repeat=n))), True
    S = rng.choice((1.0, -1.0), size=(n_random, n))
    S[0] = 1.0
    return S, False


def sign_flip_pvalues(d: np.ndarray, n_random: int = 20000, seed: int = 0) -> np.ndarray:
    """One-sided sign-flip test of mean > 0 for each column of ``d`` (trials x tests).

    Exact (all ``2**n`` sign patterns) for up to 16 trials, otherwise Monte
    Carlo with the identity pattern included.  NaN rows are not allowed.
    """
    d = np.asarray(d, dtype=float)
    if d.ndim == 1:
        d = d[:, None]
    S, _ = _sign_matrix(d.shape[0], n_random, np.random.default_rng(seed))
    null = S @ d  # patterns x tests (sums; same ordering as means)
    obs = d.sum(axis=0)
    return ((null >= obs - 1e-12).sum(axis=0)) / S.shape[0]


def benjamini_hochberg(p: np.ndarray, q: float = 0.05) -> np.ndarray:
    """Boolean mask of discoveries at false discovery rate ``q`` (same shape as ``p``)."""
    p = np.asarray(p, dtype=float)
    flat = p.ravel()
    m = flat.size
    if m == 0:
        return np.zeros_like(p, dtype=bool)
    order = np.argsort(flat)
    passed = flat[order] <= q * np.arange(1, m + 1) / m
    out = np.zeros(m, dtype=bool)
    if passed.any():
        k = np.max(np.flatnonzero(passed))
        out[order[: k + 1]] = True
    return out.reshape(p.shape)


@dataclass
class TasteFields:
    """Taste fields of one session and condition."""

    matrix: np.ndarray  # neurons x tastes, bool: the Boolean matrix M
    pvalues: np.ndarray  # neurons x tastes
    effect: np.ndarray  # neurons x tastes, mean response (ΔF/noise)
    tastes: list[str]
    window: tuple[float, float]
    baseline: tuple[float, float]
    stim: bool | None
    n_trials: np.ndarray  # trials per taste

    @property
    def responsive(self) -> np.ndarray:
        """Indices of neurons with a nonempty taste field."""
        return np.flatnonzero(self.matrix.any(axis=1))

    def breadth(self) -> np.ndarray:
        """Number of responsive neurons that respond to exactly k tastes, k = 1..m."""
        sizes = self.matrix[self.responsive].sum(axis=1)
        return np.array([(sizes == k).sum() for k in range(1, self.matrix.shape[1] + 1)])

    def field_counts(self) -> dict[frozenset, int]:
        """How many neurons have each taste field (as a set of taste names)."""
        out: dict = {}
        for row in self.matrix:
            key = frozenset(t for t, b in zip(self.tastes, row) if b)
            out[key] = out.get(key, 0) + 1
        return out

    def zscores(self) -> np.ndarray:
        """Signed confidence of each entry: probit of the one-sided p-value (positive = responds)."""
        from statistics import NormalDist

        nd = NormalDist()
        p = np.clip(self.pvalues, 1e-12, 1 - 1e-12)
        return np.vectorize(lambda x: -nd.inv_cdf(x))(p)


def taste_fields(
    session,
    window=EPOCHS["whole"],
    baseline=BASELINE,
    stim: bool | None = False,
    q: float = 0.05,
    min_effect: float = 0.0,
    neurons=None,
) -> TasteFields:
    """Measure every neuron's taste field with a sign-flip test and BH-FDR control.

    ``stim=False`` uses control trials, ``True`` stimulation trials, ``None``
    all trials.  An entry of the matrix is 1 when the test is a discovery at
    FDR ``q`` and the mean response exceeds ``min_effect`` (ΔF/noise).
    """
    d = trial_responses(session, window, baseline)
    if neurons is not None:
        d = d[:, neurons]
    tastes = list(session.tastes)
    n, m = d.shape[1], len(tastes)
    P = np.ones((n, m))
    E = np.zeros((n, m))
    counts = np.zeros(m, dtype=int)
    for k, t in enumerate(tastes):
        sel = session.trials(stim=stim, taste=t)
        counts[k] = sel.sum()
        if counts[k] == 0:
            continue
        P[:, k] = sign_flip_pvalues(d[sel])
        E[:, k] = d[sel].mean(axis=0)
    M = benjamini_hochberg(P, q) & (E > min_effect)
    return TasteFields(M, P, E, tastes, tuple(window), tuple(baseline), stim, counts)


# ---------------------------------------------------------------- truth code
def truth_code(M: np.ndarray, include_silent: bool = True, labels=None) -> NeuralCode:
    """The code with one codeword per taste (a column of M), plus the empty word."""
    M = np.asarray(M, dtype=bool)
    words = [frozenset(np.flatnonzero(M[:, k]).tolist()) for k in range(M.shape[1])]
    if include_silent:
        words.append(frozenset())
    return NeuralCode(words, n=M.shape[0], labels=labels)


def truth_relations(M: np.ndarray, include_silent: bool = True) -> set[PseudoMonomial]:
    """Degree <= 2 part of the canonical form of :func:`truth_code`, read off M directly.

    Uses Proposition 1 of docs/theory/taste-boolean-structure.md, so it costs
    O(n^2 m) instead of running the canonical-form algorithm on n neurons.
    Assumes ``include_silent`` (the empty word is a codeword), which rules
    out every relation with ``sigma`` empty.
    """
    M = np.asarray(M, dtype=bool)
    if not include_silent:
        raise NotImplementedError("only the code with the silent word is supported")
    n = M.shape[0]
    silent = ~M.any(axis=1)
    out = {PseudoMonomial({i}, ()) for i in np.flatnonzero(silent)}
    live = np.flatnonzero(~silent)
    Mi = M[live].astype(int)
    overlap = Mi @ Mi.T  # tastes driving both
    sizes = Mi.sum(axis=1)
    for a in range(len(live)):
        for b in range(len(live)):
            if a == b:
                continue
            i, j = int(live[a]), int(live[b])
            if a < b and overlap[a, b] == 0:
                out.add(PseudoMonomial({i, j}, ()))
            if overlap[a, b] == sizes[a]:  # every taste of i drives j: U_i ⊆ U_j
                out.add(PseudoMonomial({i}, {j}))
    assert n == M.shape[0]
    return out


# --------------------------------------------------------- single-trial codes
def null_thresholds(session, window, baseline=BASELINE, quantile: float = 0.95, stim: bool | None = False):
    """Per-neuron activity threshold from pre-delivery pseudo-responses.

    On each (control) trial a pseudo-window as long as ``window`` is placed at
    the end of the pre-delivery period (ending where ``baseline`` ends) and
    compared with the stretch before it, at most as long as ``baseline``.  No
    taste has been delivered yet, so the ``quantile`` of these pseudo-responses
    makes each neuron's per-trial false-positive rate about ``1 - quantile``.
    """
    L = window[1] - window[0]
    B = baseline[1] - baseline[0]
    pseudo = (baseline[1] - L, baseline[1])
    pre = (max(float(session.times[0]), pseudo[0] - B), pseudo[0])
    if pre[1] - pre[0] < 0.5 - 1e-9:
        raise ValueError("window too long for a pre-delivery null")
    sel = session.trials(stim=stim)
    null = session.window_mean(pseudo)[sel] - session.window_mean(pre)[sel]
    return np.quantile(null, quantile, axis=0)


def binarize_trials(
    session,
    window,
    baseline=BASELINE,
    threshold: float | np.ndarray | str = "null",
    quantile: float = 0.95,
) -> np.ndarray:
    """0/1 trials x neurons matrix: neuron active on a trial when its response exceeds ``threshold``.

    ``threshold="null"`` uses :func:`null_thresholds` (control trials); a
    number is an absolute threshold in ΔF/noise units.
    """
    d = trial_responses(session, window, baseline)
    if isinstance(threshold, str):
        if threshold != "null":
            raise ValueError("threshold must be 'null' or a number")
        threshold = null_thresholds(session, window, baseline, quantile)
    return d > threshold


def single_trial_code(B: np.ndarray, trials=None, neurons=None) -> NeuralCode:
    """Code with one observation per selected trial (rows of ``B``)."""
    B = np.asarray(B, dtype=bool)
    if trials is not None:
        B = B[trials]
    if neurons is not None:
        B = B[:, neurons]
    return NeuralCode.from_binary_matrix(B)


def field_noise(B: np.ndarray, M: np.ndarray, taste_index: np.ndarray, trials=None) -> tuple[np.ndarray, np.ndarray]:
    """Per-neuron dropout and false-positive rates of single trials relative to taste fields.

    dropout δ_i = P(i off on a trial | the trial's taste is in i's field);
    false positive ε_i = P(i on | taste not in the field).  NaN where undefined.
    These are the quantities of Theorem 3 of the theory notes, estimated
    directly because trials are labelled (W2 input).
    """
    B = np.asarray(B, dtype=bool)
    if trials is not None:
        B, taste_index = B[trials], np.asarray(taste_index)[trials]
    inside = np.asarray(M, dtype=bool)[:, taste_index].T  # trials x neurons
    with np.errstate(invalid="ignore", divide="ignore"):
        drop = ((~B) & inside).sum(0) / inside.sum(0)
        fp = (B & ~inside).sum(0) / (~inside).sum(0)
    return drop, fp


# ------------------------------------------------- dropout-aware containment (W2)
def containment_recovery(
    session,
    window,
    baseline=BASELINE,
    stim: bool | None = False,
    split: bool = True,
    q: float = 0.05,
    max_ratio: float = 0.3,
    alpha: float = 1e-3,
    min_units: int = 8,
    n_boot: int = 200,
    seed: int = 0,
    ref_p: float = 0.05,
) -> dict:
    """Recover the truth code's containments ``U_i ⊆ U_j`` from single trials with W2's dropout-aware test.

    The truth matrix M comes from all trials of the condition.  The test
    (:func:`neurocodes.dropout.containment_test`, one group per trial) needs
    *reference* trials, those whose taste is in each neuron's field.  With
    ``split=True`` (cross-fitting) the trials of each taste are split in two
    halves, and the reference for one half comes from fields measured on the
    other half (uncorrected one-sided sign-flip p <= ``ref_p``; 6 trials allow
    p >= 1/64, so FDR control would leave almost no fields).  A trial's own
    activity then never decides whether it counts as a field trial.  With
    ``split=False`` the reference is M itself, which reuses the tested trials
    and is optimistic.

    Returns counts of true, recovered and accepted containments among the
    responsive neurons.
    """
    from .dropout import containment_test

    full = taste_fields(session, window, baseline, stim=stim, q=q)
    resp = full.responsive
    out = dict(n_true=0, recovered=0, accepted=0, n_test_trials=0)
    if len(resp) < 2:
        return out
    M = full.matrix[resp]
    cond = session.trials(stim=stim)
    B = binarize_trials(session, window, baseline)[:, resp]
    ti = session.taste_index
    if split:
        reference = crossfit_reference(session, window, baseline, stim, resp, ref_p)
    else:
        reference = M[:, ti].T
    B, reference = B[cond], reference[cond]
    ct = containment_test(
        B,
        reference,
        groups=np.arange(B.shape[0]),
        max_ratio=max_ratio,
        alpha=alpha,
        min_units=min_units,
        n_boot=n_boot,
        seed=seed,
    )
    truth = {(min(p.sigma), min(p.tau)) for p in truth_relations(M) if p.relation_type == 2}
    acc = {(int(i), int(j)) for i, j in zip(*np.nonzero(ct.accepted))}
    out.update(n_true=len(truth), recovered=len(acc & truth), accepted=len(acc), n_test_trials=int(cond.sum()))
    return out


def _fields_on(session, window, baseline, trials, p_max):
    """Taste-field matrix from a subset of trials (all neurons), uncorrected p <= ``p_max``."""
    d = trial_responses(session, window, baseline)
    m = len(session.tastes)
    P = np.ones((session.n_neurons, m))
    E = np.zeros((session.n_neurons, m))
    for k, t in enumerate(session.tastes):
        sel = trials & (session.tastant == t)
        if sel.any():
            P[:, k] = sign_flip_pvalues(d[sel])
            E[:, k] = d[sel].mean(axis=0)
    return (P <= p_max) & (E > 0)


def crossfit_reference(session, window, baseline, stim, neurons, ref_p: float = 0.05) -> np.ndarray:
    """Cross-fitted reference (trials x neurons): is the trial's taste in the neuron's field?

    The trials of each taste (in condition ``stim``) are split into halves;
    a trial's reference comes from fields measured on the *other* half
    (uncorrected one-sided sign-flip p <= ``ref_p``), so a trial's own
    activity never decides whether it counts as a field trial.  Rows outside
    the condition are False.
    """
    cond = session.trials(stim=stim)
    first = np.zeros(session.n_trials, dtype=bool)
    for t in session.tastes:
        idx = np.flatnonzero(cond & (session.tastant == t))
        first[idx[: len(idx) // 2]] = True
    second = cond & ~first
    ti = session.taste_index
    reference = np.zeros((session.n_trials, len(neurons)), dtype=bool)
    for use, fit in ((first, second), (second, first)):
        F = _fields_on(session, window, baseline, fit, ref_p)[neurons]
        reference[use] = F[:, ti[use]].T
    return reference


# ------------------------------------------- exact test + dropout correction
@dataclass
class ExactContainments:
    """All pairwise containments ``U_i ⊆ U_j`` tested with an exact p-value and a dropout-corrected ratio."""

    p_value: np.ndarray  # (n, n) Fisher exact lower tail of the violations given the margins
    kappa: np.ndarray  # (n, n) dropout-corrected ratio κ̃ (0: containment, 1: independence)
    kappa_raw: np.ndarray  # (n, n) plain ratio O / E
    delta: np.ndarray  # (n,) dropout of each neuron from its reference trials
    accepted: np.ndarray  # (n, n) p <= alpha and κ̃ <= max_ratio (and enough data)
    params: dict

    def relations(self) -> list[PseudoMonomial]:
        return [PseudoMonomial((int(i),), (int(j),)) for i, j in zip(*np.nonzero(self.accepted))]


def exact_corrected_containments(
    active,
    reference,
    alpha: float = 1e-3,
    max_ratio: float = 0.3,
    min_on: int = 4,
    min_ref: int = 4,
) -> ExactContainments:
    r"""W1's exact test combined with W2's dropout correction, for every pair (i, j).

    Rows of ``active`` (observations x neurons) are independent observations,
    here trials.  For ``U_i ⊆ U_j`` the violations are ``V = #{i on, j off}``.

    * **Evidence (W1).**  Given the margins ``n_i = #{i on}`` and
      ``K_j = #{j off}``, independence makes ``V`` hypergeometric, so
      ``p = P(Hyp(T, K_j, n_i) <= V)`` is Fisher's exact lower tail, the
      two-factor case of the exact conditional test (calibration note,
      Theorem 15).
    * **Effect size (W2).**  With ``δ_j`` the share of j's reference
      observations in which j is off, the dropout-corrected ratio is
      ``κ̃ = (V/T - p_i δ_j) / (p_i (1 - p_j - δ_j))`` (dropout note,
      Theorem D1): 0 for a true containment whatever j's dropout, 1 under
      independence.

    A pair is accepted when ``p <= alpha``, ``κ̃ <= max_ratio``,
    ``n_i >= min_on``, j has at least ``min_ref`` reference observations and
    ``1 - p_j - δ_j > 0``.  Because acceptance requires the exact p-value, a
    pair of independent neurons is accepted with probability at most
    ``alpha`` whatever the reference and δ (theory note, Proposition 8).
    """
    from .calibrated import _hyper_pmf, _log_factorials

    A = np.asarray(active, dtype=bool)
    R = np.asarray(reference, dtype=bool)
    T, n = A.shape
    on = A.sum(axis=0)
    off = T - on
    V = A.T.astype(int) @ (~A).astype(int)  # V[i, j] = #{i on, j off}
    lf = _log_factorials(T)
    # cdf table: P(Hyp(T, K, n) <= k) for every K, n, k
    cdf = np.ones((T + 1, T + 1, T + 1))
    for K in range(T + 1):
        for m in range(T + 1):
            ks, pm = _hyper_pmf(T, K, m, lf)
            c = np.zeros(T + 1)
            c[ks] = pm
            cdf[K, m] = np.minimum(1.0, np.cumsum(c))
    P = cdf[off[None, :], on[:, None], V]
    n_ref = R.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        delta = np.where(n_ref > 0, (R & ~A).sum(axis=0) / np.maximum(n_ref, 1), np.nan)
        pi, pj = on / T, on / T
        den = pi[:, None] * (1 - pj[None, :] - delta[None, :])
        kappa = (V / T - pi[:, None] * delta[None, :]) / den
        kappa_raw = (V / T) / (pi[:, None] * (1 - pj[None, :]))
    eye = np.eye(n, dtype=bool)
    ok = ~eye & (on[:, None] >= min_on) & (n_ref[None, :] >= min_ref) & (den > 0) & np.isfinite(kappa)
    accepted = ok & (P <= alpha) & (kappa <= max_ratio)
    P = np.where(eye, np.nan, P)
    return ExactContainments(
        P,
        kappa,
        kappa_raw,
        delta,
        accepted,
        dict(alpha=alpha, max_ratio=max_ratio, min_on=min_on, min_ref=min_ref, T=T),
    )


def _fnch_lower_tail(v: int, T: int, K: int, m: int, omega: float, lf: np.ndarray) -> float:
    """P(V <= v) for Fisher's noncentral hypergeometric: P(V = k) ∝ C(K, k) C(T - K, m - k) ω^k."""
    if omega <= 0:
        return 1.0
    if not np.isfinite(omega):
        return 1.0 if v >= min(K, m) else 0.0
    ks = np.arange(max(0, m + K - T), min(K, m) + 1)
    logw = (lf[K] - lf[ks] - lf[K - ks]) + (lf[T - K] - lf[m - ks] - lf[T - K - m + ks]) + ks * np.log(omega)
    w = np.exp(logw - logw.max())
    return float(min(1.0, w[ks <= v].sum() / w.sum()))


def boundary_odds(p_i: float, p_j: float, delta: float, r: float) -> float:
    r"""Odds ratio ω of the cell (i on, j off) on the boundary κ̃ = r, for margins p_i, p_j and dropout δ.

    The boundary is ``π10 = p_i (δ + r (1 - p_j - δ))``; with the margins fixed the
    other cells follow, and ``ω = π10 π01 / (π11 π00)``.  ω increases with π10, so
    ``κ̃ >= r`` is the same as ``ω >= boundary_odds(...)`` (theory note, Proposition 9).
    Returns 0 when the boundary is at or below the smallest feasible π10 (the null
    then contains every table) and ``inf`` when it is at or above the largest.
    """
    b = p_i * (delta + r * (1.0 - p_j - delta))
    lo, hi = max(0.0, p_i - p_j), min(p_i, 1.0 - p_j)
    if b <= lo:
        return 0.0
    if b >= hi:
        return float("inf")
    p11 = p_i - b
    p01 = p_j - p11
    p00 = 1.0 - p_i - p01
    return float(b * p01 / (p11 * p00))


def _clopper_pearson_lower(k: int, n: int, level: float) -> float:
    """One-sided lower Clopper-Pearson bound for a binomial proportion (bisection, no scipy)."""
    if k == 0:
        return 0.0
    lf = _log_factorials(n)

    def upper_tail(q):  # P(Bin(n, q) >= k)
        js = np.arange(k, n + 1)
        with np.errstate(divide="ignore"):
            lp = lf[n] - lf[js] - lf[n - js] + js * np.log(q) + (n - js) * np.log1p(-q)
        return float(np.exp(lp).sum())

    a, b = 0.0, k / n
    for _ in range(60):
        mid = (a + b) / 2
        if upper_tail(mid) < level:
            a = mid
        else:
            b = mid
    return a


def _log_factorials(n: int) -> np.ndarray:
    return np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, n + 1)))])


@dataclass
class CompositeContainments:
    """All pairwise containments tested against the composite null κ̃ >= r (theory note, P9)."""

    p_value: np.ndarray  # (n, n) noncentral-hypergeometric lower tail at the boundary κ̃ = r
    omega0: np.ndarray  # (n, n) boundary odds ratio used for each pair
    kappa: np.ndarray  # (n, n) dropout-corrected ratio κ̃ (point estimate, plug-in δ)
    delta: np.ndarray  # (n,) δ used in the boundary (plug-in or lower confidence bound)
    accepted: np.ndarray  # (n, n) p <= alpha (and enough data)
    params: dict

    def relations(self) -> list[PseudoMonomial]:
        return [PseudoMonomial((int(i),), (int(j),)) for i, j in zip(*np.nonzero(self.accepted))]


def composite_containments(
    active,
    reference,
    r: float = 0.3,
    alpha: float = 1e-3,
    min_on: int = 4,
    min_ref: int = 4,
    delta_bound: str = "plugin",
    delta_level: float | None = None,
) -> CompositeContainments:
    r"""Test every pair (i, j) against the composite null "κ̃_ij >= r" rather than independence.

    Rows of ``active`` are independent trials.  Given the margins, the count
    ``V = #{i on, j off}`` has Fisher's noncentral hypergeometric law with odds
    ratio ω; the null κ̃ >= r is ω >= ω_r, where ω_r = :func:`boundary_odds`
    at the observed margins and dropout δ_j.  The p-value is the lower tail of
    V at ω_r, the largest lower tail over the null (the family has monotone
    likelihood ratio in ω).  A pair is accepted when ``p <= alpha``: there is
    evidence that j's field contains i's up to a share r of i's trials, after
    j's dropout is discounted.

    ``delta_bound="plugin"`` uses δ̂_j from the reference trials;
    ``"lower"`` uses a one-sided lower Clopper-Pearson bound at level
    ``delta_level`` (default ``alpha``), which makes the test valid at level
    ``alpha + delta_level`` when the reference trials are independent of the
    tested ones (P9c).  With ``r = 1`` and δ = 0 this is Fisher's test of
    independence, and for r < 1 every acceptance is also an acceptance of the
    independence test at the same α (P9b).
    """
    A = np.asarray(active, dtype=bool)
    R = np.asarray(reference, dtype=bool)
    T, n = A.shape
    on = A.sum(axis=0)
    off = T - on
    V = A.T.astype(int) @ (~A).astype(int)
    n_ref = R.sum(axis=0)
    k_off = (R & ~A).sum(axis=0)
    delta_hat = np.where(n_ref > 0, k_off / np.maximum(n_ref, 1), np.nan)
    if delta_bound == "plugin":
        delta = delta_hat
    elif delta_bound == "lower":
        lvl = alpha if delta_level is None else delta_level
        delta = np.array(
            [_clopper_pearson_lower(int(k), int(m), lvl) if m > 0 else np.nan for k, m in zip(k_off, n_ref)]
        )
    else:
        raise ValueError("delta_bound must be 'plugin' or 'lower'")
    lf = _log_factorials(T)
    P = np.full((n, n), np.nan)
    W = np.full((n, n), np.nan)
    p = on / T
    with np.errstate(invalid="ignore", divide="ignore"):
        den = p[:, None] * (1 - p[None, :] - delta_hat[None, :])
        kappa = (V / T - p[:, None] * delta_hat[None, :]) / den
    ok = (on[:, None] >= min_on) & (n_ref[None, :] >= min_ref) & ~np.eye(n, dtype=bool)
    for i, j in zip(*np.nonzero(ok)):
        d = delta[j]
        if not np.isfinite(d) or 1 - p[j] - d <= 0:
            ok[i, j] = False
            continue
        w = boundary_odds(p[i], p[j], d, r)
        W[i, j] = w
        P[i, j] = _fnch_lower_tail(int(V[i, j]), T, int(off[j]), int(on[i]), w, lf)
    accepted = ok & (np.nan_to_num(P, nan=1.0) <= alpha)
    return CompositeContainments(
        P,
        W,
        kappa,
        delta,
        accepted,
        dict(r=r, alpha=alpha, min_on=min_on, min_ref=min_ref, delta_bound=delta_bound, T=T),
    )


# ------------------------------------------------------------ threshold sweep
def response_threshold_sweep(
    session,
    window,
    thetas=(0.1, 0.2, 0.3, 0.4, 0.5, 0.6),
    baseline=BASELINE,
    stim: bool | None = False,
    alpha: float = 1e-3,
    max_ratio: float = 0.3,
    q: float = 0.05,
    n_boot: int = 200,
    tests=("W1", "W2", "W1+W2"),
    composite_r: float | None = None,
) -> dict:
    """Single-trial relation recovery across activity thresholds (W3), with three tests.

    A neuron is active on a trial when its response is at least ``theta``
    times its own peak response (99th percentile over the condition's trials),
    the trial-level analogue of W3's peak-fraction threshold.  At each
    ``theta`` this runs W1's calibrated test (``relation_tests``, thinned,
    spacing 1, degree <= 2), W2's dropout-aware test through W3's
    :func:`neurocodes.threshold.containment_sweep`, and the combined exact +
    dropout-corrected test, the last two with cross-fitted reference fields.
    Returns, per test, the accepted relation sets at each threshold and
    recall / precision against the truth code, plus the same for relations
    accepted at a majority of thresholds ("persistent").

    ``tests`` picks the tests to run; ``"composite"`` adds
    :func:`composite_containments` (null κ̃ >= ``composite_r``, default
    ``max_ratio``, plug-in δ) and ``"composite-lower"`` the same with a lower
    confidence bound on δ.
    """
    from .calibrated import relation_tests
    from .threshold import containment_sweep

    full = taste_fields(session, window, baseline, stim=stim, q=q)
    resp = full.responsive
    if len(resp) < 2:
        return {}
    M = full.matrix[resp]
    truth = truth_relations(M)
    t2 = {p for p in truth if p.relation_type == 2}
    t1 = {p for p in truth if p.relation_type == 1 and p.degree == 2}
    cond = session.trials(stim=stim)
    rates = np.maximum(trial_responses(session, window, baseline)[cond][:, resp], 0.0)
    ref = crossfit_reference(session, window, baseline, stim, resp)[cond]
    thetas = np.asarray(thetas, dtype=float)
    if "W2" in tests:
        sweep = containment_sweep(
            rates, thetas, ref, groups=np.arange(len(rates)), max_ratio=max_ratio, alpha=alpha, n_boot=n_boot
        )
    from .binarize import binarize_rates

    cr = max_ratio if composite_r is None else composite_r
    sets = {name: [] for name in tests}
    for k, th in enumerate(thetas):
        A = binarize_rates(rates, th)
        if "W1" in tests:
            cal = relation_tests(
                A,
                max_degree=2,
                alpha=alpha,
                max_ratio=max_ratio,
                method="thinned",
                spacing=1,
                segments=np.arange(len(A)),
            )
            sets["W1"].append({r.pm for r in cal})
        if "W2" in tests:
            acc = sweep.accepted[..., k]
            sets["W2"].append({PseudoMonomial((int(i),), (int(j),)) for i, j in zip(*np.nonzero(acc))})
        if "W1+W2" in tests:
            sets["W1+W2"].append(set(exact_corrected_containments(A, ref, alpha, max_ratio).relations()))
        if "composite" in tests:
            sets["composite"].append(set(composite_containments(A, ref, cr, alpha).relations()))
        if "composite-lower" in tests:
            sets["composite-lower"].append(
                set(composite_containments(A, ref, cr, alpha, delta_bound="lower").relations())
            )
    out = dict(thetas=thetas.tolist(), n_type1=len(t1), n_type2=len(t2), tests={})
    half = len(thetas) / 2
    for name, ss in sets.items():
        rows = []
        for acc in ss:
            rows.append(_score(acc, t1, t2, M))
        counts: dict = {}
        for acc in ss:
            for pm in acc:
                counts[pm] = counts.get(pm, 0) + 1
        persistent = {pm for pm, c in counts.items() if c > half}
        out["tests"][name] = dict(per_threshold=rows, persistent=_score(persistent, t1, t2, M))
    return out


def _score(acc, t1, t2, M) -> dict:
    from .algebra import in_neural_ideal

    truth = truth_code(M)
    a2 = {p for p in acc if p.relation_type == 2}
    a1 = {p for p in acc if p.relation_type == 1}
    correct = sum(in_neural_ideal(p, truth) for p in acc)
    return dict(
        accepted=len(acc),
        correct=int(correct),
        type2_recovered=len(a2 & t2),
        type1_recovered=len(a1 & t1),
    )
