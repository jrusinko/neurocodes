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
# and depresses activity (see docs/results-taste.md).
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
    min_units: int = 4,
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
        # cross-fitting: the reference for each half comes from fields measured on the other half
        first = np.zeros(session.n_trials, dtype=bool)
        for t in session.tastes:
            idx = np.flatnonzero(cond & (session.tastant == t))
            first[idx[: len(idx) // 2]] = True
        second = cond & ~first
        reference = np.zeros_like(B)
        for use, fit in ((first, second), (second, first)):
            F = _fields_on(session, window, baseline, fit, ref_p)[resp]
            reference[use] = F[:, ti[use]].T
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
