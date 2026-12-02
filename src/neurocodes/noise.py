r"""Receptive-field relations that survive noise: a statistical canonical form.

An exact RF relation says some pattern *never* occurs, e.g. ``U_i ∩ U_j = ∅``
means neurons i and j are never co-active.  One stray spike breaks it.  Here a
relation is accepted when its pattern occurs far *less* often than it would
if the neurons fired independently at their observed rates.

For a pseudo-monomial ``p = x_sigma * prod_tau (1 - x_j)`` let ``O`` be the
number of observations at which ``p = 1`` (the relation's violations), and

.. math::  E = T \prod_{i\in\sigma} p_i \prod_{j\in\tau} (1-p_j)

the number expected under independence, where ``p_i`` is the fraction of the
``T`` observations in which neuron ``i`` is active.  The relation is accepted
when ``O <= max_ratio * E`` *and* the Poisson probability of seeing at most
``O`` events when ``E`` are expected is below ``alpha``.  The second condition
needs ``E`` large enough, so relations about neurons that are rarely active
are not accepted only for lack of data.

As with the exact canonical form, only minimal accepted relations are kept.
With noise-free data, any relation of the exact canonical form whose ``E`` is
large enough is accepted.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .algebra import PseudoMonomial
from .code import NeuralCode


def _poisson_cdf(k: float, mu: float) -> float:
    """P(Poisson(mu) <= k), computed in log space to avoid overflow."""
    if mu <= 0:
        return 1.0
    k = int(math.floor(k))
    if k < 0:
        return 0.0
    terms = [i * math.log(mu) - mu - math.lgamma(i + 1) for i in range(k + 1)]
    m = max(terms)
    return min(1.0, math.exp(m) * sum(math.exp(t - m) for t in terms))


def _has_accepted_divisor(sigma, tau, accepted_keys) -> bool:
    """Whether a proper divisor of x_sigma (1-x)_tau is already accepted (set lookups, not a scan)."""
    if not accepted_keys:
        return False
    items = [(0, i) for i in sigma] + [(1, j) for j in tau]
    for r in range(1, len(items)):
        for sub in combinations(items, r):
            key = (frozenset(i for t, i in sub if t == 0), frozenset(i for t, i in sub if t == 1))
            if key in accepted_keys:
                return True
    return False


@dataclass(frozen=True)
class ScoredRelation:
    pm: PseudoMonomial
    observed: float  # violations seen
    expected: float  # violations expected if neurons were independent
    p_value: float

    @property
    def ratio(self) -> float:
        return self.observed / self.expected if self.expected else float("nan")

    def describe(self, labels=None) -> str:
        return self.pm.describe(labels)


def significant_relations(
    code: NeuralCode,
    max_degree: int = 3,
    max_ratio: float = 0.2,
    alpha: float = 1e-3,
    include_type3: bool = False,
) -> list[ScoredRelation]:
    """Minimal RF relations whose violations are significantly rarer than chance.

    Parameters
    ----------
    code: observed code with counts (usually the raw, unfiltered one).
    max_degree: largest ``|sigma| + |tau|`` considered.
    max_ratio: accept only if observed violations <= ``max_ratio`` x expected.
    alpha: Poisson tail probability required (a per-relation threshold; with
        many candidate relations, keep it small).
    include_type3: Type-3 relations (``X ⊆ ∪ U_tau``, i.e. "some neuron in tau
        is always active") are skipped by default, because in time-binned data
        the all-silent codeword is common for reasons unrelated to coverage.
    """

    def accept(n_obs, E):
        ok = (E > 0) & (n_obs <= max_ratio * E)
        out = np.zeros_like(ok)
        for idx in np.flatnonzero(ok):
            out[idx] = _poisson_cdf(n_obs[idx], E[idx]) <= alpha
        return out

    found = scan_relations(code, max_degree, accept, min_sigma=0 if include_type3 else 1)
    return [ScoredRelation(pm, o, e, _poisson_cdf(o, e)) for pm, o, e in found]


def scan_relations(code: NeuralCode, max_degree: int, accept, min_sigma: int = 0, with_candidates: bool = False):
    """Minimal pseudo-monomials of degree <= ``max_degree`` passing ``accept(observed, expected)``.

    With ``with_candidates`` the rule is called as ``accept(observed, expected,
    sigma, taus)``, so it can look at the candidates themselves (for example to
    compute a p-value from the time series, as :mod:`neurocodes.calibrated` does).

    Candidates are visited by increasing degree, and a candidate is skipped
    when one of its divisors was already accepted, so the result is exactly
    the set of minimal accepted pseudo-monomials, for any ``accept`` rule
    (docs/theory/statistical-canonical-form.md, Lemma 1).  Acceptance need not
    pass to multiples, so a multiple of an output relation is implied by the
    output but may fail the test on its own.  For each ``sigma`` the counts
    for all ``tau`` of size 1 or 2 are computed at once with matrix products,
    which keeps codes on 50+ neurons fast.

    Returns a list of ``(PseudoMonomial, observed, expected)``.
    """
    words = list(code.counts)
    if not words:
        return []
    n = code.n
    W = np.zeros((len(words), n), dtype=bool)
    for r, w in enumerate(words):
        W[r, list(w)] = True
    weights = np.array([code.counts[w] for w in words], dtype=float)
    T = weights.sum()
    p = (W * weights[:, None]).sum(axis=0) / T
    off = (~W).astype(float)
    found: list = []
    keys: set = set()
    for deg in range(1, max_degree + 1):
        for s in range(min_sigma, deg + 1):
            k = deg - s
            for sigma in combinations(range(n), s):
                sig = list(sigma)
                on = W[:, sig].all(axis=1) if sig else np.ones(len(words), dtype=bool)
                wv = weights * on
                p_sigma = float(np.prod(p[sig])) if sig else 1.0
                if k == 0:
                    taus = [()]
                    obs = np.array([wv.sum()])
                    E = np.array([T * p_sigma])
                elif k == 1:
                    taus = [(j,) for j in range(n) if j not in sigma]
                    idx = np.array([t[0] for t in taus], dtype=int)
                    obs = (wv @ off)[idx]
                    E = T * p_sigma * (1 - p[idx])
                elif k == 2:
                    rest = [j for j in range(n) if j not in sigma]
                    taus = list(combinations(rest, 2))
                    if not taus:
                        continue
                    M = (off * wv[:, None]).T @ off
                    a = np.array([t[0] for t in taus])
                    b = np.array([t[1] for t in taus])
                    obs = M[a, b]
                    E = T * p_sigma * (1 - p[a]) * (1 - p[b])
                else:
                    rest = [j for j in range(n) if j not in sigma]
                    taus = list(combinations(rest, k))
                    obs = np.array([wv[~W[:, list(t)].any(axis=1)].sum() for t in taus])
                    E = np.array([T * p_sigma * float(np.prod(1 - p[list(t)])) for t in taus])
                if not taus:
                    continue
                ok = accept(obs, E, sigma, taus) if with_candidates else accept(obs, E)
                for i in np.flatnonzero(ok):
                    tau = taus[i]
                    if _has_accepted_divisor(sigma, tau, keys):
                        continue
                    found.append((PseudoMonomial(sigma, tau), float(obs[i]), float(E[i])))
                    keys.add((frozenset(sigma), frozenset(tau)))
    return found


def expected_violations(code: NeuralCode, pm: PseudoMonomial) -> tuple[float, float]:
    """(observed, expected-under-independence) violation counts of one relation in ``code``."""
    T = code.total
    if not T:
        return 0.0, 0.0
    p = np.zeros(code.n)
    for w, k in code.counts.items():
        for i in w:
            p[i] += k
    p /= T
    observed = float(sum(k for w, k in code.counts.items() if pm(w)))
    expected = T * float(np.prod(p[list(pm.sigma)])) * float(np.prod(1 - p[list(pm.tau)]))
    return observed, expected


def detectable(code: NeuralCode, pm: PseudoMonomial, alpha: float = 1e-3) -> bool:
    """Whether ``pm`` could pass :func:`significant_relations` at all with this much data.

    Even with zero violations the Poisson test needs ``exp(-E) <= alpha``,
    i.e. ``E >= ln(1/alpha)`` expected violations under independence.  This
    counts bins as independent; with autocorrelated activity (episodes of L
    bins) roughly L times more data is needed (theory notes, Theorem 9).
    """
    return expected_violations(code, pm)[1] >= math.log(1 / alpha)
