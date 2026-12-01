"""Compare a code inferred from spikes with a ground-truth code, and test against chance.

The key quantity is *relation agreement*: of the minimal RF relations in the
canonical form of one code, how many hold in the other.  A relation of
``CF(J_truth)`` holds in the inferred code exactly when the corresponding
pseudo-monomial vanishes on every inferred codeword.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from .algebra import canonical_form, in_neural_ideal
from .code import NeuralCode


@dataclass
class CodeComparison:
    n_truth_codewords: int
    n_inferred_codewords: int
    codeword_precision: float  # inferred codewords that occur in the truth code
    codeword_recall: float  # truth codewords that were observed
    relation_recall: float  # truth CF relations that hold in the inferred code
    relation_precision: float  # inferred CF relations that hold in the truth code
    n_truth_relations: int
    n_inferred_relations: int

    def as_dict(self) -> dict:
        return dict(self.__dict__)


def compare_codes(inferred: NeuralCode, truth: NeuralCode, cf_inferred=None, cf_truth=None) -> CodeComparison:
    if inferred.n != truth.n:
        raise ValueError("codes must be on the same neurons")
    cf_i = canonical_form(inferred) if cf_inferred is None else cf_inferred
    cf_t = canonical_form(truth) if cf_truth is None else cf_truth
    inf_words, true_words = inferred.codewords, truth.codewords
    return CodeComparison(
        n_truth_codewords=len(true_words),
        n_inferred_codewords=len(inf_words),
        codeword_precision=len(inf_words & true_words) / len(inf_words) if inf_words else float("nan"),
        codeword_recall=len(inf_words & true_words) / len(true_words) if true_words else float("nan"),
        relation_recall=float(np.mean([in_neural_ideal(p, inf_words) for p in cf_t])) if cf_t else float("nan"),
        relation_precision=float(np.mean([in_neural_ideal(p, true_words) for p in cf_i])) if cf_i else float("nan"),
        n_truth_relations=len(cf_t),
        n_inferred_relations=len(cf_i),
    )


def circular_shift(spike_times, t_min: float, t_max: float, rng: np.random.Generator):
    """Shift each neuron's spikes by an independent random offset, wrapping around [t_min, t_max).

    Keeps every neuron's firing statistics but destroys the alignment between
    neurons and with the stimulus: the standard null model for co-firing.
    """
    span = t_max - t_min
    out = []
    for st in spike_times:
        st = np.asarray(st, dtype=float)
        st = st[(st >= t_min) & (st < t_max)]
        out.append(np.sort(t_min + (st - t_min + rng.uniform(0, span)) % span))
    return out


def null_distribution(stat: Callable[[np.random.Generator], float], n_shuffles: int = 100, seed: int = 0) -> np.ndarray:
    """Evaluate ``stat(rng)`` on ``n_shuffles`` surrogate data sets."""
    rng = np.random.default_rng(seed)
    return np.array([stat(rng) for _ in range(n_shuffles)])


def empirical_p(observed: float, null: np.ndarray, greater: bool = True) -> float:
    """One-sided permutation p-value with the +1 correction."""
    null = np.asarray(null)
    hits = (null >= observed).sum() if greater else (null <= observed).sum()
    return (hits + 1) / (len(null) + 1)


@dataclass
class RelationComparison:
    recall: float  # truth CF relations (degree <= max_degree) implied by the inferred relations
    precision: float  # inferred relations that hold exactly for the true fields
    n_truth: int
    n_inferred: int
    missed: list
    spurious: list
    by_type: dict = None  # relation type -> (recovered, total) for truth relations
    detectable_recall: float = float("nan")  # recall among truth relations the data could reveal
    n_detectable: int = 0

    def as_dict(self) -> dict:
        d = {k: v for k, v in self.__dict__.items() if k != "by_type"}
        d["missed"] = len(self.missed)
        d["spurious"] = len(self.spurious)
        for t, (got, tot) in (self.by_type or {}).items():
            d[f"type{t}_recall"] = got / tot if tot else float("nan")
            d[f"type{t}_n"] = tot
        return d


def compare_relations(
    inferred,
    truth_code: NeuralCode,
    cf_truth=None,
    max_degree: int | None = None,
    observed: NeuralCode | None = None,
    alpha: float = 1e-3,
) -> RelationComparison:
    """Compare a set of inferred relations with the true code.

    A true relation counts as recovered when some inferred relation divides
    it (it is then implied).  An inferred relation is correct when it holds
    exactly on the true code.  If the ``observed`` code is given, recall is
    also reported among the true relations that are *detectable* with that
    much data (see :func:`neurocodes.noise.detectable`).
    """
    from .algebra import implied_by
    from .noise import detectable

    cf_t = canonical_form(truth_code) if cf_truth is None else cf_truth
    if max_degree is not None:
        cf_t = {p for p in cf_t if p.degree <= max_degree}
    inferred = set(inferred)
    missed = [p for p in cf_t if not implied_by(p, inferred)]
    spurious = [p for p in inferred if not in_neural_ideal(p, truth_code)]
    by_type = {}
    for q in cf_t:
        got, tot = by_type.get(q.relation_type, (0, 0))
        by_type[q.relation_type] = (got + implied_by(q, inferred), tot + 1)
    det_recall, n_det = float("nan"), 0
    if observed is not None:
        det = [q for q in cf_t if detectable(observed, q, alpha)]
        n_det = len(det)
        if det:
            det_recall = float(np.mean([implied_by(q, inferred) for q in det]))
    return RelationComparison(
        by_type=by_type,
        detectable_recall=det_recall,
        n_detectable=n_det,
        recall=1 - len(missed) / len(cf_t) if cf_t else float("nan"),
        precision=1 - len(spurious) / len(inferred) if inferred else float("nan"),
        n_truth=len(cf_t),
        n_inferred=len(inferred),
        missed=missed,
        spurious=spurious,
    )
