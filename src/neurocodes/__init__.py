"""neurocodes: neural codes, neural ideals and receptive-field structure from spike data."""

from .algebra import (
    PseudoMonomial,
    RFRelation,
    approximate_canonical_form,
    canonical_form,
    in_neural_ideal,
    rf_relations,
    variety,
)
from .code import NeuralCode
from .noise import significant_relations

__all__ = [
    "NeuralCode",
    "PseudoMonomial",
    "RFRelation",
    "approximate_canonical_form",
    "canonical_form",
    "in_neural_ideal",
    "rf_relations",
    "significant_relations",
    "variety",
]
__version__ = "0.1.0"
