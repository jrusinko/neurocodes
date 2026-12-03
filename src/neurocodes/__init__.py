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
from .calibrated import CalibratedRelation, relation_tests
from .code import NeuralCode
from .convexity import (
    certify_convexity,
    certify_obstruction,
    convexity_report,
    denoised_code,
    local_obstructions,
    noise_rate_bounds,
    split_bins,
    supported_words,
)
from .noise import significant_relations
from .threshold import spike_threshold_sweep, threshold_sweep, type1_persistence

__all__ = [
    "CalibratedRelation",
    "NeuralCode",
    "PseudoMonomial",
    "RFRelation",
    "approximate_canonical_form",
    "canonical_form",
    "certify_convexity",
    "certify_obstruction",
    "convexity_report",
    "denoised_code",
    "in_neural_ideal",
    "local_obstructions",
    "noise_rate_bounds",
    "relation_tests",
    "rf_relations",
    "significant_relations",
    "split_bins",
    "supported_words",
    "spike_threshold_sweep",
    "threshold_sweep",
    "type1_persistence",
    "variety",
]
__version__ = "0.1.0"
