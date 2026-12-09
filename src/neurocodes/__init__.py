"""neurocodes: neural codes, neural ideals and receptive-field structure from spike data.

The public API, documented in ``docs/tool/api.md``, has three layers:

* **This namespace** (``import neurocodes as nc``): codes and the neural ideal, noise-robust relation tests, the
  end-to-end place-cell analysis, simulation, the map's shape, the embedding-dimension bound and convexity
  certificates.  These names are stable within a minor version; changes are listed in ``docs/tool/CHANGELOG.md``.
* **The report tool**: ``neurocodes.report`` (``ReportConfig``, ``run_report``) and the ``neurocodes`` command.
* **Data access**: ``neurocodes.data`` (DANDI listings and URLs, NWB loading; needs ``neurocodes[data]``) and
  figures in ``neurocodes.viz`` (needs ``neurocodes[viz]``).

Every other module (``neurocodes.dropout``, ``neurocodes.interval``, ``neurocodes.taste`` ...) is importable and
documented in its docstring, but belongs to an active research workstream and may change between minor versions.
"""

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
from .dimension import DimensionReport, dimension_lower_bound
from .noise import significant_relations
from .overlap import Realization, realize_code
from .pipeline import PlaceAnalysis, analyze_place_cells, shuffle_test
from .simulate import SimulatedSession, simulate_linear_track, simulate_open_field
from .threshold import spike_threshold_sweep, threshold_sweep, type1_persistence
from .topology import TrackTopology, track_topology

__all__ = [
    "CalibratedRelation",
    "DimensionReport",
    "NeuralCode",
    "PlaceAnalysis",
    "PseudoMonomial",
    "RFRelation",
    "Realization",
    "SimulatedSession",
    "TrackTopology",
    "analyze_place_cells",
    "approximate_canonical_form",
    "canonical_form",
    "certify_convexity",
    "certify_obstruction",
    "convexity_report",
    "denoised_code",
    "dimension_lower_bound",
    "in_neural_ideal",
    "local_obstructions",
    "noise_rate_bounds",
    "realize_code",
    "relation_tests",
    "rf_relations",
    "shuffle_test",
    "significant_relations",
    "simulate_linear_track",
    "simulate_open_field",
    "split_bins",
    "supported_words",
    "spike_threshold_sweep",
    "threshold_sweep",
    "track_topology",
    "type1_persistence",
    "variety",
]
__version__ = "0.2.0"
