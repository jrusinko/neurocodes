"""One command from a recording to a report: summary in plain language, technical details, uncertainty, figures, provenance.

::

    neurocodes report dandi:000044 --out report/            # the command-line tool
    python -m neurocodes report simulated --out demo/       # same, no download

or from Python::

    from neurocodes.report import ReportConfig, run_report
    folder, ok = run_report(ReportConfig(dataset="simulated", out="demo"))

See ``docs/tool/user-guide.md``.
"""

from .bands import LoopBands, lift_bands, loop_bands
from .config import RELATION_TESTS, SECTIONS, ConfigError, ReportConfig
from .runner import plan, run_report
from .sources import KNOWN, SourceError

__all__ = [
    "KNOWN",
    "RELATION_TESTS",
    "SECTIONS",
    "ConfigError",
    "LoopBands",
    "ReportConfig",
    "SourceError",
    "lift_bands",
    "loop_bands",
    "plan",
    "run_report",
]
