"""Control for the sleep test of ``examples/data_survey_hd_gap.py``: slow-wave sleep cut to the length of REM.

Slow-wave sleep is several times longer than REM in DANDI 000056, and a longer recording finds the loop more
easily.  This script recomputes the co-firing complex on the first stretch of slow-wave sleep with as many bins
as the session's REM (same cells, same binarization, same 5-shuffle null).

    OMP_NUM_THREADS=1 python examples/data_survey_hd_sleep_matched.py --cache cache_hd/
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


def one(job):
    path, url, cache = job
    import sys

    sys.path.insert(0, str(Path(__file__).parent))
    from data_survey_hd_gap import sleep_states

    from neurocodes.report.sources import _cached_session
    from neurocodes.ring import RING_DEFAULTS, recording_from_session, ring_code, select_cells, tuning
    from neurocodes.ring_gap import interval_code, interval_curve

    key = f"000056/{path}"
    try:
        s = _cached_session(url, cache, key)
        rec = recording_from_session(s, Path(path).stem)
        p = dict(RING_DEFAULTS)
        code = ring_code(rec, p)
        idx, _ = select_cells(rec, tuning(code, p), "sharp", p)
        st = sleep_states(url, cache, key)
    except Exception as err:  # noqa: BLE001
        return dict(session=path, status="unreadable", reason=str(err)[:200])
    if len(idx) < 4 or not st:
        return dict(session=path, status="skipped")
    rem = [(a, b) for a, b, la in st if la == "REM" and b - a >= 1.0]
    sws = [(a, b) for a, b, la in st if la == "SWS" and b - a >= 1.0]
    if not rem or not sws:
        return dict(session=path, status="skipped")
    n = len(interval_code(rec.spikes, idx, rem, p))
    S = interval_code(rec.spikes, idx, sws, p)[:n]
    out = interval_curve(S, seed=0)
    return dict(session=path, status="ok", n_cells=int(len(idx)), seconds=round(len(S) * p["bin_size"]), **out)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--summary", default="docs/results/data_survey_hd_sleep_matched.json")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    from neurocodes.data import dandi

    assets = sorted((x for x in dandi.list_assets("000056") if x.path.endswith(".nwb")), key=lambda x: x.path)
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(one, [(x.path, x.url, a.cache) for x in assets]))
    ok = [r for r in rows if r["status"] == "ok"]
    summary = dict(what="SWS cut to the number of REM bins; loop = (1,1) at >= 2 neighbouring r where no shuffle is",
                   sessions=len(ok), loop=sum(r["loop"] for r in ok),
                   loop_without_null=sum(r["loop_without_null"] for r in ok), rows=rows)  # fmt: skip
    Path(a.summary).write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "rows"}))


if __name__ == "__main__":
    main()
