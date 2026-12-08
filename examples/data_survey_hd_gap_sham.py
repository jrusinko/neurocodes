"""Control for the virtual-gap sweep: delete the same amount of time, unrelated to head direction.

``examples/data_survey_hd_gap.py`` deletes the bins in which the head pointed into an arc (plus 0.5 s either
side).  Part of any loss of the loop is then just less data.  This control repeats the sweep with a *sham* gap:
the deletion mask is computed from the head-direction series shifted in time by half the session (circularly),
so the same share of time is deleted in pieces of the same lengths, but the deleted bins are unrelated to where
the head points now.  A gap in the map should break the loop more often than the sham.

    OMP_NUM_THREADS=1 python examples/data_survey_hd_gap_sham.py --cache cache_hd/ --out results/hd_gap_sham
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

WIDTHS = (0, 10, 20, 30, 45, 60, 90, 120, 180)
MARGIN = 0.5


def one_session(dandiset: str, path: str, url: str, out: str, cache: str | None) -> dict:
    from neurocodes.report.sources import _cached_session
    from neurocodes.ring import RING_DEFAULTS, recording_from_session, ring_code, select_cells, tuning
    from neurocodes.ring_gap import gap_sweep

    done = Path(out) / f"{dandiset}_{Path(path).stem[:80]}.json"
    if done.exists():
        return json.loads(done.read_text())
    row: dict = dict(dandiset=dandiset, session=path)
    try:
        s = _cached_session(url, cache, f"{dandiset}/{path}")
        rec = recording_from_session(s, Path(path).stem)
        p = dict(RING_DEFAULTS)
        code = ring_code(rec, p)
        tun = tuning(code, p)
        idx, _ = select_cells(rec, tun, "sharp", p)
    except Exception as err:  # noqa: BLE001
        row.update(status="unreadable", reason=f"{type(err).__name__}: {err}"[:300])
        return row
    if len(idx) < 4:
        row.update(status="skipped", reason=f"{len(idx)} sharp cells")
        return row
    sham_angle = np.roll(code.angle, len(code.angle) // 2)
    tc = code.bins.mean(axis=1)
    sw = gap_sweep(code.active[:, idx], sham_angle, tun.fields[idx], widths_deg=WIDTHS, times=tc, margin=MARGIN)
    row.update(status="ok", n_cells=int(len(idx)), sham_sweep=sw)
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps(row))
    return row


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/hd_gap_sham")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--summary", default="docs/results/data_survey_hd_gap_sham.json")
    ap.add_argument("--dandiset", default="000939")
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    from neurocodes.data import dandi

    assets = sorted((x for x in dandi.list_assets(a.dandiset) if x.path.endswith(".nwb")), key=lambda x: x.path)
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        futs = [ex.submit(one_session, a.dandiset, x.path, x.url, a.out, a.cache) for x in assets]
        for fut in as_completed(futs):
            rows.append(fut.result())
            print(f"[{len(rows)}/{len(assets)}] {rows[-1]['session'][-50:]}: {rows[-1]['status']}", flush=True)
    ok = [r for r in rows if r["status"] == "ok"]
    base = {r["session"]: next(g for g in r["sham_sweep"] if g["width_deg"] == 0)["loop"] for r in ok}
    totals = {}
    for w in WIDTHS[1:]:
        cases = [(r["session"], g) for r in ok for g in r["sham_sweep"] if g["width_deg"] == w]
        kept = [g for s, g in cases if base[s]]
        totals[str(w)] = dict(
            cases=len(cases),
            cases_given_baseline=len(kept),
            loop_given_baseline=sum(g["loop"] for g in kept),
            bins_kept_median=float(np.median([g["n_bins"] for _, g in cases])),
        )
    summary = dict(dandiset=a.dandiset, margin_s=MARGIN, sessions=len(ok), loop_without_gap=sum(base.values()),
                   sham="deletion mask from the head-direction series rolled by half the session", totals=totals,
                   per_session={r["session"]: {str(w): [g["loop"] for g in r["sham_sweep"] if g["width_deg"] == w]
                                               for w in WIDTHS} for r in ok})  # fmt: skip
    Path(a.summary).parent.mkdir(parents=True, exist_ok=True)
    Path(a.summary).write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(totals, indent=1))


if __name__ == "__main__":
    main()
