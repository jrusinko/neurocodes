"""Is the head-direction ring recovered from spikes alone, session by session? (DANDI 000939 and 000056)

For every NWB session of the two dandisets this script streams the units table and the head-direction series
(no raw voltage), runs :func:`neurocodes.ring.ring_analysis` on two cell sets, and applies the report's verdict
rules (:func:`neurocodes.report.ring_report.verdict`):

* ``sharp``: tuning vector length >= 0.6 and peak >= 1 Hz (the primary set; the threshold was fixed on the two
  exploratory sessions A5801-200924 (000939) and Mouse28-140312 (000056) before this script was run);
* ``flagged``: the authors' head-direction flag (``is_head_direction`` / ``is_hd_cell``).

The dimension bound is left to the two full reports (cost); the secondary set gets 3 shuffles.
Per-session JSON goes to ``--out`` (git-ignored); a compact table goes to ``--summary``.

    python examples/data_survey_hd_ring.py --out results/hd_ring --cache cache_hd/

Only public DANDI files are read; nothing from this repository is sent anywhere.
"""

from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

DANDISETS = ("000939", "000056")
EXPLORATORY = ("sub-A5801_ses-200924", "Mouse28-140312")


def one_session(dandiset: str, path: str, url: str, out: str, cache: str | None, shuffles: int, seed: int) -> dict:
    from neurocodes.report.ring_report import verdict
    from neurocodes.report.sources import _cached_session
    from neurocodes.ring import RingError, recording_from_session, ring_analysis

    t0 = time.time()
    done = Path(out) / f"{dandiset}_{Path(path).stem[:80]}.json"
    if done.exists():  # resume an interrupted run: sessions already analysed are read back
        return json.loads(done.read_text())["row"]
    row: dict = dict(dandiset=dandiset, session=path, exploratory=any(e in path for e in EXPLORATORY))
    try:
        s = _cached_session(url, cache, f"{dandiset}/{path}")
        rec = recording_from_session(s, Path(path).stem)
    except Exception as err:  # noqa: BLE001 - recorded per session
        row.update(status="unreadable", reason=f"{type(err).__name__}: {err}"[:300])
        return row
    row.update(epoch=rec.meta["epoch_label"], units=len(rec.spikes))
    full = {}
    code = None
    for k, cells in enumerate(("sharp", "flagged")):
        try:
            # the dimension bound is in the two full reports, not here (cost); the secondary set gets 3 shuffles
            res = ring_analysis(rec, cells=cells, n_shuffles=shuffles if k == 0 else 3, dimension=False,
                                seed=seed, code=code)  # fmt: skip
        except RingError as err:
            row[cells] = dict(status="skipped", reason=str(err))
            continue
        except Exception as err:  # noqa: BLE001
            row[cells] = dict(status="error", reason=f"{type(err).__name__}: {err}"[:300])
            continue
        code = res.objects["code"]
        d = res.data
        v = verdict(d)
        full[cells] = d
        row[cells] = dict(
            status="ok",
            n_cells=d["n_cells"],
            seconds=round(d["seconds_analysed"]),
            verdict=v["verdict"],
            loop_in_complex=v["loop_in_complex"],
            ring_ratios=v["ring_ratios"],
            ring_coordinate=v["ring_coordinate"],
            manifold_error_deg=round(d["manifold"]["median_error_deg"], 1),
            manifold_ci95_deg=[round(x, 1) for x in d["manifold"]["ci95_deg"]],
            manifold_null_min_deg=round(min(d["manifold"]["null_median_error_deg"]), 1),
            cell_layout_error_deg=round(d["cell_layout"]["median_error_deg"], 1),
            largest_gap_deg=round(d["tuning"]["largest_gap_between_preferred_deg"], 1),
            good_cover_L1=d["good_cover_L1"],
            field_nerve_betti=d["window"]["field_nerve_betti"],
            window=[round(d["window"]["nu_out"], 3), round(d["window"]["nu_in"], 3)],
            window_open=d["window"]["open"],
            t1_interval=[round(d["t1_conditions"]["r_lo"], 3), round(d["t1_conditions"]["r_hi"], 3)],
            median_false_positive=round(d["t1_conditions"]["median_false_positive"], 4),
            median_dropout=round(d["t1_conditions"]["median_dropout"], 3),
            betti_curve=[[row_["r"], row_["b0"], row_["b1"]] for row_ in d["betti_curve"]],
            null_ring_any=any((x or 0) > 0 for x in d["betti_null_ring_fraction"].values()),
            dimension=(
                dict(
                    plain=d["dimension"]["plain_consensus"],
                    holdout=d["dimension"]["holdout_consensus"],
                    null=d["dimension"]["null_plain_consensus"],
                )
                if "dimension" in d
                else None
            ),  # fmt: skip
        )
    row.update(status="ok", seconds=round(time.time() - t0, 1))
    f = Path(out) / f"{dandiset}_{Path(path).stem[:80]}.json"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(
        json.dumps(dict(row=row, full=full), default=lambda x: x.tolist() if isinstance(x, np.ndarray) else str(x))
    )
    return row


def tally(rows: list[dict], cells: str, exploratory: bool | None = None) -> dict:
    ok = [r[cells] for r in rows if r.get("status") == "ok" and r.get(cells, {}).get("status") == "ok"
          and (exploratory is None or r["exploratory"] == exploratory)]  # fmt: skip
    if not ok:
        return dict(n=0)
    errs = np.array([r["manifold_error_deg"] for r in ok])
    return dict(
        n=len(ok),
        recovered=sum(r["verdict"] == "recovered" for r in ok),
        partly=sum(r["verdict"] == "partly" for r in ok),
        not_recovered=sum(r["verdict"] == "not recovered" for r in ok),
        loop_in_complex=sum(r["loop_in_complex"] for r in ok),
        ring_coordinate=sum(r["ring_coordinate"] for r in ok),
        window_open=sum(r["window_open"] for r in ok),
        good_cover_L1=sum(r["good_cover_L1"] for r in ok),
        null_ring_any=sum(r["null_ring_any"] for r in ok),
        manifold_error_median_deg=round(float(np.median(errs)), 1),
        manifold_error_range_deg=[round(float(errs.min()), 1), round(float(errs.max()), 1)],
        n_cells_median=float(np.median([r["n_cells"] for r in ok])),
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/hd_ring")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--summary", default="docs/results/data_survey_hd_ring.json")
    ap.add_argument("--shuffles", type=int, default=10)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--limit", type=int, default=None, help="at most this many sessions per dandiset (testing)")
    a = ap.parse_args()
    from neurocodes.data import dandi

    jobs = []
    for ds in DANDISETS:
        assets = sorted((x for x in dandi.list_assets(ds) if x.path.endswith(".nwb")), key=lambda x: x.path)
        jobs += [(ds, x.path, x.url) for x in assets[: a.limit]]
    print(f"{len(jobs)} sessions", flush=True)
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        futs = {ex.submit(one_session, ds, p, u, a.out, a.cache, a.shuffles, a.seed): (ds, p) for ds, p, u in jobs}
        for fut in as_completed(futs):
            ds, p = futs[fut]
            try:
                r = fut.result()
            except Exception as err:  # noqa: BLE001
                r = dict(dandiset=ds, session=p, status="error", reason=str(err)[:300])
            rows.append(r)
            sh = r.get("sharp", {})
            print(f"[{len(rows)}/{len(jobs)}] {ds} {Path(p).stem[:50]}: {r.get('status')} "
                  f"sharp={sh.get('n_cells', '-')} {sh.get('verdict', sh.get('reason', ''))}", flush=True)  # fmt: skip
    rows.sort(key=lambda r: (r["dandiset"], r["session"]))
    summary = dict(
        rule="docs: neurocodes.report.ring_report.RING_RULES; sharp = vector length >= 0.6, peak >= 1 Hz",
        exploratory_sessions=list(EXPLORATORY),
        shuffles=a.shuffles,
        seed=a.seed,
        totals={
            ds: {
                c: dict(
                    all=tally([r for r in rows if r["dandiset"] == ds], c),
                    held_out=tally([r for r in rows if r["dandiset"] == ds], c, exploratory=False),
                )
                for c in ("sharp", "flagged")
            }
            for ds in DANDISETS
        },  # fmt: skip
        sessions=rows,
    )
    sp = Path(a.summary)
    sp.parent.mkdir(parents=True, exist_ok=True)
    sp.write_text(json.dumps(summary, indent=1, default=str) + "\n")
    print(json.dumps(summary["totals"], indent=1))


if __name__ == "__main__":
    main()
