"""Ring or horseshoe? Three tests on every head-direction session of DANDI 000939 and 000056.

For each session (sharp cells, as in ``examples/data_survey_hd_ring.py``):

1. **Virtual gaps** (:func:`neurocodes.ring_gap.gap_sweep`): delete the bins in which the head pointed into an
   arc of width 10°-180° (8 positions each) and recompute the co-firing complex.  Theorem G of
   ``docs/theory/ring-or-arc.md`` predicts from the measured fields, before looking at the complex, whether the
   loop should survive (some field spans the gap) or not.  This measures how large a gap in the map the tools
   could see in this recording, and whether the theorem's prediction matches the data.
2. **Winding** (:func:`neurocodes.ring_gap.winding_analysis`): tuning curves when the head has turned further
   to the left vs further to the right (split at the median cumulative angle), against the same comparison
   for the first vs second half of the session.
3. **Sleep** (000056 only; :func:`neurocodes.ring_gap.interval_curve`): the co-firing complex in REM sleep and
   in slow-wave sleep (the paper's scoring, ``processing/behavior/sleep_states``), with cells chosen in wake,
   against a wake stretch of the same length as REM.  No head direction exists in sleep: a loop there is made
   by the network.

    OMP_NUM_THREADS=1 python examples/data_survey_hd_gap.py --cache cache_hd/ --out results/hd_gap --workers 4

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
WIDTHS = (0, 10, 20, 30, 45, 60, 90, 120, 180)
MARGIN = 0.5  # s: bins this close in time to a bin in the gap are deleted too (no crossing of the gap is kept)


def sleep_states(url: str, cache: str | None, key: str) -> list | None:
    """The paper's brain states (start, stop, label) of a 000056 session, streamed once and cached as JSON."""
    import hashlib

    f = Path(cache or ".") / ("states_" + hashlib.sha1(key.encode()).hexdigest()[:12] + ".json")
    if f.exists():
        return json.loads(f.read_text())
    import h5py
    import remfile

    with h5py.File(remfile.File(url), "r") as h:
        g = h.get("processing/behavior/sleep_states")
        if g is None:
            out = None
        else:
            lab = [v.decode() if isinstance(v, bytes) else str(v) for v in g["label"][:]]
            out = [[float(a), float(b), lab_] for a, b, lab_ in zip(g["start_time"][:], g["stop_time"][:], lab)]
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(out))
    return out


def one_session(dandiset: str, path: str, url: str, out: str, cache: str | None, seed: int) -> dict:
    from neurocodes.report.sources import _cached_session
    from neurocodes.ring import RING_DEFAULTS, RingError, recording_from_session, ring_code, select_cells, tuning
    from neurocodes.ring_gap import gap_sweep, interval_code, interval_curve, winding_analysis

    done = Path(out) / f"{dandiset}_{Path(path).stem[:80]}.json"
    if done.exists():
        return json.loads(done.read_text())
    t0 = time.time()
    row: dict = dict(dandiset=dandiset, session=path)
    try:
        s = _cached_session(url, cache, f"{dandiset}/{path}")
        rec = recording_from_session(s, Path(path).stem)
        p = dict(RING_DEFAULTS)
        code = ring_code(rec, p)
        tun = tuning(code, p)
        idx, why = select_cells(rec, tun, "sharp", p)
    except (RingError, Exception) as err:  # noqa: BLE001 - recorded per session
        row.update(status="unreadable", reason=f"{type(err).__name__}: {err}"[:300])
        return row
    if len(idx) < 4:
        row.update(status="skipped", reason=f"{len(idx)} sharp cells")
        return row
    A = code.active[:, idx]
    F = tun.fields[idx]
    width = F.sum(1) * 360.0 / p["n_angle_bins"]
    row.update(status="ok", epoch=rec.meta["epoch_label"], n_cells=int(len(idx)), seconds=round(len(A) * p["bin_size"]))
    row["field_width_deg"] = dict(median=float(np.median(width)), max=float(width.max()), min=float(width.min()))
    tc = code.bins.mean(axis=1)
    row["gap_sweep"] = gap_sweep(A, code.angle, F, widths_deg=WIDTHS, times=tc, margin=0.0)
    row["gap_sweep_margin"] = gap_sweep(A, code.angle, F, widths_deg=WIDTHS, times=tc, margin=MARGIN)
    row["winding"] = winding_analysis(code, idx, seed=seed)
    if dandiset == "000056":
        try:
            st = sleep_states(url, cache, f"{dandiset}/{path}")
        except Exception as err:  # noqa: BLE001
            st, row["sleep_error"] = None, f"{type(err).__name__}: {err}"[:200]
        if st:
            sleep = {}
            for lab in ("REM", "SWS"):
                iv = [(a, b) for a, b, la in st if la == lab and b - a >= 1.0]
                if iv:
                    S = interval_code(rec.spikes, idx, iv, p)
                    sleep[lab] = dict(seconds=round(sum(b - a for a, b in iv)), **interval_curve(S, seed=seed))
            # wake control of the same length as REM: the first bins of the analysed wake epoch
            if "REM" in sleep:
                n = min(len(A), sleep["REM"]["n_bins"])
                sleep["wake_matched"] = dict(seconds=round(n * p["bin_size"]), **interval_curve(A[:n], seed=seed))
            sleep["wake_full"] = dict(seconds=round(len(A) * p["bin_size"]), **interval_curve(A, seed=seed))
            row["sleep"] = sleep
    row["seconds_compute"] = round(time.time() - t0, 1)
    done.parent.mkdir(parents=True, exist_ok=True)
    done.write_text(json.dumps(row, default=lambda x: x.tolist() if isinstance(x, np.ndarray) else str(x)))
    return row


def summarise(rows: list[dict]) -> dict:
    out = {}
    for ds in DANDISETS:
        ok = [r for r in rows if r["dandiset"] == ds and r.get("status") == "ok"]
        if not ok:
            continue
        d: dict = dict(sessions=len(ok), n_cells_median=float(np.median([r["n_cells"] for r in ok])))
        base = [next(g for g in r["gap_sweep"] if g["width_deg"] == 0)["loop"] for r in ok]
        d["loop_without_gap"] = int(sum(base))
        for key in ("gap_sweep", "gap_sweep_margin"):
            by_w = {}
            for w in WIDTHS[1:]:
                rows_w = [(r, g) for r in ok for g in r[key] if g["width_deg"] == w]
                pred = np.array([g["predicted_loop"] for _, g in rows_w])
                obs = np.array([g["loop"] for _, g in rows_w])
                # the same, restricted to sessions whose complex has the loop before any gap
                base_ok = np.array([next(x for x in r[key] if x["width_deg"] == 0)["loop"] for r, _ in rows_w])
                by_w[str(w)] = dict(
                    cases=int(len(obs)),
                    loop=int(obs.sum()),
                    predicted=int(pred.sum()),
                    agree=int((pred == obs).sum()),
                    false_loop=int((obs & ~pred).sum()),
                    lost_loop=int((~obs & pred).sum()),
                    cases_given_baseline=int(base_ok.sum()),
                    loop_given_baseline=int(obs[base_ok].sum()),
                    predicted_given_baseline=int(pred[base_ok].sum()),
                    agree_given_baseline=int((pred == obs)[base_ok].sum()),
                )
            d[key] = by_w
        fw = np.array([r["field_width_deg"]["median"] for r in ok])
        d["field_width_median_deg"] = float(np.median(fw))
        win = [r["winding"] for r in ok if r["winding"]["dissimilarity_winding_median"] is not None]
        d["winding"] = dict(
            sessions=len(win),
            net_turns_span_median=float(np.median([w["net_turns_span"] for w in win])) if win else None,
            net_turns_span_range=[
                float(min(w["net_turns_span"] for w in win)),
                float(max(w["net_turns_span"] for w in win)),
            ]
            if win
            else None,  # fmt: skip
            winding_dissim_median=float(np.median([w["dissimilarity_winding_median"] for w in win])) if win else None,
            time_dissim_median=float(np.median([w["dissimilarity_time_median"] for w in win])) if win else None,
            ci_above_zero=int(sum(w["difference_ci95"][0] > 0 for w in win if w["difference_ci95"])),
            ci_below_zero=int(sum(w["difference_ci95"][1] < 0 for w in win if w["difference_ci95"])),
            ci_covers_zero=int(
                sum(w["difference_ci95"][0] <= 0 <= w["difference_ci95"][1] for w in win if w["difference_ci95"])
            ),  # fmt: skip
        )
        sl = [r["sleep"] for r in ok if r.get("sleep")]
        if sl:
            d["sleep"] = {
                k: dict(sessions=sum(k in s for s in sl), loop=sum(s[k]["loop"] for s in sl if k in s),
                        loop_without_null=sum(s[k]["loop_without_null"] for s in sl if k in s),
                        seconds_median=float(np.median([s[k]["seconds"] for s in sl if k in s])))
                for k in ("REM", "SWS", "wake_matched", "wake_full")
            }  # fmt: skip
        out[ds] = d
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/hd_gap")
    ap.add_argument("--cache", default=None)
    ap.add_argument("--summary", default="docs/results/data_survey_hd_gap.json")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    from neurocodes.data import dandi

    jobs = []
    for ds in DANDISETS:
        assets = sorted((x for x in dandi.list_assets(ds) if x.path.endswith(".nwb")), key=lambda x: x.path)
        jobs += [(ds, x.path, x.url) for x in assets[: a.limit]]
    print(f"{len(jobs)} sessions", flush=True)
    rows = []
    with ProcessPoolExecutor(a.workers) as ex:
        futs = {ex.submit(one_session, ds, p, u, a.out, a.cache, a.seed): (ds, p) for ds, p, u in jobs}
        for fut in as_completed(futs):
            ds, p = futs[fut]
            try:
                r = fut.result()
            except Exception as err:  # noqa: BLE001
                r = dict(dandiset=ds, session=p, status="error", reason=str(err)[:300])
            rows.append(r)
            print(f"[{len(rows)}/{len(jobs)}] {ds} {Path(p).stem[:50]}: {r.get('status')} {r.get('reason', '')}",
                  flush=True)  # fmt: skip
    rows.sort(key=lambda r: (r["dandiset"], r["session"]))
    compact = []
    for r in rows:
        c = {k: v for k, v in r.items() if k not in ("gap_sweep", "gap_sweep_margin", "winding", "sleep")}
        if r.get("status") == "ok":
            c["loop_by_width"] = {str(w): [g["loop"] for g in r["gap_sweep"] if g["width_deg"] == w] for w in WIDTHS}
            c["loop_by_width_margin"] = {
                str(w): [g["loop"] for g in r["gap_sweep_margin"] if g["width_deg"] == w] for w in WIDTHS
            }
            c["predicted_by_width"] = {
                str(w): [g["predicted_loop"] for g in r["gap_sweep"] if g["width_deg"] == w] for w in WIDTHS
            }
            c["winding"] = {k: v for k, v in r["winding"].items() if not k.startswith("per_cell")}
            if r.get("sleep"):
                c["sleep"] = {k: dict(seconds=v["seconds"], loop=v["loop"], betti=v["betti"])
                              for k, v in r["sleep"].items()}  # fmt: skip
        compact.append(c)
    summary = dict(widths_deg=list(WIDTHS), centers_per_width=8, margin_s=MARGIN, seed=a.seed,
                   loop_rule="beta (1,1) at >= 2 neighbouring thresholds r in 0.1..0.9 (no shuffle null)",
                   totals=summarise(rows), sessions=compact)  # fmt: skip
    sp = Path(a.summary)
    sp.parent.mkdir(parents=True, exist_ok=True)
    sp.write_text(json.dumps(summary, indent=1, default=str) + "\n")
    print(json.dumps(summary["totals"], indent=1))


if __name__ == "__main__":
    main()
