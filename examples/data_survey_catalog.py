"""Data survey: stream the NWB files of candidate head-direction / grid-cell dandisets and count what is in them.

Reads only HDF5 headers and small tables over HTTP (no spike trains for the catalog), so a 30 GB file costs a
few seconds.  For each file it records the number of sorted units, total spikes, the unit-table columns, the
head-direction cells flagged by the authors (if any), the behaviour series found under ``acquisition`` and
``processing``, and whether the file holds raw voltage.  A second step, ``--tuning``, loads one session per
dandiset with ``neurocodes.data.nwb.load_session`` and computes head-direction tuning curves to check that the
data show a ring (Rayleigh vector length and spread of preferred directions).

    python examples/data_survey_catalog.py --out results/data_survey            # catalog of all listed dandisets
    python examples/data_survey_catalog.py --tuning --out results/data_survey   # ring check on two sessions

Output: one JSON per dandiset in ``--out`` plus a compact summary ``docs/results/data_survey_hd_grid.json``.
Only public metadata is contacted (DANDI S3 bucket); nothing from this repository is sent.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from neurocodes.data import dandi

# dandiset -> (label, filename regex to include, max files to open or None for all, stride)
TARGETS = {
    "000939": ("HD: mouse postsubiculum", r"\.nwb$", None),
    "000056": ("HD: mouse ADn + postsubiculum", r"\.nwb$", None),
    "000987": ("HD: mouse retrosplenial", r"\.nwb$", None),
    "001699": ("HD: rat postsubiculum (Fmr1 model)", r"\.nwb$", None),
    "001676": ("HD: mouse postsubiculum calcium imaging", r"\.nwb$", 60),
    "000582": ("Grid: rat MEC (Sargolini 2006)", r"\.nwb$", None),
    "000943": ("Grid: mouse MEC (Clark & Nolan 2024)", r"\.nwb$", 40),
    "000053": ("Grid: mouse MEC (Mallory/Giocomo)", r"\.nwb$", 40),
    "001701": ("Grid/HD: mouse MEC + CA1 Neuropixels", r"\.nwb$", 60),
    "000897": ("Non-sensory: primate EC mental navigation", r"\.nwb$", None),
}


def _walk_series(g, prefix=""):
    """Yield (path, neurodata_type) for every group that is a SpatialSeries/CompassDirection/Position."""
    import h5py

    for k, o in g.items():
        if isinstance(o, h5py.Group):
            t = o.attrs.get("neurodata_type", "")
            if isinstance(t, bytes):
                t = t.decode()
            p = f"{prefix}/{k}"
            if t in ("SpatialSeries", "CompassDirection", "Position", "TimeSeries") and "data" in o:
                yield p, t, o
            yield from _walk_series(o, p)


def catalog_file(asset) -> dict:
    import h5py
    import remfile

    out = {"path": asset.path, "size_mb": round(asset.size / 1e6, 1)}
    try:
        f = h5py.File(remfile.File(asset.url), "r")
        u = f.get("units")
        out["n_units"] = int(u["id"].shape[0]) if u is not None and "id" in u else 0
        if out["n_units"]:
            out["total_spikes"] = int(u["spike_times_index"][-1])
            cols = sorted(u.keys())
            out["unit_columns"] = [c for c in cols if not c.endswith("_index")][:30]
            for c in cols:
                if re.search(r"(^|_)(hd|head_direction)", c) and c.startswith(("is_", "hd_is")):
                    out["n_hd_flagged"] = int(
                        np.sum(np.asarray(u[c][:]).astype(str) == "True")
                        + np.sum(np.asarray(u[c][:]).astype(str) == "1")
                    )
            for c in ("region", "location", "histology", "cell_type"):
                if c in u:
                    try:
                        vals = [x.decode() if isinstance(x, bytes) else str(x) for x in u[c][:]]
                        out[f"{c}_counts"] = dict(Counter(vals).most_common(6))
                    except Exception:  # noqa: BLE001
                        pass
        series = []
        for top in ("acquisition", "processing"):
            if top in f:
                for p, t, o in _walk_series(f[top], top):
                    n = int(o["data"].shape[0]) if o["data"].shape else 1
                    series.append({"path": p, "type": t, "n": n, "dim": list(o["data"].shape[1:])})
        out["behaviour_series"] = series[:12]
        acq = f.get("acquisition")
        out["has_raw_voltage"] = bool(
            acq is not None
            and any(
                "ElectricalSeries" in k or "ElectricalSeries" in str(acq[k].attrs.get("neurodata_type", ""))
                for k in acq
            )
        )
        out["has_ophys"] = "ophys" in f.get("processing", {})
        sp = f.get("general/subject/species")
        out["species"] = (sp[()].decode() if isinstance(sp[()], bytes) else str(sp[()])) if sp is not None else None
        d = f.get("session_description")
        out["description"] = (d[()].decode() if isinstance(d[()], bytes) else str(d[()]))[:160] if d is not None else ""
        f.close()
    except Exception as e:  # noqa: BLE001 - report and carry on
        out["error"] = repr(e)[:160]
    return out


def run_catalog(out_dir: Path, workers: int = 8) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {}
    for ds, (label, rx, cap) in TARGETS.items():
        assets = [a for a in dandi.list_assets(ds) if re.search(rx, a.path)]
        n_total = len(assets)
        if cap and len(assets) > cap:  # even stride over the size-sorted list
            idx = np.linspace(0, len(assets) - 1, cap).astype(int)
            assets = [assets[i] for i in idx]
        with ThreadPoolExecutor(workers) as ex:
            rows = list(ex.map(catalog_file, assets))
        (out_dir / f"catalog_{ds}.json").write_text(json.dumps(rows, indent=1))
        ok = [r for r in rows if "error" not in r]
        nu = [r["n_units"] for r in ok]
        withu = [r for r in ok if r["n_units"] > 0]
        summary[ds] = {
            "label": label,
            "n_nwb_files": n_total,
            "n_opened": len(rows),
            "n_errors": len(rows) - len(ok),
            "n_with_units": len(withu),
            "units_per_file": (
                {"min": int(min(nu)), "median": float(np.median(nu)), "max": int(max(nu))} if nu else None
            ),
            "hd_flagged_per_file_max": max((r.get("n_hd_flagged", 0) for r in ok), default=0),
            "size_gb_total": round(sum(a.size for a in dandi.list_assets(ds)) / 1e9, 1),
            "has_raw_voltage_fraction": round(float(np.mean([r["has_raw_voltage"] for r in ok])), 2) if ok else None,
            "series_types_seen": sorted(
                {s["path"].split("/")[0] + ":" + s["type"] for r in ok for s in r["behaviour_series"]}
            ),
        }
        print(ds, summary[ds]["label"], summary[ds]["n_opened"], "opened;", summary[ds]["units_per_file"], flush=True)
    return summary


def tuning_check(source: str, hd_key: str | None = None, n_bins: int = 36) -> dict:
    """Head-direction tuning of every unit in one session; returns counts and the spread of preferred directions."""
    from neurocodes.data.nwb import load_session

    s = load_session(source)
    key = hd_key or next(
        (
            k
            for k in s.position
            if "head" in k.lower()
            and "direction" in k.lower().replace("_", " ")
            or k.lower().replace("_", "-") == "head-direction"
        ),
        None,
    )
    if key is None:
        return {"error": f"no head-direction series among {list(s.position)}"}
    t, a = s.position[key]
    a = np.asarray(a, float).ravel()
    ok = np.isfinite(a)
    t, a = t[ok], a[ok]
    if a.max() > 2 * np.pi + 0.5:  # degrees
        a = np.deg2rad(a)
    a = np.mod(a, 2 * np.pi)
    # restrict to the epoch with tracked head direction
    t0, t1 = t[0], t[-1]
    dt = np.median(np.diff(t))
    edges = np.linspace(0, 2 * np.pi, n_bins + 1)
    occ = np.histogram(a, edges)[0] * dt
    pref, mvl, peak, n_sp = [], [], [], []
    for sp in s.spike_times:
        sp = sp[(sp >= t0) & (sp <= t1)]
        if len(sp) < 100:
            continue
        ang = np.interp(sp, t, np.unwrap(a)) % (2 * np.pi)
        cnt = np.histogram(ang, edges)[0]
        rate = np.divide(cnt, occ, out=np.zeros_like(occ), where=occ > 0.5)
        mid = (edges[:-1] + edges[1:]) / 2
        z = np.sum(rate * np.exp(1j * mid)) / max(rate.sum(), 1e-12)
        pref.append(float(np.angle(z) % (2 * np.pi)))
        mvl.append(float(np.abs(z)))
        peak.append(float(rate.max()))
        n_sp.append(len(sp))
    mvl, pref = np.array(mvl), np.array(pref)
    strong = mvl >= 0.3
    # coverage: largest gap between preferred directions of strongly tuned cells (a ring needs small gaps)
    p = np.sort(pref[strong])
    gaps = np.diff(np.r_[p, p[0] + 2 * np.pi]) if len(p) else np.array([2 * np.pi])
    return {
        "session": source.split("/")[-1][:80],
        "series": key,
        "n_units_with_ge100_spikes": int(len(mvl)),
        "n_strongly_tuned_mvl_ge_0.3": int(strong.sum()),
        "median_mvl_all": float(np.median(mvl)) if len(mvl) else None,
        "largest_gap_between_preferred_directions_deg": float(np.degrees(gaps.max())),
        "preferred_direction_histogram_8bins": np.histogram(pref[strong], bins=8, range=(0, 2 * np.pi))[0].tolist(),
        "duration_s": float(t1 - t0),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/data_survey")
    ap.add_argument("--summary", default="docs/results/data_survey_hd_grid.json")
    ap.add_argument("--tuning", action="store_true", help="ring check on one session each of 000939 and 000056")
    a = ap.parse_args()
    out = Path(a.out)
    result = {}
    if a.tuning:
        picks = {"000939": "sub-A5801_ses-200924_behavior+ecephys.nwb", "000056": "Mouse28-140312"}
        for ds, pat in picks.items():
            url = next(x.url for x in dandi.list_assets(ds) if pat in x.path)
            result[ds] = tuning_check(url)
            print(ds, result[ds], flush=True)
        out.mkdir(parents=True, exist_ok=True)
        (out / "tuning_check.json").write_text(json.dumps(result, indent=1))
        key = "tuning"
    else:
        result = run_catalog(out)
        key = "catalog"
    sp = Path(a.summary)
    sp.parent.mkdir(parents=True, exist_ok=True)
    cur = json.loads(sp.read_text()) if sp.exists() else {}
    cur[key] = result
    sp.write_text(json.dumps(cur, indent=1))


if __name__ == "__main__":
    main()
