"""Threshold-free comparison of spike-inferred relations with CA1 place fields (W6 with W3's sweep).

For each 1.6 m track direction-run in DANDI 000044 the script compares, across
thresholds, the pairwise relations inferred from spikes with those of the
measured rate maps (:func:`neurocodes.predictions.threshold_free_comparison`):

* Type 1: the map's critical threshold theta*_ij against the spike thresholds
  at which the pipeline's relation test accepts U_i ∩ U_j = ∅;
* Type 2: how long U_i ⊆ U_j holds along the map's threshold axis against the
  spike thresholds at which W2's dropout-aware test accepts it (standard and
  robust modes);
* the lap-bootstrap band eps of the normalised maps (W3).

Usage::

    python examples/ca1_threshold_free.py --cache cache/ [--out results/ca1_threshold_free]
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.pipeline import analyze_place_cells
from neurocodes.predictions import _auc, _spearman, threshold_free_comparison


def sessions(cache: Path | None):
    for asset in list_assets("000044"):
        f = cache / (Path(asset.path).stem + ".pkl") if cache else None
        if f is not None and f.exists():
            with open(f, "rb") as fh:
                s = pickle.load(fh)  # noqa: S301 - our own cache
        else:
            s = load_session(asset.url)
            if f is not None:
                cache.mkdir(parents=True, exist_ok=True)
                with open(f, "wb") as fh:
                    pickle.dump(s, fh)
        if "1.6m Linear Maze" in s.description and "trials" in s.intervals:
            yield Path(asset.path).stem.split("_ses-")[1].split("_")[0], s


def pooled(runs: list[dict]) -> dict:
    cat = {k: np.concatenate([r["pairs"][k] for r in runs]) for k in runs[0]["pairs"]}
    ts, a1, on = cat["theta_star"], cat["accepted_any"].astype(bool), cat["onset"]
    cp, a2 = cat["contain_persistence"], cat["contain_accepted_any"].astype(bool)
    fin = np.isfinite(on)
    return dict(
        type1=dict(
            n_pairs=len(ts),
            n_accepted=int(a1.sum()),
            auc_theta_star=_auc(-ts, a1),
            spearman_onset=_spearman(ts[fin], on[fin]) if fin.sum() > 2 else float("nan"),
            accepted_per_theta=np.sum([r["type1"]["accepted_per_theta"] for r in runs], axis=0).tolist(),
        ),
        type2=dict(
            n_pairs=len(cp),
            n_accepted=int(a2.sum()),
            auc_persistence=_auc(cp, a2),
            precision_some_threshold=float((cp[a2] > 0).mean()) if a2.any() else float("nan"),
            base_rate=float((cp > 0).mean()),
            accepted_per_theta=np.sum([r["type2"]["accepted_per_theta"] for r in runs], axis=0).tolist(),
        ),
        eps=[r["eps"] for r in runs],
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--out", default="results/ca1_threshold_free")
    ap.add_argument("--boot", type=int, default=50)
    ap.add_argument(
        "--scale-correction",
        action="store_true",
        help="bring the rate maps to the spike time scale first (W3, Proposition 12)",
    )
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res: dict[str, list] = {}
    for name, s in sessions(Path(a.cache) if a.cache else None):
        t, x = s.position["linearized_position"]
        trials = s.intervals["trials"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        pyr = s.units_where("cell_type", "pyramidal cell")
        spikes = [s.spike_times[i] for i in pyr]
        for d in sorted(trials["direction"].unique()):
            laps = [(u, v) for u, v, dd in zip(trials.start_time, trials.stop_time, trials.direction) if dd == d]
            r = analyze_place_cells(spikes, t, x, laps, edges)
            if len(r.labels) < 3:
                continue
            for test, robust in (("thinned", False), ("thinned", True), ("poisson", False)):
                r.params["relation_test"] = test
                o = threshold_free_comparison(
                    r, spikes, t, x, laps, n_boot=a.boot, robust=robust, scale_correction=a.scale_correction
                )
                key = test + ("_robust" if robust else "")
                res.setdefault(key, []).append(dict(run=f"{name} {d}", **o))
                print(
                    f"{name} {d} {key}: eps {o['eps']:.2f}, Type 1 accepted {o['type1']['n_accepted_any']}, "
                    f"Type 2 accepted {o['type2']['n_accepted_any']}",
                    flush=True,
                )
    summary = {k: pooled(v) for k, v in res.items()}
    (out / "threshold_free.json").write_text(json.dumps(dict(runs=res, pooled=summary), indent=1, default=float))
    print(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
