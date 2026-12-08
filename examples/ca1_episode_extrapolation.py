"""Plug-in recall extrapolation with the calibrated test's effective sample size (W6, DANDI 000044).

The first pass (``ca1_theory_predictions.py``) predicted recall with 2×, 4× and
unlimited laps by Theorem 1's plug-in rule: accept a true relation when its
violation ratio κ̂ is below r and the Poisson test passes at the scaled
expected count ``s·E``.  That treats time bins as independent.  The calibrated
test (W1, ``relation_test="thinned"``) keeps only every ``m``-th bin, with ``m``
the largest autocorrelation time of the cells involved
(:func:`neurocodes.calibrated.autocorrelation_times`), so its effective expected
count is ``s·E / m``.

This script reads the relation table of a ``ca1_theory_predictions.py`` run made
with the thinned test (``predictions.json``), recomputes each analysed cell's
autocorrelation time from the cached sessions, and predicts acceptance both
ways (bins and episodes).  It compares the predicted recall at 25–100% of the
laps with the recall observed on lap subsets, and extrapolates to 2×, 4×, 8×
and 16× the laps.

Usage::

    python examples/ca1_episode_extrapolation.py --predictions PATH/predictions.json --cache cache/
        [--out results/ca1_episode_extrapolation.json]
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.binarize import bin_centers, sample_at
from neurocodes.calibrated import autocorrelation_times
from neurocodes.data.dandi import list_assets
from neurocodes.pipeline import analyze_place_cells, spike_code
from neurocodes.predictions import predicted_acceptance

SCALES = (0.25, 0.5, 0.75, 1.0, 2.0, 4.0, 8.0, 16.0)


def spacings(cache: Path) -> dict[str, dict]:
    """Per direction-run: labels of the analysed cells and their autocorrelation times (bins)."""
    out = {}
    for asset in list_assets("000044"):
        f = cache / (Path(asset.path).stem + ".pkl")
        if not f.exists():
            continue
        with open(f, "rb") as fh:
            s = pickle.load(fh)  # noqa: S301 - our own cache
        if "1.6m Linear Maze" not in s.description or "trials" not in s.intervals:
            continue
        name = Path(asset.path).stem.split("_ses-")[1].split("_")[0]
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        pyr = s.units_where("cell_type", "pyramidal cell")
        spikes = [s.spike_times[i] for i in pyr]
        labels = [int(s.unit_ids[i]) for i in pyr]
        tr = s.intervals["trials"]
        for d in sorted(tr["direction"].unique()):
            laps = [(u, v) for u, v, dd in zip(tr.start_time, tr.stop_time, tr.direction) if dd == d]
            r = analyze_place_cells(spikes, t, x, laps, edges, labels=labels, field_threshold=0.3, max_degree=1)
            p = r.params
            cells = list(p["cells"])
            bins, _, active = spike_code(spikes, laps, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
            pos = sample_at(t, x, bin_centers(bins))
            A = active[~np.isnan(pos)][:, cells]
            out[f"{name} {d}"] = dict(labels=[int(v) for v in r.labels], tau=autocorrelation_times(A).tolist())
    return out


def predict(sessions: list[dict], sp: dict[str, dict], r: float, alpha: float) -> dict:
    res = {"bins": {}, "episodes": {}}
    per_type = {1: [], 2: []}
    for sess in sessions:
        if sess["track"] != "1.6m Linear Maze":
            continue
        info = sp[sess["session"]]
        if info["labels"] != [int(v) for v in sess["cells"]["label"]]:
            raise RuntimeError(f"cell selection differs from the predictions run in {sess['session']}")
        tau = np.asarray(info["tau"])
        for row in sess["relations"]:
            m = int(max(1, max(tau[c] for c in row["sigma"] + row["tau"])))
            per_type[row["type"]].append((row["kappa_hat"], row["expected"], m))
    for t, rows in per_type.items():
        k = np.array([x[0] for x in rows])
        E = np.array([x[1] for x in rows])
        m = np.array([x[2] for x in rows])
        for key, div in (("bins", np.ones_like(m)), ("episodes", m)):
            res[key][f"type{t}"] = {
                str(s): float(np.mean([predicted_acceptance(a, e / d, s, r, alpha) for a, e, d in zip(k, E, div)]))
                for s in SCALES
            }
            res[key][f"type{t}"]["inf"] = float(np.mean(np.isfinite(k) & (k < r)))
        res.setdefault("spacing_quartiles", {})[f"type{t}"] = np.percentile(m, [25, 50, 75]).tolist()
        res.setdefault("n", {})[f"type{t}"] = len(rows)
    return res


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--predictions", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=Path("results/ca1_episode_extrapolation.json"))
    a = ap.parse_args()
    d = json.loads(a.predictions.read_text())
    sp = spacings(a.cache)
    out = predict(d["sessions"], sp, r=0.3, alpha=1e-3)
    out["observed_curve"] = d["pooled_1_6m"]["curve"]
    out["spacings"] = sp
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k != "spacings"}, indent=1))


if __name__ == "__main__":
    main()
