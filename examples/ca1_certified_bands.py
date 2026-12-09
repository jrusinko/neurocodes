"""Certified relations of CA1 place fields with per-cell lap-bootstrap bands (W6 with W3, Theorem 9).

W3's lap-bootstrap band (one width for all cells) was 0.5-1.0 on DANDI 000044,
so no relation of the measured fields could be certified
(docs/results/ca1-predictions.md, 2 December late).  This script compares three
bands on the same maps:

* ``global_norm``: W3's normalised band (``bootstrap_band``, method "normalized");
  can under-cover for cells with two fields of similar height;
* ``global_rel``: W3's relative band (method "relative", Theorem 9(b));
* ``cell_rel``: one width per cell, simultaneous over cells
  (:func:`neurocodes.predictions.cell_bands`, studentised maximum of the
  relative errors);
* ``cell_hybrid``: as ``cell_rel`` but with the normalised error for cells
  whose bootstrap peak stays put (a heuristic check of Theorem 9(a)'s hypothesis);
* ``relation``: one band per relation, from the bootstrap of the relation's own
  margin, simultaneous over all relations
  (:func:`neurocodes.predictions.relation_bands`, grid step 0.05; "in" or
  "undetermined" only).

For every pair of place cells it classifies the map relation ``x_i x_j``
(Type 1, fields disjoint) and for every ordered pair ``x_i (1 - x_j)``
(Type 2, U_i inside U_j) as certified in the canonical form at some threshold,
certified out at every threshold, or undetermined
(:func:`neurocodes.predictions.certify_relation`).  With ``--spikes`` it also
compares the certified relations with the spike verdicts of the threshold-free
comparison (calibrated test for Type 1, W2's test for Type 2, any spike threshold).

* DANDI 000044 (1.6 m track): each direction-run, 5 cm bins.
* DANDI 001958 (W-track, ``--w-track``): each rat and route pooled over the day, 4 cm bins.

Usage::

    python examples/ca1_certified_bands.py --cache cache/ [--w-track cache1958/] [--spikes]
    python examples/ca1_certified_bands.py --combine a.json b.json --out all.json   # merge per-rat runs
        [--out results/ca1_certified_bands.json]
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from ca1_pass_model import linear_track, w_track  # noqa: E402

from neurocodes.algebra import PseudoMonomial  # noqa: E402
from neurocodes.binarize import bin_centers, count_spikes, interval_bins, sample_at  # noqa: E402
from neurocodes.pipeline import analyze_place_cells  # noqa: E402
from neurocodes.predictions import cell_bands, certify_relation, relation_bands, threshold_free_comparison  # noqa: E402
from neurocodes.threshold import bootstrap_band  # noqa: E402

THETAS = np.round(np.arange(0.05, 0.951, 0.025), 4)
BANDS = ("global_norm", "global_rel", "cell_rel", "cell_hybrid", "relation")


def run(name, spikes, t, xy, laps, edges, n_boot: int, spike_side: bool, seed: int = 0) -> dict | None:
    r = analyze_place_cells(spikes, t, xy, laps, edges)
    p = r.params
    cells = list(p["cells"])
    n = len(cells)
    if n < 3:
        return None
    bins, seg = interval_bins(laps, p["bin_size"], return_index=True)
    counts = count_spikes([spikes[c] for c in cells], bins)
    pos = sample_at(t, xy, bin_centers(bins))
    pos2 = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos2).any(axis=1)
    args = (counts[ok], pos[ok], p["bin_size"], edges, seg[ok])
    kw = dict(n_boot=n_boot, level=0.9, smooth_bins=p["spatial_smooth_bins"], seed=seed)
    gn = bootstrap_band(*args, **kw, method="normalized")
    gr = bootstrap_band(*args, **kw, method="relative")
    cb = cell_bands(*args, **kw, method="relative")
    ch = cell_bands(*args, **kw, method="hybrid")
    V = cb.values
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    ordered = [(i, j) for i in range(n) for j in range(n) if i != j]
    rels = {1: [PseudoMonomial((i, j), ()) for i, j in pairs], 2: [PseudoMonomial((i,), (j,)) for i, j in ordered]}
    eps_of = {
        "global_norm": lambda pm: gn.eps,
        "global_rel": lambda pm: gr.eps,
        "cell_rel": cb.relation_eps,
        "cell_hybrid": ch.relation_eps,
    }
    rb = relation_bands(*args, **{**kw, "n_boot": min(n_boot, 100)})
    vrel = {
        1: np.where(rb.certified1().any(axis=1), "in", "undetermined").tolist(),
        2: np.where(rb.certified2().any(axis=1), "in", "undetermined").tolist(),
    }
    verdicts = {
        b: {k: [certify_relation(V, pm, eps_of[b](pm), THETAS)[0] for pm in rels[k]] for k in rels}
        for b in BANDS
        if b != "relation"
    }
    verdicts["relation"] = vrel
    exact = {k: [certify_relation(V, pm, 0.0, THETAS)[0] for pm in rels[k]] for k in rels}  # plug-in maps, no band
    out = dict(
        run=name,
        n_cells=n,
        n_laps=len(laps),
        eps_global_norm=gn.eps,
        eps_global_rel=gr.eps,
        eps_cell_quartiles=np.nanpercentile(
            np.where(np.isfinite(cb.eps), cb.eps, np.nan), [0, 25, 50, 75, 100]
        ).tolist(),
        eps_cell=cb.eps.tolist(),
        eps_cell_hybrid=ch.eps.tolist(),
        eps_relation_type1_quartiles=np.percentile(rb.eps1, [25, 50, 75]).tolist() if len(rb.eps1) else [],
        crit_relation=rb.crit,
        single_peak=ch.single_peak.tolist(),
        crit=cb.crit,
        verdicts=verdicts,
        plug_in=exact,
    )
    if spike_side:
        p["relation_test"] = "thinned"
        o = threshold_free_comparison(r, spikes, t, xy, laps, n_boot=10, seed=seed)
        out["spike_type1"] = o["pairs"]["accepted_any"]
        out["spike_type2"] = o["pairs"]["contain_accepted_any"]
    return out


def tally(rows: list[dict]) -> dict:
    out = {}
    for k in (1, 2):
        d = {}
        for b in BANDS:
            v = np.concatenate([np.array(r["verdicts"][b][k]) for r in rows])
            d[b] = {s: int((v == s).sum()) for s in ("in", "out", "undetermined")}
        pv = np.concatenate([np.array(r["plug_in"][k]) for r in rows])
        d["plug_in_in"] = int((pv == "in").sum())
        d["n"] = int(len(pv))
        sk = f"spike_type{k}"
        if all(sk in r for r in rows) and rows:
            acc = np.concatenate([np.asarray(r[sk], bool) for r in rows])
            for b in ("cell_rel", "relation"):
                v = np.concatenate([np.array(r["verdicts"][b][k]) for r in rows])
                d[f"spike_{b}"] = dict(
                    accepted=int(acc.sum()),
                    certified_in=int((v == "in").sum()),
                    recall_on_certified_in=float(acc[v == "in"].mean()) if (v == "in").any() else float("nan"),
                    accepted_and_certified_in=int((acc & (v == "in")).sum()),
                )
        out[f"type{k}"] = d
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=None)
    ap.add_argument(
        "--w-track", type=Path, default=None, help="cache of DANDI 001958 sessions (see ca1_pooled_epochs.py)"
    )
    ap.add_argument("--only-w-track", action="store_true")
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--spikes", action="store_true", help="also compare with spike verdicts (slow)")
    ap.add_argument("--out", type=Path, default=Path("results/ca1_certified_bands.json"))
    ap.add_argument(
        "--combine", type=Path, nargs="+", default=None, help="merge the runs of these output files and tally them"
    )
    a = ap.parse_args()
    if a.combine:
        res = {}
        for f in a.combine:
            for key, v in json.loads(f.read_text()).items():
                for r in v["runs"]:  # JSON turned the relation-type keys into strings
                    r["verdicts"] = {b: {int(k): x for k, x in d.items()} for b, d in r["verdicts"].items()}
                    r["plug_in"] = {int(k): x for k, x in r["plug_in"].items()}
                res.setdefault(key, dict(runs=[]))["runs"] += v["runs"]
        for v in res.values():
            v["summary"] = tally(v["runs"])
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(res, indent=1, default=float))
        print(json.dumps({k: v["summary"] for k, v in res.items()}, indent=1, default=float))
        return
    sources = [] if a.only_w_track else [("000044", linear_track(a.cache))]
    if a.w_track is not None:
        sources.append(("001958", w_track(a.w_track)))
    res = {}
    for key, runs in sources:
        rows = []
        for args in runs:
            t0 = time.time()
            row = run(*args, n_boot=a.boot, spike_side=a.spikes)
            if row is None:
                continue
            rows.append(row)
            c = {b: sum(v == "in" for v in row["verdicts"][b][1]) for b in BANDS}
            print(
                f"{row['run']}: {row['n_cells']} cells, {row['n_laps']} laps, eps norm {row['eps_global_norm']:.2f} "
                f"rel {row['eps_global_rel']:.2f} cell median {row['eps_cell_quartiles'][2]:.2f}; Type-1 certified {c} "
                f"({time.time() - t0:.0f} s)",
                flush=True,
            )
        res[key] = dict(summary=tally(rows), runs=rows)
        print(key, json.dumps(res[key]["summary"], indent=1), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1, default=float))


if __name__ == "__main__":
    main()
