"""Test the theory's predictions (Theorems 1 and 3) on CA1 place cells, DANDI 000044.

For each linear-track session and running direction the script

1. runs the place-cell pipeline (measured fields = ground truth; relations
   inferred from spikes alone), exactly as ``place_cells_dandi_000044.py``;
2. estimates each cell's field share a_i, false-positive rate eps_i, dropout
   delta_i and lap-level dropout from the measured fields;
3. for every true relation (degree <= 3) compares the observed violation
   ratio kappa-hat with the ratio predicted by
   - the bit-flip model of Theorem 3 (eps_i, delta_i), and
   - the position-tuning model (cells independent given position,
     cross-fitted over lap folds);
4. measures Type-1 and Type-2 recall with 25/50/75/100% of the laps, and
   extrapolates to 2x, 4x and unlimited laps with the plug-in rule of
   Theorem 1 (accept iff kappa < r and the Poisson test passes);
5. pools relations over the sessions on the 1.6 m track.

Results are written to ``results/ca1_predictions/`` (JSON and figures).

Usage::

    pip install -e ".[data,viz]"
    python examples/ca1_theory_predictions.py                  # streams from DANDI
    python examples/ca1_theory_predictions.py --cache cache/   # keeps a local copy of the tables

Cells are sorted separately in each session (and each session is a different
rat or a different novel room), so laps cannot be pooled *for the same cells*
across sessions; pooling here is over relations.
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
from neurocodes.predictions import (
    lap_subsample_containment,
    lap_subsample_recall,
    predicted_acceptance,
    relation_table,
    summarize_predictions,
    track_data,
)

DANDISET = "000044"
FRACTIONS = (0.25, 0.5, 0.75, 1.0)
SCALES = (0.25, 0.5, 0.75, 1.0, 2.0, 4.0)


def get_session(asset, cache: Path | None):
    if cache is not None:
        f = cache / (Path(asset.path).stem + ".pkl")
        if f.exists():
            with open(f, "rb") as fh:
                return pickle.load(fh)  # noqa: S301 - our own cache
    s = load_session(asset.url)
    if cache is not None:
        cache.mkdir(parents=True, exist_ok=True)
        with open(f, "wb") as fh:
            pickle.dump(s, fh)
    return s


def track_name(description: str) -> str:
    for name in ("1.6m Linear Maze", "2m Linear Maze"):
        if name in description:
            return name
    return "other"


def run_direction(
    name, track, spikes, labels, t, x, laps, edges, n_draws, seed, field_threshold=0.3, relation_test="thinned"
):
    r = analyze_place_cells(
        spikes, t, x, laps, edges, labels=labels, field_threshold=field_threshold, relation_test=relation_test
    )
    if len(r.labels) < 2:
        return None
    p = r.params
    data = track_data(r, spikes, t, x, laps)
    rows, rates = relation_table(r, data, seed=seed)
    ks = sorted({max(2, int(round(f * len(laps)))) for f in FRACTIONS})
    curve = lap_subsample_recall(r, spikes, t, x, laps, ks, n_draws=n_draws, seed=seed)
    # W2: dropout-aware pairwise containment test, same lap subsets sizes
    curve_w2 = lap_subsample_containment(r, spikes, t, x, laps, ks, n_draws=n_draws, seed=seed)
    # robust=True: conservative correction for dropout that varies across the field
    curve_w2r = lap_subsample_containment(r, spikes, t, x, laps, ks, n_draws=n_draws, seed=seed, robust=True)
    single = [row for row in rows if "barrier" in row]
    plain_pairs = dict(n_true=len(single), recovered=float(sum(row["recovered_strict"] for row in single)))
    for row in rows:
        row["predicted_accept"] = {
            str(s): predicted_acceptance(row["kappa_hat"], row["expected"], s, p["max_ratio"], p["alpha"])
            for s in SCALES
        }
        row["predicted_accept"]["inf"] = bool(row["kappa_hat"] < p["max_ratio"])
    return dict(
        session=name,
        track=track,
        n_laps=len(laps),
        n_cells=len(r.labels),
        n_bins=int(data.active.shape[0]),
        cells=dict(
            label=[int(v) for v in r.labels],
            a=rates.a.tolist(),
            eps=rates.eps.tolist(),
            delta=rates.delta.tolist(),
            p=rates.p.tolist(),
            lap_dropout=rates.lap_dropout.tolist(),
        ),
        summary={str(k): v for k, v in summarize_predictions(rows, p["max_ratio"]).items()},
        curve=curve,
        curve_dropout=curve_w2,
        curve_dropout_robust=curve_w2r,
        plain_pairs=plain_pairs,
        relations=rows,
    )


def pooled(results: list[dict], r: float) -> dict:
    rows = [row for res in results for row in res["relations"]]
    out = dict(summary={str(k): v for k, v in summarize_predictions(rows, r).items()})
    # recall vs. share of laps, pooled over sessions (sums of recovered / sums of totals)
    curve = []
    for i, f in enumerate(FRACTIONS):
        keys = ("type1", "type2", "strict1", "strict2")
        got = dict.fromkeys(keys, 0.0)
        tot = dict.fromkeys(keys, 0.0)
        for res in results:
            c = res["curve"][min(i, len(res["curve"]) - 1)]
            for k in keys:
                got[k] += c[f"{k}_got"]
                tot[k] += c[f"{k}_n"]
        curve.append(dict(fraction=f, **{f"{k}_recall": got[k] / tot[k] if tot[k] else float("nan") for k in keys}))
    out["curve"] = curve
    pred = {}
    for s in [str(v) for v in SCALES] + ["inf"]:
        pred[s] = {
            f"type{t}_recall": float(np.mean([row["predicted_accept"][s] for row in rows if row["type"] == t]))
            for t in (1, 2)
            if any(row["type"] == t for row in rows)
        }
    out["predicted_curve"] = pred
    # W2 dropout-aware containment test: pairwise containments, pooled counts
    for key in ("curve_dropout", "curve_dropout_robust"):
        w2 = []
        for i, f in enumerate(FRACTIONS):
            c = [res[key][min(i, len(res[key]) - 1)] for res in results]
            n_true = sum(x["n_true"] for x in c)
            n_acc = sum(x["n_accepted"] for x in c)
            w2.append(
                dict(
                    fraction=f,
                    recall=sum(x["recovered"] for x in c) / n_true if n_true else float("nan"),
                    certified_recall=sum(x["certified"] for x in c) / n_true if n_true else float("nan"),
                    precision=sum(x["recovered"] for x in c) / n_acc if n_acc else float("nan"),
                    n_true=n_true,
                )
            )
        out[key] = w2
    n_pairs = sum(res["plain_pairs"]["n_true"] for res in results)
    out["plain_pair_recall"] = (
        sum(res["plain_pairs"]["recovered"] for res in results) / n_pairs if n_pairs else float("nan")
    )
    return out


def plot(results, pooled_16, out: Path, r: float):
    from neurocodes import viz

    plt = viz._plt()
    rows = [row for res in results if res["track"] == "1.6m Linear Maze" for row in res["relations"]]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    for ax, key, title in (
        (axes[0], "kappa_bitflip", "bit-flip model (Theorem 3)"),
        (axes[1], "kappa_tuning", "position tuning, cross-fitted"),
    ):
        for t, color, lab in ((2, "C1", "Type 2 (containment)"), (1, "C0", "Type 1 (disjoint)")):
            R = [row for row in rows if row["type"] == t and np.isfinite(row["kappa_hat"])]
            det = np.array([row["detectable"] for row in R])
            xs = np.array([row[key] for row in R])
            ys = np.array([row["kappa_hat"] for row in R])
            ax.scatter(xs[det], ys[det], s=10, alpha=0.5, color=color, label=lab)
            ax.scatter(xs[~det], ys[~det], s=10, alpha=0.25, facecolors="none", edgecolors=color)
        lim = [0, 2]
        ax.plot(lim, lim, color="0.5", lw=0.8)
        ax.axhline(r, color="0.3", ls=":", lw=0.8)
        ax.axvline(r, color="0.3", ls=":", lw=0.8)
        ax.set_xlim(0, 1.6)
        ax.set_ylim(-0.05, 2.0)
        ax.set_xlabel(f"predicted κ, {title}")
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel("observed κ̂ = O / Ê")
    axes[0].legend(fontsize=8, loc="upper left")
    fig.suptitle(
        "True relations, 1.6 m track sessions (filled: detectable, E ≥ ln 1/α; dotted lines: r = 0.3)", fontsize=10
    )
    fig.tight_layout()
    fig.savefig(out / "kappa_predicted_vs_observed.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4))
    for t, color in ((1, "C0"), (2, "C1")):
        fr = [c["fraction"] for c in pooled_16["curve"]]
        ax.plot(
            fr,
            [c[f"type{t}_recall"] for c in pooled_16["curve"]],
            "o-",
            color=color,
            label=f"Type {t}, observed (lap subsamples)",
        )
        ax.plot(
            fr,
            [c[f"strict{t}_recall"] for c in pooled_16["curve"]],
            "o:",
            color=color,
            mfc="none",
            label=f"Type {t}, observed, implied by true relations only",
        )
        pc = pooled_16["predicted_curve"]
        sc = [float(s) for s in pc if s != "inf"]
        ax.plot(
            sc,
            [pc[s][f"type{t}_recall"] for s in pc if s != "inf"],
            "s--",
            color=color,
            alpha=0.6,
            label=f"Type {t}, plug-in prediction",
        )
        ax.plot([5.0], [pc["inf"][f"type{t}_recall"]], "*", color=color, ms=12)
    for key, style, lab in (
        ("curve_dropout", "D-", "pairwise containment, dropout-aware test (W2)"),
        ("curve_dropout_robust", "D:", "pairwise containment, W2 robust mode"),
    ):
        w2 = pooled_16.get(key)
        if w2:
            ax.plot([c["fraction"] for c in w2], [c["recall"] for c in w2], style, color="C3", label=lab)
    ax.set_xscale("log", base=2)
    ax.set_xticks([0.25, 0.5, 1, 2, 4, 5.0])
    ax.set_xticklabels(["¼", "½", "1", "2×", "4×", "∞"])
    ax.set_xlabel("laps, as a multiple of the recorded laps")
    ax.set_ylabel("recall of true relations")
    ax.set_ylim(0, 1)
    ax.legend(fontsize=7)
    ax.set_title("Recall vs. data, pooled over 1.6 m sessions", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "recall_vs_laps.png", dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/ca1_predictions")
    ap.add_argument("--cache", default=None, help="directory for a local copy of the session tables")
    ap.add_argument("--draws", type=int, default=10, help="random lap subsets per subsample size")
    ap.add_argument("--no-plots", action="store_true")
    ap.add_argument(
        "--relation-test",
        default="thinned",
        choices=["poisson", "thinned", "episodes", "shift"],
        help="relation test (W1): 'thinned' (calibrated, default) or the original per-bin 'poisson'",
    )
    ap.add_argument(
        "--field-threshold",
        type=float,
        default=0.3,
        help="place field = rate >= this fraction of the rate-map peak (0.3 as in the place-cell results; "
        "about 0.1 matches the 0.2 s smoothing of the spike code, see docs/theory/persistent-canonical-form.md)",
    )
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    cache = Path(a.cache) if a.cache else None
    results = []
    for asset in list_assets(DANDISET):
        s = get_session(asset, cache)
        if "linearized_position" not in s.position or "trials" not in s.intervals:
            continue
        trials = s.intervals["trials"]
        if "direction" not in trials:
            continue
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        pyr = s.units_where("cell_type", "pyramidal cell")
        spikes = [s.spike_times[i] for i in pyr]
        labels = [int(s.unit_ids[i]) for i in pyr]
        track = track_name(s.description)
        for direction in sorted(trials["direction"].unique()):
            laps = [(u, v) for u, v, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
            name = f"{Path(asset.path).stem.split('_ses-')[1].split('_')[0]} {direction}"
            res = run_direction(
                name,
                track,
                spikes,
                labels,
                t,
                x,
                laps,
                edges,
                a.draws,
                seed=0,
                field_threshold=a.field_threshold,
                relation_test=a.relation_test,
            )
            if res is None:
                continue
            results.append(res)
            parts = [f"{name:>22} [{track}] {res['n_cells']} cells {res['n_laps']} laps"]
            for typ in ("1", "2"):
                d = res["summary"].get(typ, {})
                parts.append(
                    f"T{typ} recall {d.get('recall', np.nan):.2f} (strict {d.get('recall_strict', np.nan):.2f}) "
                    f"κ̂ {d.get('pooled_kappa_hat', np.nan):.2f} bit-flip {d.get('pooled_kappa_bitflip', np.nan):.2f} "
                    f"tuning {d.get('pooled_kappa_tuning', np.nan):.2f}"
                )
            print(" | ".join(parts), flush=True)
    r = 0.3
    p16 = pooled([res for res in results if res["track"] == "1.6m Linear Maze"], r)
    pall = pooled(results, r)
    (out / "predictions.json").write_text(
        json.dumps(dict(sessions=results, pooled_1_6m=p16, pooled_all=pall), indent=1, default=float)
    )
    print(json.dumps(dict(pooled_1_6m={k: v for k, v in p16.items()}), indent=1, default=float))
    if not a.no_plots:
        plot(results, p16, out, r)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
