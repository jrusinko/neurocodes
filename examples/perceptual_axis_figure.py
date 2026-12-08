"""Figures and small summary JSON for W10 analyses A (axis) and B2 (gain-corrected betweenness).

Usage::

    python examples/perceptual_axis_figure.py results/w10/axis_mixture_002009.json \
        results/w10/axis_sucrose_002009.json results/w10/gain_corrected_002009.json docs/figures/perceptual docs/results
"""

from __future__ import annotations

import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BLUE, ORANGE, GREY, INK = "#257de0", "#f47230", "#9c9c9c", "#333333"


def order_label(o, names):
    return "–".join(names[int(i)] for i in o.strip("()").split(", "))


def axis_figure(mix, suc, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    for ax, o, short in ((axes[0], mix, ["90", "65", "35", "10"]), (axes[1], suc, ["500", "250", "100", "50"])):
        r = o["analyses"]["all"]["all"]
        v = r["viol_by_order_pooled"]
        keys = sorted(v, key=lambda k: v[k])
        known = "(0, 1, 2, 3)"
        cols = [BLUE if k == known else GREY for k in keys]
        ax.bar(range(len(keys)), [v[k] for k in keys], color=cols, width=0.7)
        ax.axhline(r["holes_expected"], color=ORANGE, lw=2, ls="--")
        ax.text(
            len(keys) - 0.5,
            r["holes_expected"],
            " same-sizes null\n expectation",
            color=INK,
            va="center",
            ha="left",
            fontsize=8,
        )
        ax.set_xticks(range(len(keys)), [order_label(k, short) for k in keys], rotation=60, fontsize=8)
        unit = "sucrose:NaCl, % sucrose" if o["series"] == "mixture" else "sucrose, mM"
        ax.set_xlabel(f"order of the four stimuli ({unit})")
        ax.set_ylabel("non-interval fields, pooled over sessions")
        ax.set_title(f"{o['series']} series: {len(o['files'])} sessions; blue = delivered order", fontsize=10)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.set_xlim(-0.6, len(keys) + 2.2)
    fig.savefig(path, dpi=150)


def b2_figure(b2, path):
    rows = [
        ("uncorrected (analysis B)", "uncorrected (B reproduced): sucrose"),
        ("pool mean (primary)", "primary: sucrose, pool mean"),
        ("pool PC1", "sucrose, pool PC1"),
        ("pool 3 PCs", "sucrose, pool 3 PCs"),
        ("pool mean, NaCl trials", "specificity: sucrose camps on NaCl trials, pool mean"),
        ("pool mean, citric trials", "specificity: sucrose camps on citric acid trials, pool mean"),
        ("pool mean, quinine trials", "specificity: sucrose camps on quinine trials, pool mean"),
        ("pool mean, before delivery", "specificity: sucrose camps, baseline window, pool mean"),
    ]
    fig, ax = plt.subplots(figsize=(7.5, 4.2), constrained_layout=True)
    for k, (_lab, key) in enumerate(rows):
        r = b2["analyses"][key]
        y = len(rows) - 1 - k
        lo, hi = r["mouse_ci95"]
        c = BLUE if k < 4 else GREY
        ax.plot([lo, hi], [y, y], color=c, lw=2)
        ax.plot(r["cross_mean"], y, "o", color=c, ms=8, mec="white", mew=2)
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks(range(len(rows)), [lab for lab, _ in rows][::-1], fontsize=9)
    ax.set_xlabel("mean cross-camp noise correlation, 95% mouse-level bootstrap")
    ax.set_title("Sucrose camps: blue = sucrose trials, grey = other trials (controls)", fontsize=10)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.savefig(path, dpi=150)


def main():
    mix_p, suc_p, b2_p, figdir, resdir = sys.argv[1:6]
    mix, suc, b2 = (json.load(open(p)) for p in (mix_p, suc_p, b2_p))
    os.makedirs(figdir, exist_ok=True)
    axis_figure(mix, suc, os.path.join(figdir, "axis_002009.png"))
    b2_figure(b2, os.path.join(figdir, "gain_corrected_002009.png"))
    keep = {}
    for o in (mix, suc):
        an = {}
        for mode in ("all", "control"):
            r = dict(o["analyses"][mode]["all"])
            r["per_session"] = [
                {
                    k: p[k]
                    for k in (
                        "n_resp",
                        "holes",
                        "holes_expected",
                        "known_rank",
                        "interior_only",
                        "peaks",
                        "dips",
                        "size_counts",
                    )
                }
                for p in o["analyses"][mode]["per_session"]
            ]
            r["best_order_p_per_session"] = [
                p["best_order"]["p_value"] if p.get("best_order") else None for p in o["analyses"][mode]["per_session"]
            ]
            an[mode] = r
        keep[o["series"]] = dict(
            stimuli=o["stimuli"],
            files=o["files"],
            subjects=o["subjects"],
            groups=o["groups"],
            n_neurons=o["n_neurons"],
            seed=o["seed"],
            perm=o["perm"],
            shuffles=o["shuffles"],
            orders=o["orders"],
            analyses=an,
        )
    with open(os.path.join(resdir, "perceptual_axis_002009.json"), "w") as f:
        json.dump(keep, f, indent=1)
    with open(os.path.join(resdir, "perceptual_gain_corrected_002009.json"), "w") as f:
        json.dump(b2, f, indent=1)


if __name__ == "__main__":
    main()
