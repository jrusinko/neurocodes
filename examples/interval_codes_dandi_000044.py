"""Are the codes inferred from CA1 spikes interval codes?  (Workstream W5, open problem OP6.)

Data: DANDI 000044, as in ``place_cells_dandi_000044.py``.  For each running
direction of each linear-track session the script

1. builds the code from spikes alone (50 ms bins, 30%-of-peak activity), and
   the code of the measured place fields (the ground truth);
2. checks exactly whether each is an interval code (PQ-tree);
3. on the noisy spike code, keeps the most frequent words that are jointly an
   interval code (greedy), places every observation at its nearest kept word,
   and fits one interval per cell with the fewest bit flips;
4. compares with the measured place fields: does the recovered order of cells
   along the line match the order of their place fields on the track, and are
   the disjoint pairs of fitted intervals disjoint fields?
5. repeats step 3-4 on circularly shifted spikes (the same null as the main
   pipeline) to see what chance gives.

Usage::

    pip install -e ".[data]"
    python examples/interval_codes_dandi_000044.py --all --shuffles 100
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from neurocodes import NeuralCode
from neurocodes.algebra import pairwise_type1
from neurocodes.binarize import bin_centers, interval_bins, sample_at
from neurocodes.calibrated import autocorrelation_times
from neurocodes.compare import circular_shift, empirical_p
from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.interval import (
    analyze_code_intervals,
    helly_test,
    helly_test_thinned,
    is_interval_code,
    order_agreement,
)
from neurocodes.pipeline import analyze_place_cells, spike_code

DANDISET = "000044"
DEFAULT = "sub-Buddy/sub-Buddy_ses-Buddy-06272013_behavior+ecephys.nwb"


def n_components(mask: np.ndarray) -> int:
    m = np.asarray(mask, dtype=int)
    return int(((np.diff(np.concatenate([[0], m, [0]]))) == 1).sum())


def pair_scores(fitted: NeuralCode, truth: NeuralCode) -> dict:
    """Disjoint pairs of fitted intervals against disjoint pairs of measured fields."""
    fit_d, true_d = pairwise_type1(fitted), pairwise_type1(truth)
    # neurons with an empty fitted interval are trivially disjoint from everything: leave them out
    active = {i for w in fitted.codewords for i in w}
    fit_d = {p for p in fit_d if p[0] in active and p[1] in active}
    true_d_a = {p for p in true_d if p[0] in active and p[1] in active}
    return dict(
        type1_precision=len(fit_d & true_d_a) / len(fit_d) if fit_d else float("nan"),
        type1_recall=len(fit_d & true_d_a) / len(true_d_a) if true_d_a else float("nan"),
        n_type1_true=len(true_d_a),
        n_type1_fitted=len(fit_d),
    )


def stats(code: NeuralCode, truth: NeuralCode, field_pos: np.ndarray) -> dict:
    a = analyze_code_intervals(code)
    g = a.greedy
    truth_words = {w for w in truth.codewords if w}
    kept = set(g.kept)
    oa = order_agreement(g, code.n, field_pos)
    return dict(
        n_codewords=len(code),
        n_kept=len(g.kept),
        n_rejected=len(g.rejected),
        rejected_mass=g.rejected_mass,
        interval_threshold=g.first_rejected_count / code.total,  # frequency at which the code stops being interval
        kept_in_truth=len(kept & truth_words) / len(kept) if kept else float("nan"),
        truth_kept=len(kept & truth_words) / len(truth_words) if truth_words else float("nan"),
        **oa,
        flips_per_obs=a.flips_per_observation,
        **pair_scores(a.fitted_code, truth),
    )


HELLY = dict(false_positive=0.01, dropout=0.5, alpha=0.05)


def helly_stats(code: NeuralCode, truth: NeuralCode, active: np.ndarray) -> dict:
    """Helly-type 1-D test (Theorem H): rejected triples, and whether the measured fields agree."""

    def non1d(t):
        return not is_interval_code(truth.restrict(list(t.cells)))

    out = {}
    for blk in (1, 5, 20):
        h = helly_test(code, block=blk, **HELLY)
        rej = [t for t in h if t.rejects]
        out[f"helly_rejected_b{blk}"] = len(rej)
        out[f"helly_rejected_fields_non1d_b{blk}"] = float(np.mean([non1d(t) for t in rej])) if rej else float("nan")
        if blk == 1:
            out["helly_candidates"] = len(h)
            out["helly_fields_non1d_base"] = float(np.mean([non1d(t) for t in h])) if h else float("nan")
            out["helly_examples"] = [t.describe(code.labels) for t in sorted(rej, key=lambda t: -t.margin)[:5]]
    # W1's thinning: each triple on every s-th bin, s = largest autocorrelation time of its cells
    th = helly_test_thinned(active, **HELLY)
    out["helly_rejected_thinned"] = sum(t.rejects for t in th)
    out["autocorr_time_median"] = float(np.median(autocorrelation_times(active)))
    return out


def shuffled_codes(spikes, intervals, pos_ok, params, n, seed=0):
    starts = np.array([a for a, _ in intervals], float)
    lens = np.array([b - a for a, b in intervals], float)
    offs = np.concatenate([[0.0], np.cumsum(lens)[:-1]])

    def to_c(st):
        st = np.asarray(st, float)
        return np.concatenate([st[(st >= a) & (st < a + ln)] - a + o for a, ln, o in zip(starts, lens, offs)])

    def from_c(st):
        i = np.clip(np.searchsorted(offs, st, side="right") - 1, 0, len(offs) - 1)
        return st - offs[i] + starts[i]

    conc = [to_c(s) for s in spikes]
    rng = np.random.default_rng(seed)
    for _ in range(n):
        sh = [from_c(s) for s in circular_shift(conc, 0.0, float(lens.sum()), rng)]
        _, _, active = spike_code(sh, intervals, params["bin_size"], params["smooth_sigma"], params["active_fraction"])
        yield NeuralCode.from_binary_matrix(active[pos_ok])


def run(asset_path, url, n_shuffles):
    s = load_session(url)
    if "linearized_position" not in s.position or "trials" not in s.intervals:
        print(f"skip {asset_path}: no linearized position or laps")
        return []
    t, x = s.position["linearized_position"]
    trials = s.intervals["trials"]
    if "direction" not in trials:
        return []
    length = float(np.nanmax(x))
    edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
    pyr = s.units_where("cell_type", "pyramidal cell")
    spikes = [s.spike_times[i] for i in pyr]
    labels = [int(s.unit_ids[i]) for i in pyr]
    session = Path(asset_path).stem
    rows = []
    for direction in sorted(trials["direction"].unique()):
        laps = [(a, b) for a, b, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
        r = analyze_place_cells(spikes, t, x, laps, edges, labels=labels)
        if len(r.labels) < 3:
            continue
        t0 = time.time()
        rates = np.nan_to_num(r.maps.rates)
        field_pos = np.array([np.argmax(rr) for rr in rates], float)
        comps = [n_components(f) for f in r.fields]
        obs = stats(r.code, r.truth_code, field_pos)
        cells = r.params["cells"]
        bins = interval_bins(laps, r.params["bin_size"])
        pos = sample_at(t, x, bin_centers(bins))
        pos_ok = ~np.isnan(pos)
        _, _, act = spike_code(
            spikes, laps, r.params["bin_size"], r.params["smooth_sigma"], r.params["active_fraction"]
        )
        active_cells = act[pos_ok][:, cells]
        null = [
            stats(c, r.truth_code, field_pos)
            for c in shuffled_codes([spikes[i] for i in cells], laps, pos_ok, r.params, n_shuffles)
        ]
        row = dict(
            session=session,
            direction=direction,
            n_laps=len(laps),
            n_cells=len(r.labels),
            truth_is_interval=is_interval_code(r.truth_code),
            fields_multi_component=int(sum(c > 1 for c in comps)),
            raw_code_is_interval=is_interval_code(r.code),
            scf_type1_recall=r.comparison.as_dict().get("type1_recall", float("nan")),
            **obs,
            **helly_stats(r.code, r.truth_code, active_cells),
        )
        for k in (
            "order_rho",
            "rejected_mass",
            "flips_per_obs",
            "type1_precision",
            "type1_recall",
            "kept_in_truth",
            "coverage",
            "triples",
        ):
            vals = np.array([d[k] for d in null], float)
            row[f"null_{k}"] = float(np.nanmean(vals)) if len(vals) else float("nan")
            greater = k not in ("rejected_mass", "flips_per_obs")
            ok = vals[~np.isnan(vals)]
            row[f"p_{k}"] = empirical_p(obs[k], ok, greater=greater) if len(ok) and obs[k] == obs[k] else float("nan")
        rows.append(row)
        r_ = row  # short alias for the progress line
        print(
            f"{session} {direction:>4}: {r_['n_cells']} cells | truth interval {r_['truth_is_interval']} "
            f"({r_['fields_multi_component']} split fields) | kept {r_['n_kept']} words, "
            f"rejected mass {r_['rejected_mass']:.2f} (null {r_['null_rejected_mass']:.2f}) | "
            f"order |rho| {r_['order_rho']:.2f} (null {r_['null_order_rho']:.2f}, p {r_['p_order_rho']:.3f}; "
            f"coverage {r_['coverage']:.2f}) | triples {r_['triples']:.2f} (null {r_['null_triples']:.2f}) | "
            f"flips/obs {r_['flips_per_obs']:.2f} (null {r_['null_flips_per_obs']:.2f}) | "
            f"type-1 P/R {r_['type1_precision']:.2f}/{r_['type1_recall']:.2f} "
            f"(null {r_['null_type1_precision']:.2f}/{r_['null_type1_recall']:.2f}; "
            f"SCF R {r_['scf_type1_recall']:.2f}) | Helly rejections b1/b5/b20 "
            f"{r_['helly_rejected_b1']}/{r_['helly_rejected_b5']}/{r_['helly_rejected_b20']}, thinned "
            f"{r_['helly_rejected_thinned']} of "
            f"{r_['helly_candidates']} (fields non-1-D: {r_['helly_rejected_fields_non1d_b1']:.2f}, "
            f"base {r_['helly_fields_non1d_base']:.2f}) [{time.time() - t0:.0f}s]",
            flush=True,
        )
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--shuffles", type=int, default=50)
    ap.add_argument("--out", default="docs/results/interval_codes_000044.json")
    a = ap.parse_args()
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    assets = list_assets(DANDISET)
    if not a.all:
        assets = [x for x in assets if x.path == DEFAULT]
    rows = []
    for asset in assets:
        rows += run(asset.path, asset.url, a.shuffles)
        out.write_text(json.dumps(rows, indent=1, default=float))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
