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

With ``--fields`` it instead asks how many fields each place cell has, from
spikes alone along the true track positions (``interval-codes.md`` section 3c):
for k = 1, 2, 3 it fits at most k blocks of high firing probability per cell on
half the laps (:func:`neurocodes.interval.fit_piecewise_rate`), scores the other
half by held-out log-likelihood, and moves to k blocks only when they beat the
current choice on both halves.  Controls on simulated tracks: single-field cells (should give 1)
and cells made by merging the spikes of two distant cells (should give 2).

Usage::

    pip install -e ".[data]"
    python examples/interval_codes_dandi_000044.py --all --shuffles 100
    python examples/interval_codes_dandi_000044.py --all --fields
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
    bernoulli_loglik,
    fit_piecewise_rate,
    helly_test,
    helly_test_thinned,
    is_interval_code,
    order_agreement,
)
from neurocodes.pipeline import analyze_place_cells, spike_code
from neurocodes.simulate import simulate_linear_track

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


# ---------------------------------------------------------------------------
# --fields: how many fields per cell (at most k intervals per cell, section 3c)
# ---------------------------------------------------------------------------


def _blocks_rate(blocks, p_in, p_out, m):
    r = np.full(m, p_out)
    for lo, hi in blocks:
        r[lo:hi] = p_in
    return r


def count_fields_cv(active, xbin, lap, m, kmax=3):
    """Held-out choice of the number of fields for each column of ``active``.

    ``active`` (bins x cells) is the binary spike code, ``xbin`` the spatial bin
    (0..m-1, or -1 when unknown) and ``lap`` the lap of each time bin.  Laps are
    split into even and odd; for each split and k = 1..kmax the at-most-k-block
    rate model is fitted on one half and scored on the other.  Starting from
    ``k_hat = 0`` (constant rate), k = 1, 2, ... replaces ``k_hat`` when its
    held-out log-likelihood beats that of ``k_hat`` on both halves.  Returns per-cell k_hat, the number of blocks of the
    k_hat fit on all laps, and the held-out gain of 2 over 1 block (nats per lap).
    """
    ok = xbin >= 0
    a, x, lp = active[ok], xbin[ok], lap[ok]
    halves = [(lp % 2 == 0), (lp % 2 == 1)]
    n_laps = len(np.unique(lp))

    def counts(sel):
        tot = np.bincount(x[sel], minlength=m).astype(float)
        on = np.array([np.bincount(x[sel], weights=a[sel, i], minlength=m) for i in range(a.shape[1])])
        return on, tot

    (on0, tot0), (on1, tot1) = counts(halves[0]), counts(halves[1])
    on_all, tot_all = counts(np.ones(len(x), bool))
    out = []
    for i in range(a.shape[1]):
        ll = np.zeros((2, kmax + 1))  # ll[fold, k]; k = 0 is a constant rate
        for f, (tr, te) in enumerate([((on0, tot0), (on1, tot1)), ((on1, tot1), (on0, tot0))]):
            p0 = np.clip(tr[0][i].sum() / max(tr[1].sum(), 1), 1e-3, 1 - 1e-3)
            ll[f, 0] = bernoulli_loglik(te[0][i], te[1], np.full(m, p0))
            for k in range(1, kmax + 1):
                bl, pin, pout = fit_piecewise_rate(tr[0][i], tr[1], k)
                ll[f, k] = bernoulli_loglik(te[0][i], te[1], _blocks_rate(bl, pin, pout, m))
        k_hat = 0
        for k in range(1, kmax + 1):
            if (ll[:, k] > ll[:, k_hat]).all():
                k_hat = k
        bl_all = fit_piecewise_rate(on_all[i], tot_all, max(k_hat, 1))[0] if k_hat else []
        out.append(
            dict(
                k_hat=k_hat,
                n_blocks=len(bl_all),
                gain_2v1_per_lap=float((ll[:, 2] - ll[:, 1]).sum() / n_laps) if kmax >= 2 else float("nan"),
            )
        )
    return out


def _spatial_bins(spikes, laps, t, x, edges, params):
    bins, _, act = spike_code(spikes, laps, params["bin_size"], params["smooth_sigma"], params["active_fraction"])
    _, seg = interval_bins(laps, params["bin_size"], return_index=True)
    pos = sample_at(t, x, bin_centers(bins))
    xb = np.full(len(pos), -1)
    good = ~np.isnan(pos)
    xb[good] = np.clip(np.searchsorted(edges, pos[good], side="right") - 1, 0, len(edges) - 2)
    return act, xb, seg


def _tally(rows_cells):
    k = np.array([c["k_hat"] for c in rows_cells])
    return {f"k{j}": int((k == j).sum()) for j in range(4)}


def simulated_controls(seeds=(0, 1, 2)):
    """Single-field cells should give k_hat = 1; merged pairs of distant cells k_hat = 2."""
    rows = []
    for seed in seeds:
        s = simulate_linear_track(n_cells=16, noise_rate=0.5, n_laps=40, lap_dropout=0.3, seed=seed)
        laps = s.laps[::2]
        edges = np.linspace(0, 1.6, 33)
        params = dict(bin_size=0.05, smooth_sigma=0.1, active_fraction=0.3)
        order = np.argsort(s.centers)
        merged = [np.sort(np.concatenate([s.spike_times[order[j]], s.spike_times[order[j + 8]]])) for j in range(8)]
        for name, sp in (("single", list(s.spike_times)), ("merged", merged)):
            act, xb, seg = _spatial_bins(sp, laps, s.times, s.positions, edges, params)
            cells = count_fields_cv(act, xb, seg, len(edges) - 1)
            rows.append(dict(seed=seed, kind=name, n=len(cells), **_tally(cells)))
            print(f"sim seed {seed} {name}: {_tally(cells)}", flush=True)
    return rows


def run_fields(asset_path, url):
    s = load_session(url)
    if "linearized_position" not in s.position or "trials" not in s.intervals:
        return []
    t, x = s.position["linearized_position"]
    trials = s.intervals["trials"]
    if "direction" not in trials:
        return []
    length = float(np.nanmax(x))
    edges = np.linspace(0, length, int(round(length / 0.05)) + 1)
    pyr = s.units_where("cell_type", "pyramidal cell")
    spikes = [s.spike_times[i] for i in pyr]
    labels = [int(s.unit_ids[i]) for i in pyr]
    session = Path(asset_path).stem
    rows = []
    for direction in sorted(trials["direction"].unique()):
        laps = [(a, b) for a, b, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
        r = analyze_place_cells(spikes, t, x, laps, [edges], labels=labels)
        if len(r.labels) < 3:
            continue
        cells = r.params["cells"]
        act, xb, seg = _spatial_bins([spikes[i] for i in cells], laps, t, x, edges, r.params)
        est = count_fields_cv(act, xb, seg, len(edges) - 1)
        comps = [n_components(f) for f in r.fields]
        k = np.array([e["k_hat"] for e in est])
        c = np.array(comps)
        row = dict(
            session=session,
            direction=direction,
            n_laps=len(laps),
            n_cells=len(cells),
            **_tally(est),
            map_split=int((c > 1).sum()),
            both_multi=int(((k >= 2) & (c > 1)).sum()),
            spikes_multi_map_single=int(((k >= 2) & (c <= 1)).sum()),
            map_multi_spikes_single=int(((k <= 1) & (c > 1)).sum()),
            cells=[dict(label=r.labels[j], map_components=comps[j], **est[j]) for j in range(len(cells))],
        )
        rows.append(row)
        print(
            f"{session} {direction:>4}: {len(cells)} cells, {len(laps)} laps | k_hat 0/1/2/3: "
            f"{row['k0']}/{row['k1']}/{row['k2']}/{row['k3']} | map split {row['map_split']} | "
            f"both multi {row['both_multi']}, spikes-only multi {row['spikes_multi_map_single']}, "
            f"map-only multi {row['map_multi_spikes_single']}",
            flush=True,
        )
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--shuffles", type=int, default=50)
    ap.add_argument("--fields", action="store_true", help="count fields per cell (section 3c) instead")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    default = "docs/results/interval_fields_000044.json" if a.fields else "docs/results/interval_codes_000044.json"
    out = Path(a.out or default)
    out.parent.mkdir(parents=True, exist_ok=True)
    assets = list_assets(DANDISET)
    if not a.all:
        assets = [x for x in assets if x.path == DEFAULT]
    rows: list = []
    if a.fields:
        controls = simulated_controls()
        for asset in assets:
            rows += run_fields(asset.path, asset.url)
            out.write_text(json.dumps(dict(controls=controls, runs=rows), indent=1, default=float))
    else:
        for asset in assets:
            rows += run(asset.path, asset.url, a.shuffles)
            out.write_text(json.dumps(rows, indent=1, default=float))
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
