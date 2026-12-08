"""Embedding dimension of CA1 place-cell codes: open field (2) vs linear track (1).

Data: DANDI 000552 (Huszár et al. 2022, Buzsáki lab): silicon-probe CA1
recordings in mice that, in some sessions, explored an open field and ran on a
linear track in the same recording.  The same pyramidal cells are analysed in
each environment.

For each environment the script

1. keeps running periods (speed above 5% of the arena's extent per second;
   on linear tracks, each running direction separately),
2. selects place cells from spikes + position (as in the place-cell pipeline),
   keeping only cells whose field has one connected component (``--all-cells``
   keeps every place cell),
3. builds the binary code from spikes alone, with no position,
4. estimates the co-activity complex and reports the dimension lower bound from
   decided witnesses (empty simplices, chordless cycles, octahedra) for several
   thresholds ``r`` (:func:`neurocodes.dimension.dimension_lower_bound`),
5. confirms witnesses on held-out blocks, with Poisson tests and with tests
   valid for autocorrelated activity, and
6. pools the recordings: in each one, witnesses of dimension 2 found on one
   half are tested on the other half and vice versa (all bins are used), the
   smallest p-value is Bonferroni-corrected, and the recordings' p-values are
   combined by Fisher's method, separately for open fields and linear tracks.
   Faces are tested three ways: block bootstrap (asymptotic), block KL bounds
   and the betting e-value of Proposition E6 (both finite-sample).

Theory: docs/theory/embedding-dimension.md.  The convex-field prediction is a
bound of 2 in the open field and 1 on the track.

Usage::

    pip install -e ".[data]"
    python examples/embedding_dimension_dandi_000552.py            # all open-field sessions
    python examples/embedding_dimension_dandi_000552.py --cache DIR  # keep downloaded tables (pickle)
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes import NeuralCode
from neurocodes.binarize import bin_centers, sample_at
from neurocodes.calibrated import autocorrelation_times
from neurocodes.compare import circular_shift
from neurocodes.data.dandi import asset_url
from neurocodes.data.nwb import load_session
from neurocodes.dimension import (
    dimension_lower_bound,
    fisher_combine,
    lagged_independence_ratio,
    session_evidence,
    split_code,
    witness_tests,
)
from neurocodes.pipeline import DEFAULTS, select_place_cells, spike_code
from neurocodes.place import place_fields, rate_maps

DANDISET = "000552"
# The behaviour+ecephys sessions with an open field (from the dandiset's asset metadata).
SESSIONS = [
    "sub-e13-26m1/sub-e13-26m1_ses-e13-26m1-211124",
    "sub-e15-13f1/sub-e15-13f1_ses-e15-13f1-220117",
    "sub-e15-13f1/sub-e15-13f1_ses-e15-13f1-220118",
    "sub-e15-13f1/sub-e15-13f1_ses-e15-13f1-220119",
    "sub-e16-3m2/sub-e16-3m2_ses-e16-3m2-211210",
    "sub-e16-3m2/sub-e16-3m2_ses-e16-3m2-211211",
    "sub-e16-3m2/sub-e16-3m2_ses-e16-3m2-211212",
]
RATIOS = (0.1, 0.2, 0.3, 0.5)
SINGLE_FIELD = True


def running_intervals(t, pos, min_speed, min_duration=0.5, smooth=0.25):
    """(start, stop) periods where the smoothed speed exceeds ``min_speed``."""
    pos = pos[:, None] if pos.ndim == 1 else pos
    ok = ~np.isnan(pos).any(axis=1)
    t, pos = t[ok], pos[ok]
    dt = np.median(np.diff(t))
    v = np.gradient(pos, t, axis=0)
    k = max(1, int(round(smooth / dt)))
    kern = np.ones(k) / k
    v = np.stack([np.convolve(v[:, d], kern, mode="same") for d in range(v.shape[1])], axis=1)
    return _runs(t, np.linalg.norm(v, axis=1) > min_speed, min_duration), t, v


def _runs(t, mask, min_duration):
    out, start = [], None
    for i, m in enumerate(mask):
        if m and start is None:
            start = t[i]
        if (not m or i == len(mask) - 1) and start is not None:
            stop = t[i]
            if stop - start >= min_duration:
                out.append((float(start), float(stop)))
            start = None
    return out


def n_components(mask: np.ndarray) -> int:
    """Number of connected components (4-neighbour in 2-D) of a boolean field mask."""
    seen = np.zeros(mask.shape, bool)
    count = 0
    for start in zip(*np.nonzero(mask)):
        if seen[start]:
            continue
        count += 1
        stack = [start]
        seen[start] = True
        while stack:
            cur = stack.pop()
            for d in range(mask.ndim):
                for step in (-1, 1):
                    nb = list(cur)
                    nb[d] += step
                    nb = tuple(nb)
                    if 0 <= nb[d] < mask.shape[d] and mask[nb] and not seen[nb]:
                        seen[nb] = True
                        stack.append(nb)
    return count


def analyse(spikes, t, pos, intervals, edges, n_shuffles, rng, single_field=None):
    p = DEFAULTS
    bins, counts, active = spike_code(spikes, intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
    x = sample_at(t, pos, bin_centers(bins))
    x2 = x[:, None] if x.ndim == 1 else x
    has = ~np.isnan(x2).any(axis=1)
    maps = rate_maps(counts, x, p["bin_size"], edges, smooth_bins=p["spatial_smooth_bins"])
    fields = place_fields(maps, threshold=p["field_threshold"], min_peak_rate=p["min_peak_rate"])
    cells = select_place_cells(maps, fields, min_info=p["min_info"], min_peak_rate=p["min_peak_rate"])
    n_selected = len(cells)
    if single_field is None:
        single_field = SINGLE_FIELD
    if single_field:  # convex receptive fields have one component; cells with several fields create cycles
        cells = np.array([c for c in cells if n_components(fields[c]) == 1], dtype=int)
    A = active[has][:, cells]
    labels = [int(c) for c in cells]
    code = NeuralCode.from_binary_matrix(A, labels=labels)
    reports = dimension_lower_bound(code, RATIOS)
    # find witnesses on half of the bins, confirm them on the other half
    search, hold = split_code(A, gap=20, labels=labels, block=600)  # alternating 30 s blocks
    held = dimension_lower_bound(search, RATIOS, holdout=hold)
    # the same, with W1's calibrated tests: faces on bins thinned beyond the cells'
    # autocorrelation time, non-faces by circular shifts; family-wise 5% per level
    spacing = max(1, int(np.median(autocorrelation_times(A)))) if A.shape[1] else 1
    search, hold_m = split_code(A, gap=20, labels=labels, block=600, holdout_matrix=True)
    held_t = dimension_lower_bound(search, RATIOS, holdout=hold_m, holdout_alpha=0.05, holdout_spacing=spacing)
    # pooled-evidence ingredient: cross-fitted p-value that some witness of 2 is real (r = 0.3)
    ev = session_evidence(A, bound=2, max_ratio=0.3, spacing=spacing, labels=labels)
    # the same with finite-sample face tests: block KL bounds, and the betting e-value (Proposition E6)
    ev_kl = session_evidence(A, bound=2, max_ratio=0.3, spacing=spacing, labels=labels, face_test="kl")
    ev_e = session_evidence(A, bound=2, max_ratio=0.3, spacing=spacing, labels=labels, face_test="evalue")
    lag_ratio = {}
    if ev_e.best is not None:  # E6's assumption: cells independent at lag `spacing` (ratio near 1)
        for sg, want in witness_tests(ev_e.best):
            if want == "face":
                lag_ratio[str(sorted(labels[i] for i in sg))] = lagged_independence_ratio(A, frozenset(sg), spacing)
    row = dict(
        evidence_kl_p=ev_kl.p_value,
        evidence_kl_best_p=ev_kl.best_p,
        evidence_evalue_p=ev_e.p_value,
        evidence_evalue_n_tested=ev_e.n_tested,
        evidence_evalue_best_p=ev_e.best_p,
        evidence_evalue_best=ev_e.best.describe(labels) if ev_e.best else None,
        evidence_evalue_lag_ratio=lag_ratio,
        evidence_p=ev.p_value,
        evidence_n_tested=ev.n_tested,
        evidence_best_p=ev.best_p,
        evidence_best=ev.best.describe(labels) if ev.best else None,
        n_place_cells=n_selected,
        n_cells=len(cells),
        n_bins=int(has.sum()),
        minutes=round(sum(b - a for a, b in intervals) / 60, 1),
        mean_active=round(float(active[has][:, cells].sum(1).mean()), 2),
        reports=[r.as_dict() for r in reports],
        bound_consensus=consensus([r.bound for r in reports]),
        holdout_reports=[r.as_dict() for r in held],
        holdout_consensus=consensus([r.bound for r in held]),
        spacing=spacing,
        calibrated_reports=[r.as_dict() for r in held_t],
        calibrated_consensus=consensus([r.bound for r in held_t]),
    )
    if n_shuffles:
        t0, t1 = intervals[0][0], intervals[-1][1]
        null = []
        for _ in range(n_shuffles):
            sh = circular_shift([spikes[i] for i in cells], t0, t1, rng)
            _, _, a = spike_code(sh, intervals, p["bin_size"], p["smooth_sigma"], p["active_fraction"])
            c = NeuralCode.from_binary_matrix(a[has])
            null.append(consensus([r.bound for r in dimension_lower_bound(c, RATIOS)]))
        row["null_consensus"] = null
    return row


def consensus(bounds) -> int:
    """Largest b reached by at least half of the thresholds."""
    b = sorted(bounds, reverse=True)
    return int(b[(len(b) - 1) // 2])


def load(path, cache):
    if cache:
        f = Path(cache) / (Path(path).name + ".pkl")
        if f.exists():
            return pickle.loads(f.read_bytes())
    s = load_session(asset_url(DANDISET, path + "_behavior+ecephys.nwb"))
    if cache:
        Path(cache).mkdir(parents=True, exist_ok=True)
        f.write_bytes(pickle.dumps(s))
    return s


def run_session(path, cache, n_shuffles, rng):
    s = load(path, cache)
    pyr = s.units_where("putative_cell_type", "Pyramidal Cell")
    spikes = [s.spike_times[i] for i in pyr]
    rows = []
    for name, (t, pos) in s.position.items():
        env = name.split("_", 1)[1]
        if name.startswith("SpatialSeries") and env.startswith("openField"):
            ext = np.nanmax(pos, 0) - np.nanmin(pos, 0)
            iv, _, _ = running_intervals(t, pos, 0.05 * float(ext.max()))
            edges = [np.linspace(np.nanmin(pos[:, d]), np.nanmax(pos[:, d]) + 1e-9, 21) for d in range(2)]
            rows.append(
                dict(
                    session=Path(path).name,
                    env=env,
                    kind="open field",
                    direction="",
                    **analyse(spikes, t, pos, iv, edges, n_shuffles, rng),
                )
            )
        elif name.startswith("Linearized") and env.startswith("linear"):
            length = float(np.nanmax(pos))
            iv_all, tt, v = running_intervals(t, pos, 0.05 * length)
            for sign, label in ((1, "+"), (-1, "-")):
                iv = _runs(tt, sign * v[:, 0] > 0.05 * length, 0.5)
                edges = [np.linspace(0, length + 1e-9, 41)]
                rows.append(
                    dict(
                        session=Path(path).name,
                        env=env,
                        kind="linear track",
                        direction=label,
                        **analyse(spikes, t, pos, iv, edges, n_shuffles, rng),
                    )
                )
    for r in rows:
        print(
            r["session"],
            r["env"],
            r["direction"],
            "cells",
            r["n_cells"],
            "of",
            r["n_place_cells"],
            "min",
            r["minutes"],
            "bounds",
            [x["bound"] for x in r["reports"]],
            "consensus",
            r["bound_consensus"],
            "holdout",
            [x["bound"] for x in r["holdout_reports"]],
            r["holdout_consensus"],
            f"calibrated (spacing {r['spacing']})",
            [x["bound"] for x in r["calibrated_reports"]],
            r["calibrated_consensus"],
            "evidence p",
            f"{r['evidence_p']:.3g} ({r['evidence_n_tested']} tested)",
            f"KL {r['evidence_kl_p']:.3g}, e-value {r['evidence_evalue_p']:.3g}",
            f"(best {r['evidence_evalue_best_p']:.3g})",
            "null",
            r.get("null_consensus"),
            flush=True,
        )
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=None)
    ap.add_argument("--shuffles", type=int, default=2)
    ap.add_argument("--all-cells", action="store_true", help="keep place cells with several fields")
    ap.add_argument("--out", default="results/embedding_dimension_000552.json")
    args = ap.parse_args()
    rng = np.random.default_rng(0)
    global SINGLE_FIELD
    SINGLE_FIELD = not args.all_cells
    rows = []
    for p in SESSIONS:
        rows += run_session(p, args.cache, args.shuffles, rng)
    pooled = {}
    for kind in ("open field", "linear track"):
        for key, tag in (("evidence_p", ""), ("evidence_kl_p", "kl_"), ("evidence_evalue_p", "evalue_")):
            ps = [r[key] for r in rows if r["kind"] == kind and r["evidence_n_tested"] > 0]
            bonf = min(1.0, min(ps) * len(ps)) if ps else 1.0
            pooled[tag + kind] = dict(
                n_recordings=len(ps), fisher_p=fisher_combine(ps), bonferroni_min_p=bonf, p_values=ps
            )
            print(f"pooled {tag}{kind}: Fisher p = {fisher_combine(ps):.3g}, min-p x n = {bonf:.3g} over {len(ps)}")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(dict(rows=rows, pooled=pooled), indent=1, default=str))


if __name__ == "__main__":
    main()
