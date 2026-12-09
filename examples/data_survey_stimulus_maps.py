"""First map reports for senses other than place and head direction: trial-based stimuli.

``neurocodes report`` reads continuous variables (track position, head direction).  The tier-A
datasets of ``docs/surveys/other-senses.md`` instead present discrete stimuli in trials (tones,
arm bumps, gratings, flashed squares, a wall moved to the whiskers).  This script runs, for each,
the same questions the report asks, on trial responses instead of time bins:

1. **Tuning.**  Each unit's response on a trial is its spike count in a window after the event,
   compared with a baseline window.  A unit is *responsive* if, for at least one stimulus value,
   its responses exceed its baselines (one-sided Mann-Whitney, Bonferroni over values, 0.01).
   Its *field* is the set of stimulus values where its mean evoked rate is at least half its peak.
2. **Field nerve.**  Betti numbers (b0, b1) of the nerve of the fields of the (at most 60) most strongly
   responding units: the shape the tuning
   curves alone imply on the sampled stimulus set (a line of 5 tones cannot have a loop; a circle
   of 8 directions has one only if fields are narrower than half the circle).
3. **Co-firing complex from single trials.**  A unit is *active* on a trial if its count exceeds the
   95th percentile of its baseline counts.  ``neurocodes.ring.betti_curve`` gives (b0, b1) of the
   estimated co-firing complex (W8) at each threshold r, from these words alone (no stimulus used).
4. **Population geometry.**  Mean z-scored population vectors per stimulus value, correlation
   distance, classical MDS.  Graded against the stimulus: Spearman rho with the first axis (line),
   cyclic order of the MDS angles (circle), Procrustes R^2 against (x, y) (grid).
5. **Decoding.**  Leave-one-trial-out nearest-centroid decoding of the stimulus from the trial
   vectors, its accuracy against a label-shuffle null, and the mean error in stimulus steps.

    python examples/data_survey_stimulus_maps.py --out results/stimulus_maps [--only tones,bump]

Writes ``docs/results/data_survey_stimulus_maps.json`` (numbers) and one figure per condition in
``docs/figures/other_senses/``.  Data are streamed from the public DANDI S3 bucket.
"""

from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from neurocodes.code import NeuralCode
from neurocodes.data import dandi
from neurocodes.dimension import estimate_complex
from neurocodes.ring import betti, betti_curve, field_nerve_faces
from neurocodes.topology import classical_mds

SUMMARY = Path("docs/results/data_survey_stimulus_maps.json")
FIGS = Path("docs/figures/other_senses")
RATIOS = (0.1, 0.2, 0.3, 0.5)
MAX_COMPLEX_CELLS = 60


@dataclass
class Condition:
    key: str
    title: str
    dandiset: str
    file: str
    kind: str  # "line", "circle" or "grid"
    values: np.ndarray  # (trials,) or (trials, 2) for a grid
    onsets: np.ndarray
    window: tuple[float, float]
    baseline_onsets: np.ndarray
    baseline: tuple[float, float]
    spikes: list = field(repr=False, default_factory=list)
    unit_note: str = ""
    value_unit: str = ""


# ------------------------------------------------------------------------------------------ loading
def _open(ds: str, pattern: str | None = None):
    import h5py
    import remfile

    nwb = sorted((a for a in dandi.list_assets(ds) if a.path.endswith(".nwb") and a.size > 0), key=lambda a: a.size)
    a = next(x for x in nwb if pattern in x.path) if pattern else nwb[len(nwb) // 2]
    return h5py.File(remfile.File(a.url), "r"), a.path


def _spikes(f, keep: np.ndarray | None = None, span: tuple[float, float] | None = None) -> list[np.ndarray]:
    """Spike times per unit.  With ``keep`` the units are read one slice at a time (large files); with
    ``span`` only spikes inside that time range are kept, so memory stays small."""
    u = f["units"]
    idx = u["spike_times_index"][:]
    starts = np.r_[0, idx[:-1]]
    if keep is None:
        st = u["spike_times"][:]
        return [np.sort(st[starts[i] : idx[i]]) for i in range(len(idx))]
    out = []
    for i in np.flatnonzero(keep):
        s = np.sort(u["spike_times"][starts[i] : idx[i]])
        if span is not None:
            s = s[(s >= span[0]) & (s <= span[1])]
        out.append(s.astype(np.float64))
    return out


def _col(t, name):
    x = t[name][:]
    if x.dtype.kind in "SO":
        x = np.array([float(v.decode() if isinstance(v, bytes) else v) for v in x])
    return x.astype(float)


def load_tones() -> list[Condition]:
    f, path = _open("000986")
    t = f["intervals/trials"]
    on = _col(t, "start_time")
    fr = _col(t, "stim_frequency")
    sp = _spikes(f)
    f.close()
    c = Condition("tones", "Mouse auditory cortex, pure tones (DANDI 000986)", "000986", path, "line",
                  np.log2(fr / fr.min()), on, (0.0, 0.1), on, (-0.1, 0.0), sp,
                  "all sorted units (the file has no area or quality column)", "octaves above 2 kHz")  # fmt: skip
    return [c]


def load_area2() -> list[Condition]:
    f, path = _open("000127", "train")
    t = f["intervals/trials"]
    bump_t, bump_d = _col(t, "bump_time"), _col(t, "bump_dir")
    hold_bump = np.array([bool(x) for x in t["ctr_hold_bump"][:]])
    move_t, tgt = _col(t, "move_onset_time"), _col(t, "target_dir")
    tgt_on = _col(t, "target_on_time")
    res = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in t["result"][:]])
    sp = _spikes(f)
    f.close()
    b = np.isfinite(bump_t) & np.isfinite(bump_d) & hold_bump
    r = (res == "R") & np.isfinite(move_t) & np.isfinite(tgt) & np.isfinite(tgt_on) & ~hold_bump
    note = "all sorted units (65; Utah array in area 2)"
    return [
        Condition("bump", "Macaque area 2, passive arm bumps (DANDI 000127)", "000127", path, "circle",
                  bump_d[b], bump_t[b], (0.0, 0.15), bump_t[b], (-0.1, 0.0), sp, note, "degrees"),
        Condition("reach", "Macaque area 2, active reaches (DANDI 000127)", "000127", path, "circle",
                  tgt[r], move_t[r], (-0.1, 0.3), tgt_on[r], (-0.3, 0.0), sp, note, "degrees"),
    ]  # fmt: skip


def load_whisker() -> list[Condition]:
    f, path = _open("000301")
    t = f["intervals/trials"]
    ex = _col(t, "surface_excursion_start_time")
    loc = _col(t, "surface_location")
    sp = _spikes(f)
    f.close()
    k = np.isfinite(ex) & np.isfinite(loc)
    return [Condition("whisker", "Mouse superior colliculus, wall moved to the whiskers (DANDI 000301)", "000301",
                      path, "line", loc[k], ex[k], (0.0, 0.4), ex[k], (-0.5, 0.0), sp,
                      "all sorted units (68)", "wall location index")]  # fmt: skip


def load_vision() -> list[Condition]:
    f, path = _open("001568")
    u = f["units"]
    qc = np.array([str(x.decode() if isinstance(x, bytes) else x) in ("True", "1", "true") for x in u["default_qc"][:]])
    g = f["intervals/drifting_gratings_field_block_presentations"]
    g_on, g_ori, g_con = _col(g, "start_time"), _col(g, "orientation"), _col(g, "contrast")
    rf = f["intervals/receptive_field_block_presentations"]
    rf_on = _col(rf, "start_time")
    xy = np.column_stack([_col(rf, "x_position"), _col(rf, "y_position")])
    on_all = np.r_[g_on, rf_on]
    sp = _spikes(f, qc, (on_all.min() - 1.0, on_all.max() + 2.0))
    f.close()
    k = g_con > 0
    note = f"units with default_qc true ({int(qc.sum())} of {len(qc)}), all probes and areas pooled"
    return [
        Condition("gratings", "Mouse visual cortex (Neuropixels), drifting-grating direction (DANDI 001568)",
                  "001568", path, "circle", g_ori[k], g_on[k], (0.05, 1.0), g_on[k], (-0.25, 0.0), sp, note,
                  "degrees"),
        Condition("rf_grid", "Mouse visual cortex (Neuropixels), gratings flashed on a grid (DANDI 001568)",
                  "001568", path, "grid", xy, rf_on, (0.03, 0.25), rf_on, (-0.1, 0.0), sp, note,
                  "degrees of visual field"),
    ]  # fmt: skip


LOADERS = {"tones": load_tones, "area2": load_area2, "whisker": load_whisker, "vision": load_vision}


# ----------------------------------------------------------------------------------------- analysis
def _ranks(x: np.ndarray) -> np.ndarray:
    """Mid-ranks (ties averaged), 1-based."""
    x = np.asarray(x, float)
    o = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    r[o] = np.arange(1, len(x) + 1)
    u, inv = np.unique(x, return_inverse=True)
    return (np.bincount(inv, r) / np.bincount(inv))[inv]


def mw_greater_p(x: np.ndarray, y: np.ndarray) -> float:
    """One-sided Mann-Whitney p-value that x tends to exceed y (normal approximation, tie-corrected)."""
    import math

    n1, n2 = len(x), len(y)
    if n1 == 0 or n2 == 0:
        return 1.0
    r = _ranks(np.r_[x, y])
    u = r[:n1].sum() - n1 * (n1 + 1) / 2
    n = n1 + n2
    _, t = np.unique(np.r_[x, y], return_counts=True)
    var = n1 * n2 / 12 * ((n + 1) - (t**3 - t).sum() / (n * (n - 1)))
    if var <= 0:
        return 1.0
    z = (u - n1 * n2 / 2 - 0.5) / math.sqrt(var)
    return 0.5 * math.erfc(z / math.sqrt(2))


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = _ranks(a), _ranks(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def counts(spikes: list[np.ndarray], onsets: np.ndarray, win: tuple[float, float]) -> np.ndarray:
    """(trials, units) spike counts in [onset + win[0], onset + win[1])."""
    a, b = onsets + win[0], onsets + win[1]
    return np.column_stack([np.searchsorted(s, b) - np.searchsorted(s, a) for s in spikes])


def value_labels(c: Condition) -> tuple[np.ndarray, np.ndarray]:
    """Distinct stimulus values (rows) and each trial's index into them."""
    v = c.values if c.values.ndim == 2 else c.values[:, None]
    uniq, lab = np.unique(np.round(v, 6), axis=0, return_inverse=True)
    return uniq, lab.ravel()


def nerve_betti(fields: np.ndarray) -> list[int]:
    return betti(field_nerve_faces(fields, max_size=3), 1)


def contiguous_fraction(fields: np.ndarray, kind: str) -> float | None:
    """Share of non-empty fields that are one run of consecutive values (an interval; on a circle, an arc)."""
    if kind == "grid" or not len(fields):
        return None
    ok = []
    for f in fields:
        if not f.any():
            continue
        runs = int(np.sum(np.diff(np.r_[0, f.astype(int), 0]) == 1))
        if kind == "circle" and f[0] and f[-1] and runs > 1:
            runs -= 1
        ok.append(runs == 1)
    return round(float(np.mean(ok)), 3) if ok else None


def decided_curve(A: np.ndarray, ratios=RATIOS, alpha: float = 1e-3) -> list[dict]:
    """Like ``betti_curve`` but with undetermined sets counted as non-faces (only decided faces kept)."""
    code = NeuralCode.from_binary_matrix(np.asarray(A, dtype=np.uint8))
    out = []
    for r in ratios:
        est = estimate_complex(code, max_ratio=r, alpha=alpha, max_size=3, undetermined_as_face=False)
        b = betti(est.faces, 1)
        out.append(dict(r=float(r), b0=b[0], b1=b[1], n_edges=sum(1 for f in est.faces if len(f) == 2)))
    return out


def mds_grade(kind: str, uniq: np.ndarray, Y: np.ndarray) -> dict:
    if kind == "line":
        rho = spearman(uniq[:, 0], Y[:, 0])
        return {"spearman_axis1": round(float(abs(rho)), 3)}
    if kind == "circle":
        ang = np.arctan2(Y[:, 1] - Y[:, 1].mean(), Y[:, 0] - Y[:, 0].mean())
        order = np.argsort(ang)
        k = len(order)
        steps = np.diff(np.r_[order, order[0]])
        ok = int(np.sum((steps % k == 1) | (steps % k == k - 1)))
        return {"cyclic_neighbours_kept": ok, "of": k}
    X = uniq - uniq.mean(0)
    Yc = Y - Y.mean(0)
    U, s, Vt = np.linalg.svd(Yc.T @ X)
    R = U @ Vt
    scale = s.sum() / (Yc**2).sum()
    res = ((X - scale * Yc @ R) ** 2).sum()
    return {"procrustes_r2": round(float(1 - res / (X**2).sum()), 3)}


def decode(Z: np.ndarray, lab: np.ndarray, kind: str, uniq: np.ndarray, n_null: int = 200, seed: int = 0) -> dict:
    """Leave-one-out nearest-centroid decoding (correlation similarity)."""

    def run(lb):
        k = lb.max() + 1
        S = np.array([Z[lb == j].sum(0) for j in range(k)])
        n = np.bincount(lb, minlength=k).astype(float)
        pred = np.empty(len(lb), int)
        for i in range(len(lb)):
            C = S.copy()
            C[lb[i]] -= Z[i]
            nn = n.copy()
            nn[lb[i]] -= 1
            C = C / np.maximum(nn, 1)[:, None]
            Cc = C - C.mean(1, keepdims=True)
            zi = Z[i] - Z[i].mean()
            sim = Cc @ zi / (np.linalg.norm(Cc, axis=1) * np.linalg.norm(zi) + 1e-12)
            pred[i] = int(np.argmax(sim))
        return pred

    pred = run(lab)
    acc = float(np.mean(pred == lab))
    rng = np.random.default_rng(seed)
    null = [float(np.mean(run(p) == p)) for p in (rng.permutation(lab) for _ in range(n_null))]
    k = len(uniq)
    if kind == "circle":
        d = np.abs(pred - lab) % k
        err = np.minimum(d, k - d)
    elif kind == "line":
        err = np.abs(pred - lab)
    else:
        err = np.linalg.norm(uniq[pred] - uniq[lab], axis=1)
    conf = np.zeros((k, k), int)
    np.add.at(conf, (lab, pred), 1)
    return {
        "accuracy": round(acc, 3),
        "chance": round(1 / k, 3),
        "null_95": round(float(np.quantile(null, 0.95)), 3),
        "p_shuffle": round((1 + sum(x >= acc for x in null)) / (1 + n_null), 4),
        "mean_error": round(float(err.mean()), 3),
        "mean_error_unit": "steps" if kind != "grid" else c_unit(kind),
        "confusion": conf.tolist(),
    }


def c_unit(kind):  # grid errors are in the stimulus's own units
    return "degrees of visual field"


def analyse(c: Condition, n_null: int) -> tuple[dict, dict]:
    t0 = time.time()
    R = counts(c.spikes, c.onsets, c.window)
    B = counts(c.spikes, c.baseline_onsets, c.baseline)
    rw, bw = c.window[1] - c.window[0], c.baseline[1] - c.baseline[0]
    uniq, lab = value_labels(c)
    k = len(uniq)
    # responsive units
    alpha = 0.01 / k
    resp = np.zeros(R.shape[1], bool)
    for j in range(R.shape[1]):
        if R[:, j].sum() == 0:
            continue
        for v in range(k):
            x = R[lab == v, j] / rw
            y = B[:, j] / bw
            if mw_greater_p(x, y) < alpha:
                resp[j] = True
                break
    idx = np.flatnonzero(resp)
    tun = np.array([[R[lab == v, j].mean() / rw - B[:, j].mean() / bw for v in range(k)] for j in idx]).reshape(-1, k)
    peak = tun.max(1) if len(idx) else np.array([])
    fields = (tun >= 0.5 * peak[:, None]) & (tun > 0) if len(idx) else np.zeros((0, k), bool)
    pref = tun.argmax(1) if len(idx) else np.array([], int)
    # single-trial activity
    thr = np.percentile(B, 95, axis=0)
    A = (R > thr[None, :]).astype(np.uint8)
    strength = (peak / np.maximum(B[:, idx].mean(0) / bw, 0.5)) if len(idx) else np.array([])
    top_pos = np.argsort(-strength)[:MAX_COMPLEX_CELLS] if len(idx) else np.array([], int)
    top = idx[top_pos]  # the nerve and the co-firing complex use the same (at most 60) strongest units
    bc = betti_curve(A[:, top], RATIOS) if len(top) >= 3 else []
    bd = decided_curve(A[:, top]) if len(top) >= 3 else []
    sweep, contig = {}, {}
    for th in (0.5, 0.6, 0.7, 0.8, 0.9):
        F = (tun >= th * peak[:, None]) & (tun > 0) if len(idx) else np.zeros((0, k), bool)
        sweep[f"{th:.1f}"] = nerve_betti(F[top_pos]) if len(idx) else None
        contig[f"{th:.1f}"] = contiguous_fraction(F, c.kind)
    # population geometry
    Zall = (R - R.mean(0)) / np.maximum(R.std(0), 1e-9)
    Z = Zall[:, idx] if len(idx) >= 3 else Zall
    M = np.array([Z[lab == v].mean(0) for v in range(k)])
    Mc = M - M.mean(1, keepdims=True)
    C = (Mc @ Mc.T) / (np.linalg.norm(Mc, axis=1)[:, None] * np.linalg.norm(Mc, axis=1)[None, :] + 1e-12)
    D = np.sqrt(np.maximum(2 * (1 - C), 0))
    Y, eig = classical_mds(D, 2)
    out = {
        "title": c.title,
        "dandiset": c.dandiset,
        "file": c.file,
        "units": c.unit_note,
        "n_units": int(R.shape[1]),
        "n_trials": int(len(lab)),
        "n_values": k,
        "kind": c.kind,
        "value_unit": c.value_unit,
        "values": uniq.squeeze().round(3).tolist(),
        "trials_per_value": np.bincount(lab).tolist(),
        "window_s": list(c.window),
        "baseline_s": list(c.baseline),
        "n_responsive": int(len(idx)),
        "preferred_value_counts": np.bincount(pref, minlength=k).tolist(),
        "field_fraction_median": round(float(np.median(fields.mean(1))), 3) if len(idx) else None,
        "field_nerve_betti": nerve_betti(fields[top_pos]) if len(idx) else None,
        "trial_active_rate_median": round(float(np.median(A[:, idx].mean(0))), 3) if len(idx) else None,
        "complex_cells": int(len(top)),
        "betti_curve": bc,
        "betti_curve_decided_only": bd,
        "field_nerve_betti_by_level": sweep,
        "fields_contiguous_by_level": contig,
        "mds_eigen_top5": [round(float(x), 3) for x in eig[:5]],
        "mds_grade": mds_grade(c.kind, uniq, Y),
        "decoding": decode(Z, lab, c.kind, uniq, n_null=n_null),
        "seconds": round(time.time() - t0, 1),
    }
    fig = {"tuning": tun, "pref": pref, "Y": Y, "uniq": uniq, "conf": np.array(out["decoding"]["confusion"])}
    return out, fig


# ------------------------------------------------------------------------------------------ figures
def figure(c: Condition, res: dict, fd: dict, path: Path) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    k = res["n_values"]
    labels = [f"{v:g}" if np.ndim(v) == 0 else f"({v[0]:g},{v[1]:g})" for v in res["values"]]
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), constrained_layout=True)
    T = fd["tuning"]
    if len(T):
        order = np.lexsort((-T.max(1), fd["pref"]))
        Tn = T[order] / np.maximum(T[order].max(1, keepdims=True), 1e-9)
        im = ax[0].imshow(np.clip(Tn, -1, 1), aspect="auto", cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest")
        fig.colorbar(im, ax=ax[0], shrink=0.8, label="evoked rate / peak")
    ax[0].set_title(f"Tuning of {res['n_responsive']} responsive units\n(sorted by preferred value)", fontsize=10)
    ax[0].set_xlabel(f"stimulus ({res['value_unit']})")
    ax[0].set_ylabel("unit")
    step = max(1, k // 9)
    ax[0].set_xticks(range(0, k, step), labels[::step], rotation=45 if k > 9 else 0, fontsize=7)
    Y = fd["Y"]
    if res["kind"] == "grid":
        u = fd["uniq"]
        sc = ax[1].scatter(
            Y[:, 0], Y[:, 1], c=u[:, 0], cmap="viridis", s=20 + 40 * (u[:, 1] - u[:, 1].min()) / max(np.ptp(u[:, 1]), 1)
        )
        fig.colorbar(sc, ax=ax[1], shrink=0.8, label="x position (size: y)")
    else:
        cmap = "twilight" if res["kind"] == "circle" else "viridis"
        sc = ax[1].scatter(Y[:, 0], Y[:, 1], c=np.arange(k), cmap=cmap, s=60, zorder=3)
        if res["kind"] == "circle":
            ax[1].plot(np.r_[Y[:, 0], Y[0, 0]], np.r_[Y[:, 1], Y[0, 1]], "-", color="0.6", zorder=1)
        else:
            ax[1].plot(Y[:, 0], Y[:, 1], "-", color="0.6", zorder=1)
        for i in range(k):
            ax[1].annotate(labels[i], Y[i], fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax[1].set_title("Population map from responses alone\n(MDS of mean responses; grey: true order)", fontsize=10)
    ax[1].set_xticks([])
    ax[1].set_yticks([])
    conf = fd["conf"]
    ax[2].imshow(conf / np.maximum(conf.sum(1, keepdims=True), 1), cmap="Greys", vmin=0, vmax=1)
    d = res["decoding"]
    ax[2].set_title(
        f"Decoding single trials: {d['accuracy']:.0%} correct\n"
        f"(chance {d['chance']:.0%}, shuffle 95% {d['null_95']:.0%})",
        fontsize=10,
    )
    ax[2].set_xlabel("decoded")
    ax[2].set_ylabel("presented")
    if k <= 16:
        ax[2].set_xticks(range(k), labels, fontsize=7, rotation=45)
        ax[2].set_yticks(range(k), labels, fontsize=7)
    fig.suptitle(res["title"], fontsize=11)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", default=",".join(LOADERS), help=f"comma list from {', '.join(LOADERS)}")
    ap.add_argument("--null", type=int, default=200, help="label shuffles for the decoding null")
    ap.add_argument("--out", default="results/stimulus_maps")
    a = ap.parse_args()
    Path(a.out).mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)
    cur = json.loads(SUMMARY.read_text()) if SUMMARY.exists() else {}
    for name in a.only.split(","):
        for c in LOADERS[name]():
            res, fd = analyse(c, a.null)
            figure(c, res, fd, FIGS / f"{c.key}.png")
            cur[c.key] = res
            SUMMARY.write_text(json.dumps(cur, indent=1))
            (Path(a.out) / f"{c.key}.json").write_text(json.dumps(res, indent=1))
            bc = " ".join(f"r={x['r']}:({x['b0']},{x['b1']})" for x in res["betti_curve"])
            d = res["decoding"]
            print(f"{c.key}: units {res['n_responsive']}/{res['n_units']} trials {res['n_trials']} "
                  f"values {res['n_values']} nerve {res['field_nerve_betti']} complex {bc} mds {res['mds_grade']} "
                  f"decode {d['accuracy']} (chance {d['chance']}, p {d['p_shuffle']})", flush=True)  # fmt: skip


if __name__ == "__main__":
    main()
