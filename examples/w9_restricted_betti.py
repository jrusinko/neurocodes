"""W9: certified (restricted) Betti tables of the polarized neural ideal on real codes.

Theory: docs/theory/polarized-stability.md, Section 7 (Proposition R1, Definition R2,
Theorem R3, Corollary R5).  For every set U of k neurons the script

1. counts the projected words of U in the observed binary data,
2. calls each of the 2^k local words present / absent / ambiguous at resolution m0
   (Chernoff bounds, Bonferroni over all words of all sets, block = dependence length),
3. keeps the multidegrees W (with support exactly U) whose induced complex is the same
   for every code between "present" and "present + ambiguous" (certified multidegrees),
4. reports their Betti numbers, the local reg and pdim of fully certified sets, and the
   certified lower bounds reg_cert, pdim_cert for the whole ideal.

As an outside reference it compares both the certified table and the raw observed code
(every word seen at least once) with a reference code: the place-field code for CA1
(one word per 5 cm spatial bin) and the taste-field code (one word per taste plus the
silent word) for taste.  The reference is a model of the code, not ground truth.

Usage::

    python examples/w9_restricted_betti.py ca1 [--cache cache/] [--out results/w9_restricted_betti_ca1.json]
    python examples/w9_restricted_betti.py ca1 --pass-widths 1 2 4 8 [--out ...]   (pass-level codes)
    python examples/w9_restricted_betti.py figure RESULT.json OUT.png [m0]          (pass-level figure)
    python examples/w9_restricted_betti.py taste DATA_DIR [--out results/w9_restricted_betti_taste.json]

``DATA_DIR`` holds the 26 palatability NWB files of DANDI 002009 (see
examples/taste_dandi_002009.py for the download line).
"""

from __future__ import annotations

import argparse
import collections
import glob
import itertools
import json
import os
import pickle
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "docs" / "theory"))
import polarized_stability as ps  # noqa: E402

M0S = (0.005, 0.01, 0.02)
TASTE_M0S = (0.05, 0.1)
PASS_M0S = (0.02, 0.05, 0.1)

_CERT = {}


def certified(pr, am, k):
    key = (k, pr, am)
    if key not in _CERT:
        _CERT[key] = ps.restricted_table(pr, am, k)
    return _CERT[key]


def local_reg(b):
    """(pdim, reg) of a multigraded Betti dict, None when it is zero."""
    nz = [(i, W) for (i, W), v in b.items() if v]
    if not nz:
        return None
    return max(i for i, _ in nz), max(bin(W).count("1") - i for i, W in nz)


def full_support(k):
    return [W for W in range(1, 1 << 2 * k) if ps.support(W, k) == (1 << k) - 1]


def is_full(W, k):
    return ps.support(W, k) == (1 << k) - 1


def analyze(active, reference, k=3, m0s=M0S, alpha=0.05, block=None, max_sets=4000, seed=0, eps=None, delta=None):
    """Certified local Betti tables of the binary data ``active`` (T x n).

    reference: iterable of words (int bitmasks over the n neurons) or None.
    block: per-cell dependence lengths (array of n ints) or None for independent rows.
    eps, delta: per-cell false-positive and dropout rates for the noise-aware calls of
    Theorem R5 (None: plain calls, eps = delta = 0)."""
    A = np.asarray(active, dtype=bool)
    T, n = A.shape
    sets = list(itertools.combinations(range(n), k))
    if len(sets) > max_sets:
        sets = random.Random(seed).sample(sets, max_sets)
    a = alpha / (len(sets) * 2 * 2**k)  # Bonferroni: two bounds per local word, every word of every set
    weights = 1 << np.arange(k)
    fulls = full_support(k)
    n_all = (1 << 2 * k) - 1
    out = dict(T=int(T), n=int(n), k=k, n_sets=len(sets), alpha=alpha, by_m0={})
    raw_tab = dict(agree=0, total=0, reg_agree=0)
    ref_cache = {}
    per_m0 = {
        m0: dict(
            cert=0,
            total=0,
            full_sets=0,
            agree=0,
            reg_agree=0,
            reg=collections.Counter(),
            pdim=collections.Counter(),
            table=collections.Counter(),
            reg_cert=0,
            pdim_cert=0,
            ref_reg=collections.Counter(),
            nz=0,
            nz_agree=0,
            nz_degree=collections.Counter(),
        )
        for m0 in m0s
    }
    for U in sets:
        idx = A[:, U] @ weights
        counts = np.bincount(idx, minlength=2**k).tolist()
        raw = frozenset(u for u, c in enumerate(counts) if c)
        b_raw = ps.local_betti(raw, k)
        bl = int(max(block[list(U)])) if block is not None else 1
        if reference is not None:
            ref = frozenset(sum(((w >> u) & 1) << j for j, u in enumerate(U)) for w in reference)
            if ref not in ref_cache:
                ref_cache[ref] = ps.local_betti(ref, k)
            b_ref = ref_cache[ref]
            for W in fulls:
                raw_tab["total"] += 1
                raw_tab["agree"] += all(b_raw.get((i, W), 0) == b_ref.get((i, W), 0) for i in range(2 * k))
            raw_tab["reg_agree"] += local_reg({key: v for key, v in b_raw.items()}) == local_reg(b_ref)
        for m0 in m0s:
            s = per_m0[m0]
            if eps is None:
                pr, _ab, am = ps.call_words(counts, T, m0, a, bl)
            else:
                pr, _ab, am = ps.call_words(counts, T, m0, a, bl, eps=[eps[u] for u in U], delta=[delta[u] for u in U])
            cert, sub, inv = certified(pr, am, k)  # every certified W over U, any support
            cert_full = [W for W in cert if is_full(W, k)]
            s["total"] += len(fulls)
            s["cert"] += len(cert_full)
            for (i, W), v in sub.items():
                if is_full(W, k):  # each multidegree counted once, by its own support
                    s["table"][(i, bin(W).count("1"))] += v
            if inv is not None:
                s["pdim_cert"] = max(s["pdim_cert"], inv[0])
                s["reg_cert"] = max(s["reg_cert"], inv[1])
            fully = len(cert) == n_all
            if fully:
                s["full_sets"] += 1
                lr = local_reg(ps.local_betti(pr, k)) if pr else None
                s["reg"][str(lr[1]) if lr else "zero"] += 1
                s["pdim"][str(lr[0]) if lr else "zero"] += 1
            if reference is not None:
                bp = ps.local_betti(pr, k) if pr else {}
                s["agree"] += sum(
                    all(bp.get((i, W), 0) == b_ref.get((i, W), 0) for i in range(2 * k)) for W in cert_full
                )
                for W in cert_full:  # certified multidegrees with a nonzero Betti number
                    if any(bp.get((i, W), 0) for i in range(2 * k)):
                        s["nz"] += 1
                        s["nz_agree"] += all(bp.get((i, W), 0) == b_ref.get((i, W), 0) for i in range(2 * k))
                        s["nz_degree"][bin(W).count("1")] += 1
                if fully:
                    lref = local_reg(b_ref)
                    s["reg_agree"] += (local_reg(bp) if pr else None) == lref
                    s["ref_reg"][str(lref[1]) if lref else "zero"] += 1
    for m0, s in per_m0.items():
        row = dict(
            certified_share=s["cert"] / max(1, s["total"]),
            fully_certified_sets=s["full_sets"],
            local_reg=dict(s["reg"]),
            local_pdim=dict(s["pdim"]),
            reg_cert=s["reg_cert"],
            pdim_cert=s["pdim_cert"],
            table={f"{i},{j}": v for (i, j), v in sorted(s["table"].items())},
        )
        if reference is not None:
            row.update(
                certified_agree_with_reference=s["agree"] / max(1, s["cert"]),
                nonzero_certified=s["nz"],
                nonzero_certified_agree_with_reference=s["nz_agree"],
                nonzero_certified_by_size={str(j): v for j, v in sorted(s["nz_degree"].items())},
                fully_certified_reg_agree=s["reg_agree"],
                reference_local_reg_on_those=dict(s["ref_reg"]),
            )
        out["by_m0"][str(m0)] = row
    if reference is not None:
        out["raw"] = dict(
            agree_with_reference=raw_tab["agree"] / max(1, raw_tab["total"]),
            local_reg_agree=raw_tab["reg_agree"],
        )
    return out


# ---------------------------------------------------------------------------- CA1


def pass_code(data, width):
    """Pass-level code: one row per (lap, spatial window of ``width`` bins) that the animal visited.

    A cell is active in a row if it was active in any time bin of that lap inside that
    window.  Returns (rows x cells activity, reference words, eps, delta), with the reference
    the field code at the same resolution (cells whose field meets the window) and eps, delta
    the per-cell false-positive and dropout rates of the rows relative to it."""
    win = data.xbin // width
    nwin = data.fields.shape[1] // width + (data.fields.shape[1] % width > 0)
    key = data.lap * nwin + win
    keys, inv = np.unique(key, return_inverse=True)
    A = np.zeros((len(keys), data.active.shape[1]), dtype=bool)
    np.logical_or.at(A, inv, data.active)
    F = np.zeros((nwin, data.fields.shape[0]), dtype=bool)  # windows x cells
    for b in range(data.fields.shape[1]):
        F[b // width] |= data.fields[:, b]
    inside = F[keys % nwin]
    with np.errstate(invalid="ignore", divide="ignore"):
        delta = (~A & inside).sum(0) / inside.sum(0)
        eps = (A & ~inside).sum(0) / (~inside).sum(0)
    ref = {int(sum(1 << i for i in np.flatnonzero(F[w]))) for w in np.unique(keys % nwin)}
    return A, ref, np.nan_to_num(eps), np.nan_to_num(delta)


def ca1_runs(cache, widths=()):
    from neurocodes.calibrated import autocorrelation_times
    from neurocodes.data.dandi import list_assets
    from neurocodes.data.nwb import load_session
    from neurocodes.pipeline import analyze_place_cells
    from neurocodes.predictions import noise_rates, track_data

    for asset in list_assets("000044"):
        f = cache / (Path(asset.path).stem + ".pkl") if cache else None
        if f is not None and f.exists():
            with open(f, "rb") as fh:
                s = pickle.load(fh)  # noqa: S301 - our own cache
        else:
            s = load_session(asset.url)
        if not (
            "1.6m Linear Maze" in s.description and "trials" in s.intervals and "linearized_position" in s.position
        ):
            continue
        name = Path(asset.path).stem.split("_ses-")[1].split("_")[0]
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        spikes = [s.spike_times[i] for i in s.units_where("cell_type", "pyramidal cell")]
        tr = s.intervals["trials"]
        for d in sorted(tr["direction"].unique()):
            laps = [(u, v) for u, v, dd in zip(tr.start_time, tr.stop_time, tr.direction) if dd == d]
            r = analyze_place_cells(spikes, t, x, laps, edges)
            if len(r.labels) < 3:
                continue
            data = track_data(r, spikes, t, x, laps)
            F = data.fields  # cells x spatial bins
            ref = {int(sum(1 << i for i in np.flatnonzero(F[:, b]))) for b in range(F.shape[1])}
            block = autocorrelation_times(data.active)
            nr = noise_rates(data)
            if not widths:
                yield f"{name} {d}", data.active, ref, block, np.nan_to_num(nr.eps), np.nan_to_num(nr.delta)
            for wd in widths:
                A, pref, eps, delta = pass_code(data, wd)
                yield f"{name} {d} pass{wd * 5}cm", A, pref, None, eps, delta


def taste_runs(data_dir):
    from neurocodes.data.taste import load_taste_session
    from neurocodes.taste import CALCIUM_EPOCHS, binarize_trials, field_noise, taste_fields

    window = CALCIUM_EPOCHS["whole"]
    for fn in sorted(glob.glob(os.path.join(data_dir, "*.nwb"))):
        s = load_taste_session(fn)
        tf = taste_fields(s, window, stim=False)
        resp = np.flatnonzero(tf.matrix.any(axis=1))
        if len(resp) < 3:
            continue
        B = binarize_trials(s, window)[s.trials(stim=False)][:, resp]
        M = tf.matrix[resp]
        ref = {int(sum(1 << i for i in np.flatnonzero(M[:, t]))) for t in range(M.shape[1])} | {0}
        drop, fp = field_noise(B, M, s.taste_index[s.trials(stim=False)])
        yield Path(fn).stem, B, ref, None, np.nan_to_num(fp), np.nan_to_num(drop)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("dataset", choices=["ca1", "taste"])
    ap.add_argument("data_dir", nargs="?", default=None, help="taste: folder with the 002009 NWB files")
    ap.add_argument("--cache", type=Path, default=None, help="ca1: folder of cached sessions (.pkl)")
    ap.add_argument("--k", type=int, default=3)
    ap.add_argument(
        "--pass-widths",
        type=int,
        nargs="*",
        default=[],
        help="ca1: pass-level codes over spatial windows of these many 5 cm bins (rows = lap x window)",
    )
    ap.add_argument("--max-sets", type=int, default=4000)
    ap.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    if a.dataset == "ca1":
        runs, m0s = ca1_runs(a.cache, a.pass_widths), (PASS_M0S if a.pass_widths else M0S)
    else:
        if not a.data_dir:
            ap.error("taste needs DATA_DIR")
        runs, m0s = taste_runs(a.data_dir), TASTE_M0S
    out = []
    for name, active, ref, block, eps, delta in runs:
        kw = dict(k=a.k, m0s=m0s, block=block, max_sets=a.max_sets)
        row = dict(
            run=name,
            plain=analyze(active, ref, **kw),
            noise_aware=analyze(active, ref, eps=eps, delta=delta, **kw),
            eps_median=float(np.median(eps)),
            delta_median=float(np.median(delta)),
        )
        out.append(row)
        for mode in ("plain", "noise_aware"):
            r = row[mode]
            best = r["by_m0"][str(m0s[1])]
            print(
                f"{name} [{mode}]: n={r['n']} T={r['T']} sets={r['n_sets']} | m0={m0s[1]}: certified "
                f"{best['certified_share']:.0%}, fully certified sets {best['fully_certified_sets']}, "
                f"agree {best.get('certified_agree_with_reference', float('nan')):.0%} "
                f"(raw {r['raw']['agree_with_reference']:.0%}), reg_cert {best['reg_cert']}",
                flush=True,
            )
    path = a.out or Path(f"results/w9_restricted_betti_{a.dataset}_k{a.k}.json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1))
    print(f"wrote {path}")


def figure(json_path: Path, out: Path, m0: str = "0.05") -> None:
    """Bar chart of nonzero certified Betti entries on pass-level CA1 codes, by window width.

    Each bar is split into entries that agree with the place-field code at the same
    resolution and entries that do not; left panel plain calls, right panel noise-aware."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = json.loads(Path(json_path).read_text())
    widths = sorted({r["run"].split()[-1] for r in rows}, key=lambda w: int(w[4:-2]))
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=False)
    for ax, mode, title in zip(
        axes, ("plain", "noise_aware"), ("plain calls (observed code)", "noise-aware calls (R5)")
    ):
        agree, other = [], []
        for w in widths:
            xs = [r[mode]["by_m0"][m0] for r in rows if r["run"].endswith(w)]
            a = sum(x["nonzero_certified_agree_with_reference"] for x in xs)
            agree.append(a)
            other.append(sum(x["nonzero_certified"] for x in xs) - a)
        pos = np.arange(len(widths))
        ax.bar(pos, agree, color="#2a6f97", label="agrees with field code")
        ax.bar(pos, other, bottom=agree, color="#c9c9c9", label="differs from field code")
        for p, a, o in zip(pos, agree, other):
            ax.text(p, a + o, f"{a + o}", ha="center", va="bottom", fontsize=9)
        ax.set_xticks(pos, [w[4:] for w in widths])
        ax.set_xlabel("spatial window per pass")
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(f"nonzero certified Betti entries\n(8 direction-runs, k = 3, m0 = {m0})")
    axes[1].legend(frameon=False, fontsize=8)
    fig.suptitle("Pass-level CA1 codes (DANDI 000044): which Betti numbers can be certified", fontsize=11)
    fig.tight_layout()
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "figure":  # figure JSON OUT.png [m0]
        figure(Path(sys.argv[2]), Path(sys.argv[3]), *sys.argv[4:5])
    else:
        main()
