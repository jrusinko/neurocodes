"""W10 analysis A2: are the holes along a known axis real, or missed detections?  DANDI 002009.

Usage::

    python examples/perceptual_holdout_holes_002009.py DATA_DIR SERIES OUT.json [--splits 50] [--seed 20261209]

``SERIES`` is ``mixture`` (cache/taste002009_mix) or ``sucrose`` (cache/taste002009_suc), as in
``perceptual_axis_002009.py``; the window, baseline and series orders are the same.

Pre-registered (written before any held-out number was computed; plan W10 item A2)
-------------------------------------------------------------------------------------
Analysis A found that 13-21% of responsive neurons have a *hole* along the delivered order (a field that
is not an interval), but with ~12 trials per condition a convex field can be measured with a gap simply
because one stimulus was missed.  A2 separates the two with held-out trials.

1. Split.  Within every stimulus x stimulation condition (12 trials), 6 trials go to half A and 6 to B
   at random.  ``--splits`` random splits; each split is used in both directions (A defines, B tests,
   then B defines, A tests).
2. Fields on the defining half: one-sided sign-flip test of mean response > 0 (exact, 12 trials per
   stimulus), BH-FDR 0.05 over neurons x 4 stimuli, positive mean (as A, on half the trials).
3. Categories of (neuron, position) pairs, defined on the defining half only:
   GAP    = a position strictly between the lowest and highest positions of a non-interval field that is
            not in the field (the hole itself);
   MEMBER = a position in the field of a hole neuron (same neurons as GAP);
   OUT    = a position outside the span of the field, over ALL responsive neurons (positions where the
            neuron was not detected and that no interval reading would add).
4. Held-out response of a pair: the neuron's mean response on the testing half's trials of that position,
   divided by the SD of the neuron's responses over all testing-half trials (a z-like effect size).
   Per session and direction: the mean over the pairs of each category, g (GAP), m (MEMBER), o (OUT).
5. Main statistic: the GAP FILL FRACTION  F = (g - o) / (m - o), computed from the category means pooled
   over sessions (ratio of sums of per-session means, equal session weights) and averaged over splits and
   directions.  F near 1: on new trials the hole responds like the rest of the field, so the hole was a
   missed detection (consistent with convex fields).  F near 0: the hole stays silent like positions
   outside the field, so it is a real gap (against convex fields along this axis, S2).
   Secondary: the fraction of pairs in each category with held-out sign-flip p < 0.05 (6 trials,
   smallest p = 1/64).
6. Uncertainty: per session, g, m, o averaged over splits and directions; session bootstrap and mouse-level
   bootstrap (resample mice, keep their sessions) of F, 5000 draws, 95% percentile.  Split-to-split SD of
   F also reported.
7. Robustness: GAP positions of size-2 fields {0,2},{1,3},{0,3} only versus size-3 fields {0,1,3},{0,2,3}
   only; MEMBER restricted to the positions adjacent to the gap.
Reading fixed in advance: F's mouse-level interval above 0.5 and excluding 0 -> holes are mostly missed
detections; interval below 0.5 and excluding 1 -> holes are mostly real; otherwise undecided.  Caveat
stated in advance: interior positions may evoke smaller responses than ends (or the reverse) for reasons
other than field shape, which moves g relative to m without any hole being real.
"""

from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np

from neurocodes.data.taste import load_taste_session
from neurocodes.taste import BASELINE, CALCIUM_EPOCHS, benjamini_hochberg, sign_flip_pvalues, trial_responses

SERIES = {
    "mixture": ["S:N = 90:10", "S:N = 65:35", "S:N = 35:65", "S:N = 10:90"],
    "sucrose": ["500 mM", "250 mM", "100 mM", "50 mM"],
}
LATE = CALCIUM_EPOCHS["late"]
M = 4
CATS = ("gap", "member", "out", "gap_size2", "gap_size3", "member_adjacent")


def split_halves(lab, cond, rng):
    """Boolean mask of half A: half of every stimulus x condition cell."""
    a = np.zeros(len(lab), dtype=bool)
    for k in range(M):
        for c in (0, 1):
            idx = np.flatnonzero((lab == k) & (cond == c))
            a[rng.permutation(idx)[: len(idx) // 2]] = True
    return a


def fields(X, lab):
    P = np.ones((X.shape[1], M))
    E = np.zeros_like(P)
    for k in range(M):
        P[:, k] = sign_flip_pvalues(X[lab == k])
        E[:, k] = X[lab == k].mean(0)
    return benjamini_hochberg(P, 0.05) & (E > 0)


def categories(F):
    """Dict category -> list of (neuron, position) pairs from the field matrix F (neurons x 4)."""
    out = {c: [] for c in CATS}
    for i in np.flatnonzero(F.any(1)):
        pos = np.flatnonzero(F[i])
        lo, hi = pos.min(), pos.max()
        gaps = [p for p in range(lo + 1, hi) if not F[i, p]]
        for p in range(M):
            if p < lo or p > hi:
                out["out"].append((i, p))
        if not gaps:
            continue
        key = "gap_size2" if len(pos) == 2 else "gap_size3"
        for g in gaps:
            out["gap"].append((i, g))
            out[key].append((i, g))
            for q in (g - 1, g + 1):
                if F[i, q]:
                    out["member_adjacent"].append((i, q))
        for p in pos:
            out["member"].append((i, p))
    return out


def heldout(X, lab, cats):
    """Mean held-out effect size and fraction held-out-positive per category."""
    sd = X.std(0)
    sd[sd < 1e-12] = np.inf
    means = np.column_stack([X[lab == k].mean(0) for k in range(M)]) / sd[:, None]
    pv = np.column_stack([sign_flip_pvalues(X[lab == k]) for k in range(M)])
    res = {}
    for c, pairs in cats.items():
        if not pairs:
            res[c] = (np.nan, np.nan, 0)
            continue
        ii, pp = np.array(pairs).T
        res[c] = (float(means[ii, pp].mean()), float((pv[ii, pp] < 0.05).mean()), len(pairs))
    return res


def fill(g, m, o):
    return (g - o) / (m - o) if np.isfinite(g) and abs(m - o) > 1e-12 else np.nan


def boot(per, subjects, rng, nb=5000, gkey="gap", mkey="member"):
    """per: sessions x (g, m, o) dict arrays.  Session and mouse bootstrap of F from summed means."""
    G, Mm, Oo = per[gkey], per[mkey], per["out"]
    ok = np.isfinite(G) & np.isfinite(Mm) & np.isfinite(Oo)
    G, Mm, Oo = G[ok], Mm[ok], Oo[ok]
    subj = [s for s, k in zip(subjects, ok) if k]

    def f(idx):
        return fill(G[idx].mean(), Mm[idx].mean(), Oo[idx].mean())
    n = len(G)
    est = f(np.arange(n))
    sb = [f(rng.integers(0, n, n)) for _ in range(nb)]
    mice = sorted(set(subj))
    by = {u: [i for i, s in enumerate(subj) if s == u] for u in mice}
    mb = []
    for _ in range(nb):
        pick = rng.integers(0, len(mice), len(mice))
        mb.append(f(np.array([i for p in pick for i in by[mice[p]]])))
    q = [0.025, 0.975]
    return dict(F=float(est), n_sessions=int(n), n_mice=len(mice), session_ci95=np.nanquantile(sb, q).tolist(),
                mouse_ci95=np.nanquantile(mb, q).tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("series", choices=list(SERIES))
    ap.add_argument("out")
    ap.add_argument("--splits", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261209)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    files = sorted(glob.glob(os.path.join(a.data_dir, "*.nwb")))
    if a.limit:
        files = files[: a.limit]
    sessions = [load_taste_session(f) for f in files]
    for s in sessions:
        assert [str(t) for t in s.tastes] == SERIES[a.series], s.tastes
    S = len(sessions)
    acc = {c: np.zeros((a.splits * 2, S)) for c in CATS}
    pos = {c: np.zeros((a.splits * 2, S)) for c in CATS}
    cnt = {c: np.zeros((a.splits * 2, S)) for c in CATS}
    n_resp = np.zeros((a.splits * 2, S))
    data = []
    for s in sessions:
        X = trial_responses(s, LATE, BASELINE)
        data.append((X, s.taste_index, s.stim.astype(int)))
    for b in range(a.splits):
        for j, (X, lab, cond) in enumerate(data):
            A = split_halves(lab, cond, rng)
            for d, (dfn, tst) in enumerate(((A, ~A), (~A, A))):
                F = fields(X[dfn], lab[dfn])
                cats = categories(F)
                r = heldout(X[tst], lab[tst], cats)
                row = 2 * b + d
                n_resp[row, j] = F.any(1).sum()
                for c in CATS:
                    acc[c][row, j], pos[c][row, j], cnt[c][row, j] = r[c]
        if (b + 1) % 10 == 0:
            print(f"  split {b + 1}/{a.splits}", flush=True)
    mean = {c: np.nanmean(acc[c], axis=0) for c in CATS}  # per session, averaged over splits
    fpos = {c: np.nanmean(pos[c], axis=0) for c in CATS}
    subjects = [s.subject for s in sessions]
    per_split_F = [fill(np.nanmean(acc["gap"][r]), np.nanmean(acc["member"][r]), np.nanmean(acc["out"][r]))
                   for r in range(2 * a.splits)]
    res = dict(
        main=boot(mean, subjects, rng),
        size2=boot(mean, subjects, rng, gkey="gap_size2"),
        size3=boot(mean, subjects, rng, gkey="gap_size3"),
        adjacent_members=boot(mean, subjects, rng, mkey="member_adjacent"),
        split_sd_F=float(np.nanstd(per_split_F, ddof=1)),
        category_mean_effect={c: float(np.nanmean(mean[c])) for c in CATS},
        category_frac_heldout_positive={c: float(np.nanmean(fpos[c])) for c in CATS},
        mean_pairs_per_half={c: float(cnt[c].sum(1).mean()) for c in CATS},
        mean_responsive_per_half=float(n_resp.sum(1).mean()),
        per_session={c: mean[c].tolist() for c in ("gap", "member", "out")},
    )
    out = dict(dandiset="002009", series=a.series, stimuli=SERIES[a.series], files=[os.path.basename(f) for f in files],
               subjects=subjects, n_neurons=[s.n_neurons for s in sessions], seed=a.seed, splits=a.splits, result=res)
    m = res["main"]
    print(f"{a.series}: F={m['F']:.3f} mouseCI={np.round(m['mouse_ci95'], 3)} sessCI={np.round(m['session_ci95'], 3)} "
          f"g/m/o={[round(res['category_mean_effect'][c], 3) for c in ('gap', 'member', 'out')]} "
          f"pos={[round(res['category_frac_heldout_positive'][c], 3) for c in ('gap', 'member', 'out')]} "
          f"pairs={[round(res['mean_pairs_per_half'][c]) for c in ('gap', 'member', 'out')]}", flush=True)
    for k in ("size2", "size3", "adjacent_members"):
        print(f"  {k}: F={res[k]['F']:.3f} mouseCI={np.round(res[k]['mouse_ci95'], 3)}")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, default=float)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
