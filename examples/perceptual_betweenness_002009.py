"""W10 analysis B: is sucrose "between" NaCl and citric acid?  Noise-correlation signs on DANDI 002009.

Usage::

    python examples/perceptual_betweenness_002009.py DATA_DIR OUT.json [--B 2000] [--seed 20261204]

``DATA_DIR`` holds the 26 palatability NWB files of DANDI 002009 (see
``examples/taste_dandi_002009.py`` for the download line).

Pre-registered test (docs/theory/perceptual-space.md, Section 5, S6; plan W10 item B)
-------------------------------------------------------------------------------------
W7's best interval order is NaCl - sucrose - citric acid - quinine.  The map
model reads it as sucrose lying between NaCl and citric acid.  Then on
*sucrose* trials, neurons whose taste fields leave sucrose towards NaCl and
neurons whose fields leave it towards citric acid should be **negatively**
noise-correlated (and positively within each camp).  Labelled lines with a
shared gain predict cross-camp correlations >= 0 (S5).

* Groups, fixed without the target taste's trials: taste fields are measured
  on the other three tastes only (sign-flip test, BH-FDR 0.05 over neurons x 3
  tastes, all 24 trials of each taste).  Left camp = responds to the left
  neighbour and not to the right one; right camp = the reverse.
  Target sucrose: left NaCl, right citric acid (primary).
  Target citric acid: left sucrose, right quinine (secondary).
* Response per trial: mean of the calcium-late window (1.0-2.5 s) minus the
  baseline (-3 to -1 s), as in W7.  Noise residuals: target-taste trials,
  centred within each stimulation condition (12 control + 12 LC trials).
* Statistic: per session, the mean Pearson correlation over cross-camp pairs;
  pooled = mean over sessions with >= 1 neuron in each camp (equal weights,
  as in S6).
* Null 1 (trial shuffle): permute each neuron's residuals across trials,
  independently, within condition.  One-sided p, lower tail.  This is the
  "independent given the stimulus" null; a shared gain would push the
  statistic up, so the test is conservative for that alternative.
* Null 2 (camp-label shuffle): contrast = cross-camp minus within-camp mean
  correlation; the null re-splits the same neurons at random into groups of
  the same sizes.  Tests the "two camps" (balanced sign graph) prediction and
  is immune to correlation offsets shared by all pairs (drift, neuropil).
* Controls: the same cross-camp statistic on the other tastes' trials and on
  the pre-delivery baseline window of the target trials (no taste yet), so a
  drift or demixing artefact (which does not depend on the taste) shows up
  there too; ChrimsonR versus tdTomato (light-only) mice; control-only and
  LC-only trials; the binary single-trial code (W7 null thresholds) as in S6;
  the calcium-whole window (0.5-2.5 s).
* Uncertainty: session bootstrap 95% interval of the pooled statistic.
  Power: SD of the null pooled statistic, minimal detectable effect at 80%
  power (one-sided 0.05), and power at the effect size of the S6 simulation.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
from statistics import NormalDist

import numpy as np

from neurocodes.data.taste import load_taste_session
from neurocodes.taste import (
    BASELINE,
    CALCIUM_EPOCHS,
    benjamini_hochberg,
    binarize_trials,
    sign_flip_pvalues,
    trial_responses,
)

TARGETS = {  # target taste: (left neighbour, right neighbour) in the order N - S - C - Q
    "sucrose": ("NaCl", "citric acid"),
    "citric acid": ("sucrose", "quinine"),
}
ND = NormalDist()


# ------------------------------------------------------------------ pieces
def camps(s, d, target, left, right, q=0.05, require_target=False):
    """Indices of left- and right-camp neurons from the three non-target tastes.

    ``require_target=True`` (sensitivity run) also asks that the neuron responds to the target
    taste itself, i.e. fields {left, target} versus {target, right} as in the note.  It uses the
    target trials' means only; the trial-shuffle null keeps every neuron's values, so the null
    stays valid, but the groups are then no longer fixed without the target trials.
    """
    used = list(s.tastes) if require_target else [t for t in s.tastes if t != target]
    P = np.column_stack([sign_flip_pvalues(d[s.trials(taste=t)]) for t in used])
    E = np.column_stack([d[s.trials(taste=t)].mean(0) for t in used])
    M = benjamini_hochberg(P, q) & (E > 0)
    L, R = M[:, used.index(left)], M[:, used.index(right)]
    T = M[:, used.index(target)] if require_target else np.ones(len(L), dtype=bool)
    return np.flatnonzero(L & ~R & T), np.flatnonzero(R & ~L & T)


def residuals(x, cond):
    """Centre each column within each condition label."""
    x = np.array(x, dtype=float)
    for c in np.unique(cond):
        x[cond == c] -= x[cond == c].mean(0)
    return x


def corr_blocks(X, g1, g2):
    """Mean cross-camp and mean within-camp correlation (zero-variance columns dropped)."""
    sd = X.std(0)
    g1 = [i for i in g1 if sd[i] > 1e-12]
    g2 = [i for i in g2 if sd[i] > 1e-12]
    if not g1 or not g2:
        return np.nan, np.nan
    Z = (X - X.mean(0)) / np.where(sd > 1e-12, sd, 1.0)
    C = Z.T @ Z / len(Z)
    cross = C[np.ix_(g1, g2)].mean()
    w = [C[np.ix_(g, g)][np.triu_indices(len(g), 1)] for g in (g1, g2)]
    w = np.concatenate(w)
    within = w.mean() if w.size else np.nan
    return cross, within


def permute_within(X, cond, rng):
    """Permute every column independently across the rows of each condition."""
    Y = X.copy()
    for c in np.unique(cond):
        idx = np.flatnonzero(cond == c)
        order = np.argsort(rng.random((len(idx), X.shape[1])), axis=0)
        Y[idx] = np.take_along_axis(X[idx], order, axis=0)
    return Y


# ------------------------------------------------------------------ one block of sessions
def pooled_tests(units, B, rng):
    """units: list of (X residuals, cond, g1, g2).  Returns statistic, CI, nulls and power."""
    units = [u for u in units if len(u[2]) and len(u[3])]
    if not units:
        return dict(n_sessions=0)
    per = np.array([corr_blocks(X, g1, g2) for X, c, g1, g2 in units])
    ok = ~np.isnan(per[:, 0])
    units = [u for u, k in zip(units, ok) if k]
    per = per[ok]
    cross, within = per[:, 0], per[:, 1]
    obs = cross.mean()
    contrast_per = cross - np.nan_to_num(within, nan=0.0)
    has_w = ~np.isnan(within)
    obs_contrast = (cross[has_w] - within[has_w]).mean() if has_w.any() else np.nan
    # null 1: trial shuffle
    null1 = np.empty(B)
    for b in range(B):
        null1[b] = np.nanmean([corr_blocks(permute_within(X, c, rng), g1, g2)[0] for X, c, g1, g2 in units])
    # null 2: camp-label shuffle (only sessions with a within-camp pair)
    null2 = np.empty(B)
    wunits = [u for u, k in zip(units, has_w) if k]
    for b in range(B):
        vals = []
        for X, _c, g1, g2 in wunits:
            allg = rng.permutation(np.concatenate([g1, g2]))
            a, w = corr_blocks(X, allg[: len(g1)], allg[len(g1) :])
            vals.append(a - w)
        null2[b] = np.nanmean(vals) if vals else np.nan
    boot = np.array([cross[rng.integers(0, len(cross), len(cross))].mean() for _ in range(5000)])
    sd0 = null1.std(ddof=1)
    mde80 = (ND.inv_cdf(0.95) + ND.inv_cdf(0.80)) * sd0
    return dict(
        n_sessions=len(units),
        n_pairs=int(sum(len(g1) * len(g2) for _, _, g1, g2 in units)),
        camp_sizes=[[len(g1), len(g2)] for _, _, g1, g2 in units],
        cross_per_session=cross.tolist(),
        within_per_session=within.tolist(),
        cross_mean=float(obs),
        cross_ci95=[float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))],
        frac_sessions_negative=float(np.mean(cross < 0)),
        p_trial_shuffle=float((1 + np.sum(null1 <= obs)) / (B + 1)),
        p_trial_shuffle_upper=float((1 + np.sum(null1 >= obs)) / (B + 1)),
        null_mean=float(null1.mean()),
        null_sd=float(sd0),
        null_q025_q975=[float(np.quantile(null1, 0.025)), float(np.quantile(null1, 0.975))],
        mde80=float(mde80),
        contrast_mean=float(obs_contrast),
        n_sessions_contrast=int(has_w.sum()),
        p_label_shuffle=float((1 + np.sum(null2 <= obs_contrast)) / (B + 1)),
        label_null_q025_q975=[float(np.nanquantile(null2, 0.025)), float(np.nanquantile(null2, 0.975))],
        _contrast_per_session=contrast_per.tolist(),
    )


def s6_effect(rng, reps=400, T=24, g=5):
    """Mean cross-group correlation in the S6 map-model simulation (same parameters as the check)."""
    vals = []
    for _ in range(reps):
        Y = 0.4 * rng.normal(size=T)
        gain = 0.3 * rng.normal(size=T)
        groups = []
        for side in (-1, 1):
            edge = rng.normal(0, 0.15, size=g)
            A = side * (Y[:, None] - edge[None, :]) > -gain[:, None]
            flip = rng.random(A.shape) < 0.1
            drop = rng.random(A.shape) < 0.3
            groups.append(np.where(A, ~drop, flip).astype(float))
        X = np.hstack(groups)
        c, _ = corr_blocks(X, list(range(g)), list(range(g, 2 * g)))
        if not np.isnan(c):
            vals.append(c)
    return float(np.mean(vals))


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("out")
    ap.add_argument("--B", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--require-target", action="store_true", help="camps must also respond to the target taste")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    files = sorted(glob.glob(os.path.join(a.data_dir, "*palatability*.nwb")))
    sessions = [load_taste_session(f) for f in files]
    print(f"{len(sessions)} sessions", flush=True)

    effect_s6 = s6_effect(np.random.default_rng(a.seed + 1))
    out = dict(
        dandiset="002009",
        files=[os.path.basename(f) for f in files],
        groups=[s.group for s in sessions],
        n_neurons=[s.n_neurons for s in sessions],
        seed=a.seed,
        B=a.B,
        require_target=a.require_target,
        s6_effect_binary=effect_s6,
        analyses={},
    )

    def run(label, target, window, trial_mode, subset, eval_taste=None, eval_window=None, binary=False):
        left, right = TARGETS[target]
        eval_taste = eval_taste or target
        units, sizes = [], []
        for s in sessions:
            if subset == "ChrimsonR" and s.is_control_animal:
                continue
            if subset == "tdTomato" and not s.is_control_animal:
                continue
            d = trial_responses(s, window, BASELINE)
            g1, g2 = camps(s, d, target, left, right, require_target=a.require_target)
            sel = s.trials(taste=eval_taste)
            if trial_mode == "control":
                sel &= ~s.stim
            elif trial_mode == "stim":
                sel &= s.stim
            if binary:
                x = binarize_trials(s, window).astype(float)[sel]
            elif eval_window is not None:
                x = s.window_mean(eval_window)[sel]
            else:
                x = d[sel]
            cond = s.stim[sel].astype(int)
            keep = np.concatenate([g1, g2])  # only camp neurons enter the statistic
            X = residuals(x[:, keep], cond)
            units.append((X, cond, np.arange(len(g1)), np.arange(len(g1), len(keep))))
            sizes.append([len(g1), len(g2)])
        res = pooled_tests(units, a.B, rng)
        res.update(
            target=target,
            eval_taste=eval_taste,
            window=list(window),
            trials=trial_mode,
            subset=subset,
            binary=binary,
            eval_window=list(eval_window) if eval_window else None,
        )
        out["analyses"][label] = res
        print(
            f"{label:42s} n={res.get('n_sessions', 0):2d} cross={res.get('cross_mean', np.nan):+.4f} "
            f"CI={np.round(res.get('cross_ci95', [np.nan, np.nan]), 4)} p={res.get('p_trial_shuffle', np.nan):.4f} "
            f"contrast={res.get('contrast_mean', np.nan):+.4f} pL={res.get('p_label_shuffle', np.nan):.4f} "
            f"mde80={res.get('mde80', np.nan):.4f}",
            flush=True,
        )

    late, whole = CALCIUM_EPOCHS["late"], CALCIUM_EPOCHS["whole"]
    # primary
    run("primary: sucrose, all mice", "sucrose", late, "both", "all")
    # secondary: around citric acid
    run("secondary: citric, all mice", "citric acid", late, "both", "all")
    # controls and sensitivity for the sucrose test
    for subset in ("ChrimsonR", "tdTomato"):
        run(f"sucrose, {subset}", "sucrose", late, "both", subset)
    for mode in ("control", "stim"):
        run(f"sucrose, {mode} trials only", "sucrose", late, mode, "all")
    run("sucrose, calcium-whole window", "sucrose", whole, "both", "all")
    run("sucrose, binary code (S6 statistic)", "sucrose", late, "both", "all", binary=True)
    for t in ("NaCl", "citric acid", "quinine"):
        run(f"specificity: sucrose camps on {t} trials", "sucrose", late, "both", "all", eval_taste=t)
    run("specificity: sucrose camps, baseline window", "sucrose", late, "both", "all", eval_window=BASELINE)
    for t in ("sucrose", "NaCl", "quinine"):
        run(f"specificity: citric camps on {t} trials", "citric acid", late, "both", "all", eval_taste=t)

    # Taste specificity (added after the smoke run; descriptive): per session, cross-camp correlation on
    # the target taste's trials minus the mean over the other three tastes' trials.
    rng_b = np.random.default_rng(a.seed + 2)
    for target, others, key in (
        ("sucrose", ("NaCl", "citric acid", "quinine"), "specificity: sucrose camps on {} trials"),
        ("citric acid", ("sucrose", "NaCl", "quinine"), "specificity: citric camps on {} trials"),
    ):
        base = "primary: sucrose, all mice" if target == "sucrose" else "secondary: citric, all mice"
        rows = [out["analyses"][base]] + [out["analyses"][key.format(t)] for t in others]
        if len({r["n_sessions"] for r in rows}) != 1 or rows[0]["n_sessions"] != len(sessions):
            continue
        diff = np.array(rows[0]["cross_per_session"]) - np.mean([r["cross_per_session"] for r in rows[1:]], axis=0)
        boot = np.array([diff[rng_b.integers(0, len(diff), len(diff))].mean() for _ in range(5000)])
        out["analyses"][f"taste specificity: {target} minus other tastes"] = dict(
            target=target,
            n_sessions=len(diff),
            diff_per_session=diff.tolist(),
            diff_mean=float(diff.mean()),
            diff_ci95=[float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))],
            frac_sessions_negative=float(np.mean(diff < 0)),
        )
        ci = np.round(np.quantile(boot, [0.025, 0.975]), 4)
        print(f"taste specificity {target}: diff={diff.mean():+.4f} CI={ci}")
    sd_bin = out["analyses"]["sucrose, binary code (S6 statistic)"]["null_sd"]
    out["power_note"] = dict(
        s6_effect_binary=effect_s6,
        power_binary_at_s6_effect=float(1 - ND.cdf(ND.inv_cdf(0.95) - abs(effect_s6) / sd_bin)),
        caveat="Normal approximation to the trial-shuffle null of the binary statistic; the S6 effect size "
        "depends on the simulated noise levels of perceptual_space_checks.py.",
    )
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, default=float)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
