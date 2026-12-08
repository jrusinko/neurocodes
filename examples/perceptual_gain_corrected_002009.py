"""W10 analysis B2: the betweenness test after removing a shared gain, DANDI 002009.

Usage::

    python examples/perceptual_gain_corrected_002009.py DATA_DIR OUT.json [--B 2000] [--seed 20261208]

Pre-registered (written before any gain-corrected number was computed; theory: S5b of
docs/theory/perceptual-space.md; plan W10 item B2)
-------------------------------------------------------------------------------------
Analysis B (docs/results/perceptual-betweenness.md) found cross-camp noise correlations of +0.030 on
sucrose trials where the map model predicts < 0, and S5 says a shared gain can hide a negative sign.
B2 repeats B with the gain removed:

* Camps, window (calcium-late 1.0-2.5 s minus baseline -3 to -1 s), noise residuals (target-taste
  trials centred within stimulation condition) and targets (sucrose primary, citric acid secondary)
  are exactly those of B (functions imported from ``perceptual_betweenness_002009.py``).
* Reference pool: every neuron of the session that is in neither camp (responsive or not).  Its
  residuals are z-scored and averaged per trial: g_hat.  Each camp neuron's residuals are replaced by
  their least-squares residuals on g_hat (one coefficient per neuron, no intercept after centring).
  Because the pool excludes the camp neurons, this does not produce the -1/(N-1) artefact of
  subtracting a mean that includes the pair; S5b shows the corrected population covariance under
  labelled lines with one-signed gain loadings is >= 0, and equals the map term when the pool is
  large and its field normals average out.
* Statistic: mean cross-camp Pearson correlation of the corrected residuals per session, pooled as
  the equal-weight mean over sessions (as B).
* Variants: (primary) pool mean; (a) first principal component of the pool's z-scored residuals;
  (b) first three principal components (removes more shared structure, also more map signal).
* Null: trial shuffle of every neuron (camps AND pool) independently within condition, the whole
  correction recomputed; one-sided lower p; ``--B`` permutations.
* Taste specificity: the same corrected statistic for the sucrose camps on NaCl, citric acid and
  quinine trials and on the baseline window of sucrose trials; per-session target minus mean of the
  three other tastes, with bootstrap interval.
* Splits: ChrimsonR / tdTomato; control-only trials.
* Uncertainty: session bootstrap and mouse-level bootstrap (resample mice, keep all their sessions),
  5000 draws, 95% percentile.  MDE80 = (z_0.95 + z_0.80) x null SD.
* Reading fixed in advance: a corrected pooled mean below 0 with p < 0.05 that is also lower on the
  target than on the other tastes supports the map reading; a corrected mean >= 0 means the S6
  negative sign is not seen even after removing one shared factor (it does not exclude a gain that
  differs between tastes or more than three shared factors).
"""

from __future__ import annotations

import argparse
import glob
import importlib.util
import json
import os
from statistics import NormalDist

import numpy as np

from neurocodes.data.taste import load_taste_session
from neurocodes.taste import BASELINE, CALCIUM_EPOCHS, trial_responses

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "perceptual_betweenness_002009", os.path.join(_HERE, "perceptual_betweenness_002009.py")
)
_b = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_b)
camps, residuals, corr_blocks = _b.camps, _b.residuals, _b.corr_blocks
permute_within, TARGETS = _b.permute_within, _b.TARGETS
ND = NormalDist()
LATE = CALCIUM_EPOCHS["late"]


def gain_factors(R, method):
    """Shared factors (trials x k) from the reference residuals R (trials x pool)."""
    sd = R.std(0)
    Rz = (R[:, sd > 1e-12] - R[:, sd > 1e-12].mean(0)) / sd[sd > 1e-12]
    if Rz.shape[1] == 0:
        return np.zeros((len(R), 0))
    if method == "mean":
        return Rz.mean(1, keepdims=True)
    k = 1 if method == "pc1" else 3
    U, S, _ = np.linalg.svd(Rz, full_matrices=False)
    return U[:, :k] * S[:k]


def correct(X, F):
    """Least-squares residuals of the columns of X on the factors F (both centred)."""
    if F.shape[1] == 0:
        return X
    Xc = X - X.mean(0)
    Fc = F - F.mean(0)
    beta, *_ = np.linalg.lstsq(Fc, Xc, rcond=None)
    return Xc - Fc @ beta


def unit_stat(X, ng1, ng2, method):
    """Corrected cross-camp mean correlation; X = residuals with camp columns first, then the pool."""
    k = ng1 + ng2
    Xc = correct(X[:, :k], gain_factors(X[:, k:], method)) if method != "none" else X[:, :k]
    return corr_blocks(Xc, np.arange(ng1), np.arange(ng1, k))[0]


def boot_ci(vals, subjects, rng, nb=5000):
    vals = np.asarray(vals)
    n = len(vals)
    sb = [vals[rng.integers(0, n, n)].mean() for _ in range(nb)]
    mice = sorted(set(subjects))
    by = {m: [i for i, s in enumerate(subjects) if s == m] for m in mice}
    mb = []
    for _ in range(nb):
        pick = rng.integers(0, len(mice), len(mice))
        mb.append(vals[[i for p in pick for i in by[mice[p]]]].mean())
    q = [0.025, 0.975]
    return np.quantile(sb, q).tolist(), np.quantile(mb, q).tolist()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("out")
    ap.add_argument("--B", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261208)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    files = sorted(glob.glob(os.path.join(a.data_dir, "*palatability*.nwb")))
    sessions = [load_taste_session(f) for f in files]
    print(f"{len(sessions)} sessions", flush=True)
    out = dict(
        dandiset="002009",
        files=[os.path.basename(f) for f in files],
        subjects=[s.subject for s in sessions],
        groups=[s.group for s in sessions],
        seed=a.seed,
        B=a.B,
        analyses={},
    )

    def run(label, target, method, subset="all", trial_mode="both", eval_taste=None, eval_window=None):
        left, right = TARGETS[target]
        eval_taste = eval_taste or target
        units, subj = [], []
        for s in sessions:
            if subset == "ChrimsonR" and s.is_control_animal:
                continue
            if subset == "tdTomato" and not s.is_control_animal:
                continue
            d = trial_responses(s, LATE, BASELINE)
            g1, g2 = camps(s, d, target, left, right)
            if not len(g1) or not len(g2):
                continue
            sel = s.trials(taste=eval_taste)
            if trial_mode == "control":
                sel &= ~s.stim
            x = s.window_mean(eval_window)[sel] if eval_window is not None else d[sel]
            cond = s.stim[sel].astype(int)
            pool = np.setdiff1d(np.arange(s.n_neurons), np.concatenate([g1, g2]))
            X = residuals(x[:, np.concatenate([g1, g2, pool])], cond)
            units.append((X, cond, len(g1), len(g2)))
            subj.append(s.subject)
        per = np.array([unit_stat(X, n1, n2, method) for X, _c, n1, n2 in units])
        ok = ~np.isnan(per)
        units = [u for u, k in zip(units, ok) if k]
        subj = [m for m, k in zip(subj, ok) if k]
        per = per[ok]
        obs = float(per.mean())
        null = np.empty(a.B)
        for b in range(a.B):
            null[b] = np.nanmean([unit_stat(permute_within(X, c, rng), n1, n2, method) for X, c, n1, n2 in units])
        sci, mci = boot_ci(per, subj, rng)
        sd0 = float(null.std(ddof=1))
        res = dict(
            target=target,
            method=method,
            subset=subset,
            trials=trial_mode,
            eval_taste=eval_taste,
            eval_window=list(eval_window) if eval_window else None,
            n_sessions=len(per),
            n_mice=len(set(subj)),
            subjects=subj,
            cross_per_session=per.tolist(),
            cross_mean=obs,
            session_ci95=sci,
            mouse_ci95=mci,
            frac_sessions_negative=float(np.mean(per < 0)),
            p_lower=float((1 + np.sum(null <= obs)) / (a.B + 1)),
            p_upper=float((1 + np.sum(null >= obs)) / (a.B + 1)),
            null_mean=float(null.mean()),
            null_sd=sd0,
            null_q025_q975=np.quantile(null, [0.025, 0.975]).tolist(),
            mde80=float((ND.inv_cdf(0.95) + ND.inv_cdf(0.80)) * sd0),
        )
        out["analyses"][label] = res
        print(
            f"{label:48s} n={len(per):2d} cross={obs:+.4f} sCI={np.round(sci, 4)} mCI={np.round(mci, 4)} "
            f"pL={res['p_lower']:.4f} null={res['null_mean']:+.4f}+-{sd0:.4f}",
            flush=True,
        )
        return res

    run("uncorrected (B reproduced): sucrose", "sucrose", "none")
    prim = run("primary: sucrose, pool mean", "sucrose", "mean")
    run("sucrose, pool PC1", "sucrose", "pc1")
    run("sucrose, pool 3 PCs", "sucrose", "pc3")
    sec = run("secondary: citric, pool mean", "citric acid", "mean")
    run("uncorrected (B reproduced): citric", "citric acid", "none")
    run("sucrose, pool mean, ChrimsonR", "sucrose", "mean", subset="ChrimsonR")
    run("sucrose, pool mean, tdTomato", "sucrose", "mean", subset="tdTomato")
    run("sucrose, pool mean, control trials only", "sucrose", "mean", trial_mode="control")
    spec = {}
    for target, base, others in (
        ("sucrose", prim, ("NaCl", "citric acid", "quinine")),
        ("citric acid", sec, ("sucrose", "NaCl", "quinine")),
    ):
        rows = [
            run(f"specificity: {target} camps on {t} trials, pool mean", target, "mean", eval_taste=t) for t in others
        ]
        if target == "sucrose":
            run("specificity: sucrose camps, baseline window, pool mean", "sucrose", "mean", eval_window=BASELINE)
        if all(r["subjects"] == base["subjects"] for r in rows):
            diff = np.array(base["cross_per_session"]) - np.mean([r["cross_per_session"] for r in rows], axis=0)
            sci, mci = boot_ci(diff, base["subjects"], rng)
            spec[target] = dict(
                diff_mean=float(diff.mean()),
                session_ci95=sci,
                mouse_ci95=mci,
                frac_sessions_negative=float(np.mean(diff < 0)),
                diff_per_session=diff.tolist(),
            )
            print(f"taste specificity {target}: {diff.mean():+.4f} sCI={np.round(sci, 4)} mCI={np.round(mci, 4)}")
    out["taste_specificity"] = spec
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, default=float)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
