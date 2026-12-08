"""W10 analysis A: betweenness along a known axis (mixture and concentration series), DANDI 002009.

Usage::

    python examples/perceptual_axis_002009.py DATA_DIR SERIES OUT.json [--perm 2000] [--shuffles 200] [--seed 20261207]

``SERIES`` is ``mixture`` (sucrose:NaCl 90:10, 65:35, 35:65, 10:90; 20 sessions in
``cache/taste002009_mix``) or ``sucrose`` (500, 250, 100, 50 mM; 16 sessions in
``cache/taste002009_suc``).  ``session.tastes`` is already in series order; the script asserts it.

Pre-registered analysis (docs/theory/perceptual-space.md Section 4, S2; plan W10 item A).
Written before any result on these two series was looked at.
-------------------------------------------------------------------------------------
Position 0..3 = the four stimuli in series order; ends = positions 0 and 3, interior = 1 and 2.
Response per trial: mean of the calcium-late window (1.0-2.5 s) minus baseline (-3 to -1 s), as W7/B.

1. Fields.  ``taste_fields``: exact/Monte-Carlo sign-flip test per neuron x stimulus, BH-FDR 0.05
   over neurons x 4 stimuli, entry = discovery and mean > 0.  Primary: all 24 trials per stimulus
   (stim=None; LC stimulation is balanced across stimuli).  Robustness: control trials only (stim=False).
2. Holes.  Responsive row = nonempty field.  A hole = responsive row that is not an interval of the
   known order.  Exact null P4b (``violation_null_pvalue``): each row replaced by a random subset of
   the same size.  Per session: observed, expected, P(V <= obs).  Pooled: sum observed vs sum expected;
   exact pooled p = P(V <= obs) from the convolution of all per-session Bernoulli(q_row) (lower tail,
   the map model predicts FEWER holes than chance) and P(V >= obs) (upper tail).  Rows of size 1 and 4
   cannot be holes under the null (q = 0), so the null is informative only about size-2 and size-3 rows.
3. Order recovery.  Over the 12 orders (up to reversal) count rows that are not intervals.  Rank of the
   known order = 1 + number of orders with strictly fewer violations (ties also reported), per session
   and for the pooled violation sums.  ``best_order_null`` (500 simulations per session, same-sizes null)
   gives P(min V_null <= min V_obs): it asks whether SOME order fits better than chance, not whether the
   known one does; the known-order question is item 2.
4. Field types.  End-touching = the field contains position 0 or 3; interior-only = nonempty and
   contained in {1, 2}.  Under the same-sizes null P(interior-only | size k) = C(2,k)/C(4,k)
   (1/2, 1/6, 0, 0 for k = 1..4).  Pooled observed vs expected interior-only count, exact
   Poisson-binomial p (two tails).  Also counted: up-sets {3}, {2,3}, {1,2,3}; down-sets likewise.
5. Main statistic: peaks and dips (continuous, threshold-free beyond the field selection).
   For interior m in {1, 2} and neuron i: PEAK if mean(m) > mean(0) and > mean(3); p = max of the two
   one-sided two-sample PERMUTATION p-values (mean(m) - mean(end) >= observed), permuting stimulus
   labels within stimulation condition (stratified), --perm permutations, p = (1 + #>=)/(1 + perm)
   (no Welch fallback was needed).  Peak candidates: responsive neurons (item 1); family =
   neurons x 2 interior points, BH 0.05.  DIP = mirror (m below both ends, lower tails) among neurons
   responsive at BOTH ends; family = those neurons x 2, BH 0.05.  Counts per session and pooled.
   Calibration: ``--shuffles`` label-permuted copies (stimulus labels shuffled across the 4 stimuli
   within each stimulation condition, whole pipeline including field selection rerun); report the null
   mean and SD of the pooled count and p = (1 + #null >= obs)/(1 + shuffles) for peaks and for dips.
   This null says "all four stimuli evoke the same response distribution"; it does not model
   additive-saturating channels (below).
6. Splits and uncertainty.  ChrimsonR vs tdTomato (session.group); control-trials-only repeat of
   items 1-5.  Pooled fractions (holes / responsive, excess of interior-only over expected, excess of
   peaks and dips over their shuffle means, per responsive neuron) with a session bootstrap and a
   mouse-level bootstrap (resample subjects, take all their sessions), 5000 draws, 95% percentile.

Interpretation fixed in advance.  Many holes or dips: convex-map model rejected along this axis.
Peaks (interior-tuned neurons) are expected if mixtures lie between components; for concentration,
a peak at a middle level means intensity acts as a map coordinate and not only as gain (a single
monotone channel cannot give a peak).  CAVEAT: additive saturating (concave) channels g1(s) + g2(n)
can also give a middle peak in a mixture series, so peaks are not decisive against labelled lines;
dips are the cleaner violation.
"""

from __future__ import annotations

import argparse
import glob
import json
import os

import numpy as np

from neurocodes.boolean import (
    best_order_null,
    column_orders,
    noninterval_probability,
    order_score,
    violation_null_pvalue,
)
from neurocodes.data.taste import load_taste_session
from neurocodes.taste import (
    BASELINE,
    CALCIUM_EPOCHS,
    benjamini_hochberg,
    trial_responses,
)

SERIES = {
    "mixture": ["S:N = 90:10", "S:N = 65:35", "S:N = 35:65", "S:N = 10:90"],
    "sucrose": ["500 mM", "250 mM", "100 mM", "50 mM"],
}
LATE = CALCIUM_EPOCHS["late"]
M = 4
ORDERS = list(column_orders(M))
KNOWN = (0, 1, 2, 3)
INTERIOR_NULL = {1: 0.5, 2: 1 / 6, 3: 0.0, 4: 0.0}


# ---------------------------------------------------------------- pieces
def trial_arrays(s, mode):
    """(responses, stimulus index, condition) for the chosen trial subset."""
    d = trial_responses(s, LATE, BASELINE)
    sel = np.ones(len(d), dtype=bool) if mode == "all" else ~s.stim
    return d[sel], s.taste_index[sel], s.stim[sel].astype(int)


def perm_pvalues(X, lab, cond, a, b, B, rng):
    """One-sided permutation p-values (upper, lower) for mean_a - mean_b, per column of X.

    Stimulus labels a/b are permuted within each stimulation condition.  Returns (diff, p_up, p_low).
    """
    ia, ib = lab == a, lab == b
    Xa, Xb = X[ia], X[ib]
    diff = Xa.mean(0) - Xb.mean(0)
    na, nb = ia.sum(), ib.sum()
    tot = X[ia | ib].sum(0)
    sum_a = np.zeros((B, X.shape[1]))
    for c in np.unique(cond):
        sub = (ia | ib) & (cond == c)
        n_c = sub.sum()
        n_a = (ia & (cond == c)).sum()
        L = np.argsort(np.argsort(rng.random((B, n_c)), axis=1), axis=1) < n_a
        sum_a += L.astype(float) @ X[sub]
    null = sum_a / na - (tot - sum_a) / nb
    p_up = (1 + (null >= diff - 1e-12).sum(0)) / (B + 1)
    p_low = (1 + (null <= diff + 1e-12).sum(0)) / (B + 1)
    return diff, p_up, p_low


def peaks_dips(X, lab, cond, Mf, B, rng):
    """Counts of significant peaks and dips (BH 0.05) for one session; Mf = field matrix."""
    n = X.shape[1]
    resp = Mf.any(1)
    both = Mf[:, 0] & Mf[:, 3]
    pk, dp = np.ones((n, 2)), np.ones((n, 2))
    pk_ok, dp_ok = np.zeros((n, 2), bool), np.zeros((n, 2), bool)
    for j, m in enumerate((1, 2)):
        d0, up0, lo0 = perm_pvalues(X, lab, cond, m, 0, B, rng)
        d3, up3, lo3 = perm_pvalues(X, lab, cond, m, 3, B, rng)
        pk[:, j] = np.maximum(up0, up3)
        dp[:, j] = np.maximum(lo0, lo3)
        pk_ok[:, j] = (d0 > 0) & (d3 > 0) & resp
        dp_ok[:, j] = (d0 < 0) & (d3 < 0) & both
    out = {}
    for name, p, ok in (("peaks", pk, pk_ok), ("dips", dp, dp_ok)):
        idx = np.flatnonzero(ok.any(1))
        if len(idx) == 0:
            out[name] = 0
            continue
        pp = np.where(ok[idx], p[idx], 1.0)
        out[name] = int(benjamini_hochberg(pp, 0.05).sum())  # family: eligible neurons x 2 interior points
    return out


def field_stats(Mf):
    """Holes, expected holes, per-order violations, field-type counts for the responsive rows."""
    R = Mf[Mf.any(1)]
    sizes = R.sum(1)
    qs = np.array([noninterval_probability(int(k), M) for k in sizes])
    viol = np.array([order_score(R, o).violations for o in ORDERS]) if len(R) else np.zeros(len(ORDERS), int)
    known = ORDERS.index(KNOWN)
    interior = ~(R[:, 0] | R[:, 3])
    ex_int = np.array([INTERIOR_NULL[int(k)] for k in sizes])
    sets = {"up": [(3,), (2, 3), (1, 2, 3)], "down": [(0,), (0, 1), (0, 1, 2)]}

    def count(fam):
        return int(sum(any(tuple(np.flatnonzero(r)) == f for f in fam) for r in R))

    return dict(
        n_resp=int(len(R)),
        size_counts=[int((sizes == k).sum()) for k in range(1, M + 1)],
        holes=int(viol[known]),
        holes_expected=float(qs.sum()),
        qs=qs.tolist(),
        viol_by_order=viol.tolist(),
        known_rank=int(1 + (viol < viol[known]).sum()),
        known_tied=int((viol == viol[known]).sum()),
        interior_only=int(interior.sum()),
        interior_expected=float(ex_int.sum()),
        ex_int_list=ex_int.tolist(),
        upsets=count(sets["up"]),
        downsets=count(sets["down"]),
        end_touching=int((~interior).sum()),
    )


def poisson_binomial(ps):
    dist = np.array([1.0])
    for p in ps:
        if p > 0:
            dist = np.convolve(dist, [1 - p, p])
    return dist


def tails(obs, ps):
    d = poisson_binomial(ps)
    return float(d[: obs + 1].sum()), float(d[obs:].sum())


def session_result(s, mode, B, rng, labels=None, with_best=False, seed=0):
    X, lab, cond = trial_arrays(s, mode)
    if labels is not None:
        lab = labels
    # fields on this (possibly relabelled) data
    from neurocodes.taste import sign_flip_pvalues

    P = np.ones((X.shape[1], M))
    E = np.zeros_like(P)
    for k in range(M):
        P[:, k] = sign_flip_pvalues(X[lab == k])
        E[:, k] = X[lab == k].mean(0)
    Mf = benjamini_hochberg(P, 0.05) & (E > 0)
    res = field_stats(Mf)
    res.update(peaks_dips(X, lab, cond, Mf, B, rng))
    res["frac_resp_by_pos"] = Mf.mean(0).tolist()
    if with_best:
        R = Mf[Mf.any(1)]
        res["best_order"] = best_order_null(R, n_sim=500, seed=seed) if len(R) else None
        vn, ve, pv = violation_null_pvalue(R, KNOWN) if len(R) else (0, 0.0, 1.0)
        res["holes_p_lower"] = pv
    return res


def shuffled_labels(lab, cond, rng):
    new = lab.copy()
    for c in np.unique(cond):
        idx = np.flatnonzero(cond == c)
        new[idx] = rng.permutation(lab[idx])
    return new


def pool(rows):
    """Pooled holes / order / field-type tests over a list of per-session results."""
    qs = np.concatenate([r["qs"] for r in rows]) if rows else np.array([])
    holes = int(sum(r["holes"] for r in rows))
    ex_int = np.concatenate([r["ex_int_list"] for r in rows]) if rows else np.array([])
    ni = int(sum(r["interior_only"] for r in rows))
    viol = np.sum([r["viol_by_order"] for r in rows], axis=0) if rows else np.zeros(len(ORDERS), int)
    known = ORDERS.index(KNOWN)
    lo, up = tails(holes, qs) if len(qs) else (1.0, 1.0)
    ilo, iup = tails(ni, ex_int) if len(ex_int) else (1.0, 1.0)
    return dict(
        n_sessions=len(rows),
        n_resp=int(sum(r["n_resp"] for r in rows)),
        holes=holes,
        holes_expected=float(qs.sum()),
        holes_p_lower=lo,
        holes_p_upper=up,
        known_rank_pooled=int(1 + (viol < viol[known]).sum()),
        known_tied_pooled=int((viol == viol[known]).sum()),
        viol_by_order_pooled={str(o): int(v) for o, v in zip(ORDERS, viol)},
        best_pooled_order=str(ORDERS[int(np.argmin(viol))]),
        interior_only=ni,
        interior_expected=float(ex_int.sum()),
        interior_p_lower=ilo,
        interior_p_upper=iup,
        end_touching=int(sum(r["end_touching"] for r in rows)),
        upsets=int(sum(r["upsets"] for r in rows)),
        downsets=int(sum(r["downsets"] for r in rows)),
        peaks=int(sum(r["peaks"] for r in rows)),
        dips=int(sum(r["dips"] for r in rows)),
        frac_resp_by_pos=np.mean([r["frac_resp_by_pos"] for r in rows], axis=0).tolist() if rows else None,
    )


def bootstrap(rows, subjects, null_pk, null_dp, rng, nb=5000):
    """Session and mouse-level bootstrap of pooled per-responsive-neuron fractions."""
    n = len(rows)
    A = np.array(
        [
            [
                r["n_resp"],
                r["holes"],
                r["holes_expected"],
                r["interior_only"],
                r["interior_expected"],
                r["peaks"],
                r["dips"],
            ]
            for r in rows
        ],
        dtype=float,
    )
    A = np.column_stack([A, null_pk, null_dp])

    def stats(idx):
        t = A[idx].sum(0)
        nr = max(t[0], 1.0)
        return np.array(
            [
                t[1] / nr,
                (t[1] - t[2]) / nr,
                t[3] / nr,
                (t[3] - t[4]) / nr,
                t[5] / nr,
                (t[5] - t[7]) / nr,
                t[6] / nr,
                (t[6] - t[8]) / nr,
            ]
        )

    names = [
        "holes_frac",
        "holes_excess_frac",
        "interior_frac",
        "interior_excess_frac",
        "peaks_frac",
        "peaks_excess_frac",
        "dips_frac",
        "dips_excess_frac",
    ]
    est = stats(np.arange(n))
    subj = sorted(set(subjects))
    by = {u: [i for i, x in enumerate(subjects) if x == u] for u in subj}
    sb, mb = [], []
    for _ in range(nb):
        sb.append(stats(rng.integers(0, n, n)))
        pick = rng.integers(0, len(subj), len(subj))
        mb.append(stats(np.array([i for p in pick for i in by[subj[p]]])))
    sb, mb = np.array(sb), np.array(mb)

    def q(b):
        return np.quantile(b, [0.025, 0.975], axis=0).T

    return {
        nm: dict(est=float(e), session_ci=q(sb)[k].tolist(), mouse_ci=q(mb)[k].tolist())
        for k, (nm, e) in enumerate(zip(names, est))
    }


# ---------------------------------------------------------------- main
def analyse(sessions, mode, B, n_shuf, rng, seed, with_best):
    obs = [session_result(s, mode, B, rng, with_best=with_best, seed=seed + i) for i, s in enumerate(sessions)]
    null = np.zeros((n_shuf, len(sessions), 2))
    for b in range(n_shuf):
        for i, s in enumerate(sessions):
            X, lab, cond = trial_arrays(s, mode)
            r = session_result(s, mode, B, rng, labels=shuffled_labels(lab, cond, rng))
            null[b, i] = (r["peaks"], r["dips"])
        if (b + 1) % 20 == 0:
            print(f"  [{mode}] shuffle {b + 1}/{n_shuf}", flush=True)
    return obs, null


def summarise(sessions, obs, null, rng, sel=None):
    sel = np.arange(len(sessions)) if sel is None else np.asarray(sel, dtype=int)
    if len(sel) == 0:
        return dict(n_sessions=0)
    rows = [obs[i] for i in sel]
    out = pool(rows)
    if null.shape[0]:
        tot = null[:, sel, :].sum(1)  # shuffles x 2
        for k, nm in enumerate(("peaks", "dips")):
            o = out[nm]
            out[f"{nm}_null_mean"] = float(tot[:, k].mean())
            out[f"{nm}_null_sd"] = float(tot[:, k].std(ddof=1))
            out[f"{nm}_null_q025_q975"] = np.quantile(tot[:, k], [0.025, 0.975]).tolist()
            out[f"{nm}_p_upper"] = float((1 + (tot[:, k] >= o).sum()) / (1 + len(tot)))
            out[f"{nm}_p_lower"] = float((1 + (tot[:, k] <= o).sum()) / (1 + len(tot)))
        pk_s = null[:, sel, 0].mean(0)
        dp_s = null[:, sel, 1].mean(0)
        out["bootstrap"] = bootstrap(rows, [sessions[i].subject for i in sel], pk_s, dp_s, rng)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("data_dir")
    ap.add_argument("series", choices=list(SERIES))
    ap.add_argument("out")
    ap.add_argument("--perm", type=int, default=2000)
    ap.add_argument("--shuffles", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--limit", type=int, default=0, help="smoke test: first N sessions only")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    files = sorted(glob.glob(os.path.join(a.data_dir, "*.nwb")))
    if a.limit:
        files = files[: a.limit]
    sessions = [load_taste_session(f) for f in files]
    for s in sessions:
        assert [str(t) for t in s.tastes] == SERIES[a.series], s.tastes
    print(f"{a.series}: {len(sessions)} sessions, {sum(s.n_neurons for s in sessions)} neurons", flush=True)
    out = dict(
        dandiset="002009",
        series=a.series,
        stimuli=SERIES[a.series],
        files=[os.path.basename(f) for f in files],
        subjects=[s.subject for s in sessions],
        groups=[s.group for s in sessions],
        n_neurons=[s.n_neurons for s in sessions],
        seed=a.seed,
        perm=a.perm,
        shuffles=a.shuffles,
        orders=[list(o) for o in ORDERS],
        analyses={},
    )
    for mode in ("all", "control"):
        obs, null = analyse(
            sessions,
            mode,
            a.perm,
            a.shuffles if mode == "all" else max(a.shuffles // 2, 1),
            rng,
            a.seed,
            with_best=True,
        )
        res = {"all": summarise(sessions, obs, null, rng)}
        chi = [i for i, s in enumerate(sessions) if not s.is_control_animal]
        tdt = [i for i, s in enumerate(sessions) if s.is_control_animal]
        res["ChrimsonR"] = summarise(sessions, obs, null, rng, chi)
        res["tdTomato"] = summarise(sessions, obs, null, rng, tdt)
        res["per_session"] = [{k: v for k, v in r.items() if k not in ("qs", "ex_int_list")} for r in obs]
        out["analyses"][mode] = res
        r = res["all"]
        g = r.get
        print(
            f"[{mode}] resp={r['n_resp']} holes={r['holes']} exp={r['holes_expected']:.1f} "
            f"pLow={r['holes_p_lower']:.3g} knownRank={r['known_rank_pooled']} "
            f"interior={r['interior_only']}/{r['interior_expected']:.1f} "
            f"peaks={r['peaks']} (null {g('peaks_null_mean', np.nan):.1f}, p {g('peaks_p_upper', np.nan):.3g}) "
            f"dips={r['dips']} (null {g('dips_null_mean', np.nan):.1f}, p {g('dips_p_upper', np.nan):.3g})",
            flush=True,
        )
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as f:
        json.dump(out, f, indent=1, default=float)
    print("wrote", a.out)


if __name__ == "__main__":
    main()
