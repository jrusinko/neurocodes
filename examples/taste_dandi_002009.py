"""Taste codes from DANDI 002009: taste fields, Boolean-matrix structure and single-trial relations.

Usage::

    python examples/taste_dandi_002009.py DATA_DIR [OUT.json]

``DATA_DIR`` holds the palatability NWB files of DANDI 002009 (26 files,
~550 MB).  Download them with::

    python -c "from neurocodes.data.taste import taste_assets; import urllib.request as u; \
[u.urlretrieve(a.url, a.path.split('/')[-1]) for a in taste_assets()]"

For every session, epoch and stimulation condition this computes the
neurons x tastes matrix of taste fields (sign-flip test, BH-FDR 0.05), the
interval-order statistics for all 12 orders of the 4 tastes, the Boolean rank
and rank profile, and the recovery of the truth code's relations from
single-trial codes.  Results go to a JSON file; ``docs/results-taste.md``
summarises them.

Single-trial relations are tested three ways: W1's calibrated test
(``relation_tests``, method "thinned"), the old Poisson test of
``significant_relations`` for comparison, and
W2's dropout-aware containment test (``containment_recovery``, cross-fitted
reference fields).
"""

from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

from neurocodes.boolean import (
    PALATABILITY_ORDER,
    boolean_rank,
    join_irreducible_count,
    rank_orders,
    rank_profile,
    violation_null_pvalue,
)
from neurocodes.calibrated import relation_tests
from neurocodes.compare import compare_relations
from neurocodes.data.taste import load_taste_session
from neurocodes.noise import significant_relations
from neurocodes.taste import (
    CALCIUM_EPOCHS,
    EPOCHS,
    binarize_trials,
    containment_recovery,
    field_noise,
    single_trial_code,
    taste_fields,
    truth_code,
    truth_relations,
)

WINDOWS = {
    "nominal-early": EPOCHS["early"],
    "nominal-late": EPOCHS["late"],
    "calcium-early": CALCIUM_EPOCHS["early"],
    "calcium-late": CALCIUM_EPOCHS["late"],
    "calcium-whole": CALCIUM_EPOCHS["whole"],
}


def analyze_condition(s, window, stim, alphas=(1e-3, 1e-2)):
    tf = taste_fields(s, window, stim=stim)
    resp = tf.responsive
    M = tf.matrix[resp]
    pal = [s.tastes.index(t) for t in PALATABILITY_ORDER]
    out = dict(
        n_neurons=s.n_neurons,
        n_responsive=int(len(resp)),
        breadth=tf.breadth().tolist(),
        fields={"|".join(sorted(k)) or "-": v for k, v in tf.field_counts().items()},
    )
    if len(resp) == 0:
        return out
    v, e, p = violation_null_pvalue(M, pal)
    W = np.abs(tf.zscores()[resp])
    orders = rank_orders(M)
    worders = {o.order: o.cost for o in rank_orders(M, W)}
    out.update(
        sizes=M.sum(axis=1).tolist(),
        pal_violations=v,
        pal_expected=e,
        pal_p=p,
        orders=[
            dict(order=[s.tastes[i] for i in o.order], violations=o.violations, cost=o.cost, wcost=worders[o.order])
            for o in orders
        ],
    )
    r, gens = boolean_rank(M)
    prof = rank_profile(M)
    out.update(
        boolean_rank=r,
        row_rank=join_irreducible_count(M),
        generators=[[s.tastes[j] for j in range(4) if (g >> j) & 1] for g in gens],
        rank_profile=[
            dict(k=k, flips=c, generators=[[s.tastes[j] for j in range(4) if (g >> j) & 1] for g in gg])
            for k, c, gg in prof
        ],
    )
    # single-trial codes on the responsive neurons
    B = binarize_trials(s, window)
    trials = s.trials(stim=stim)
    drop, fp = field_noise(B[:, resp], M, s.taste_index, trials)
    code = single_trial_code(B, trials=trials, neurons=resp)
    cf_truth = truth_relations(M)
    truth = truth_code(M)
    rec = {}
    Btr = B[trials][:, resp]
    for a in alphas:
        # W1's calibrated test.  One row per trial; trials are separate deliveries, so
        # spacing=1 (rows are in analysis order, not time order, so the default
        # autocorrelation-based spacing would measure taste blocks, not dependence).
        cal = relation_tests(Btr, max_degree=2, alpha=a, method="thinned", spacing=1, segments=np.arange(len(Btr)))
        plain = significant_relations(code, max_degree=2, alpha=a)
        for name, found in (("calibrated", cal), ("poisson", plain)):
            cmp = compare_relations(
                [r.pm for r in found], truth, cf_truth=cf_truth, max_degree=2, observed=code, alpha=a
            )
            d = cmp.as_dict()
            rec[f"{name}|{a}"] = {k: d[k] for k in d if k not in ("missed", "spurious")} | dict(
                n_missed=len(cmp.missed), n_spurious=len(cmp.spurious)
            )
    # W2 dropout-aware containment test, with cross-fitted reference fields
    rec["w2_crossfit"] = containment_recovery(s, window, stim=stim, split=True)
    out.update(
        dropout_median=float(np.nanmedian(drop)),
        falsepos_median=float(np.nanmedian(fp)),
        n_trials=int(trials.sum()),
        recovery=rec,
    )
    return out


def main(data_dir, out_path="taste_results.json"):
    files = sorted(glob.glob(os.path.join(data_dir, "*palatability*.nwb")))
    results = []
    for fn in files:
        s = load_taste_session(fn)
        row = dict(file=os.path.basename(fn), subject=s.subject, protocol=s.protocol, group=s.group, conditions={})
        for name, w in WINDOWS.items():
            for stim in (False, True):
                row["conditions"][f"{name}|{'stim' if stim else 'control'}"] = analyze_condition(s, w, stim)
        results.append(row)
        c = row["conditions"]["calcium-late|control"]
        print(
            f"{row['file'][:40]:40s} {s.group[:9]:9s} n={s.n_neurons:3d} resp={c['n_responsive']:3d} "
            f"palV={c.get('pal_violations')} exp={c.get('pal_expected', 0):.1f} p={c.get('pal_p', 1):.3g} "
            f"rank={c.get('boolean_rank')}",
            flush=True,
        )
    with open(out_path, "w") as f:
        json.dump(results, f, indent=1, default=float)
    print("wrote", out_path)


if __name__ == "__main__":
    main(*sys.argv[1:])
