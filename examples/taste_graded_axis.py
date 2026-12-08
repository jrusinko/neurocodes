"""Taste fields along a known 1-D stimulus axis: sucrose concentration and sucrose:NaCl mixtures (W7, OP6/OP8).

Usage::

    python examples/taste_graded_axis.py DATA_DIR [OUT.json]

``DATA_DIR`` holds NWB files of DANDI 002009 (the ``sucrose``, ``mixture`` and
``palatability`` sessions; download with ``neurocodes.data.taste.taste_assets(kind)``).
For every session and condition (control / LC stimulation) and calcium epoch,
taste fields are measured as in ``taste_dandi_002009.py``.  The stimulus axis is
known: concentration 50 < 100 < 250 < 500 mM, or sucrose share 10 < 35 < 65 < 90 %.
For that order the script reports

* the exact same-sizes test (P4b) per session and pooled over sessions
  (rows treated as independent);
* the column-permutation test (P4d, ``order_permutation_null``), which keeps the
  dependence between neurons: is the stimulus order better than the other 11?
* the best order shared by all sessions, against the same column-permutation
  null (P4e, ``best_common_order_null``, 2,000 draws);
* the shapes of the fields: monotone up (contains the top of the axis), monotone
  down (contains the bottom), interior (a band that touches neither end), all
  four, and non-intervals.

For the palatability sessions the hypothesised order is the palatability order
(sucrose, NaCl, citric acid, quinine), the test of results-taste section 2.
``docs/results/taste.md`` section 8 summarises the output.
"""

from __future__ import annotations

import glob
import json
import os
import re
import sys

import numpy as np

from neurocodes.boolean import (
    PALATABILITY_ORDER,
    best_common_order_null,
    is_interval,
    order_permutation_null,
    violation_null_pvalue,
)
from neurocodes.data.taste import load_taste_session
from neurocodes.taste import CALCIUM_EPOCHS, taste_fields


def axis_order(kind, tastes):
    """Column indices of ``tastes`` from the low to the high end of the known axis."""
    if kind == "palatability":
        return [list(tastes).index(t) for t in PALATABILITY_ORDER]
    if kind == "sucrose":
        key = [float(re.findall(r"[\d.]+", t)[0]) for t in tastes]
    else:  # "S:N = 90:10": sucrose share
        key = [float(re.findall(r"(\d+):(\d+)", t)[0][0]) for t in tastes]
    return list(np.argsort(key))


def shape(row) -> str:
    k = int(row.sum())
    m = len(row)
    if k == 0:
        return "empty"
    if k == m:
        return "all"
    if not is_interval(row):
        return "non-interval"
    if row[-1]:
        return "up"
    if row[0]:
        return "down"
    return "interior"


def main(data_dir, out_path="taste_graded_axis.json"):
    rows = []
    for kind in ("sucrose", "mixture", "palatability"):
        for fn in sorted(glob.glob(os.path.join(data_dir, f"*{kind}*.nwb"))):
            s = load_taste_session(fn)
            order = axis_order(kind, s.tastes)
            for stim in (False, True):
                for ep in ("early", "late"):
                    tf = taste_fields(s, CALCIUM_EPOCHS[ep], stim=stim)
                    M = tf.matrix[tf.responsive][:, order]  # columns now low -> high
                    rows.append(
                        dict(
                            kind=kind,
                            file=os.path.basename(fn),
                            stim=stim,
                            epoch=ep,
                            axis=[str(s.tastes[i]) for i in order],
                            n_neurons=s.n_neurons,
                            M=M.astype(int).tolist(),
                        )
                    )
            print(os.path.basename(fn), flush=True)
    summary = {}
    for kind in ("sucrose", "mixture", "palatability"):
        for stim in (False, True):
            for ep in ("early", "late"):
                sel = [r for r in rows if r["kind"] == kind and r["stim"] == stim and r["epoch"] == ep]
                if not sel:
                    continue
                Ms = [np.array(r["M"], dtype=bool).reshape(-1, 4) for r in sel]
                stack = np.vstack(Ms)
                v, e, p = violation_null_pvalue(stack, [0, 1, 2, 3])
                perm = order_permutation_null(Ms, [[0, 1, 2, 3]] * len(Ms))
                bc = best_common_order_null(Ms, n_sim=2000)
                shapes: dict = {}
                for row in stack:
                    shapes[shape(row)] = shapes.get(shape(row), 0) + 1
                sizes = np.bincount(stack.sum(axis=1), minlength=5).tolist()
                summary[f"{kind}/{'stim' if stim else 'control'}/{ep}"] = dict(
                    sessions=len(sel),
                    responsive=int(len(stack)),
                    sizes=sizes,
                    shapes=shapes,
                    same_sizes=dict(violations=v, expected=e, p_value=p),
                    column_permutation=dict(
                        violations=perm["violations"],
                        expected=perm["expected"],
                        p_value=perm["p_value"],
                        sessions_best=sum(x["violations"] == x["best"] for x in perm["sessions"]),
                    ),
                    best_common_order=dict(bc, best_order=[sel[0]["axis"][i] for i in bc["best_order"]]),
                )
    with open(out_path, "w") as f:
        json.dump(dict(summary=summary, sessions=rows), f)
    for k, v in summary.items():
        ss, cp = v["same_sizes"], v["column_permutation"]
        print(
            f"{k:30s} n={v['responsive']:4d} sizes={v['sizes']} shapes={v['shapes']}\n"
            f"{'':30s} same-sizes V={ss['violations']} E={ss['expected']:.1f} p={ss['p_value']:.2g}; "
            f"column-perm E={cp['expected']:.1f} p={cp['p_value']:.2g}, "
            f"axis best in {cp['sessions_best']}/{v['sessions']}\n"
            f"{'':30s} best common order {v['best_common_order']['best_order']}: "
            f"V={v['best_common_order']['violations']} null {v['best_common_order']['null_mean']:.1f}"
            f"±{v['best_common_order']['null_sd']:.1f} p={v['best_common_order']['p_value']:.3g}"
        )
    print("wrote", out_path)


if __name__ == "__main__":
    main(*sys.argv[1:])
