"""Single-trial taste containments tested against the composite null κ̃ >= r (W7, theory note P9).

Usage::

    python examples/taste_composite_null.py DATA_DIR [OUT.json]

``DATA_DIR`` holds the palatability NWB files of DANDI 002009 (see
``taste_dandi_002009.py``).  For every session, calcium-late epoch, control and
stimulation trials, this runs :func:`neurocodes.taste.response_threshold_sweep`
with the combined W1 + W2 test (null: independence) next to the composite-null
test (null: κ̃ >= r, plug-in δ and lower-bound δ), at the same thresholds,
α = 1e-3 and r = 0.3 as ``taste_threshold_sweep.py``.  ``docs/results-taste.md``
section 7 summarises the output.
"""

from __future__ import annotations

import glob
import json
import os
import sys

from neurocodes.data.taste import load_taste_session
from neurocodes.taste import CALCIUM_EPOCHS, response_threshold_sweep

TESTS = ("W1+W2", "composite", "composite-lower")


def summarise(rows):
    out = {}
    for stim in (False, True):
        sel = [r for r in rows if r["stim"] == stim and r.get("tests")]
        n2 = sum(r["n_type2"] for r in sel)
        res = {}
        for name in TESTS:
            k = len(sel[0]["thetas"])
            per = []
            for t in range(k):
                acc = sum(r["tests"][name]["per_threshold"][t]["accepted"] for r in sel)
                cor = sum(r["tests"][name]["per_threshold"][t]["correct"] for r in sel)
                rec = sum(r["tests"][name]["per_threshold"][t]["type2_recovered"] for r in sel)
                per.append(dict(theta=sel[0]["thetas"][t], accepted=acc, correct=cor, type2_recovered=rec))
            ps = [r["tests"][name]["persistent"] for r in sel]
            res[name] = dict(
                per_threshold=per,
                persistent=dict(
                    accepted=sum(p["accepted"] for p in ps),
                    correct=sum(p["correct"] for p in ps),
                    type2_recovered=sum(p["type2_recovered"] for p in ps),
                ),
            )
        out["stim" if stim else "control"] = dict(sessions=len(sel), n_type2=n2, tests=res)
    return out


def main(data_dir, out_path="taste_composite.json"):
    rows = []
    for fn in sorted(glob.glob(os.path.join(data_dir, "*palatability*.nwb"))):
        s = load_taste_session(fn)
        for stim in (False, True):
            r = response_threshold_sweep(s, CALCIUM_EPOCHS["late"], stim=stim, tests=TESTS)
            rows.append(dict(file=os.path.basename(fn), group=s.group, stim=stim, **r))
        print(os.path.basename(fn), flush=True)
    summary = summarise(rows)
    with open(out_path, "w") as f:
        json.dump(dict(summary=summary, sessions=rows), f)
    for cond, v in summary.items():
        print(cond, "true containments:", v["n_type2"])
        for name, t in v["tests"].items():
            best = max(t["per_threshold"], key=lambda x: x["type2_recovered"])
            p = t["persistent"]
            print(
                f"  {name:16s} best θ={best['theta']}: {best['type2_recovered']} "
                f"({best['correct']}/{best['accepted']} correct); persistent {p['type2_recovered']} "
                f"({p['correct']}/{p['accepted']} correct)"
            )
    print("wrote", out_path)


if __name__ == "__main__":
    main(*sys.argv[1:])
