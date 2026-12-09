"""Replication checks for the mixture-axis interval result of results/taste.md section 8 (W7).

Usage::

    python examples/taste_mixture_replication.py DATA_DIR [OUT.json]

``DATA_DIR`` holds the ``mixture`` NWB files of DANDI 002009.  The hypothesis
being replicated, fixed before this run: along the sucrose share axis
10:90 < 35:65 < 65:35 < 90:10, taste fields in LC-stimulation trials are
intervals more often than under relabelled stimuli (column-permutation test,
theory note P4d), and in control trials they are not.  Three splits, each
fixed in advance:

* **Session type.** Phasic-stimulation sessions vs tonic-stimulation sessions
  (independent sessions; the stimulation protocol differs).
* **Trial halves.** Within each session and condition, the first and the
  second half of each tastant's trials in time order (6 + 6 trials); fields are
  measured on each half separately (one-sided sign-flip p <= 0.05, uncorrected:
  with 6 trials BH-FDR finds nothing).
* **Matched control.** The same halves in control trials, so stimulation and
  control are compared at equal trial counts.

Fields use the calcium-early (0.5-1.0 s) and calcium-late (1.0-2.5 s) epochs, as
in ``taste_graded_axis.py``.  ``docs/results/taste.md`` section 9 summarises the output.
"""

from __future__ import annotations

import glob
import json
import os
import re
import sys

import numpy as np

from neurocodes.boolean import order_permutation_null
from neurocodes.data.taste import load_taste_session
from neurocodes.taste import BASELINE, CALCIUM_EPOCHS, benjamini_hochberg, sign_flip_pvalues, trial_responses


def axis_order(tastes):
    key = [float(re.findall(r"(\d+):(\d+)", t)[0][0]) for t in tastes]  # sucrose share
    return list(np.argsort(key))


def fields(session, window, trials, q=0.05, p_max=None):
    """Taste-field matrix (responsive neurons x tastes) from the trials in mask ``trials``.

    BH-FDR ``q`` across the session's neuron x taste tests, or, with ``p_max``,
    uncorrected one-sided sign-flip p <= ``p_max`` (used for 6-trial halves, where
    the smallest attainable p is 1/64 and BH finds nothing).
    """
    d = trial_responses(session, window, BASELINE)
    m = len(session.tastes)
    P = np.ones((session.n_neurons, m))
    E = np.zeros((session.n_neurons, m))
    for k, t in enumerate(session.tastes):
        sel = trials & (session.tastant == t)
        P[:, k] = sign_flip_pvalues(d[sel])
        E[:, k] = d[sel].mean(axis=0)
    M = (benjamini_hochberg(P, q) if p_max is None else P <= p_max) & (E > 0)
    return M[M.any(axis=1)]


def halves(session, stim):
    """Masks of the first and second half (time order) of each tastant's trials in condition ``stim``."""
    first = np.zeros(session.n_trials, dtype=bool)
    for t in session.tastes:
        idx = np.flatnonzero(session.trials(stim=stim, taste=t))
        idx = idx[np.argsort(session.trial_within_tastant[idx], kind="stable")]
        first[idx[: len(idx) // 2]] = True
    cond = session.trials(stim=stim)
    return first & cond, ~first & cond


def test(Ms):
    r = order_permutation_null(Ms, [[0, 1, 2, 3]] * len(Ms))
    return dict(
        sessions=len(Ms),
        responsive=int(sum(len(M) for M in Ms)),
        violations=r["violations"],
        expected=r["expected"],
        p_value=r["p_value"],
        sessions_best=sum(x["violations"] == x["best"] for x in r["sessions"]),
    )


def main(data_dir, out_path="taste_mixture_replication.json"):
    mats: dict = {}
    for fn in sorted(glob.glob(os.path.join(data_dir, "*mixture*.nwb"))):
        s = load_taste_session(fn)
        order = axis_order(s.tastes)
        protocol = "phasic" if "phasic" in s.session_id else "tonic"
        for stim in (False, True):
            cond = "stim" if stim else "control"
            h1, h2 = halves(s, stim)
            for ep in ("early", "late"):
                w = CALCIUM_EPOCHS[ep]
                full = fields(s, w, s.trials(stim=stim))[:, order]
                mats.setdefault((cond, ep, protocol, "all trials"), []).append(full)
                for name, h in (("first half", h1), ("second half", h2)):
                    mats.setdefault((cond, ep, "all sessions", name), []).append(fields(s, w, h, p_max=0.05)[:, order])
        print(os.path.basename(fn), flush=True)
    rows = []
    for (cond, ep, sessions, trials), Ms in sorted(mats.items()):
        rows.append(dict(condition=cond, epoch=ep, sessions_used=sessions, trials=trials, **test(Ms)))
    with open(out_path, "w") as f:
        json.dump(rows, f, indent=1)
    for r in rows:
        print(
            f"{r['condition']:7s} {r['epoch']:5s} {r['sessions_used']:12s} {r['trials']:11s} "
            f"n={r['sessions']:2d} resp={r['responsive']:4d} V={r['violations']:3d} E={r['expected']:6.1f} "
            f"p={r['p_value']:.3g} best in {r['sessions_best']}"
        )
    print("wrote", out_path)


if __name__ == "__main__":
    main(*sys.argv[1:])
