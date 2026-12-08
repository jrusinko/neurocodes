"""Single-trial taste relations across activity thresholds, with W1, W2 and the combined test.

Usage::

    python examples/taste_threshold_sweep.py DATA_DIR [OUT.json]

``DATA_DIR`` holds the palatability NWB files of DANDI 002009 (see
``taste_dandi_002009.py``).  For every session, calcium-late epoch, control
and stimulation trials, this runs :func:`neurocodes.taste.response_threshold_sweep`
(about 15 minutes in all).  ``docs/results/taste.md`` section 6 summarises the output.
"""

from __future__ import annotations

import glob
import json
import os
import sys

from neurocodes.data.taste import load_taste_session
from neurocodes.taste import CALCIUM_EPOCHS, response_threshold_sweep


def main(data_dir, out_path="taste_sweep.json"):
    rows = []
    for fn in sorted(glob.glob(os.path.join(data_dir, "*palatability*.nwb"))):
        s = load_taste_session(fn)
        for stim in (False, True):
            r = response_threshold_sweep(s, CALCIUM_EPOCHS["late"], stim=stim)
            rows.append(dict(file=os.path.basename(fn), group=s.group, stim=stim, **r))
        print(os.path.basename(fn), flush=True)
    with open(out_path, "w") as f:
        json.dump(rows, f)
    print("wrote", out_path)


if __name__ == "__main__":
    main(*sys.argv[1:])
