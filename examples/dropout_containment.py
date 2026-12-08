"""Dropout-aware containment test (workstream W2): simulations and DANDI 000044.

Compares the plain relation test with the dropout-aware containment test of
:mod:`neurocodes.dropout` on pairwise containments ``U_i ⊆ U_j`` of place
fields.

1. Simulated place cells with lap-to-lap dropout (independent or shared
   across cells): recall of the true containments, precision, and how well the
   corrected ratio tracks the fields' noise-free ratio.
2. The CA1 sessions of DANDI 000044 (same selection as
   ``place_cells_dandi_000044.py``).

Usage::

    python examples/dropout_containment.py --sim            # about a minute
    python examples/dropout_containment.py --dandi          # streams 5 sessions
    python examples/dropout_containment.py --calibration    # exact paired test, about 3 minutes

3. ``--calibration``: type-I error of the exact lap-paired test
   (``paired_exact_test``, note Section 8.5) for a true containment when *j*'s
   within-lap dropout varies smoothly inside each zone, with CA1-like profiles.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from neurocodes.pipeline import analyze_place_cells, dropout_containment
from neurocodes.simulate import simulate_linear_track

KEYS = [
    "n_true_containments",
    "plain_recall",
    "dropout_recall",
    "dropout_certified_recall",
    "dropout_precision",
    "dropout_precision_near",
    "kappa_corr",
    "kappa_raw_corr",
    "median_delta",
    "median_skip",
    "median_eta",
    "median_eta_min",
    "median_eta_max",
    "median_asymmetry",
    "share_symmetric",
    "median_skew",
]


def simulations(n_seeds: int = 5) -> list[dict]:
    rows = []
    for lap, shared in [(0.0, 0.0), (0.15, 0.0), (0.3, 0.0), (0.5, 0.0), (0.0, 0.3), (0.3, 0.3)]:
        for conditional, robust in ((True, False), (False, False), (True, True), (True, "edge"), (True, "auto")):
            reps = []
            for seed in range(n_seeds):
                s = simulate_linear_track(
                    n_cells=12, n_laps=60, seed=seed, lap_dropout=lap, shared_dropout=shared, noise_rate=0.25
                )
                edges = [np.linspace(0, 1.6, 33)]
                for d in (0, 1):
                    laps = s.laps[d::2]
                    r = analyze_place_cells(s.spike_times, s.times, s.positions, laps, edges)
                    _, rep = dropout_containment(
                        r, s.spike_times, s.times, s.positions, laps, conditional=conditional, robust=robust,
                        paired=robust == "auto",
                    )
                    reps.append(rep)
            row = dict(lap_dropout=lap, shared_dropout=shared, conditional=conditional, robust=robust)
            keys = KEYS + [k for k in reps[0] if k.startswith("paired_")]
            row.update({k: float(np.nanmean([x[k] for x in reps])) for k in keys})
            rows.append(row)
            print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items()})
    return rows


def dandi() -> list[dict]:
    from neurocodes.data.dandi import list_assets
    from neurocodes.data.nwb import load_session

    rows = []
    for asset in list_assets("000044"):
        s = load_session(asset.url)
        if "linearized_position" not in s.position or "trials" not in s.intervals:
            continue
        trials = s.intervals["trials"]
        if "direction" not in trials:
            continue
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        pyr = s.units_where("cell_type", "pyramidal cell")
        spikes = [s.spike_times[i] for i in pyr]
        for direction in sorted(trials["direction"].unique()):
            laps = [(a, b) for a, b, d in zip(trials.start_time, trials.stop_time, trials.direction) if d == direction]
            r = analyze_place_cells(spikes, t, x, laps, edges)
            if len(r.labels) < 2:
                continue
            modes = [("activity", False), ("field", False)] + [("activity", m) for m in (True, "edge", "auto")]
            for ref, robust in modes:
                paired = ref == "activity" and robust == "auto"  # exact paired tests once per run
                table, rep = dropout_containment(r, spikes, t, x, laps, reference=ref, robust=robust, paired=paired)
                row = dict(session=Path(asset.path).stem.split("_ses-")[1].split("_")[0], direction=direction)
                row.update(reference=ref, robust=robust, n_cells=len(r.labels), n_laps=len(laps), **rep)
                rows.append(row)
                print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items()})
    return rows


def calibration(n_rep: int = 200, alpha: float = 0.05) -> list[dict]:
    """Rejection rate of a true containment by ``paired_exact_test`` (zone-stratified) at level ``alpha``.

    1 cm bins on a 200 cm track; *j*'s field is 50 cm long with within-lap
    dropout ``eta0 + (eta1 - eta0) u^2`` (u = distance from the centre / 25 cm),
    plus independent lap dropout 0.5; *i* is a 10 cm field inside it, at *j*'s
    edge (worst case) or centre.  Zones of ``zone_cm`` cm.
    """
    from neurocodes.dropout import paired_exact_test, simulate_passes

    G, c, L, m = 200, 100, 25, 10
    xs = np.arange(G)
    u = np.abs(xs + 0.5 - c) / L
    fj = u <= 1
    rows = []
    for eta0, eta1 in ((0.2, 0.55), (0.1, 0.8)):
        dl = np.zeros((2, G))
        dl[1] = np.where(fj, eta0 + (eta1 - eta0) * u**2, 0)
        for zone_cm in (2, 5, 10):
            for laps in (30, 60, 120):
                for place, lo in (("edge", c + L - m), ("centre", c - m // 2)):
                    fi = (xs >= lo) & (xs < lo + m)
                    z = np.tile(xs // zone_cm, laps)
                    rej = 0
                    for seed in range(n_rep):
                        a, r, g = simulate_passes(
                            np.array([fi, fj]), n_passes=laps, delta=dl, lap_dropout=0.5, seed=seed
                        )
                        rej += bool(paired_exact_test(a, r, g, alpha=alpha, zones=z).violated()[0, 1])
                    row = dict(eta0=eta0, eta1=eta1, zone_cm=zone_cm, laps=laps, place=place,
                               alpha=alpha, n_rep=n_rep, reject_rate=rej / n_rep)
                    rows.append(row)
                    print(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim", action="store_true")
    ap.add_argument("--dandi", action="store_true")
    ap.add_argument("--calibration", action="store_true")
    ap.add_argument("--out", default="results/dropout")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.sim:
        (out / "simulations.json").write_text(json.dumps(simulations(), indent=1))
    if a.dandi:
        (out / "dandi_000044.json").write_text(json.dumps(dandi(), indent=1))
    if a.calibration:
        (out / "paired_calibration.json").write_text(json.dumps(calibration(), indent=1))


if __name__ == "__main__":
    main()
