"""Pool laps across run epochs of one day (DANDI 001958): does recall rise with laps of the *same* cells?

DANDI 000044 has one session per rat, so its laps cannot be pooled beyond one
session.  DANDI 001958 (Lee et al., CC-BY-4.0) sorts CA1 units over a whole
day of 4-7 run epochs on a W-track, so the traversals of one route can be
pooled across epochs.  For each rat and route the script measures, with k of
the route's traversals drawn at random from all epochs:

* strict Type-1 / Type-2 recall of the plain Poisson relation test;
* strict Type-1 / Type-2 recall of W1's calibrated (thinned) test;
* recall and precision of W2's dropout-aware containment test.

Theorem T3 predicts that Type-1 recall keeps rising with k, and that the plain
test's Type-2 recall stays flat (the dropout barrier) while W2's does not.

Caveat: the run epochs differ in visual condition (light, dark, stimulation;
``processing/associated_files`` in each file), so fields need not be identical
across epochs.  Fields are measured from all traversals.

Usage::

    python examples/ca1_pooled_epochs.py --cache cache1958/ [--rats L14 L15] [--out results/ca1_pooled_epochs]
"""

from __future__ import annotations

import argparse
import json
import pickle
from pathlib import Path

from neurocodes.data.dandi import list_assets
from neurocodes.data.trajectories import grid_edges, load_trajectory_session, trajectory_laps
from neurocodes.pipeline import analyze_place_cells
from neurocodes.predictions import lap_subsample_containment, lap_subsample_recall

DANDISET = "001958"


def session(rat: str, cache: Path | None):
    f = cache / f"sub-{rat}.pkl" if cache else None
    if f is not None and f.exists():
        with open(f, "rb") as fh:
            return pickle.load(fh)  # noqa: S301 - our own cache
    # the dandiset also holds small per-object NWB files (added after 3 Dec 2026); the session is the largest
    nwbs = [a for a in list_assets(DANDISET) if a.path.startswith(f"sub-{rat}/") and a.path.endswith(".nwb")]
    asset = max(nwbs, key=lambda a: a.size)
    s = load_trajectory_session(asset.url, region="ca1")
    if f is not None:
        cache.mkdir(parents=True, exist_ok=True)
        with open(f, "wb") as fh:
            pickle.dump(s, fh)
    return s


def run_route(s, route: str, fractions, draws: int, thinned_draws: int) -> dict:
    t, xy = s.position["head_position"]
    laps = trajectory_laps(s, route)
    r = analyze_place_cells(s.spike_times, t, xy, laps, grid_edges(xy, 4.0))
    ks = sorted({max(5, round(f * len(laps))) for f in fractions})
    out = dict(route=route, n_laps=len(laps), n_cells=len(r.labels), ladder=ks)
    out["poisson"] = lap_subsample_recall(r, s.spike_times, t, xy, laps, ks, n_draws=draws)
    out["w2"] = lap_subsample_containment(r, s.spike_times, t, xy, laps, ks, n_draws=draws)
    r.params = dict(r.params, relation_test="thinned")
    out["thinned"] = lap_subsample_recall(r, s.spike_times, t, xy, laps, ks, n_draws=thinned_draws)
    return out


def show(rat: str, o: dict) -> None:
    print(f"{rat} {o['route']}: {o['n_cells']} cells, {o['n_laps']} traversals", flush=True)
    for p, th, w in zip(o["poisson"], o["thinned"], o["w2"]):
        f = lambda row, k: row[f"{k}_got"] / max(row[f"{k}_n"], 1)  # noqa: E731
        print(
            f"  k={p['n_laps']:4d}  poisson T1 {f(p, 'strict1'):.3f} T2 {f(p, 'strict2'):.3f} | "
            f"thinned T1 {f(th, 'strict1'):.3f} T2 {f(th, 'strict2'):.3f} | "
            f"W2 recall {w['recovered'] / max(w['n_true'], 1):.3f} "
            f"precision {w['recovered'] / max(w['n_accepted'], 1):.3f}",
            flush=True,
        )


def pool(out: Path) -> dict:
    """Pool counts over every rat and route in ``out`` at each share of laps (sums of got / sums of totals)."""
    res = [o for f in sorted(out.glob("L*.json")) for o in json.loads(f.read_text())]
    rows = {}
    for o in res:
        for i, frac in enumerate(("25%", "50%", "75%", "100%")):
            r = rows.setdefault(
                frac, dict.fromkeys(["p1", "p1n", "p2", "p2n", "t1", "t1n", "t2", "t2n", "w", "wn", "wa"], 0.0)
            )
            p, th, w = o["poisson"][i], o["thinned"][i], o["w2"][i]
            for key, row, k in (
                ("p1", p, "strict1"),
                ("p2", p, "strict2"),
                ("t1", th, "strict1"),
                ("t2", th, "strict2"),
            ):
                r[key] += row[f"{k}_got"]
                r[key + "n"] += row[f"{k}_n"]
            r["w"] += w["recovered"]
            r["wn"] += w["n_true"]
            r["wa"] += w["n_accepted"]
    table = {
        frac: dict(
            poisson_type1=r["p1"] / r["p1n"],
            poisson_type2=r["p2"] / r["p2n"],
            thinned_type1=r["t1"] / r["t1n"],
            thinned_type2=r["t2"] / r["t2n"],
            w2_recall=r["w"] / r["wn"],
            w2_precision=r["w"] / r["wa"],
        )
        for frac, r in rows.items()
    }
    return dict(n_runs=len(res), n_cells=sum(o["n_cells"] for o in res), pooled=table)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=None)
    ap.add_argument("--rats", nargs="+", default=["L12", "L14", "L15", "L19"])
    ap.add_argument(
        "--routes", nargs="+", default=["center_to_left", "left_to_center", "center_to_right", "right_to_center"]
    )
    ap.add_argument("--fractions", nargs="+", type=float, default=[0.25, 0.5, 0.75, 1.0])
    ap.add_argument("--draws", type=int, default=3)
    ap.add_argument("--thinned-draws", type=int, default=1)
    ap.add_argument("--out", type=Path, default=Path("results/ca1_pooled_epochs"))
    ap.add_argument("--pool", action="store_true", help="only pool the per-rat results already in --out")
    a = ap.parse_args()
    if a.pool:
        print(json.dumps(pool(a.out), indent=1))
        return
    a.out.mkdir(parents=True, exist_ok=True)
    for rat in a.rats:
        s = session(rat, a.cache)
        res = []
        for route in a.routes:
            o = run_route(s, route, a.fractions, a.draws, a.thinned_draws)
            show(rat, o)
            res.append(o)
            (a.out / f"{rat}.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
