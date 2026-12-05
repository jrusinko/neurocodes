"""W4's convexity certificates on real CA1 data (DANDI 000044, 1.6 m track).

The script runs ``certify_convexity`` on all cells of each direction-run
(whole sessions: hundreds of obstructions with large links), and on *local
stars*: each cell whose measured field has two or more
components (the only way a 1-D place code can be non-convex) together with
the (up to 6) cells whose fields overlap most with its span; and, as a
control, as many randomly chosen single-field cells with their neighbours.

For every star it runs the whole chain of :func:`neurocodes.convexity.certify_convexity`
(time split, W1's thinned relation tests, cross-fitted rate bounds, the
automatic resolution m0) and records each obstruction's verdict, m_bar,
gamma_lower and the rate bounds.

Usage::

    python examples/ca1_certify_convexity.py --cache cache/ [--out results/ca1_certify_convexity.json]

``--no-prune`` turns off Proposition J's pruning (the configuration of PR #35,
before pruning existed), so that obstructions and their estimated noise floors
are reported even when pruning would keep only the empty word.
``--stars-only`` skips the whole-session runs.
"""

from __future__ import annotations

import argparse
import collections
import json
import pickle
from pathlib import Path

import numpy as np

from neurocodes.convexity import certify_convexity
from neurocodes.data.dandi import list_assets
from neurocodes.data.nwb import load_session
from neurocodes.pipeline import analyze_place_cells
from neurocodes.predictions import track_data


def components(b: np.ndarray) -> list[tuple[int, int]]:
    d = np.diff(np.r_[0, b.astype(int), 0])
    return list(zip(np.where(d == 1)[0], np.where(d == -1)[0]))


def neighbours(fields: np.ndarray, i: int, k: int = 6) -> list[int]:
    """The ``k`` cells whose fields overlap most with the span of cell ``i``'s field (2 bins of slack)."""
    rs = components(fields[i])
    span = np.zeros(fields.shape[1], dtype=bool)
    span[max(0, rs[0][0] - 2) : rs[-1][1] + 2] = True
    ov = [(int((fields[j] & span).sum()), j) for j in range(len(fields)) if j != i and (fields[j] & span).any()]
    return [j for _, j in sorted(ov, reverse=True)[:k]]


def sessions(cache: Path | None):
    for asset in list_assets("000044"):
        f = cache / (Path(asset.path).stem + ".pkl") if cache else None
        if f is not None and f.exists():
            with open(f, "rb") as fh:
                s = pickle.load(fh)  # noqa: S301 - our own cache
        else:
            s = load_session(asset.url)
        ok = "1.6m Linear Maze" in s.description and "trials" in s.intervals and "linearized_position" in s.position
        if ok:
            yield Path(asset.path).stem.split("_ses-")[1].split("_")[0], s


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=Path("results/ca1_certify_convexity.json"))
    ap.add_argument("--no-prune", action="store_true", help="certify without pruning unsupported words")
    ap.add_argument("--stars-only", action="store_true", help="skip whole direction-runs")
    a = ap.parse_args()
    prune = not a.no_prune
    out = []
    for name, s in sessions(a.cache):
        t, x = s.position["linearized_position"]
        length = float(np.nanmax(x))
        edges = [np.linspace(0, length, int(round(length / 0.05)) + 1)]
        spikes = [s.spike_times[i] for i in s.units_where("cell_type", "pyramidal cell")]
        tr = s.intervals["trials"]
        for d in sorted(tr["direction"].unique()):
            laps = [(u, v) for u, v, dd in zip(tr.start_time, tr.stop_time, tr.direction) if dd == d]
            r = analyze_place_cells(spikes, t, x, laps, edges, relation_test="thinned")
            if len(r.labels) < 2:
                continue
            data = track_data(r, spikes, t, x, laps)
            F = data.fields
            row = dict(run=f"{name} {d}", kind="whole", n_cells=len(F))
            try:
                if a.stars_only:
                    raise ValueError("skipped (--stars-only)")
                rep = certify_convexity(data.active, data.pos[:, 0], edges, segments=data.lap, prune=prune)
                c = rep.certificates
                out.append(
                    dict(
                        row,
                        n_relations=len(rep.relations),
                        n_obstructions=len(rep.obstructions),
                        status=dict(collections.Counter(o.status for o in rep.obstructions)),
                        verdicts=[x.verdict for x in c],
                        noise_floor=[x.noise_floor for x in c],
                        certifiable=[bool(x.certifiable) for x in c],
                        m_bar=[x.m_bar for x in c],
                        m0=c[0].resolution if c else None,
                        n_pruned=len(rep.pruned),
                        false_positive=rep.false_positive.tolist(),
                        dropout=rep.dropout.tolist(),
                    )
                )
            except ValueError as e:
                out.append(dict(row, error=str(e)))
            two = [i for i in range(len(F)) if len(components(F[i])) >= 2]
            one = [i for i in range(len(F)) if len(components(F[i])) == 1]
            rng = np.random.default_rng(0)
            ctrl = [int(i) for i in rng.choice(one, size=min(len(one), len(two)), replace=False)] if one else []
            for kind, cells in (("two-field", two), ("one-field", ctrl)):
                for i in cells:
                    sub = [i, *neighbours(F, i)]
                    row = dict(run=f"{name} {d}", kind=kind, cell=int(r.labels[i]), n_cells=len(sub))
                    try:
                        rep = certify_convexity(
                            data.active[:, sub], data.pos[:, 0], edges, segments=data.lap, prune=prune
                        )
                    except ValueError as e:
                        out.append(dict(row, error=str(e)))
                        continue
                    c = rep.certificates
                    out.append(
                        dict(
                            row,
                            n_relations=len(rep.relations),
                            n_obstructions=len(rep.obstructions),
                            verdicts=[x.verdict for x in c],
                            noise_floor=[x.noise_floor for x in c],
                            certifiable=[bool(x.certifiable) for x in c],
                            # observed share of holdout bins in the star's facet regions (no noise correction)
                            facet_share=[sum(n for _, n, _ in x.span_bounds) / x.T if x.T else None for x in c],
                            n_pruned=len(rep.pruned),
                            m_bar=[x.m_bar for x in c],
                            gamma_lower=[x.gamma_lower for x in c],
                            m0=c[0].resolution if c else None,
                            T_holdout=c[0].T if c else None,
                            false_positive=rep.false_positive.tolist(),
                            dropout=rep.dropout.tolist(),
                        )
                    )
            print(f"{name} {d}: {len(two)} two-field cells", flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out, indent=1, default=float))
    ok = [row for row in out if "verdicts" in row]
    dlt = np.concatenate([row["dropout"] for row in ok])
    eps = np.concatenate([row["false_positive"] for row in ok])
    for kind in ("whole", "two-field", "one-field"):
        rows = [row for row in ok if row["kind"] == kind]
        v = collections.Counter(x for row in rows for x in row["verdicts"])
        mb = [m for row in rows for m in row["m_bar"]]
        nf = np.array([m for row in rows for m in row["noise_floor"]], dtype=float)
        cert = sum(x for row in rows for x in row["certifiable"])
        print(
            f"{kind}: {len(rows)} codes, {sum(1 for row in rows if row['n_obstructions'])} with obstructions, "
            f"verdicts {dict(v)}, m_bar < 1 in {sum(m < 1 for m in mb)}, certifiable {cert}, "
            f"noise floor quartiles {np.round(np.nanpercentile(nf, [25, 50, 75]), 3) if len(nf) else None}, "
            f"relations (median) {np.median([row['n_relations'] for row in rows]):.0f}, "
            f"pruned (median) {np.median([row['n_pruned'] for row in rows]):.0f}"
        )
    stars = [row for row in ok if row["kind"] != "whole"]
    ratio_m0 = [f / row["m0"] for row in stars if row["m0"] for f in row["noise_floor"]]
    ratio_mu = [f / s for row in stars for f, s in zip(row["noise_floor"], row["facet_share"]) if s]
    for label, v in (("noise floor / m0", ratio_m0), ("noise floor / facet share", ratio_mu)):
        q = np.round(np.nanpercentile(v, [25, 50, 75]), 3) if v else None
        print(f"stars: {label} quartiles {q} (n = {len(v)})")
    print("dropout bound quartiles", np.round(np.percentile(dlt, [25, 50, 75]), 2))
    print("false-positive bound quartiles", np.round(np.percentile(eps, [25, 50, 75]), 3))


if __name__ == "__main__":
    main()
