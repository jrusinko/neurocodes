"""Numerical checks for docs/theory/ring-or-arc.md (ring or horseshoe: Theorem G and its corollaries).

Run: python docs/theory/ring_or_arc_checks.py   (about 20 seconds)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS (or SOME FAILED, exit code 1).

Every check compares a statement of the note with an independent exact computation
(:func:`neurocodes.ring_gap.gap_nerve`: membership at every endpoint and every midpoint between consecutive
endpoints, which decides every intersection of finitely many arcs exactly).  Controls (marked "control")
remove a hypothesis and check that the statement then fails, so that a pass is informative.

G1  Theorem G on random covers of the circle by arcs of length <= 1/2 with a random closed gap:
    beta = (1, 1) iff some arc contains the gap, else beta_1 = 0 (and beta_0 = 1)
G2  Corollary G1: a gap shorter than every nonempty intersection leaves the nerve unchanged
G3  Corollary G2: a gap at least as long as every arc leaves no loop
G4  Proposition A: open intervals of a line (an arc code, a helix) never give a loop
G5  control: with arcs longer than 1/2 (L1 fails) Theorem G's "if" direction fails on some cover
G6  the transition on simulated cells (ring_gap.simulate_gap): ring and small gap keep the loop, gap wider
    than every field and arc code lose it
G7  the bridge in simulated stimulus gaps is made by the cells that prefer directions inside the gap (Theorem
    G's straddlers): with them the loop survives gaps wider than the 30%-level fields; without them it does not
"""

import sys

import numpy as np

from neurocodes.ring_gap import gap_nerve, straddlers

ok = True
rng = np.random.default_rng(20261208)


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}", flush=True)


def covers_circle(a, L):
    """Do the open arcs (a_i, a_i + L_i) cover R/Z?  (exact: test endpoints and midpoints)"""
    res = gap_nerve(a, L, 0.0, -1.0, max_size=1)
    return res["covers_visited"]


def random_cover(n, lmax, lmin=0.05):
    for _ in range(1000):
        a = rng.uniform(0, 1, n)
        L = rng.uniform(lmin, lmax, n)
        if covers_circle(a, L):
            return a, L
    return None


# ------------------------------------------------------------------ G1 Theorem G
counts = {"loop, straddler": 0, "no loop, no straddler": 0, "violations": 0}
for _ in range(1500):
    cov = random_cover(int(rng.integers(3, 12)), 0.5)
    if cov is None:
        continue
    a, L = cov
    g = float(rng.choice([rng.uniform(0, 0.04), rng.uniform(0, 0.5)]))
    c = float(rng.uniform(0, 1))
    res = gap_nerve(a, L, c, g)
    s = straddlers(a, L, c, g)
    if s and tuple(res["betti"]) == (1, 1):
        counts["loop, straddler"] += 1
    elif not s and tuple(res["betti"]) == (1, 0):
        counts["no loop, no straddler"] += 1
    else:
        counts["violations"] += 1
report("G1 Theorem G (arcs <= 1/2)", counts["violations"] == 0 and min(counts.values()) >= 0, str(counts))
report("G1 both cases occur", counts["loop, straddler"] > 100 and counts["no loop, no straddler"] > 100, str(counts))

# ------------------------------------------------------------------ G2 small gaps change nothing
same = tried = 0
for _ in range(400):
    cov = random_cover(int(rng.integers(3, 10)), 0.5)
    if cov is None:
        continue
    a, L = cov
    full = gap_nerve(a, L, 0.0, -1.0)
    # delta: shortest nonempty intersection among faces of size <= 3 (arcs <= 1/2: intersections are arcs)
    pts = np.linspace(0, 1, 20001)[:-1]
    M = np.array([(np.mod(pts - a[i], 1) > 0) & (np.mod(pts - a[i], 1) < L[i]) for i in range(len(a))])
    lens = [np.logical_and.reduce(M[list(f)]).mean() for f in full["faces"] if f]
    delta = min(x for x in lens if x > 0)
    g = 0.9 * delta - 1e-4
    if g <= 0:
        continue
    tried += 1
    res = gap_nerve(a, L, float(rng.uniform(0, 1)), g)
    same += res["faces"] == full["faces"]
report("G2 gap < delta keeps the nerve", same == tried and tried > 100, f"{same} of {tried} nerves unchanged")

# ------------------------------------------------------------------ G3 long gaps leave no loop
lost = tried = 0
for _ in range(400):
    cov = random_cover(int(rng.integers(3, 12)), 0.5)
    if cov is None:
        continue
    a, L = cov
    g = float(L.max()) + float(rng.uniform(0, 0.2))
    if g >= 0.95:
        continue
    tried += 1
    lost += gap_nerve(a, L, float(rng.uniform(0, 1)), g)["betti"][1] == 0
report("G3 gap >= longest arc: no loop", lost == tried and tried > 100, f"{lost} of {tried} without a loop")

# ------------------------------------------------------------------ G4 intervals of a line (arc code, helix)
# an interval (s, s + l) of the line [0, 0.8] is the arc (s, s + l) of R/Z with the gap [0.8, 1] removed,
# when no interval reaches past 0.8: Proposition A
loops = tried = 0
for _ in range(400):
    n = int(rng.integers(3, 14))
    s = rng.uniform(0, 0.7, n)
    lengths = np.minimum(rng.uniform(0.02, 0.4, n), 0.8 - s)
    res = gap_nerve(s, lengths, 0.8, 0.2 - 1e-9)
    tried += 1
    loops += res["betti"][1] > 0
report("G4 intervals of a line: no loop", loops == 0 and tried > 100, f"{loops} loops in {tried} interval families")

# ------------------------------------------------------------------ G5 control: arcs longer than 1/2
bad = tried = 0
example = None
for _ in range(3000):
    cov = random_cover(int(rng.integers(2, 6)), 0.95, lmin=0.3)
    if cov is None:
        continue
    a, L = cov
    g = float(rng.uniform(0.01, 0.3))
    c = float(rng.uniform(0, 1))
    s = straddlers(a, L, c, g)
    if not s:
        continue
    tried += 1
    res = gap_nerve(a, L, c, g)
    if tuple(res["betti"]) != (1, 1):
        bad += 1
        example = example or (np.round(a, 3).tolist(), np.round(L, 3).tolist(), round(c, 3), round(g, 3), res["betti"])
report("G5 control: some cover with arcs > 1/2 and a straddler has no single loop", bad > 0,
       f"{bad} of {tried}; e.g. starts, lengths, gap start, gap length, Betti = {example}")  # fmt: skip

# ------------------------------------------------------------------ G6 simulated cells
from neurocodes.ring import RING_DEFAULTS, RING_RATIOS, betti_curve, ring_code  # noqa: E402
from neurocodes.ring_gap import loop_detected, simulate_gap  # noqa: E402

p = dict(RING_DEFAULTS)
want = {("ring", 0): True, ("stimulus_gap", 20): True, ("stimulus_gap", 180): False, ("neural_arc", 30): False,
        ("helix", 0): False}  # fmt: skip
got = {}
for model, gap in want:
    rec = simulate_gap(model, gap, n_cells=20, duration=900.0, seed=3)
    A = ring_code(rec, p).active
    got[(model, gap)] = loop_detected(betti_curve(A[:, A.any(axis=0)], RING_RATIOS))
report("G6 simulated transition", got == want, ", ".join(f"{m} {g}°: loop={v}" for (m, g), v in got.items()))

# ------------------------------------------------------------------ G7 who bridges a stimulus gap
with_gap_cells, without = [], []
for kappa, gap in ((4.0, 120), (8.0, 90)):
    for seed in (0, 1):
        rec = simulate_gap("stimulus_gap", gap, n_cells=20, duration=1800.0, kappa=kappa, seed=seed)
        A = ring_code(rec, p).active
        inside = np.array(rec.meta["preferred"]) > 2 * np.pi - np.radians(gap)
        with_gap_cells.append(loop_detected(betti_curve(A[:, A.any(axis=0)], RING_RATIOS)))
        B = A[:, ~inside]
        without.append(loop_detected(betti_curve(B[:, B.any(axis=0)], RING_RATIOS)))
report("G7 gap-preferring cells make the bridge", all(with_gap_cells) and not any(without),
       f"loop with them {sum(with_gap_cells)}/4, without them {sum(without)}/4 (k=4 120°, k=8 90°)")  # fmt: skip

print("ALL PASS" if ok else "SOME FAILED")
sys.exit(0 if ok else 1)
