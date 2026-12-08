"""Adversarial computations for the independent review of docs/theory/loop-recovery.md (T1, P3).

Not run by CI (the name has no "check"). Review notes: research/reviews/2026-12-04-math-loop-recovery-review.md.

    python docs/theory/loop_review_adversarial.py              # R1-R4, a few seconds
    python docs/theory/loop_review_adversarial.py --mutations  # R5: sabotage the checks (about 2 min)

R1  spike-level dropout (each spike kept independently; a bin is active if one spike is kept) is NOT the
    bin-level dropout of P3: nu changes when bins can hold more than one spike and rates vary inside fields
R2  counterexample to the plain-language reading of P3: 70% spike dropout loses the loop of 5 head-direction cells
R3  nonstationary dropout (keep rates that change during the session) moves the lift
R4  graded (von Mises) tuning: the ring is recovered only on a range of r that depends on tuning width
R5  each mutation removes a hypothesis or breaks a step of loop_recovery_checks.py; a useful check prints FAIL
"""

import pathlib
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import numpy as np

from neurocodes.dimension import reduced_betti

F = frozenset
X = (np.arange(20000) + 0.5) / 20000  # uniform occupancy on the circle R/Z (grid integration)


def nu(S, s):
    s = list(s)
    q = S[:, s].prod(1).mean()
    e = np.mean([S[:, i].mean() * S[:, [j for j in s if j != i]].prod(1).mean() for i in s])
    return q / e


def betti_r(S, r, m=3):
    """Unreduced GF(2) Betti numbers (b0, b1) of the population complex Delta_r^{<=m}."""
    n = S.shape[1]
    faces = {F()} | {F([i]) for i in range(n)}
    for k in range(2, m + 1):
        for s in combinations(range(n), k):
            s = F(s)
            if all(s - {i} in faces for i in s) and nu(S, s) > r:
                faces.add(s)
    rb = reduced_betti(faces, max_degree=1)
    b = [rb.get(k, 0) for k in range(2)]
    b[0] += 1
    return tuple(b)


def von_mises(n, peak, kappa, base=0.0):
    """Expected spikes per bin of n head-direction cells with evenly spaced preferred directions."""
    c = np.arange(n) / n
    return peak * np.exp(kappa * (np.cos(2 * np.pi * (X[:, None] - c[None])) - 1)) + base


def adversarial():
    keep = 0.3
    print("R1 spike-level dropout, 8 cells, kappa 4, 70% of spikes dropped (Poisson counts per bin)")
    for peak in (0.05, 0.5, 2.0, 5.0):
        lam = von_mises(8, peak, 4.0)
        S0, S1, S2 = 1 - np.exp(-lam), 1 - np.exp(-keep * lam), keep * (1 - np.exp(-lam))
        parts = []
        for s in ((0, 1), (0, 2), (0, 1, 2)):
            a, b, c = nu(S0, s), nu(S1, s), nu(S2, s)
            parts.append(f"nu{''.join(map(str, s))} {a:.3f} -> spike {b:.3f} ({b / a - 1:+.1%}), bin-level {c:.3f}")
        print(f"   peak {peak} spikes/bin: " + "; ".join(parts))
    arc = (np.abs(((X[:, None] - np.arange(8)[None] / 8) + 0.5) % 1 - 0.5) < 0.15).astype(float)
    S0, S1 = 1 - np.exp(-3.0 * arc), 1 - np.exp(-3.0 * keep * arc)
    print(
        f"   step fields (3 spikes/bin inside, none outside): nu01 {nu(S0, (0, 1)):.4f} -> {nu(S1, (0, 1)):.4f}, "
        f"nu012 {nu(S0, (0, 1, 2)):.4f} -> {nu(S1, (0, 1, 2)):.4f} (unchanged: keep ratio constant on the support)"
    )

    print("R2 5 cells, kappa 8, peak 4 spikes/bin, r = 0.5, m = 3")
    lam = von_mises(5, 4.0, 8.0)
    S0, S1 = 1 - np.exp(-lam), 1 - np.exp(-keep * lam)
    print(
        f"   nu01 {nu(S0, (0, 1)):.3f} -> {nu(S1, (0, 1)):.3f}; Betti of Delta_r: no dropout {betti_r(S0, 0.5)}, "
        f"70% spike dropout {betti_r(S1, 0.5)}, 70% bin-level dropout {betti_r(keep * S0, 0.5)}"
    )

    print("R3 nonstationary dropout: two halves of the session, uniform occupancy, 8 arcs of length 0.3")
    for name, k0, k1 in (("opposite drift", (0.9, 0.3), (0.3, 0.9)), ("common drift", (0.9, 0.3), (0.9, 0.3))):
        q01 = 0.5 * (k0[0] * k1[0] + k0[1] * k1[1]) * (arc[:, 0] * arc[:, 1]).mean()
        p0, p1 = np.mean(k0) * arc[:, 0].mean(), np.mean(k1) * arc[:, 1].mean()
        base = (arc[:, 0] * arc[:, 1]).mean() / (arc[:, 0].mean() * arc[:, 1].mean())
        print(f"   {name} (cell 0 keeps {k0}, cell 1 keeps {k1} per half): lift01 {base:.3f} -> {q01 / (p0 * p1):.3f}")

    print("R4 graded tuning, 8 cells, peak 0.5 spikes/bin, baseline 0.01: Betti of Delta_r (m = 3) by r")
    for kappa in (2.0, 4.0, 8.0):
        S = 1 - np.exp(-von_mises(8, 0.5, kappa, 0.01))
        row = ", ".join(f"r={r}: {betti_r(S, r)}" for r in (0.1, 0.2, 0.3, 0.5, 0.7))
        print(f"   kappa {kappa}: {row}; nu03 {nu(S, (0, 3)):.3f}, nu04 {nu(S, (0, 4)):.3f}")


CHECKS = pathlib.Path(__file__).with_name("loop_recovery_checks.py")
MUTATIONS = {
    "K3: one keep variable shared by all cells": (
        "pz = np.prod(np.where(Zs == 1, keep, 1 - keep), axis=1)",
        "pz = np.where(Zs.sum(1) == n, 0.5, 0.0) + np.where(Zs.sum(1) == 0, 0.5, 0.0)",
    ),
    "K4: wrong reduction eps' = eps": (
        "B = Population(ind16 + (1 - ind16) * eps16 / (1 - dl16))",
        "B = Population(ind16 + (1 - ind16) * eps16)",
    ),
    "K1a: arcs up to 0.9 of the circle": ("L = rng.uniform(0.05, 0.5, n)", "L = rng.uniform(0.05, 0.9, n)"),
    "K1b: torus discs up to radius 0.45": ("rad = rng.uniform(0.1, 0.249, n)", "rad = rng.uniform(0.1, 0.45, n)"),
    "K1c: caps up to 140 degrees": ("th = rng.uniform(0.3, np.pi / 2 - 0.01, n)", "th = rng.uniform(0.3, 2.45, n)"),
    "K2a: ring arcs of length 0.7 (not a good cover)": ("ring_L = np.full(8, 0.3)", "ring_L = np.full(8, 0.7)"),
    "K6: max_size = 2 (skeleton too small for H_1)": (
        "est = estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=m)",
        "est = estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=2)",
    ),
    "K6: T = 300 bins": (
        "code = simulate(sampler, member, eps, dl, T, 1000 + k)",
        "code = simulate(sampler, member, eps, dl, 300, 1000 + k)",
    ),
    "K6: independence baseline (kappa) instead of nu": (
        "est = estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=m)",
        "est = estimate_complex(code, max_ratio=r, alpha=1e-3, max_size=m, baseline='independent')",
    ),
}


def _run(item):
    name, (old, new) = item
    src = CHECKS.read_text()
    assert src.count(old) == 1, name
    with tempfile.TemporaryDirectory() as d:
        p = pathlib.Path(d) / "mutant.py"
        p.write_text(src.replace(old, new))
        out = subprocess.run([sys.executable, str(p)], capture_output=True, text=True, timeout=1200).stdout
    return name, [line for line in out.splitlines() if line.startswith("[FAIL]")]


def mutations():
    print("R5 mutation test of loop_recovery_checks.py")
    with ProcessPoolExecutor(5) as ex:
        for name, fails in ex.map(_run, MUTATIONS.items()):
            print(f"   {name}: {len(fails)} FAIL" + (f"  (first: {fails[0][7:120]})" if fails else ""))


if __name__ == "__main__":
    if "--mutations" in sys.argv:
        mutations()
    else:
        adversarial()
