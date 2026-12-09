"""Numerical checks for docs/theory/calibration.md (Theorems 10-17 and the method comparison).

Run: python docs/theory/calibration_checks.py          (about a minute; used in CI)
     python docs/theory/calibration_checks.py --full   (the numbers quoted in the note; ~10 minutes)
Each check prints PASS/FAIL (or [info] for tables) with the numbers compared.
"""

import math
import sys

import numpy as np

from neurocodes.calibrated import (
    _poisson_p,
    loo_expected,
    loo_p,
    _segments_mask,
    autocorrelation_times,
    episode_counts,
    hyper_cdf,
    relation_tests,
    shift_p,
    thinned_p,
)

FULL = "--full" in sys.argv
rng = np.random.default_rng(7)
ok = True


def report(good, text):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {text}")


def lchoose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hyper_pmf(T, K, n):
    """pmf of |S cap B| for a uniform n-subset S of [T] and a fixed K-subset B."""
    out = np.zeros(min(K, n) + 1)
    for k in range(max(0, n + K - T), min(K, n) + 1):
        out[k] = math.exp(lchoose(K, k) + lchoose(T - K, n - k) - lchoose(T, n))
    return out


def poisson_cdf(k, lam):
    return sum(math.exp(i * math.log(lam) - lam - math.lgamma(i + 1)) for i in range(k + 1))


# --- Check 1 (Theorem 10): conditional law of O vs Poisson(E-hat) on k <= E-hat - 1 ----------
# Given the margins, O = |S_1 cap ... cap S_d| for independent uniform subsets of sizes n_i.
def intersection_law(T, sizes):
    dist = np.zeros(T + 1)
    dist[sizes[0]] = 1.0
    for n in sizes[1:]:
        new = np.zeros(T + 1)
        for M, w in enumerate(dist):
            if w > 0:
                h = hyper_pmf(T, M, n)
                new[: len(h)] += w * h
        dist = new
    return dist


worst, cases, nonreal, rooted = 0.0, 0, 0, 0
Tmax2, Tmax3 = (60, 30) if FULL else (36, 16)
for d, Tmax in ((2, Tmax2), (3, Tmax3)):
    for T in range(2, Tmax + 1):
        for sizes in (
            [(a, b) for a in range(1, T) for b in range(a, T)]
            if d == 2
            else [(a, b, c) for a in range(1, T) for b in range(a, T) for c in range(b, T)]
        ):
            dist = intersection_law(T, sizes)
            lam = T * math.prod(s / T for s in sizes)
            mean = float(np.dot(np.arange(T + 1), dist))
            assert abs(mean - lam) < 1e-9 * max(1, lam)  # E[O | margins] = E-hat exactly
            cdf = np.cumsum(dist)
            for k in range(0, int(math.floor(lam - 1)) + 1):
                cases += 1
                worst = max(worst, cdf[k] / poisson_cdf(k, lam))
            if d == 3 and T <= 14:
                c = np.trim_zeros(dist, "f")
                c = np.trim_zeros(c, "b")
                if len(c) > 1:
                    rooted += 1
                    roots = np.roots(c[::-1])
                    if np.max(np.abs(roots.imag)) > 1e-6 * max(1.0, np.max(np.abs(roots))):
                        nonreal += 1
report(worst <= 1 + 1e-9, f"check1 P(O<=k | margins) <= P(Poisson(E)<=k) for all k<=E-1: max ratio {worst:.4f} over {cases} cases")
report(nonreal == 0, f"check1 conditional pgf of a triple intersection is real-rooted ({rooted} laws, {nonreal} with complex roots)")


# --- Models -----------------------------------------------------------------------------------
def markov(T, n, p_on, dwell):
    """n independent two-state chains with stationary P(on)=p_on and mean on-dwell `dwell` bins."""
    a_off = 1 / dwell
    a_on = a_off * p_on / (1 - p_on)
    st = rng.random(n) < p_on
    out = np.empty((T, n), dtype=bool)
    u = rng.random((T, n))
    for t in range(T):
        out[t] = st
        st = np.where(st, u[t] >= a_off, u[t] < a_on)
    return out


FIELDS = [(0.10, 0.30), (0.50, 0.70), (0.15, 0.25), (0.60, 0.95)]


def track(laps, fields=FIELDS, delta=0.1, eps=0.01, fp_dwell=3):
    """Laps of 60-100 bins; a cell fires on its field except on skipped passes (prob delta), plus flicker."""
    rows, seg = [], []
    for lap in range(laps):
        nb = int(rng.integers(60, 100))
        x = np.arange(nb) / nb
        act = np.zeros((nb, len(fields)), dtype=bool)
        for i, (a, b) in enumerate(fields):
            if rng.random() > delta:
                act[:, i] = (x >= a) & (x < b)
        rows.append(act)
        seg += [lap] * nb
    A = np.vstack(rows)
    A |= markov(len(A), len(fields), eps, fp_dwell)
    return A, np.array(seg)


def pvalues(A, seg, sigma, tau, spacing):
    cont = _segments_mask(len(A), seg)
    cols = [A[:, i] for i in sigma] + [~A[:, j] for j in tau]
    O = int(np.logical_and.reduce(cols).sum())  # noqa: E741
    E = len(A) * float(np.prod([c.mean() for c in cols]))
    k, Eep = episode_counts(A, sigma, tau, cont)
    return O, E, Eep, dict(
        poisson=_poisson_p(O, E),
        episodes=_poisson_p(k, Eep),
        thinned=thinned_p(A, sigma, tau, spacing)[0],
        thinned_poisson=thinned_p(A, sigma, tau, spacing, exact=False)[0],
        shift=shift_p(A, sigma, tau),
    )


METHODS = ("poisson", "episodes", "thinned_poisson", "thinned", "shift")

# --- Check 2: size under the null (independent cells), p-values at 0.01 and 0.05 -------------
reps = 1500 if FULL else 250
print(f"[info] check2 size: share of p-values <= 0.01 / <= 0.05 for independent cells ({2 * reps} relations per row)")
size = {}
for name, make in [
    ("Markov, on-dwell 1", lambda: (markov(4000, 3, 0.15, 1), None)),
    ("Markov, on-dwell 5", lambda: (markov(4000, 3, 0.15, 5), None)),
    ("Markov, on-dwell 20", lambda: (markov(4000, 3, 0.15, 20), None)),
    ("lap-locked + Markov", None),
]:
    P = {m: [] for m in METHODS}
    for _ in range(reps):
        if make is None:
            A0, seg = track(40, fields=[(0.1, 0.3)], eps=0.0)
            A = np.column_stack([A0[:, 0], markov(len(A0), 1, 0.18, 16)[:, 0]])
        else:
            A, seg = make()
        tc = autocorrelation_times(A)
        for sigma, tau in [((0, 1), ()), ((0,), (1,))]:
            s = int(max(tc[list(sigma) + list(tau)]))
            for m, p in pvalues(A, seg, sigma, tau, s)[3].items():
                P[m].append(p)
    size[name] = {m: (np.mean(np.array(v) <= 0.01), np.mean(np.array(v) <= 0.05)) for m, v in P.items()}
    print(f"[info]   {name:22s} " + "  ".join(f"{m} {a:.3f}/{b:.3f}" for m, (a, b) in size[name].items()))
# Binomial slack: 4 standard errors at the nominal level.
slack = lambda a: a + 4 * math.sqrt(a * (1 - a) / (2 * reps))  # noqa: E731
valid = all(size[s][m][i] <= slack(a) for s in size for m in ("episodes", "thinned_poisson", "thinned", "shift")
            for i, a in enumerate((0.01, 0.05)))
report(valid, "check2 episodes, thinned and shift p-values are calibrated (share <= nominal + 4 s.e.) in every null model")
report(size["Markov, on-dwell 20"]["poisson"][0] > 0.05, "check2 the bin-level Poisson p-value is not (share at 0.01 is "
       f"{size['Markov, on-dwell 20']['poisson'][0]:.3f} with 20-bin episodes)")

# --- Check 3: regression target for check 2 of checks.py (alpha = 1e-3, max_ratio = 0.3) -----
share = {}
for m in ("poisson", "thinned", "episodes", "shift"):
    acc = 0
    for _ in range(10 if not FULL else 20):
        act = markov(4000, 10, 0.05, 20)
        acc += sum(1 for r in relation_tests(act, 2, 0.3, 1e-3, method=m) if r.pm.relation_type == 1)
    share[m] = acc / (45 * (10 if not FULL else 20))
print("[info] check3 independent neurons, 20-bin episodes, share of pairs called disjoint: "
      + ", ".join(f"{m} {v:.4f}" for m, v in share.items()))
report(all(share[m] <= 0.005 for m in ("thinned", "episodes", "shift")) and share["poisson"] > 0.05,
       "check3 calibrated tests call (almost) no pair disjoint where the Poisson test calls many")

# --- Check 4: power on a simulated track (true relations, autocorrelated activity) ----------
rels = {"U0∩U1=∅": ((0, 1), ()), "U0∩U3=∅": ((0, 3), ()), "U2⊆U0": ((2,), (0,))}
R = 200 if FULL else 40
print(f"[info] check4 power at alpha=1e-3, max_ratio=0.3 ({R} sessions per row)")
power = {}
for laps in (10, 20, 40, 80):
    acc = {k: dict.fromkeys(METHODS, 0) for k in rels}
    info = {k: [] for k in rels}
    for _ in range(R):
        A, seg = track(laps)
        tc = autocorrelation_times(A)
        for name, (sigma, tau) in rels.items():
            s = int(max(tc[list(sigma) + list(tau)]))
            O, E, Eep, ps = pvalues(A, seg, sigma, tau, s)  # noqa: E741
            info[name].append((len(A), E, O / E, Eep, s))
            if O <= 0.3 * E:
                for m in METHODS:
                    acc[name][m] += ps[m] <= 1e-3
    for name in rels:
        T, E, kap, Eep, s = np.mean(info[name], axis=0)
        power[(laps, name)] = {m: v / R for m, v in acc[name].items()}
        print(f"[info]   laps {laps:3d} {name:9s} T={T:5.0f} E={E:6.1f} kappa={kap:.2f} episodes expected={Eep:5.1f} "
              f"spacing={s:4.1f} | " + " ".join(f"{m} {v / R:.2f}" for m, v in acc[name].items()))
report(power[(80, "U0∩U1=∅")]["thinned"] >= 0.5 and power[(80, "U0∩U1=∅")]["episodes"] >= 0.5,
       "check4 thinned and episode tests detect a true disjointness with 80 laps")
report(all(power[(laps, n)]["shift"] <= power[(laps, n)]["thinned"] + 0.1 for laps in (10, 20, 40, 80) for n in rels),
       "check4 the circular-shift test is the least powerful on lap data (near-identity rotations keep fields apart)")

# --- Check 5 (Theorem 14): leave-one-out baseline for degree >= 3 ----------------------------
# (a) size under the null: three independent clumped cells, Type-1 triple and a Type-2 triple.
reps5 = 1000 if FULL else 150
P = {m: [] for m in ("thinned", "episodes", "shift")}
for _ in range(reps5):
    A = markov(4000, 3, 0.3, 10)
    tc = autocorrelation_times(A)
    cont = _segments_mask(len(A), None)
    for sigma, tau in [((0, 1, 2), ()), ((0, 1), (2,))]:
        for m in P:
            P[m].append(loo_p(A, sigma, tau, m, int(tc.max()), cont)[0])
sz = {m: (np.mean(np.array(v) <= 0.01), np.mean(np.array(v) <= 0.05)) for m, v in P.items()}
print(f"[info] check5 leave-one-out p-values, independent cells with 10-bin episodes ({2 * reps5} relations): "
      + "  ".join(f"{m} {a:.3f}/{b:.3f}" for m, (a, b) in sz.items()))
s5 = lambda a: a + 4 * math.sqrt(a * (1 - a) / (2 * reps5))  # noqa: E731
report(all(sz[m][i] <= s5(a) for m in sz for i, a in enumerate((0.01, 0.05))),
       "check5 leave-one-out p-values are calibrated (share <= nominal + 4 s.e.)")


# (b) a triple that never fires together, all pairs overlapping, false positives eps = 0.001.
def atoms_sample(T, eps=0.001, delta=0.1):
    atoms = [((0, 1), 0.015), ((0,), 0.01), ((1,), 0.01), ((0, 2), 0.0025), ((1, 2), 0.0025), ((2,), 0.01)]
    pr = [a[1] for a in atoms] + [1 - sum(a[1] for a in atoms)]
    x = rng.choice(len(pr), size=T, p=pr)
    U = np.zeros((len(pr), 3), dtype=bool)
    for k, (w, _) in enumerate(atoms):
        U[k, list(w)] = True
    S = U[x]
    return np.where(S, rng.random((T, 3)) > delta, rng.random((T, 3)) < eps)


found = {"independent": 0, "facets": 0}
kap, nus = [], []
R5 = 20 if FULL else 5
for _ in range(R5):
    A = atoms_sample(1_000_000)
    O = int(A.all(axis=1).sum())  # noqa: E741
    kap.append(O / (len(A) * A.mean(axis=0).prod()))
    nus.append(O / loo_expected(A, (0, 1, 2), ())[0])
    for b in found:
        rel = relation_tests(A, 3, 0.3, 1e-3, method="thinned", spacing=1, baseline=b)
        found[b] += any(r.describe() == "U_0 ∩ U_1 ∩ U_2 = ∅" for r in rel)
print(f"[info] check5 triple with eps=0.001: kappa {np.mean(kap):.2f}, nu {np.mean(nus):.2f}; "
      f"found in {found['independent']}/{R5} runs with the independence baseline, {found['facets']}/{R5} with facets")
report(found["facets"] == R5 and found["independent"] == 0,
       "check5 the leave-one-out baseline certifies the triple; the independence baseline cannot")

# --- Check 6 (Proposition 16): the mean of the leave-one-out p-values is not valid -------------
R6 = 4000 if FULL else 800
a6 = 0.05 / 3
mean_rej = max_rej = 0
for _ in range(R6):
    b = rng.random(2000) < 0.5
    c = np.where(rng.random(2000) < 0.1, b, ~b)
    a = rng.random(2000) < 0.3
    cols = [a, b, c]
    ps = []
    for k in range(3):
        rest = np.logical_and.reduce([cols[j] for j in range(3) if j != k])
        ps.append(hyper_cdf(int((rest & cols[k]).sum()), 2000, int(rest.sum()), int(cols[k].sum())))
    mean_rej += np.mean(ps) <= a6
    max_rej += max(ps) <= a6
print(f"[info] check6 alpha={a6:.4f}: mean of p_c rejects {mean_rej / R6:.4f}, max rejects {max_rej / R6:.4f}")
report(mean_rej / R6 > 1.5 * a6 and max_rej / R6 <= a6 + 4 * math.sqrt(a6 / R6),
       "check6 averaging the leave-one-out p-values is anti-conservative; the maximum is not")
# --- Check 7 (Theorem 17): thinned rows of a mixing process are within (n-1) beta(s) of i.i.d. ---------
import itertools  # noqa: E402


def two_state(p1, dwell):
    """Stationary two-state chain with P(on) = p1 and mean on-dwell `dwell` bins: (P, pi, lambda)."""
    a = 1 / dwell
    b = a * p1 / (1 - p1)
    return np.array([[1 - b, b], [a, 1 - a]]), np.array([1 - p1, p1]), 1 - a - b


worst7, eq2 = 0.0, 0.0
cases7 = 0
for p1 in (0.05, 0.15, 0.4):
    for dwell in (1.5, 5, 20):
        P, pi, lam = two_state(p1, dwell)
        for s in (1, 3, 10, 30):
            Q = np.linalg.matrix_power(P, s)
            beta = 2 * pi[0] * pi[1] * abs(lam) ** s
            if beta < 1e-8:
                continue
            for n in range(2, 11):
                tv = 0.0
                for y in itertools.product((0, 1), repeat=n):
                    pj = qj = pi[y[0]]
                    for i in range(1, n):
                        pj *= Q[y[i - 1], y[i]]
                        qj *= pi[y[i]]
                    tv += abs(pj - qj)
                tv /= 2
                cases7 += 1
                worst7 = max(worst7, tv / ((n - 1) * beta))
                if n == 2:
                    eq2 = max(eq2, abs(tv - beta))
report(worst7 <= 1 + 1e-9 and eq2 < 1e-12,
       f"check7 TV(thinned rows, i.i.d.) <= (n-1) beta(s), beta(s) = 2 pi0 pi1 |lambda|^s, equality at n=2 "
       f"(max ratio {worst7:.4f} over {cases7} exact cases)")
print("[info] check7 spacing for an excess level <= 1e-3 (two cells, P(on)=0.15, T=4000) vs the rho0=0.1 rule:")
for dwell in (5, 20, 50):
    _, pi, lam = two_state(0.15, dwell)
    s_rho = next(k for k in range(1, 10**6) if lam**k <= 0.1)
    bnd = (4000 // s_rho - 1) * 2 * 2 * pi[0] * pi[1] * abs(lam) ** s_rho
    s_b = next(s for s in range(1, 10**6) if (4000 // s - 1) * 2 * 2 * pi[0] * pi[1] * abs(lam) ** s <= 1e-3)
    print(f"[info]   on-dwell {dwell}: rho0 rule s={s_rho} (bound {bnd:.2f}); "
          f"Theorem 17 needs s={s_b} (n={4000 // s_b})")

# --- Check 8: a null with hidden long memory that the rho0 rule does not see --------------------------
R8 = 300 if FULL else 15
T8 = 100000 if FULL else 20000


def runs_chain(T, p1, dwell):
    a = 1 / dwell
    b = a * p1 / (1 - p1)
    state, parts, n_ = rng.random() < p1, [], 0
    while n_ < T:
        L = int(rng.geometric(a if state else b))
        parts.append(np.full(L, state))
        n_ += L
        state = not state
    return np.concatenate(parts)[:T]


p8 = {"rule": [], "x10": []}
sp8 = []
for _ in range(R8):
    # fast flicker OR a rare slow state: autocorrelation plateaus near 0.09 out to thousands of bins
    A = np.stack([runs_chain(T8, 0.3, 1.5) | runs_chain(T8, 0.045, 8000) for _ in range(2)], 1)
    s8 = int(max(autocorrelation_times(A, 0.1)))
    sp8.append(s8)
    for sg, tu in (((0, 1), ()), ((0,), (1,))):
        p8["rule"].append(thinned_p(A, sg, tu, s8)[0])
        p8["x10"].append(thinned_p(A, sg, tu, 10 * s8)[0])
res8 = {k: (np.mean(np.array(v) <= 0.01), np.mean(np.array(v) <= 0.05)) for k, v in p8.items()}
print(f"[info] check8 hidden long memory, T={T8}, {2 * R8} relations: median rho0-rule spacing {np.median(sp8):.1f}; "
      f"share <= 0.01 / 0.05: rule {res8['rule'][0]:.3f} / {res8['rule'][1]:.3f}, "
      f"10x spacing {res8['x10'][0]:.3f} / {res8['x10'][1]:.3f}")
report(res8["rule"][1] <= 0.05 + 4 * math.sqrt(0.05 * 0.95 / (2 * R8)),
       "check8 the exact thinned test with the rho0 spacing stays within nominal level + 4 s.e. "
       "under hidden long memory")
print("ALL PASS" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
