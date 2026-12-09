"""Numerical checks for docs/theory/margin-certificates.md.

Run: python docs/theory/margin_checks.py   (about 70 seconds)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS.
"""

from collections import Counter

import numpy as np

from neurocodes import NeuralCode, significant_relations
from neurocodes.convexity import (
    certify_convexity,
    certify_obstruction,
    convexity_report,
    cross_fitted_reference,
    noise_rate_bounds,
    required_bins,
    split_bins,
    supported_words,
)

rng = np.random.default_rng(0)
F = frozenset
ok = True


def report(name, good, msg):
    global ok
    ok &= bool(good)
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {msg}")


def code_from(active):
    return NeuralCode(Counter(F(np.flatnonzero(r).tolist()) for r in active), n=active.shape[1])


def gap_fields(xs, h):
    """Proposition 7 of the theory notes: U0=(0,1), U1=(-1/2,1/2-h/2), U2=(1/2+h/2,3/2) on X=[-1,2]."""
    return np.column_stack([(0 < xs) & (xs < 1), (-0.5 < xs) & (xs < 0.5 - h / 2), (0.5 + h / 2 < xs) & (xs < 1.5)])


def split_fields(xs):
    """A non-convex code: U0=(0,1)∪(2,3), U1=(-1/2,1), U2=(2,7/2) on X=[-1,4]."""
    return np.column_stack(
        [((0 < xs) & (xs < 1)) | ((2 < xs) & (xs < 3)), (-0.5 < xs) & (xs < 1), (2 < xs) & (xs < 3.5)]
    )


def flip(ind, eps, dlt):
    return np.where(ind, rng.random(ind.shape) >= dlt, rng.random(ind.shape) < eps)


# The gap code's denoised code after the spurious relation U0 ⊆ U1 ∪ U2 removes the word {0}.
DEN = {F(), F({1}), F({0, 1}), F({0, 2}), F({2})}
SIGMA = F({0})


def gap_truth(h):
    """Exact local masses (star = {0,1,2}): word {0}, span facets 01 and 02, non-face 012."""
    return {"word": h / 3, F({0, 1}): (0.5 - h / 2) / 3, F({0, 2}): (0.5 - h / 2) / 3, "nonface": 0.0}


def covered(cert, truth):
    good = cert.word_lower <= truth["word"] <= cert.word_upper
    good &= all(lo <= truth[f] for f, _, lo in cert.span_bounds)
    good &= all(up >= truth["nonface"] for _, _, up in cert.nonface_bounds)
    return good


# --- Check M1: simultaneous coverage of the certificate's bounds (Proposition C(a)-(e), Lemma B with b = 1) ---
h, T, reps, alpha = 0.1, 5000, 300, 0.1
truth = gap_truth(h)
for eps, dlt in [(0.0, 0.0), (0.01, 0.1)]:
    miss = 0
    for _ in range(reps):
        code = code_from(flip(gap_fields(rng.uniform(-1, 2, T), h), eps, dlt))
        cert = certify_obstruction(code, DEN, SIGMA, false_positive=eps, dropout=dlt, alpha=alpha)
        miss += not covered(cert, truth)
    report(
        "M1 coverage",
        miss / reps <= alpha,
        f"eps={eps}, delta={dlt}, T={T}: some bound wrong in {miss}/{reps} runs (allowed alpha={alpha})",
    )

# --- Check M2: clumped bins (each stimulus held for L bins): block=1 under-covers, block=L is valid ---
L = 10
rates = {}
for block in (1, L):
    miss = 0
    for _ in range(reps):
        xs = np.repeat(rng.uniform(-1, 2, T // L), L)
        code = code_from(gap_fields(xs, h))
        cert = certify_obstruction(code, DEN, SIGMA, alpha=alpha, block=block)
        miss += not covered(cert, truth)
    rates[block] = miss / reps
report(
    "M2 dependent bins",
    rates[L] <= alpha < rates[1],
    f"episodes of {L} bins: failure rate {rates[1]:.3f} with block=1, {rates[L]:.3f} with block={L} (alpha={alpha})",
)

# --- Check M3: Proposition 7's spurious obstruction is refuted; a real one is certified ---
code = code_from(gap_fields(rng.uniform(-1, 2, 200_000), 0.1))
rep = convexity_report(code, significant_relations(code, 3, 0.3, 1e-3), max_ratio=0.3)
c = rep.certificates[0] if rep.certificates else None
report(
    "M3 spurious",
    c is not None and c.word == SIGMA and c.verdict == "refuted",
    rep.summary().replace("\n", " | "),
)
code = code_from(split_fields(rng.uniform(-1, 4, 200_000)))
rep = convexity_report(code, significant_relations(code, 3, 0.3, 1e-3), max_ratio=0.3)
c = rep.certificates[0] if rep.certificates else None
report("M3 real", c is not None and c.verdict == "certified", rep.summary().replace("\n", " | "))

# --- Check M4: Proposition C(e) under dropout. A convex code with a small gap atom (h=0.05, atom 0.0167)
# and noise eps=0.005, delta=0.05. The crude bound C(d) cannot refute the spurious obstruction (it charges
# 5% dropout against a word seen in about 3% of bins); the sharp bound C(e) can, and stays below the truth.
# Without refutation the certificate would still be correct: its proviso (an atom <= m_bar) covers h/3. ---
h, eps, dlt = 0.05, 0.005, 0.05
code = code_from(flip(gap_fields(rng.uniform(-1, 2, 200_000), h), eps, dlt))
rep = convexity_report(code, significant_relations(code, 3, 0.3, 1e-3), eps, dlt, max_ratio=0.3)
c = rep.certificates[0] if rep.certificates else None
report(
    "M4 sharp refutation",
    c is not None and c.verdict == "refuted" and 0 < c.word_lower <= h / 3 <= c.m_bar and c.removed_by[0].fragile,
    f"true gap atom {h / 3:.4f}; " + rep.summary().replace("\n", " | "),
)

# --- Check M5: holdout (Section 4.1). Relations and obstructions from the first half of the bins,
# certificates from the second half after a gap; verdicts as in M3 and M4. ---
for name, fields, lo, hi, e, d, want in [
    ("gap h=0.05, noisy", lambda x: gap_fields(x, 0.05), -1, 2, 0.005, 0.05, "refuted"),
    ("non-convex, noise-free", split_fields, -1, 4, 0.0, 0.0, "certified"),
]:
    B = flip(fields(rng.uniform(lo, hi, 400_000)), e, d)
    sel, hold = split_bins(B, 0.5, gap=100)
    rep = convexity_report(sel, significant_relations(sel, 3, 0.3, 1e-3), e, d, max_ratio=0.3, holdout=hold)
    c = rep.certificates[0] if rep.certificates else None
    report(f"M5 holdout {name}", c is not None and c.verdict == want, rep.summary().replace("\n", " | "))

# --- Check M6: estimated noise rates (Proposition F). Rate bounds from bins inside / outside each field
# cover the true rates; with them, the M4 code is still refuted on a holdout (total level 0.025 + 0.025). ---
h, eps, dlt = 0.05, 0.005, 0.05
cover = 0
for _ in range(100):
    xs = rng.uniform(-1, 2, 20_000)
    ind = gap_fields(xs, h)
    eb, db = noise_rate_bounds(flip(ind, eps, dlt), reference=ind, outside=~ind, alpha=0.1)
    cover += bool(np.all(eb >= eps) and np.all(db >= dlt))
report("M6 rate coverage", cover >= 90, f"all 6 rate bounds above the truth in {cover}/100 runs (alpha=0.1)")
xs = rng.uniform(-1, 2, 400_000)
ind = gap_fields(xs, h)
B = flip(ind, eps, dlt)
sel, hold = split_bins(B, 0.5, gap=100)
eb, db = noise_rate_bounds(B[200_100:], reference=ind[200_100:], outside=~ind[200_100:], alpha=0.025)
rep = convexity_report(sel, significant_relations(sel, 3, 0.3, 1e-3), eb, db, alpha=0.025, max_ratio=0.3, holdout=hold)
c = rep.certificates[0] if rep.certificates else None
report(
    "M6 estimated rates",
    c is not None and c.verdict == "refuted" and 0 < c.word_lower <= h / 3,
    f"dropout bounds {np.round(db, 4).tolist()}; " + rep.summary().replace("\n", " | "),
)

# --- Check M7: power (Proposition G). Non-convex code with eps=0.01, delta=0.02. With the true pattern
# probabilities q, required_bins gives T at which P(m_bar >= m0) <= beta; simulate at T and at T/4. ---
eps, dlt, m0, beta = 0.01, 0.02, 0.03, 0.1
big = flip(split_fields(rng.uniform(-1, 4, 2_000_000)), eps, dlt)
q = [np.mean(big[:, 0] & ~big[:, 1] & ~big[:, 2]), np.mean(big.all(axis=1))]  # word among star; non-face 012
keep = [(1 - dlt) * (1 - eps) ** 2, (1 - dlt) ** 3]
DEN2 = DEN  # same denoised code shape: {}, 1, 01, 02, 2 with {0} missing
k = certify_obstruction(code_from(big[:1000]), DEN2, SIGMA, false_positive=eps, dropout=dlt).n_bounds
T_req = required_bins(q, keep, m0, 0.05, beta, k)
rates = {}
for T_ in (T_req, T_req // 4):
    fails = 0
    for _ in range(200):
        cc = certify_obstruction(
            code_from(flip(split_fields(rng.uniform(-1, 4, T_)), eps, dlt)),
            DEN2,
            SIGMA,
            false_positive=eps,
            dropout=dlt,
        )
        fails += cc.m_bar >= m0
    rates[T_] = fails / 200
report(
    "M7 power",
    rates[T_req] <= beta,
    f"m0={m0}: required T={T_req}; share with m_bar >= m0 is {rates[T_req]:.3f} at T and "
    f"{rates[T_req // 4]:.3f} at T/4 (beta={beta})",
)

# --- Check M8: many obstructions (Proposition H). Two independent copies of the non-convex code on 6 cells.
# The product code has several obstructions ({0,3} and the faces above it); each is certified at
# alpha / (number of obstructions), so all hold together with probability >= 1 - alpha. ---
xs = rng.uniform(-1, 4, 200_000)
ys = rng.uniform(-1, 4, 200_000)
B = np.column_stack([split_fields(xs), split_fields(ys)])
sel, hold = split_bins(B, 0.5)
rep = convexity_report(sel, significant_relations(sel, 3, 0.3, 1e-3), max_ratio=0.3, holdout=hold)
J = len(rep.certificates)
report(
    "M8 familywise",
    J >= 2 and all(c.verdict == "certified" and abs(c.alpha - 0.05 / J) < 1e-12 for c in rep.certificates),
    f"{J} obstructions, each at alpha={0.05 / J:.4f}: "
    + ", ".join("{" + ",".join(map(str, sorted(c.word))) + f"}} m_bar={c.m_bar:.1e}" for c in rep.certificates),
)

# --- Shared by M9 and M10: cells on a 2 m linear track, 0.25 m/s, 50 ms bins, laps back and forth. ---
TRACK = 2.0
EDGES = [np.linspace(0, TRACK, 201)]


def track(fields, laps, eps, dlt):
    step = 0.25 * 0.05
    pos = np.concatenate([np.arange(0, TRACK, step) if k % 2 == 0 else np.arange(TRACK, 0, -step) for k in range(laps)])
    ind = np.column_stack([np.any([(a < pos) & (pos < b) for a, b in f], axis=0) for f in fields])
    return pos, flip(ind, eps, dlt)


# --- Check M9: activity-picked reference bins (Proposition F'). Dropout 0.3, no false positives, 8 cells,
# 2 laps, 1 cm spatial bins. Fields marked from the same activity (W2's activity_reference) bias the dropout
# estimate down, so the bounds lose their guarantee (here Bonferroni slack hides it in the coverage count);
# fields fitted on the first half and used on the second (cross_fitted_reference) are unbiased. ---
from neurocodes.pipeline import activity_reference  # noqa: E402

c8 = rng.uniform(0.2, 1.8, 8)
w8 = rng.uniform(0.15, 0.35, 8)
f8 = [[(c - w / 2, c + w / 2)] for c, w in zip(c8, w8)]
cov = {"same": 0, "cross": 0}
dhat = {"same": [], "cross": []}
for _ in range(200):
    pos, act = track(f8, 2, 0.0, 0.3)
    ref = activity_reference(act, pos, EDGES)
    train = np.arange(len(pos)) < len(pos) // 2
    ref_x, _ = cross_fitted_reference(act, pos, EDGES, train)
    for name, r in (("same", ref), ("cross", ref_x)):
        _, db = noise_rate_bounds(act, reference=r, alpha=0.1)
        cov[name] += bool(np.all(db >= 0.3))
        dhat[name].append(np.mean([(~act[r[:, j], j]).mean() for j in range(8)]))
report(
    "M9 activity-picked bins",
    cov["cross"] / 200 >= 0.9 and abs(np.mean(dhat["cross"]) - 0.3) < 0.01 and np.mean(dhat["same"]) < 0.27,
    f"true dropout 0.30; mean estimate {np.mean(dhat['same']):.3f} same-data vs {np.mean(dhat['cross']):.3f} "
    f"cross-fitted; all 8 bounds cover in {cov['same']}/200 vs {cov['cross']}/200 runs (alpha=0.1)",
)

# --- Check M10: end to end (certify_convexity: split, W1's thinned relation tests, per-cell block from
# autocorrelation times, cross-fitted rate bounds, resolution m0 from speed and smoothing). 800 laps,
# eps=0.001, dropout 0.1. A non-convex cell (two fields, each covered by one of two disjoint cells) is
# certified; a convex code with a 2 cm gap (below the 10 cm resolution) is not certified. ---
extra = [[(0.05, 0.25)], [(1.75, 1.95)]]
cases = [
    ("non-convex", [[(0.4, 0.6), (1.4, 1.6)], [(0.3, 0.65)], [(1.35, 1.7)]] + extra, "certified"),
    ("2 cm gap", [[(0.5, 1.0)], [(0.3, 0.74)], [(0.76, 1.2)]] + extra, "inconclusive"),
]
for name, fields, want in cases:
    pos, act = track(fields, 800, 0.001, 0.1)
    rep = certify_convexity(act, pos, EDGES)
    c = [x for x in rep.certificates if x.word == SIGMA]
    report(
        f"M10 end to end, {name}",
        len(c) == 1 and c[0].verdict == want,
        f"m0={c[0].resolution if c else None:.3f}, dropout bounds {np.round(rep.dropout, 3).tolist()}; "
        + rep.summary().replace("\n", " | "),
    )

# --- Check M11: spurious co-firing words (Proposition J). (a) Coverage on independent bins: positions
# uniform on the track, the M10 non-convex fields, eps=0.005, dropout 0.1 known; in 200 runs of 20000 bins
# every word kept by supported_words (alpha=0.05) is a true codeword in >= 95% of runs, and the true words
# with atom >= 2% are kept. (b) End to end at 200 laps, eps=0.005: without pruning a false-positive word
# hides the obstruction at {0}; with pruning (default) it is found at {0} with gamma_lower > 0. ---
nc = cases[0][1]
grid = np.linspace(0, TRACK, 20001)[:-1] + TRACK / 40000
ind_g = np.column_stack([np.any([(a < grid) & (grid < b) for a, b in f], axis=0) for f in nc])
atoms = Counter(F(np.flatnonzero(r).tolist()) for r in ind_g)
truth = set(atoms)
big = {w for w, c in atoms.items() if c / len(grid) >= 0.02}
good_runs, kept_big = 0, 0
for _ in range(200):
    x = rng.uniform(0, TRACK, 20000)
    ind = np.column_stack([np.any([(a < x) & (x < b) for a, b in f], axis=0) for f in nc])
    kept = supported_words(code_from(flip(ind, 0.005, 0.1)), 0.005, 0.1, alpha=0.05)
    good_runs += kept <= truth
    kept_big += big <= kept
pos, act = track(nc, 200, 0.005, 0.1)
r0 = certify_convexity(act, pos, EDGES, prune=False)
r1 = certify_convexity(act, pos, EDGES)
c1 = [x for x in r1.certificates if x.word == SIGMA]
report(
    "M11 spurious co-firing words",
    good_runs >= 190
    and kept_big == 200
    and not any(x.word == SIGMA and x.gamma_lower > 0 for x in r0.certificates)
    and len(c1) == 1
    and c1[0].gamma_lower > 0
    and not (r1.denoised - truth),
    f"kept words all true in {good_runs}/200 runs, all {len(big)} words with atom >= 2% kept in {kept_big}/200; "
    "200 laps without pruning: "
    + r0.summary().replace("\n", " | ")
    + "; with pruning: "
    + r1.summary().replace("\n", " | "),
)

# M12 (independent review, 4 Dec 2026): the estimated noise floor of a genuinely non-convex star.
# True atoms {0,1} and {0,2} of mass 0.05 each (mu = 0.1), the rest empty; obstruction {0}.
# The exact floor is max(P(W={0}) / kappa_word, P(W ⊇ {0,1,2}) / (1-delta)^3). With eps = 0 it equals
# delta*mu, not delta*mu/(1-delta): the survival factor of cell 0 cancels against kappa.


def exact_floor(atoms, eps, dlt, n=3):
    def k(w, v):
        out = 1.0
        for i in range(n):
            if i in v:
                out *= (1 - dlt) if i in w else dlt
            else:
                out *= eps if i in w else (1 - eps)
        return out

    q_word = sum(m * k(SIGMA, v) for v, m in atoms.items())
    q_face = sum(m * k(F({0, 1, 2}), v) for v, m in atoms.items())
    return max(q_word / ((1 - dlt) * (1 - eps) ** 2), q_face / (1 - dlt) ** 3)


atoms12 = {F({0, 1}): 0.05, F({0, 2}): 0.05, F(): 0.9}
keys12 = list(atoms12)
rows12, good12 = [], True
for eps12, dlt12 in [(0.0, 0.3), (0.0, 0.7), (0.05, 0.7)]:
    pick = rng.choice(len(keys12), size=400_000, p=[atoms12[w] for w in keys12])
    truth12 = np.array([[i in keys12[j] for i in range(3)] for j in range(len(keys12))])[pick]
    cert12 = certify_obstruction(
        code_from(flip(truth12, eps12, dlt12)), DEN, SIGMA, false_positive=eps12, dropout=dlt12
    )
    ex = exact_floor(atoms12, eps12, dlt12)
    old = dlt12 * 0.1 / (1 - dlt12)
    good12 &= abs(cert12.noise_floor - ex) <= 0.05 * ex
    if eps12 == 0:
        good12 &= abs(ex - dlt12 * 0.1) < 1e-12 and abs(cert12.noise_floor - old) > 0.2 * old
    rows12.append(
        f"eps={eps12}, delta={dlt12}: noise_floor {cert12.noise_floor:.4f}, exact {ex:.4f}, old rule {old:.4f}"
    )
report("M12 noise floor", good12, "; ".join(rows12))

# --- Check M13 (round 7): Proposition J' (size-weighted family of bounds, neighbours to distance 2).
# 20 cells with interval fields on the 2 m track, positions uniform (independent bins), eps=0.005, dropout
# 0.1 known, 20000 bins, 20 runs; true words from a 400001-point grid. (a) every word kept by the default
# supported_words is a true codeword in >= 19/20 runs; (b) the check can fail: with the dropout bound
# understated as 0.02 false words are kept in >= 15/20 runs; (c) power, share of true words with atom
# >= 0.5% kept: the fixed family costs little against the unproved round-5 rule at depth 1 (within 0.05),
# and depth 2 keeps at least 0.2 more. ---
n13, T13 = 20, 20000


def fields13(x):
    c = np.linspace(0.1, 1.9, n13)
    return np.abs(x[:, None] - c[None, :]) < 0.125 + 0.02 * np.sin(np.arange(n13))[None, :]


grid13 = fields13(np.linspace(0, TRACK, 400001))
atoms13 = Counter(F(np.flatnonzero(r).tolist()) for r in grid13)
truth13 = set(atoms13)
big13 = {w for w, c in atoms13.items() if w and c / len(grid13) >= 0.005}
rules13 = {
    "J' depth 2": {"sharp": False},
    "J' depth 1": {"depth": 1, "sharp": False},
    "round-5 rule": {"family": "observed", "depth": 1},
}
share13 = {k: [] for k in rules13}
all_true13, fooled13 = 0, 0
for _ in range(20):
    ind = fields13(rng.uniform(0, TRACK, T13))
    code = code_from(flip(ind, 0.005, 0.1))
    code.n = n13
    for name, kw in rules13.items():
        kept = supported_words(code, 0.005, 0.1, alpha=0.05, **kw) - {F()}
        share13[name].append(len(kept & big13) / len(big13))
        if name == "J' depth 2":
            all_true13 += kept <= truth13
    fooled13 += bool(supported_words(code, 0.005, 0.02, alpha=0.05, sharp=False) - {F()} - truth13)
mean13 = {k: float(np.mean(v)) for k, v in share13.items()}
report(
    "M13 Proposition J'",
    all_true13 >= 19
    and fooled13 >= 15
    and abs(mean13["J' depth 1"] - mean13["round-5 rule"]) <= 0.05
    and mean13["J' depth 2"] >= mean13["round-5 rule"] + 0.2,
    f"kept words all true in {all_true13}/20 runs; with the dropout bound understated (0.02) false words "
    f"kept in {fooled13}/20; share of the {len(big13)} true words with atom >= 0.5% kept: "
    + ", ".join(f"{k} {v:.3f}" for k, v in mean13.items()),
)


# --- Check M14 (round 8): Proposition J'' (flip-class bounds on each word's own share). M13's 20 cells and
# fields, independent bins, eps=0.01, dropout 0.3 known, 20 runs at 20000 bins and 4 runs at 100000.
# (a) every kept word is a true codeword in all runs; (b) the check can fail: with the dropout bound
# understated as 0.05 false words are kept in most runs (20000 bins only); (c) power, share of the true words with
# atom >= 0.5% kept: J'' keeps at least half at 20000 bins and at least 90% at 100000, where J' keeps at most 5%. ---
rows14, good14 = [], True
for T14, runs14 in ((20000, 20), (100000, 4)):
    all_true, fooled, sh, fl = 0, 0, [], []
    for _ in range(runs14):
        ind = fields13(rng.uniform(0, TRACK, T14))
        code = code_from(flip(ind, 0.01, 0.3))
        code.n = n13
        k_sharp = supported_words(code, 0.01, 0.3, alpha=0.05) - {F()}
        k_flat = supported_words(code, 0.01, 0.3, alpha=0.05, sharp=False) - {F()}
        all_true += k_sharp <= truth13 and k_flat <= truth13
        if T14 == 20000:
            fooled += bool(supported_words(code, 0.01, 0.05, alpha=0.05) - {F()} - truth13)
        sh.append(len(k_sharp & big13) / len(big13))
        fl.append(len(k_flat & big13) / len(big13))
    need = 0.5 if T14 == 20000 else 0.9
    good14 &= (
        all_true == runs14 and (T14 > 20000 or fooled >= runs14 // 2) and np.mean(sh) >= need and np.mean(fl) <= 0.05
    )
    rows14.append(
        f"T={T14}: all kept words true in {all_true}/{runs14} runs; "
        + (f"understated dropout (0.05) keeps false words in {fooled}/{runs14}; " if T14 == 20000 else "")
        + f"share of true words with atom >= 0.5% kept: J'' {np.mean(sh):.3f}, J' {np.mean(fl):.3f}"
    )
report("M14 Proposition J'' at dropout 0.3", good14, "; ".join(rows14))

print("ALL PASS" if ok else "SOME CHECK FAILED")
