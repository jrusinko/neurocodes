"""Stability of reg and pdim of the polarized neural ideal under one-word changes (OP9).

Companion to docs/theory/polarized-stability.md.

Run:  python docs/theory/polarized_stability.py          (n = 3, 4 exhaustive; about a minute)
      python docs/theory/polarized_stability.py --n5     (adds n = 5 samples; a few minutes)

Everything is self-contained (no Macaulay2 needed):
  * P(J_C) is computed as the minimal transversal monomials x_sigma y_tau whose subcube
    Q(sigma, tau) = {v : v_i = 1 on sigma, v_j = 0 on tau} misses C
    (= polarized canonical form, Guentuerkuen-Jeffries-Sun Thm 3.2).
  * Betti numbers come from Hochster's formula, beta_{i,W}(I) = dim H~_{|W|-i-2}(Delta_W),
    with homology computed over GF(2) and GF(3) (they agree on every case checked).
Conventions follow Kara-Lew (arXiv:2602.16993): reg and pdim of the ideal I itself.
"""
from __future__ import annotations

import itertools
import random
import sys
from collections import Counter

# ----------------------------------------------------------------------------------------
# Codes are frozensets of ints in [0, 2^n); bit i of a word = neuron i active.
# Variables: x_i -> bit i, y_i -> bit n + i of a 2n-bit vertex mask.


def polarized_gens(code, n):
    """Minimal generators of P(J_C) as 2n-bit masks (x part low, y part high)."""
    cand = []
    for assign in itertools.product((0, 1, 2), repeat=n):  # 0: absent, 1: x_i, 2: y_i
        sigma = sum(1 << i for i in range(n) if assign[i] == 1)
        tau = sum(1 << i for i in range(n) if assign[i] == 2)
        if all(not ((c & sigma) == sigma and (c & tau) == 0) for c in code):
            cand.append(sigma | (tau << n))
    cand.sort(key=lambda m: bin(m).count("1"))
    gens = []
    for m in cand:
        if not any((g & m) == g for g in gens):
            gens.append(m)
    return gens


def _rank_mod_p(rows, p):
    """Rank over GF(p) of a list of dict{col: val} rows."""
    rows = [dict(r) for r in rows if r]
    rank = 0
    pivots = {}
    for r in rows:
        r = {k: v % p for k, v in r.items() if v % p}
        while r:
            col = min(r)
            if col in pivots:
                prow = pivots[col]
                f = r[col] * pow(prow[col], p - 2, p) % p
                for k, v in prow.items():
                    nv = (r.get(k, 0) - f * v) % p
                    if nv:
                        r[k] = nv
                    else:
                        r.pop(k, None)
            else:
                pivots[col] = r
                rank += 1
                break
    return rank


def betti_table(gens, nvars, p=2):
    """Return Counter {(i, j): beta_{i,j}(I)} via Hochster's formula over GF(p)."""
    out = Counter()
    for (i, W), h in multigraded_betti(gens, nvars, p).items():
        out[(i, bin(W).count("1"))] += h
    return out


def multigraded_betti(gens, nvars, p=2):
    """Return Counter {(i, W): beta_{i,W}(I)}, W a vertex mask, via Hochster's formula."""
    if not gens:
        return Counter()
    V = (1 << nvars) - 1
    # faces of Delta: masks containing no generator
    faces = [f for f in range(V + 1) if not any((g & f) == g for g in gens)]
    # candidate W: lcm's (unions) of generator subsets
    lcms = {0}
    for g in gens:
        lcms |= {L | g for L in lcms}
    lcms.discard(0)
    out = Counter()
    for W in lcms:
        fw = [f for f in faces if (f & W) == f]
        by_dim = {}
        for f in fw:
            by_dim.setdefault(bin(f).count("1") - 1, []).append(f)
        index = {d: {f: k for k, f in enumerate(fs)} for d, fs in by_dim.items()}
        maxd = max(by_dim)
        ranks = {}
        for d in range(0, maxd + 1):  # boundary d -> d-1 (d = 0 maps to the empty face)
            rows = []
            for f in by_dim.get(d, []):
                row = {}
                verts = [b for b in range(nvars) if f >> b & 1]
                for s, b in enumerate(verts):
                    row[index[d - 1][f & ~(1 << b)]] = (-1) ** s
                rows.append(row)
            ranks[d] = _rank_mod_p(rows, p)
        wsize = bin(W).count("1")
        for d in range(-1, maxd + 1):
            h = len(by_dim.get(d, [])) - ranks.get(d, 0) - ranks.get(d + 1, 0)
            if h:
                out[(wsize - d - 2, W)] += h
    return out


def invariants(code, n, p=2):
    """(pdim, reg, betti) of P(J_C); None for C = F^n (I = 0) or C empty (I = S)."""
    if len(code) in (0, 2 ** n):
        return None
    b = betti_table(polarized_gens(code, n), 2 * n, p)
    pdim = max(i for i, _ in b)
    reg = max(j - i for i, j in b)
    return pdim, reg, b


# ----------------------------------------------------------------------------------------
# Hyperoctahedral symmetry (permute neurons, flip neurons) preserves (pdim, reg).


def group(n):
    els = []
    for perm in itertools.permutations(range(n)):
        for flip in range(2 ** n):
            img = []
            for w in range(2 ** n):
                u = w ^ flip
                img.append(sum(((u >> i) & 1) << perm[i] for i in range(n)))
            els.append(img)
    return els


def canon(code, G):
    return min(tuple(sorted(g[w] for w in code)) for g in G)


# ----------------------------------------------------------------------------------------


def exhaustive(n, p=2, verbose=True):
    G = group(n)
    N = 2 ** n
    reps = {}
    for mask in range(1, 2 ** N - 1):
        code = frozenset(w for w in range(N) if mask >> w & 1)
        k = canon(code, G)
        if k not in reps:
            reps[k] = code
    inv = {k: invariants(c, n, p)[:2] for k, c in reps.items()}

    def look(code):
        if len(code) in (0, N):
            return None
        return inv[canon(code, G)]

    add, rem = Counter(), Counter()
    worst = {}
    for k, C in reps.items():
        a = inv[k]
        for w in range(N):
            if w in C:
                b = look(C - {w})
                key, ctr = "remove", rem
            else:
                b = look(C | {w})
                key, ctr = "add", add
            if b is None:
                continue
            d = (b[0] - a[0], b[1] - a[1])
            ctr[d] += 1
            for idx, name in ((0, "pdim"), (1, "reg")):
                cur = worst.get((key, name))
                if cur is None or abs(d[idx]) > abs(cur[0]):
                    worst[(key, name)] = (d[idx], sorted(C), w, a, b)
    if verbose:
        print(f"n={n}: {len(reps)} symmetry classes of codes (excluding empty and full cube)")
        print(f"  (pdim, reg) region: {sorted(set(inv.values()))}")
        for key, ctr in (("add one word", add), ("remove one word", rem)):
            tot = sum(ctr.values())
            same = sum(v for d, v in ctr.items() if d == (0, 0))
            print(f"  {key}: {tot} (code, word) pairs; both unchanged in {same / tot:.1%}")
            for name, idx in (("pdim", 0), ("reg", 1)):
                h = Counter()
                for d, v in ctr.items():
                    h[d[idx]] += v
                print(f"    change in {name}: {dict(sorted(h.items()))}")
        for (key, name), (dv, C, w, a, b) in sorted(worst.items()):
            print(f"  largest |change| in {name} on {key}: {dv:+d}  C={C} word={w} "
                  f"(pdim,reg) {a} -> {b}")
    return reps, inv, add, rem


# ----------------------------------------------------------------------------------------
# Data-like codes: interval (1-D place-field) codes plus rare noise words, n = 5.


def interval_code(n, rng):
    """Code of n random intervals on [0, 1] (all regions of the arrangement)."""
    ends = []
    for _i in range(n):
        a, b = sorted(rng.random() for _ in range(2))
        ends.append((a, b))
    pts = sorted({0.0, 1.0} | {e for ab in ends for e in ab})
    code = set()
    for lo, hi in zip(pts, pts[1:]):
        x = (lo + hi) / 2
        code.add(sum(1 << i for i, (a, b) in enumerate(ends) if a <= x < b))
    return frozenset(code)


def data_like(n=5, trials=200, seed=1):
    rng = random.Random(seed)
    N = 2 ** n
    add, rem = Counter(), Counter()
    for _ in range(trials):
        C = interval_code(n, rng)
        a = invariants(C, n)
        if a is None:
            continue
        w = rng.choice([u for u in range(N) if u not in C])
        b = invariants(C | {w}, n)
        if b is not None:
            add[(b[0] - a[0], b[1] - a[1])] += 1
        if len(C) > 1:
            c = rng.choice(sorted(C))
            b = invariants(C - {c}, n)
            if b is not None:
                rem[(b[0] - a[0], b[1] - a[1])] += 1
    for key, ctr in (("add one random word", add), ("remove one codeword", rem)):
        tot = sum(ctr.values())
        same = ctr[(0, 0)]
        print(f"n={n} interval codes, {key}: {tot} trials, unchanged {same / tot:.1%}")
        for name, idx in (("pdim", 0), ("reg", 1)):
            h = Counter()
            for d, v in ctr.items():
                h[d[idx]] += v
            print(f"    change in {name}: {dict(sorted(h.items()))}")


# ----------------------------------------------------------------------------------------
# Checks of statements in the note.


def check_known(n):
    """Kara-Lew extremal values, as a check of this implementation."""
    N = 2 ** n
    full = frozenset(range(N))
    v = 0
    vbar = N - 1
    ok = True
    pdim, reg, _ = invariants(full - {v, vbar}, n)
    ok &= (pdim, reg) == (1, 2 * n - 1)
    pdim, reg, _ = invariants(frozenset({v, vbar}), n)
    ok &= (pdim, reg) == (2 * n - 3, 3)
    pdim, reg, _ = invariants(frozenset({v}), n)
    ok &= (pdim, reg) == (n - 1, 1)
    pdim, reg, _ = invariants(full - {v}, n)
    ok &= (pdim, reg) == (0, n)
    print(f"Kara-Lew extremal values reproduced for n={n}: {'PASS' if ok else 'FAIL'}")
    return ok


def check_char(n, samples=200, seed=0):
    """Betti tables over GF(2) and GF(3) agree."""
    rng = random.Random(seed)
    N = 2 ** n
    for _ in range(samples):
        C = frozenset(w for w in range(N) if rng.random() < rng.random())
        a, b = invariants(C, n, 2), invariants(C, n, 3)
        if (a is None) != (b is None) or (a and a[2] != b[2]):
            print(f"char difference at n={n}, C={sorted(C)}")
            return False
    print(f"Betti tables agree over GF(2) and GF(3) on {samples} random codes, n={n}: PASS")
    return True


def check_polar_complex(n, samples=300, seed=2):
    """Prop 1: P(J_C) + (x_i y_i) = Stanley-Reisner ideal of Gamma(C), facets F_c."""
    rng = random.Random(seed)
    N = 2 ** n
    full = (1 << 2 * n) - 1
    for _ in range(samples):
        C = frozenset(w for w in range(N) if rng.random() < 0.5)
        if not C:
            continue
        gens = polarized_gens(C, n)
        facets = [c | ((~c & (N - 1)) << n) for c in C]
        for f in range(full + 1):
            in_K = any((g & f) == g for g in gens) or any(
                (f >> i & 1) and (f >> (n + i) & 1) for i in range(n))
            in_gamma = any((f & F) == f for F in facets)
            if in_K == in_gamma:
                print(f"Prop 1 fails for C={sorted(C)}")
                return False
    print(f"Prop 1 (P(J_C) + B = I_Gamma(C)) on {samples} random codes, n={n}: PASS")
    return True


def check_locality(n, samples=150, seed=4):
    """Prop 2: beta_{i,W} is unchanged by adding w whenever W meets F_w in a face of Gamma(C)."""
    rng = random.Random(seed)
    N = 2 ** n
    tested = changed = 0
    for _ in range(samples):
        C = frozenset(u for u in range(N) if rng.random() < rng.choice([0.3, 0.5, 0.8]))
        rest = [u for u in range(N) if u not in C]
        if not C or len(rest) < 2:
            continue
        w = rng.choice(rest)
        Fw = w | ((~w & (N - 1)) << n)
        facets = [c | ((~c & (N - 1)) << n) for c in C]
        b0 = multigraded_betti(polarized_gens(C, n), 2 * n)
        b1 = multigraded_betti(polarized_gens(C | {w}, n), 2 * n)
        for W in range(1, 1 << 2 * n):
            stable = any((W & Fw & F) == (W & Fw) for F in facets)
            diff = any(b0[(i, W)] != b1[(i, W)] for i in range(2 * n))
            if stable:
                tested += 1
                if diff:
                    print(f"Prop 2 fails: C={sorted(C)}, w={w}, W={W:b}")
                    return False
            elif diff:
                changed += 1
    print(f"Prop 2 (locality) on {samples} random (C, w), n={n}: PASS "
          f"({tested} protected multidegrees unchanged; {changed} unprotected ones changed)")
    return True


def check_rare_word_family(nmax=5):
    """Prop 3 family: a nondegenerate code of size 2^n - 2 that loses reg n-1 when one
    word is added, and the reverse removal."""
    ok = True
    for n in range(3, nmax + 1):
        N = 2 ** n
        full = frozenset(range(N))
        C = full - {0, N - 1}
        a = invariants(C, n)
        b = invariants(C | {0}, n)
        ok &= a[:2] == (1, 2 * n - 1) and b[:2] == (0, n)
    print(f"Single added word drops reg from 2n-1 to n, n=3..{nmax}: {'PASS' if ok else 'FAIL'}")
    return ok


def check_free_neuron_family(nmax=5):
    """Prop 4: C = D x F_2 (last neuron free) with one extra word outside: compare."""
    rng = random.Random(3)
    rows = []
    for n in range(3, nmax + 1):
        2 ** n
        for _ in range(20):
            D = frozenset(w for w in range(2 ** (n - 1)) if rng.random() < 0.5)
            if len(D) in (0, 2 ** (n - 1)):
                continue
            C = frozenset(D | {w | (1 << (n - 1)) for w in D})
            a = invariants(C, n)
            a0 = invariants(D, n - 1)
            if a[:2] != a0[:2]:
                print("free neuron changes invariants?!", n, sorted(D))
                return False
            rows.append(n)
    print("Free-neuron extension leaves (pdim, reg) unchanged (Kara-Lew Thm 3.6): PASS")
    return True


if __name__ == "__main__":
    ok = True
    for n in (3, 4):
        ok &= check_known(n)
    ok &= check_char(3) and check_char(4, samples=100)
    ok &= check_polar_complex(3) and check_polar_complex(4, samples=100)
    ok &= check_locality(3) and check_locality(4, samples=60)
    ok &= check_rare_word_family(5 if "--n5" in sys.argv else 4)
    ok &= check_free_neuron_family(4)
    for n in (3, 4):
        exhaustive(n)
    if "--n5" in sys.argv:
        check_known(5)
        data_like(5, trials=150)
    print("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)
