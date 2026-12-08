"""Stability of reg and pdim of the polarized neural ideal under one-word changes (OP9).

Companion to docs/theory/polarized-stability.md.

Run:  python docs/theory/polarized_stability.py          (n = 3, 4 exhaustive; about a minute)
      python docs/theory/polarized_stability.py --n5     (adds n = 5 samples; a few minutes)
      python docs/theory/polarized_stability.py --sim    (adds the Section 7.4 simulations; about a minute)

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


# ----------------------------------------------------------------------------------------
# Section 6: the polar complex Gamma(C) (ideal P(J_C) + B) under one-word changes.


def polar_gens(code, n):
    """Minimal generators of I_Gamma(C) = P(J_C) + <x_i y_i> (Prop. S1)."""
    return polarized_gens(code, n) + [(1 << i) | (1 << (n + i)) for i in range(n)]


def polar_reg(code, n):
    b = betti_table(polar_gens(code, n), 2 * n)
    return max(j - i for i, j in b)


def check_polar_reg_bound(n, exhaustive_classes=True, samples=150, seed=5):
    """Prop S7: reg I_Gamma(C + w) <= reg I_Gamma(C) + 1 for every code C and word w.

    Also records the change distribution and that the reverse bound fails by 2 at n = 4
    (C = {0000, 1100, 1010, 1001}, w = 1000, neurons read left to right)."""
    N = 2 ** n
    if exhaustive_classes:
        G = group(n)
        codes = sorted({canon(tuple(w for w in range(N) if m >> w & 1), G) for m in range(1, 2 ** N - 1)})
        pairs = [(frozenset(c), w) for c in codes for w in range(N) if w not in c]
    else:
        rng = random.Random(seed)
        pairs = []
        while len(pairs) < samples:
            C = frozenset(w for w in range(N) if rng.random() < rng.choice([0.15, 0.3, 0.5, 0.7, 0.85]))
            if C and len(C) < N:
                pairs.append((C, rng.choice([u for u in range(N) if u not in C])))
    ch = Counter()
    cache = {}

    def r(C):
        if C not in cache:
            cache[C] = polar_reg(C, n)
        return cache[C]

    for C, w in pairs:
        ch[r(C | {w}) - r(C)] += 1
    ok = max(ch) <= 1
    kind = "all classes" if exhaustive_classes else f"{samples} random pairs"
    print(f"Prop S7 (reg I_Gamma rises by <= 1 when a word is added), n={n}, {kind}: "
          f"{'PASS' if ok else 'FAIL'}; changes {dict(sorted(ch.items()))}")
    if n == 4:
        C = frozenset({0, 3, 5, 9})  # bit i = neuron i: {}, {0,1}, {0,2}, {0,3}
        drop = r(C) - r(C | {1})
        print(f"  reverse direction: adding {{0}} to the star code {{0,01,02,03}} lowers reg I_Gamma "
              f"from {r(C)} to {r(C | {1})} (drop {drop})")
        ok &= drop == 2
    return ok


# ----------------------------------------------------------------------------------------
# Section 7: restriction to a neuron set and the restricted (certified) Betti table.


def project(code, n, U):
    """Projection C|_U as ints over len(U) bits (bit k = neuron U[k])."""
    return frozenset(sum(((c >> u) & 1) << k for k, u in enumerate(U)) for c in code)


def lift_mask(W, U, n):
    """A vertex mask over the 2|U| local variables -> the mask over the 2n global variables."""
    k = len(U)
    out = 0
    for j, u in enumerate(U):
        if W >> j & 1:
            out |= 1 << u
        if W >> (k + j) & 1:
            out |= 1 << (n + u)
    return out


def support(W, k):
    """Neuron set touched by a vertex mask over 2k variables, as a k-bit mask."""
    return (W | (W >> k)) & ((1 << k) - 1)


_LOCAL = {}


def local_betti(code, k):
    """Multigraded Betti numbers {(i, W): beta} of P(J_code) on k neurons (cached).

    Empty dict when the code is the full cube (ideal 0)."""
    key = (k, code)
    if key not in _LOCAL:
        _LOCAL[key] = {} if len(code) == 2 ** k else dict(multigraded_betti(polarized_gens(code, k), 2 * k))
    return _LOCAL[key]


def gens_inside(code, k, W):
    """Minimal generators of P(J_code) that divide x_W (= minimal non-faces of Delta_W)."""
    return frozenset(g for g in polarized_gens(code, k) if (g & W) == g)


def certified_multidegrees(present, ambiguous, k, full_support_only=False):
    """Multidegrees W over the 2k local variables whose induced complex is the same for every
    code between `present` and `present | ambiguous` (Def. R2).  With full_support_only, only
    those using every one of the k neurons (each multidegree then belongs to one neuron set)."""
    lo, hi = frozenset(present), frozenset(present) | frozenset(ambiguous)
    full = (1 << k) - 1
    out = []
    for W in range(1, 1 << 2 * k):
        if full_support_only and support(W, k) != full:
            continue
        if not ambiguous or gens_inside(lo, k, W) == gens_inside(hi, k, W):
            out.append(W)
    return out


def restricted_table(present, ambiguous, k, full_support_only=False):
    """(certified W list, {(i, W): beta} on them, (pdim, reg) over them or None)."""
    cert = certified_multidegrees(present, ambiguous, k, full_support_only)
    if not present:
        return cert, {}, None
    b = local_betti(frozenset(present), k)
    cs = set(cert)
    sub = {(i, W): v for (i, W), v in b.items() if W in cs and v}
    if not sub:
        return cert, sub, None
    pd = max(i for i, _ in sub)
    rg = max(bin(W).count("1") - i for i, W in sub)
    return cert, sub, (pd, rg)


def check_restriction(n, samples=60, seed=7):
    """Prop R1: beta_{i,W}(P(J_C)) = beta_{i,W}(P(J_{C|U})) whenever W uses only neurons in U."""
    rng = random.Random(seed)
    N = 2 ** n
    tested = 0
    for _ in range(samples):
        C = frozenset(w for w in range(N) if rng.random() < rng.choice([0.2, 0.5, 0.8]))
        if not C or len(C) == N:
            continue
        bg = multigraded_betti(polarized_gens(C, n), 2 * n)
        k = rng.choice(range(1, n))
        U = sorted(rng.sample(range(n), k))
        bl = local_betti(project(C, n, U), k)
        for W in range(1, 1 << 2 * k):
            G = lift_mask(W, U, n)
            for i in range(2 * k):
                tested += 1
                if bg.get((i, G), 0) != bl.get((i, W), 0):
                    print(f"Prop R1 fails: C={sorted(C)}, U={U}, W={W:b}")
                    return False
    print(f"Prop R1 (restriction to a neuron set) on {samples} random (C, U), n={n}: PASS ({tested} entries)")
    return True


def check_sandwich(k, samples=300, seed=8):
    """Thm R3: on certified multidegrees every code between Pr and Pr + Amb has the same Betti numbers."""
    rng = random.Random(seed)
    N = 2 ** k
    nonvac = 0
    for _ in range(samples):
        words = list(range(N))
        rng.shuffle(words)
        a, b = sorted(rng.sample(range(1, N), 2))
        Pr, Amb = frozenset(words[:a]), frozenset(words[a:b])
        cert, sub, _ = restricted_table(Pr, Amb, k)
        mid = Pr | frozenset(u for u in Amb if rng.random() < 0.5)
        bm = local_betti(mid, k)
        bp = local_betti(Pr, k)
        for W in cert:
            for i in range(2 * k):
                if bm.get((i, W), 0) != bp.get((i, W), 0):
                    print(f"Thm R3 fails: Pr={sorted(Pr)}, Amb={sorted(Amb)}, W={W:b}")
                    return False
        full = [W for W in range(1, 1 << 2 * k) if support(W, k) == N - 1]
        nonvac += any(any(bm.get((i, W), 0) != bp.get((i, W), 0) for i in range(2 * k)) for W in full)
    print(f"Thm R3 (sandwich) on {samples} random (Pr, Amb), k={k}: PASS "
          f"({nonvac} cases where an uncertified multidegree did change)")
    return True


def noisy_interval_bins(n, T, eps, delta, rng, min_len=0.15):
    """T time bins from n random interval fields on [0, 1] (uniform position), M1 noise:
    each cell fires falsely w.p. eps outside its field and drops out w.p. delta inside.
    Returns (true code, list of observed words, field intervals)."""
    ends = []
    for _ in range(n):
        a = rng.random() * (1 - min_len)
        b = min(1.0, a + min_len + rng.random() * 0.35)
        ends.append((a, b))
    true = interval_code_from(ends)
    obs = []
    for _ in range(T):
        x = rng.random()
        w = 0
        for i, (a, b) in enumerate(ends):
            inside = a <= x < b
            if (inside and rng.random() >= delta) or (not inside and rng.random() < eps):
                w |= 1 << i
        obs.append(w)
    return true, obs, ends


def interval_code_from(ends):
    pts = sorted({0.0, 1.0} | {e for ab in ends for e in ab})
    return frozenset(sum(1 << i for i, (a, b) in enumerate(ends) if a <= (lo + hi) / 2 < b)
                     for lo, hi in zip(pts, pts[1:]))


def local_word_probs(ends, U, eps, delta):
    """Exact probability of each projected word on U per bin (uniform position, M1 noise)."""
    pts = sorted({0.0, 1.0} | {e for ab in ends for e in ab})
    k = len(U)
    pr = [0.0] * (2 ** k)
    for lo, hi in zip(pts, pts[1:]):
        x = (lo + hi) / 2
        on = [ends[u][0] <= x < ends[u][1] for u in U]
        for v in range(2 ** k):
            q = hi - lo
            for j in range(k):
                p1 = (1 - delta) if on[j] else eps
                q *= p1 if v >> j & 1 else 1 - p1
            pr[v] += q
    return pr


def call_words(counts, T, m0, alpha, block=1, eps=None, delta=None):
    """Present / absent / ambiguous calls for the 2^k local words from their bin counts (Thm R5).

    Model M1: the noise-free local word v has probability p(v) per bin; each cell j then
    fires falsely w.p. <= eps[j] and drops out w.p. <= delta[j], independently.  Observed
    probability p~(u) = sum_v p(v) K(v -> u).  With kappa_u = K(u -> u):
      present  if  lower(p~(u)) > leak(u) + m0     => p(u) > m0,
      absent   if  upper(p~(u)) < kappa_u * m0      => p(u) < m0,
    where leak(u) = sum_{v != u} min(1, upper(p~(v)) / kappa_v) K(v -> u) bounds the noise
    mass that other words send to u.  With eps = delta = 0 this is: present if the lower
    bound exceeds m0, absent if the upper bound is below m0.  Bounds as in
    neurocodes.convexity.binomial_lower/upper (block = dependence length); the caller
    splits alpha over all bounds (two per word)."""
    from neurocodes.convexity import binomial_lower, binomial_upper

    m = len(counts)
    k = m.bit_length() - 1
    eps = [0.0] * k if eps is None else list(eps)
    delta = [0.0] * k if delta is None else list(delta)

    def K(v, u):
        q = 1.0
        for j in range(k):
            a, b = v >> j & 1, u >> j & 1
            q *= (1 - delta[j] if b else delta[j]) if a else (eps[j] if b else 1 - eps[j])
        return q

    up = [binomial_upper(c, T, alpha, block) for c in counts]
    lo = [binomial_lower(c, T, alpha, block) for c in counts]
    kap = [K(v, v) for v in range(m)]
    pr, ab, am = set(), set(), set()
    for u in range(m):
        noisy = any(eps) or any(delta)
        leak = sum(min(1.0, up[v] / max(kap[v], 1e-300)) * K(v, u) for v in range(m) if v != u) if noisy else 0.0
        if lo[u] > leak + m0:
            pr.add(u)
        elif up[u] < kap[u] * m0:
            ab.add(u)
        else:
            am.add(u)
    return frozenset(pr), frozenset(ab), frozenset(am)


def simulate_restricted(n=8, k=3, sessions=20, T=4000, eps=0.02, delta=0.15, m0=0.012, alpha=0.05, seed=11,
                        noise_aware=True, verbose=True):
    """Calibration of the certified local Betti table on simulated noisy place codes.

    For every neuron set U of size k it compares three local codes with the truth:
    raw = every projected word seen at least once; certified = Def. R2 with the calls of
    Thm R5 (noise_aware: with the true eps, delta; otherwise eps = delta = 0).
    Targets: the noise-free projected code, and the code at resolution m0 that Thm R5 is
    about (noise-free words of probability >= m0; observed-process probability > m0 when
    not noise_aware).  The margin condition holds on U when the two targets agree."""
    rng = random.Random(seed)
    tot = Counter()
    nsets = len(list(itertools.combinations(range(n), k)))
    a = alpha / (2 * 2 ** k * nsets)  # Bonferroni per session: two bounds per word, every word, every set
    full = [W for W in range(1, 1 << 2 * k) if support(W, k) == (1 << k) - 1]

    def reg_of(b):
        return max((bin(W).count("1") - i for (i, W), v in b.items() if v), default=None)

    def same(b1, b2, W):
        return all(b1.get((i, W), 0) == b2.get((i, W), 0) for i in range(2 * k))

    for _s in range(sessions):
        true, obs, ends = noisy_interval_bins(n, T, eps, delta, rng)
        for U in itertools.combinations(range(n), k):
            proj_true = project(true, n, U)
            if noise_aware:
                p = local_word_probs(ends, U, 0.0, 0.0)
                res = frozenset(v for v in range(2 ** k) if p[v] >= m0)
            else:
                p = local_word_probs(ends, U, eps, delta)
                res = frozenset(v for v in range(2 ** k) if p[v] > m0)
            margin = res == proj_true
            counts = [0] * (2 ** k)
            for w in obs:
                counts[sum(((w >> u) & 1) << j for j, u in enumerate(U))] += 1
            raw = frozenset(u for u, c in enumerate(counts) if c)
            if noise_aware:
                pr, _ab, am = call_words(counts, T, m0, a, eps=[eps] * k, delta=[delta] * k)
            else:
                pr, _ab, am = call_words(counts, T, m0, a)
            bt, br, bres = local_betti(proj_true, k), local_betti(raw, k), (local_betti(res, k) if res else {})
            bp = local_betti(pr, k) if pr else {}
            cert_all = restricted_table(pr, am, k)[0]
            fully = len(cert_all) == (1 << 2 * k) - 1
            cs = set(cert_all)
            tot["U"] += 1
            tot["U_full"] += fully
            tot["U_margin"] += margin
            for W in full:
                nz = any(bt.get((i, W), 0) for i in range(2 * k))
                tot["W"] += 1
                tot["W_nz"] += nz
                tot["raw_wrong"] += not same(bt, br, W)
                tot["raw_wrong_nz"] += nz and not same(bt, br, W)
                if W in cs:
                    bad = not same(bt, bp, W)
                    tot["cert"] += 1
                    tot["cert_wrong"] += bad
                    tot["cert_nz"] += nz
                    tot["cert_wrong_nz"] += nz and bad
                    tot["cert_margin"] += margin
                    tot["cert_wrong_margin"] += margin and bad
                    tot["cert_wrong_res"] += not same(bres, bp, W)
            tot["reg_wrong_raw"] += reg_of(br) != reg_of(bt)
            tot["reg_wrong_cert"] += fully and reg_of(bp) != reg_of(bt)
            tot["reg_wrong_cert_res"] += fully and reg_of(bp) != reg_of(bres)
    if verbose:
        print(f"Simulated place codes (n={n}, k={k}, {sessions} sessions x {T} bins, eps={eps}, delta={delta}, "
              f"m0={m0}, {'noise-aware' if noise_aware else 'plain'} calls):")
        print(f"  multidegrees of full support: {tot['W']} ({tot['W_nz']} with a nonzero true Betti number); "
              f"raw observed code wrong at {tot['raw_wrong'] / tot['W']:.1%} "
              f"({tot['raw_wrong_nz'] / max(1, tot['W_nz']):.1%} of the nonzero ones)")
        print(f"  certified {tot['cert'] / tot['W']:.1%} of multidegrees; vs noise-free code wrong at "
              f"{tot['cert_wrong']} ({tot['cert_wrong_nz']} of the {tot['cert_nz']} nonzero); "
              f"vs code at resolution m0 wrong at {tot['cert_wrong_res']}")
        print(f"  margin condition holds on {tot['U_margin']}/{tot['U']} sets; certified multidegrees there "
              f"{tot['cert_margin']}, wrong {tot['cert_wrong_margin']}")
        print(f"  fully certified sets {tot['U_full']}/{tot['U']}; "
              f"local reg wrong: raw {tot['reg_wrong_raw']}/{tot['U']}, "
              f"certified {tot['reg_wrong_cert']}/{tot['U_full']} (vs resolution code {tot['reg_wrong_cert_res']})")
    return tot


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
    ok &= check_polar_reg_bound(3) and check_polar_reg_bound(4)
    ok &= check_restriction(4) and check_sandwich(2) and check_sandwich(3)
    sim = simulate_restricted(sessions=4)
    ok &= sim["cert_wrong_margin"] == 0 and sim["cert_wrong_res"] == 0 and sim["cert_margin"] > 0
    if "--sim" in sys.argv:  # the numbers of Section 7.4
        simulate_restricted(sessions=20)
        simulate_restricted(sessions=20, noise_aware=False)
        simulate_restricted(sessions=10, T=20000)
    if "--n5" in sys.argv:
        check_polar_reg_bound(5, exhaustive_classes=False)
        check_known(5)
        data_like(5, trials=150)
    print("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)
