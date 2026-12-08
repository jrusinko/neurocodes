"""Numerical checks for docs/theory/dimension-notions.md (Math track: notions of dimension, DN1-DN22, DR1-DR26).

Run: python docs/theory/dimension_notions_checks.py   (under a minute)
Each check prints PASS/FAIL with the numbers compared, then ALL PASS (or SOME FAILED, exit code 1).
Ranges: every code on n <= 3 neurons (256 codes), 400 random codes on n = 4 and 150 on n = 5 (seed 0).

V1  Proposition V: x in V_K(J_C) iff the subcube Q(x) lies in C. Evaluated exactly (integers) at every point of
    {0,1,2,-1}^n for n <= 3 and {0,1,2}^n for n = 4, both with the generators rho_v (v not in C) and with the
    canonical form from neurocodes.algebra (so the two generating sets have the same variety over Q).
V2  Corollaries V1-V2: maximal_subcubes equals a brute-force list of maximal subcubes (all 3^n of them tried);
    the union of their affine spans equals V on the grid; no span contains another.
V3  Corollary V3: hamming_components equals the number of components of the intersection graph of the spans.
B1  DR8 chain  dim V_K <= VC <= floor(log2|C|), ceil(log2|C|) <= Boolean rank <= n,
    ceil(log2|C|) <= rank_GF2 <= rank_R <= n, VC <= rank_GF2; VC checked by brute force; counts of strict steps;
    the explicit gap families of DR9.
B2  DR10: Boolean rank against real and GF(2) rank: neither bounds the other (explicit matrices; random search).
S1  DR7: simplicial codes (all 166 nonempty complexes on at most 4 vertices, by brute force over
    down-closed families): dim V_K = largest codeword size, components = facets, connected.
H1  DR11: codes of k random open half-planes in R^2 (k = 3..6) and half-spaces in R^3: VC <= d; three discs
    in Venn position give VC 3 in the plane (so DR11 needs half-spaces).
G1  DR12, DR13 and DR14: random intervals on a line: union components from the geometry equal union_components
    of the code; with distinct endpoints the Hamming graph is connected; the two complementary half-planes
    (code {{0},{1}}) and two equal discs ({{}, {0,1}}) give 2 components; three codes show DR13.
L1  DR20: dim_loc <= Leray number on 300 random complexes (n <= 6).
N1  DR27: one added word changes dim V_K, VC, Boolean rank and the linear ranks by at most 1
    (every code and word, n <= 3; 400 random pairs, n = 4);
    the families where components change by n - 1 (one-hot plus the silent word; the cube minus one word).
W1  Worked examples 1 and 2 of the note: every value in their tables.
"""

import sys
from itertools import combinations, product

import numpy as np

from neurocodes import NeuralCode
from neurocodes.algebra import canonical_form
from neurocodes.boolean import boolean_rank
from neurocodes.dimension import leray_number
from neurocodes.notions import (
    code_complex,
    dimension_notions,
    hamming_components,
    linear_rank,
    local_dimension,
    maximal_subcubes,
    subcube_dimension,
    union_components,
    vc_dimension,
)

FAILED = []


def report(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'} {name} {detail}")
    if not ok:
        FAILED.append(name)


def masks(n):
    return list(range(1 << n))


def to_set(m):
    return frozenset(i for i in range(m.bit_length()) if m >> i & 1)


def all_codes(n):
    N = 1 << n
    for bits in range(1 << N):
        yield [to_set(m) for m in range(N) if bits >> m & 1]


def random_codes(n, k, rng):
    N = 1 << n
    for _ in range(k):
        size = int(rng.integers(1, N))
        yield [to_set(int(m)) for m in rng.choice(N, size=size, replace=False)]


def pm_value(sigma, tau, x):
    v = 1
    for i in sigma:
        v *= x[i]
    for j in tau:
        v *= 1 - x[j]
    return v


def q_of_x(x, n):
    """Subcube of words agreeing with x where x is 0/1."""
    free = [i for i in range(n) if x[i] not in (0, 1)]
    base = frozenset(i for i in range(n) if x[i] == 1)
    return {base | frozenset(t) for k in range(len(free) + 1) for t in combinations(free, k)}


def codes_for_checks(rng):
    out = [(3, c) for c in all_codes(3)] + [(2, c) for c in all_codes(2)] + [(1, c) for c in all_codes(1)]
    out += [(4, c) for c in random_codes(4, 400, rng)]
    return out


def brute_max_subcubes(C, n):
    cubes = []
    for pattern in product((0, 1, 2), repeat=n):
        free = [i for i in range(n) if pattern[i] == 2]
        base = frozenset(i for i in range(n) if pattern[i] == 1)
        Q = {base | frozenset(t) for k in range(len(free) + 1) for t in combinations(free, k)}
        if Q <= C:
            cubes.append((frozenset(Q), pattern))
    maximal = [p for Q, p in cubes if not any(Q < Q2 for Q2, _ in cubes)]
    return sorted(maximal)


def pattern_of(a, S, n):
    return tuple(2 if S >> i & 1 else (1 if a >> i & 1 else 0) for i in range(n))


def check_V(rng):
    n_codes = n_points = 0
    bad_v = bad_cf = bad_cubes = bad_union = bad_nest = bad_conn = 0
    for n, code in codes_for_checks(rng):
        C = set(code)
        if not C:
            continue
        n_codes += 1
        non = [to_set(m) for m in masks(n) if to_set(m) not in C]
        cf = canonical_form(NeuralCode(C, n=n)) if len(C) < (1 << n) else set()
        cubes = maximal_subcubes(NeuralCode(C, n=n))
        pats = [pattern_of(a, S, n) for a, S in cubes]
        if sorted(pats) != brute_max_subcubes(C, n):
            bad_cubes += 1
        # V2: no span contains another (span(Q) in span(Q') iff Q subset of Q')
        for p, q in combinations(pats, 2):
            if all(b == 2 or a == b for a, b in zip(p, q)) or all(a == 2 or a == b for a, b in zip(p, q)):
                bad_nest += 1
        values = (0, 1, 2, -1) if n <= 3 else (0, 1, 2)
        for x in product(values, repeat=n):
            n_points += 1
            in_v = all(pm_value(v, frozenset(range(n)) - v, x) == 0 for v in non)
            if in_v != (q_of_x(x, n) <= C):
                bad_v += 1
            in_cf = all(pm_value(g.sigma, g.tau, x) == 0 for g in cf)
            if in_cf != in_v:
                bad_cf += 1
            in_union = any(all(p[i] == 2 or p[i] == x[i] for i in range(n)) for p in pats)
            if in_union != in_v:
                bad_union += 1
        # V3: components of the intersection graph of the spans (spans meet iff patterns compatible)
        k = len(pats)
        parent = list(range(k))

        def find(i, parent=parent):
            while parent[i] != i:
                i = parent[i]
            return i

        for i, j in combinations(range(k), 2):
            if all(a == 2 or b == 2 or a == b for a, b in zip(pats[i], pats[j])):
                parent[find(i)] = find(j)
        if len({find(i) for i in range(k)}) != hamming_components(NeuralCode(C, n=n)):
            bad_conn += 1
    report("V1 Prop V (generators rho_v)", bad_v == 0, f"({n_codes} codes, {n_points} points, {bad_v} mismatches)")
    report("V1 canonical form has the same variety over Q", bad_cf == 0, f"({bad_cf} mismatches)")
    report("V2 maximal subcubes = brute force", bad_cubes == 0, f"({bad_cubes} mismatches)")
    report("V2 union of spans = V on the grid", bad_union == 0, f"({bad_union} mismatches)")
    report("V2 no span contains another", bad_nest == 0, f"({bad_nest} nested pairs)")
    report("V3 components = Hamming components", bad_conn == 0, f"({bad_conn} mismatches)")


def brute_vc(C, n):
    best = 0
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            if len({frozenset(c) & frozenset(S) for c in C}) == 1 << k:
                best = k
    return best


def matrix(C, n):
    words = sorted(C, key=sorted)
    return [[1 if i in w else 0 for w in words] for i in range(n)]


def check_chain(rng):
    bad = bad_vc = total = 0
    strict = [0, 0, 0, 0]
    codes = [(3, c) for c in all_codes(3)] + [(4, c) for c in random_codes(4, 400, rng)]
    codes += [(5, c) for c in random_codes(5, 150, rng)]
    for n, code in codes:
        C = set(code)
        if not C:
            continue
        total += 1
        nc = NeuralCode(C, n=n)
        dv = subcube_dimension(nc)
        vc = vc_dimension(nc)
        if vc != brute_vc(C, n):
            bad_vc += 1
        lg = int(np.floor(np.log2(len(C)) + 1e-12))
        lc = int(np.ceil(np.log2(len(C)) - 1e-12))
        try:
            br = boolean_rank(matrix(C, n), max_candidates=200)[0]
        except ValueError:
            br = None
        r2, rr = linear_rank(nc, "GF2"), linear_rank(nc, "R")
        chain = [dv, vc, lg] + ([br] if br is not None else []) + [n]
        if any(a > b for a, b in zip(chain, chain[1:])):
            bad += 1
        if not (lc <= r2 <= rr <= n and vc <= r2 and (br is None or lc <= br)):
            bad += 1
        for i, (a, b) in enumerate(zip(chain, chain[1:])):
            if a < b and i < 4:
                strict[i] += 1
    report("B1 VC = brute-force shattering", bad_vc == 0, f"({total} codes, {bad_vc} mismatches)")
    report(
        "B1 chain dimV <= VC <= log2|C| <= br, rank_GF2 <= rank_R <= n",
        bad == 0,
        f"({total} codes; strict steps: dimV<VC {strict[0]}, VC<log {strict[1]}, log<br {strict[2]})",
    )
    # DR6 gap families
    ok = True
    for n in range(2, 8):
        onehot = [frozenset()] + [frozenset({i}) for i in range(n)]
        nc = NeuralCode(onehot, n=n)
        br = boolean_rank(matrix(onehot, n))[0]
        ok &= subcube_dimension(nc) == 1 and vc_dimension(nc) == 1 and br == n
        anti = [frozenset(), frozenset(range(n))]
        nc2 = NeuralCode(anti, n=n)
        ok &= subcube_dimension(nc2) == 0 and vc_dimension(nc2) == 1
    report("B1 gap families (one-hot + silent: 1,1,n; {0, all}: 0,1)", ok, "(n = 2..7)")


def check_ranks():
    cyc = np.array([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [1, 0, 0, 1]])
    br_c, rr_c = boolean_rank(cyc.tolist())[0], np.linalg.matrix_rank(cyc)
    comp = 1 - np.eye(6, dtype=int)
    br_j, rr_j = boolean_rank(comp.tolist(), max_candidates=100)[0], np.linalg.matrix_rank(comp)
    report(
        "B2 Boolean rank vs real rank: neither bounds the other",
        br_c > rr_c and br_j < rr_j,
        f"(4-cycle matrix: br {br_c} > rank {rr_c}; J-I of size 6: br {br_j} < rank {rr_j})",
    )

    # GF(2): the same two matrices, as codes (columns = codewords)
    def as_code(M):
        M = np.asarray(M)
        return NeuralCode([frozenset(np.flatnonzero(M[:, j])) for j in range(M.shape[1])], n=M.shape[0])

    g_c, g_j = linear_rank(as_code(cyc), "GF2"), linear_rank(as_code(comp), "GF2")
    report(
        "B2 Boolean rank vs GF(2) rank: neither bounds the other",
        br_c > g_c and br_j < g_j,
        f"(4-cycle: br {br_c} > GF(2) rank {g_c}; J-I of size 6: br {br_j} < GF(2) rank {g_j})",
    )


def down_closed_families(n):
    nonempty = [to_set(m) for m in range(1, 1 << n)]
    for bits in range(1, 1 << len(nonempty)):
        F = {nonempty[i] for i in range(len(nonempty)) if bits >> i & 1}
        if all((f - {v}) in F or len(f) == 1 for f in F for v in f):
            yield F | {frozenset()}


def check_simplicial():
    bad = count = 0
    for F in down_closed_families(4):
        count += 1
        nc = NeuralCode(F, n=4)
        facets = [f for f in F if not any(f < g for g in F)]
        dv = subcube_dimension(nc)
        if dv != max(len(f) for f in F) or len(maximal_subcubes(nc)) != len(facets) or hamming_components(nc) != 1:
            bad += 1
    report(
        "S1 simplicial codes: dim = max face size, components = facets, connected",
        bad == 0,
        f"({count} complexes on 4 vertices, {bad} mismatches)",
    )


def code_of_regions(member):
    """member: (points, k) boolean array; codewords occupied by sampled points."""
    return {frozenset(np.flatnonzero(row)) for row in member}


def check_halfspaces(rng):
    worst = {2: 0, 3: 0}
    for d in (2, 3):
        for _ in range(60):
            k = int(rng.integers(d + 1, 7))
            A = rng.normal(size=(k, d))
            b = rng.normal(size=k)
            P = rng.uniform(-6, 6, size=(20000, d))
            member = (P @ A.T) > b
            C = code_of_regions(member)
            worst[d] = max(worst[d], vc_dimension(NeuralCode(C, n=k)))
    # Venn discs in the plane: three unit discs with centres on a small triangle
    centres = np.array([[0, 0.5], [0.43, -0.25], [-0.43, -0.25]])
    P = rng.uniform(-2, 2, size=(40000, 2))
    member = np.stack([((P - c) ** 2).sum(1) < 1 for c in centres], 1)
    venn = vc_dimension(NeuralCode(code_of_regions(member), n=3))
    report(
        "H1 half-spaces: VC <= d",
        worst[2] <= 2 and worst[3] <= 3,
        f"(max VC {worst[2]} in R^2, {worst[3]} in R^3; 60 arrangements each)",
    )
    report("H1 three Venn discs in the plane have VC 3", venn == 3, f"(VC {venn})")


def check_lines(rng):
    bad_union = bad_conn = 0
    for _ in range(300):
        k = int(rng.integers(2, 8))
        ends = np.sort(rng.uniform(0, 10, size=(k, 2)), axis=1) * rng.uniform(0.2, 1.0)
        # stimulus space X = (0, 10); sample midpoints between all consecutive endpoints, plus the ends
        cuts = np.sort(np.concatenate([[0, 10], ends.ravel()]))
        pts = (cuts[:-1] + cuts[1:]) / 2
        member = (pts[:, None] > ends[None, :, 0]) & (pts[:, None] < ends[None, :, 1])
        C = code_of_regions(member)
        # union components from the geometry: merge overlapping intervals
        order = ends[np.argsort(ends[:, 0])]
        comps, right = 0, -np.inf
        for lo, hi in order:
            if lo > right:
                comps += 1
            right = max(right, hi)
        if union_components(C) != comps:
            bad_union += 1
        if hamming_components(NeuralCode(C, n=k)) != 1:
            bad_conn += 1
    halfplanes = NeuralCode([frozenset({0}), frozenset({1})], n=2)
    discs = NeuralCode([frozenset(), frozenset({0, 1})], n=2)
    trio = [
        ([frozenset(), frozenset({0}), frozenset({1})], 1, 2),
        ([frozenset({0}), frozenset({1})], 2, 2),
        ([frozenset(), frozenset({0, 1})], 2, 1),
    ]
    ok13 = all(hamming_components(NeuralCode(c, n=2)) == h and union_components(c) == u for c, h, u in trio)
    report("G1 two equal discs: 2 components", hamming_components(discs) == 2, f"({hamming_components(discs)})")
    report("G1 DR13 Hamming vs union components: neither bounds the other", ok13, "(codes 1|2, 2|2, 2|1)")
    report("G1 union components = geometry (intervals)", bad_union == 0, f"(300 families, {bad_union} mismatches)")
    report("G1 distinct endpoints => Hamming graph connected", bad_conn == 0, f"({bad_conn} disconnected)")
    report(
        "G1 complementary half-planes: 2 components",
        hamming_components(halfplanes) == 2,
        f"({hamming_components(halfplanes)})",
    )


def check_local(rng):
    bad = 0
    for _ in range(300):
        n = int(rng.integers(3, 7))
        words = [frozenset(np.flatnonzero(rng.random(n) < 0.45)) for _ in range(int(rng.integers(2, 9)))]
        faces = code_complex(words) | {frozenset({i}) for i in range(n)}
        if local_dimension(faces) > leray_number(faces).leray:
            bad += 1
    report("L1 dim_loc <= Leray number", bad == 0, f"(300 random complexes, {bad} violations)")


def check_one_word(rng):
    worst_v = worst_vc = 0
    pairs = []
    for code in all_codes(3):
        C = set(code)
        for m in range(8):
            w = to_set(m)
            if C and w not in C:
                pairs.append((3, C, w))
    for code in random_codes(4, 400, rng):
        C = set(code)
        missing = [to_set(m) for m in range(16) if to_set(m) not in C]
        if missing:
            pairs.append((4, C, missing[int(rng.integers(len(missing)))]))
    for n, C, w in pairs:
        a, b = NeuralCode(C, n=n), NeuralCode(C | {w}, n=n)
        worst_v = max(worst_v, abs(subcube_dimension(b) - subcube_dimension(a)))
        worst_vc = max(worst_vc, abs(vc_dimension(b) - vc_dimension(a)))
        worst_vc = max(worst_vc, abs(boolean_rank(matrix(C | {w}, n))[0] - boolean_rank(matrix(C, n))[0]))
        for f in ("GF2", "R"):
            worst_vc = max(worst_vc, abs(linear_rank(b, f) - linear_rank(a, f)))
    report(
        "N1 one word moves dim V_K, VC, Boolean rank, ranks by <= 1",
        worst_v <= 1 and worst_vc <= 1,
        f"({len(pairs)} code-word pairs; largest changes {worst_v}, {worst_vc})",
    )
    ok = True
    for n in range(3, 7):
        onehot = {frozenset({i}) for i in range(n)}
        ok &= hamming_components(NeuralCode(onehot, n=n)) == n
        ok &= hamming_components(NeuralCode(onehot | {frozenset()}, n=n)) == 1
        cube = {to_set(m) for m in range(1 << n)}
        ok &= len(maximal_subcubes(NeuralCode(cube - {frozenset(range(n))}, n=n))) == n
        ok &= len(maximal_subcubes(NeuralCode(cube, n=n))) == 1
    report("N1 component counts can move by n - 1", ok, "(n = 3..6)")


def check_examples():
    ring = NeuralCode([{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}], n=3)
    want_ring = {
        "DN1 neurons n": 3,
        "DN2 codewords |C|": 6,
        "DN3 simplicial dimension dim Δ(C)": 1,
        "DN4 F2-variety points (= |C|; dimension 0)": 6,
        "DN5 variety dimension over R or C": 1,
        "DN6 irreducible components over R or C": 6,
        "DN7 connected components over R or C": 1,
        "DN8 VC dimension (Boolean independence)": 2,
        "DN9 Boolean rank": 3,
        "DN11 components of the union of fields": 1,
        "DN12 reduced Betti numbers of Δ(C)": {1: 1},
        "DN13 open intervals realise it (odim <= 1)": False,
        "DN14 Leray number L(Δ)": 2,
        "DN15 Helly bound": 2,
        "DN17 interval code at sampled points (sensor-sparse dimension 1)": False,
        "DN19 local dimension dim_loc(Δ)": 1,
    }
    got = dimension_notions(ring)
    bad = {k: (got.get(k), v) for k, v in want_ring.items() if got.get(k) != v}
    report("W1 worked example 1 (three head-direction arcs)", not bad, f"{bad if bad else ''}")
    full = NeuralCode([frozenset(t) for k in range(4) for t in combinations(range(3), k)], n=3)
    want_full = {
        "DN2 codewords |C|": 8,
        "DN3 simplicial dimension dim Δ(C)": 2,
        "DN5 variety dimension over R or C": 3,
        "DN6 irreducible components over R or C": 1,
        "DN7 connected components over R or C": 1,
        "DN8 VC dimension (Boolean independence)": 3,
        "DN9 Boolean rank": 3,
        "DN11 components of the union of fields": 1,
        "DN12 reduced Betti numbers of Δ(C)": {},
        "DN13 open intervals realise it (odim <= 1)": False,
        "DN14 Leray number L(Δ)": 0,
        "DN15 Helly bound": 0,
        "DN17 interval code at sampled points (sensor-sparse dimension 1)": False,
        "DN19 local dimension dim_loc(Δ)": 0,
    }
    got = dimension_notions(full)
    bad = {k: (got.get(k), v) for k, v in want_full.items() if got.get(k) != v}
    report("W1 worked example 2 (three Venn discs)", not bad, f"{bad if bad else ''}")


def main():
    rng = np.random.default_rng(0)
    check_V(rng)
    check_chain(rng)
    check_ranks()
    check_simplicial()
    check_halfspaces(rng)
    check_lines(rng)
    check_local(rng)
    check_one_word(rng)
    check_examples()
    if FAILED:
        print("SOME FAILED:", FAILED)
        sys.exit(1)
    print("ALL PASS")


if __name__ == "__main__":
    main()
