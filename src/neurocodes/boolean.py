r"""Boolean-matrix structure of a code on a small stimulus set: interval orders and Boolean rank.

The input is a 0/1 matrix ``M`` with one row per neuron and one column per
stimulus (for taste: the neurons x tastes matrix of taste fields).

**Interval orders (consecutive ones).**  An ordering of the columns is an
*interval order* for ``M`` when every row's ones are consecutive in it, i.e.
every receptive field is an interval of a line on which the stimuli sit.
For taste, the hypothesis that gustatory cortex codes *palatability* predicts
that the palatability order (sucrose, NaCl, citric acid, quinine) is such an
order, approximately.  For noisy matrices we use the *flip cost*: the fewest
entries (or the least total weight of entries) to change so that every row
becomes an interval.  For a fixed order this is a maximum-subarray problem per
row (Proposition 3 of docs/theory/taste-boolean-structure.md); for few
columns all orders are enumerated.

**Boolean rank.**  The Boolean rank of ``M`` is the least ``k`` with
``M = B ∘ C`` (Boolean product) for ``B`` n x k and ``C`` k x m.  Read on
rows: the least number of *generators* (subsets of stimuli) such that every
receptive field is a union of generators.  It is computed exactly here for
up to about 6 columns, together with the best rank-k approximation (fewest
flips) for each k.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations, permutations
from math import comb

import numpy as np

PALATABILITY_ORDER = ("sucrose", "NaCl", "citric acid", "quinine")


# ----------------------------------------------------------------- intervals
def is_interval(row) -> bool:
    """True when the ones of ``row`` are consecutive (an empty row counts)."""
    idx = np.flatnonzero(np.asarray(row, dtype=bool))
    return idx.size == 0 or idx[-1] - idx[0] + 1 == idx.size


def interval_cost(row, weights=None) -> tuple[float, tuple[int, int] | None]:
    """Least total weight of entries to flip so that ``row`` becomes an interval.

    Returns ``(cost, (a, b))`` where ``row[a:b]`` is the best interval
    (``None`` for the empty interval).  With unit weights the cost is a
    number of flips.  Uses cost(I) = sum of weights on ones - sum over I of
    s_t, with s_t = +w_t on ones and -w_t on zeros, so the best I is a maximum
    subarray of s (Kadane), and the empty interval when that maximum is < 0.
    """
    row = np.asarray(row, dtype=bool)
    w = np.ones(row.size) if weights is None else np.asarray(weights, dtype=float)
    s = np.where(row, w, -w)
    best, best_ab = 0.0, None
    cur, start = 0.0, 0
    for t, v in enumerate(s):
        if cur <= 0:
            cur, start = v, t
        else:
            cur += v
        if cur > best + 1e-12:
            best, best_ab = cur, (start, t + 1)
    return float(w[row].sum() - best), best_ab


def column_orders(m: int):
    """All orderings of ``m`` columns, one from each pair (order, reverse)."""
    for p in permutations(range(m)):
        if p[0] < p[-1] or m == 1:
            yield p


@dataclass(frozen=True)
class OrderScore:
    order: tuple  # column indices
    cost: float  # least total (weighted) flips to make every row an interval
    violations: int  # rows that are not intervals in this order

    def names(self, labels) -> tuple:
        return tuple(labels[i] for i in self.order)


def order_score(M, order, weights=None) -> OrderScore:
    M = np.asarray(M, dtype=bool)
    order = list(order)
    W = None if weights is None else np.asarray(weights, dtype=float)[:, order]
    cost = 0.0
    viol = 0
    for r in range(M.shape[0]):
        row = M[r, order]
        if not is_interval(row):
            viol += 1
            cost += interval_cost(row, None if W is None else W[r])[0]
    return OrderScore(tuple(order), cost, viol)


def rank_orders(M, weights=None) -> list[OrderScore]:
    """Every column order (up to reversal), best (lowest cost) first."""
    M = np.asarray(M, dtype=bool)
    scores = [order_score(M, o, weights) for o in column_orders(M.shape[1])]
    return sorted(scores, key=lambda s: (s.cost, s.violations, s.order))


def noninterval_probability(k: int, m: int) -> float:
    """P(a uniformly random k-subset of m points on a line is not an interval) = 1 - (m-k+1)/C(m,k)."""
    if k <= 1 or k >= m:
        return 0.0
    return 1.0 - (m - k + 1) / comb(m, k)


def violation_null_pvalue(M, order) -> tuple[int, float, float]:
    """Exact test of "rows are intervals in ``order`` more often than random sets of the same sizes".

    Null: each row is replaced by a uniformly random subset of the columns
    with the same number of ones, independently across rows.  The number of
    non-interval rows is then a sum of independent Bernoulli(q_k) variables
    (Proposition 4).  Returns ``(observed violations, expected, P(V <= observed))``.
    """
    M = np.asarray(M, dtype=bool)
    m = M.shape[1]
    sizes = M.sum(axis=1)
    qs = [noninterval_probability(int(k), m) for k in sizes]
    dist = np.array([1.0])
    for q in qs:
        if q == 0:
            continue
        dist = np.convolve(dist, [1 - q, q])
    v = order_score(M, order).violations
    return v, float(sum(qs)), float(dist[: v + 1].sum())


def order_permutation_null(matrices, orders) -> dict:
    """Pooled test of hypothesised column orders that keeps the dependence between rows (P4d).

    ``matrices`` is a list of Boolean matrices (one per session, rows = neurons)
    and ``orders`` the hypothesised column order of each.  The null is that each
    session's column labels are exchangeable with respect to its matrix: the
    hypothesised order is a uniformly random order, independently across
    sessions.  The rows of a matrix are never resampled, so any dependence
    between the neurons of a session is kept.  The statistic is the total number
    of non-interval rows, ``sum_s V_s(order_s)``; under the null ``V_s`` is
    uniform over the ``m!/2`` orders up to reversal, and the pooled law is the
    convolution of these, so the p-value ``P(total <= observed)`` is exact.

    Returns the observed total, its null mean, the exact p-value and, per
    session, the hypothesised order's violations, the best order's and the
    one-session p-value ``#{orders with V <= V_obs} / #orders``.
    """
    dist = np.array([1.0])
    total = 0
    mean = 0.0
    per = []
    for M, order in zip(matrices, orders):
        M = np.asarray(M, dtype=bool)
        vs = np.array([order_score(M, o).violations for o in column_orders(M.shape[1])])
        v = order_score(M, order).violations
        total += v
        mean += vs.mean()
        pmf = np.bincount(vs, minlength=vs.max() + 1) / len(vs)
        dist = np.convolve(dist, pmf)
        per.append(dict(violations=int(v), best=int(vs.min()), p_value=float((vs <= v).mean()), n_orders=len(vs)))
    return dict(
        violations=int(total),
        expected=float(mean),
        p_value=float(min(1.0, dist[: total + 1].sum())),
        sessions=per,
    )


def best_common_order_null(matrices, n_sim: int = 2000, seed: int = 0) -> dict:
    """Column-permutation null for the best order shared by all sessions (P4e).

    The statistic is ``min over orders π of sum_s V_s(π)``: the best single
    order for the pooled sessions.  Under the null of P4d each session's columns
    are relabelled by an independent uniform permutation; rows are never
    resampled, so dependence between neurons is kept.  Monte Carlo over
    ``n_sim`` draws; p-value ``(1 + #{sim <= obs}) / (n_sim + 1)``.
    """
    rng = np.random.default_rng(seed)
    Ms = [np.asarray(M, dtype=bool) for M in matrices]
    m = Ms[0].shape[1]
    perms = list(permutations(range(m)))
    orders = list(column_orders(m))
    # V[s][perm index][order index]: violations of order o after relabelling by perm
    tabs = []
    for M in Ms:
        tab = np.array([[order_score(M[:, list(p)], o).violations for o in orders] for p in perms])
        tabs.append(tab)
    obs_tot = sum(t[0] for t in tabs)  # perms[0] is the identity
    obs = int(obs_tot.min())
    best = orders[int(np.argmin(obs_tot))]
    sims = np.empty(n_sim)
    for k in range(n_sim):
        tot = sum(t[rng.integers(len(perms))] for t in tabs)
        sims[k] = tot.min()
    return dict(
        best_order=tuple(int(i) for i in best),
        violations=obs,
        null_mean=float(sims.mean()),
        null_sd=float(sims.std()),
        p_value=float((1 + (sims <= obs).sum()) / (n_sim + 1)),
    )


def random_same_sizes(M, rng) -> np.ndarray:
    """Each row replaced by a uniformly random set of the same size (the null of Proposition 4)."""
    M = np.asarray(M, dtype=bool)
    out = np.zeros_like(M)
    m = M.shape[1]
    for r, k in enumerate(M.sum(axis=1)):
        out[r, rng.choice(m, size=int(k), replace=False)] = True
    return out


def best_order_null(M, n_sim: int = 2000, seed: int = 0) -> dict:
    """Monte Carlo for the *best* order under the same-sizes null.

    Returns the observed least violation count over all orders, its null
    distribution's p-value P(min V_null <= min V_obs), and the observed
    margin between the best order and the second best.
    """
    M = np.asarray(M, dtype=bool)
    rng = np.random.default_rng(seed)
    obs = rank_orders(M)
    vmin = min(s.violations for s in obs)
    sims = np.array([min(s.violations for s in rank_orders(random_same_sizes(M, rng))) for _ in range(n_sim)])
    return dict(
        min_violations=vmin,
        p_value=float((1 + (sims <= vmin).sum()) / (n_sim + 1)),
        null_mean=float(sims.mean()),
    )


# --------------------------------------------------------------- Boolean rank
def _masks(M) -> list[int]:
    M = np.asarray(M, dtype=bool)
    return [int(sum(1 << j for j in np.flatnonzero(r))) for r in M]


def _intersection_closure(rows: set[int]) -> set[int]:
    closure = set(rows)
    frontier = set(rows)
    while frontier:
        new = {a & b for a in frontier for b in closure} - closure
        closure |= new
        frontier = new
    closure.discard(0)
    return closure


def boolean_rank(M, max_candidates: int = 40) -> tuple[int, list[int]]:
    """Exact Boolean rank of ``M`` and one optimal set of generators (as column bitmasks).

    Generators can be taken to be intersections of rows (Proposition 5), so
    the search runs over the intersection closure of the distinct rows by
    increasing size.  Exponential in general; fine for a handful of columns.
    """
    rows = {r for r in _masks(M) if r}
    if not rows:
        return 0, []
    cands = sorted(_intersection_closure(rows))
    if len(cands) > max_candidates:
        raise ValueError(f"{len(cands)} candidate generators; too many for exact search")
    for k in range(1, len(rows) + 1):
        for gens in combinations(cands, k):
            if all(_union_below(r, gens) == r for r in rows):
                return k, list(gens)
    raise AssertionError("unreachable: the rows themselves generate")


def _union_below(r: int, gens) -> int:
    u = 0
    for g in gens:
        if g & ~r == 0:
            u |= g
    return u


def join_irreducible_count(M) -> int:
    """Number of union-irreducible elements of the union closure of the rows (the 'row rank')."""
    rows = {r for r in _masks(M) if r}
    closure = set(rows)
    frontier = set(rows)
    while frontier:
        new = {a | b for a in frontier for b in closure} - closure
        closure |= new
        frontier = new
    irr = 0
    for x in closure:
        below = [y for y in closure if y != x and y & ~x == 0]
        u = 0
        for y in below:
            u |= y
        if u != x:
            irr += 1
    return irr


def factorization_cost(M, generators, weights=None) -> tuple[float, np.ndarray]:
    """Least total (weighted) flips so that every row is a union of some of ``generators``.

    Returns the cost and the approximating 0/1 matrix.  Each row picks, among
    all 2^k unions of generators, the one nearest to it.
    """
    M = np.asarray(M, dtype=bool)
    n, m = M.shape
    W = np.ones((n, m)) if weights is None else np.asarray(weights, dtype=float)
    k = len(generators)
    G = np.array([[(g >> j) & 1 for j in range(m)] for g in generators], dtype=bool).reshape(k, m)
    unions = np.zeros((1 << k, m), dtype=bool)
    for s in range(1, 1 << k):
        unions[s] = G[[i for i in range(k) if (s >> i) & 1]].any(axis=0)
    # cost[r, s] = sum_j W[r, j] * (M[r, j] != unions[s, j])
    cost = (W * M) @ (~unions).T.astype(float) + (W * ~M) @ unions.T.astype(float)
    best = cost.argmin(axis=1)
    return float(cost[np.arange(n), best].sum()), unions[best]


def best_factorization(M, k: int, weights=None) -> tuple[float, list[int], np.ndarray]:
    """Best rank-``k`` Boolean approximation of ``M`` by exhaustive search over generator sets.

    Generators range over all nonempty subsets of the columns, so this is
    exact but only for few columns (``m`` up to about 5).
    """
    M = np.asarray(M, dtype=bool)
    m = M.shape[1]
    if k == 0:
        W = np.ones(M.shape) if weights is None else np.asarray(weights, dtype=float)
        return float((W * M).sum()), [], np.zeros_like(M)
    best = (np.inf, None, None)
    for gens in combinations(range(1, 1 << m), k):
        c, A = factorization_cost(M, gens, weights)
        if c < best[0] - 1e-12:
            best = (c, list(gens), A)
    return best


def rank_profile(M, weights=None, max_k: int | None = None) -> list[tuple[int, float, list[int]]]:
    """``(k, least flips, generators)`` for k = 0..max_k (default: number of columns)."""
    M = np.asarray(M, dtype=bool)
    max_k = M.shape[1] if max_k is None else max_k
    out = []
    for k in range(max_k + 1):
        c, g, _ = best_factorization(M, k, weights)
        out.append((k, c, g))
        if c == 0:
            break
    return out


def mask_to_names(mask: int, labels) -> tuple:
    return tuple(labels[j] for j in range(len(labels)) if (mask >> j) & 1)
