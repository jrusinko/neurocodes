"""Interval codes: neural codes realisable by intervals on a line (1-D convexity).

A code is realisable by intervals on a line, observed at finitely many points
(Rosen and Zhang's *sensor-sparse* regime; this is the right notion for a
track discretised into position bins), exactly when its codewords can be put
in an order in which every neuron's codewords are consecutive: the
words x neurons matrix has the **consecutive-ones property** (C1P).  Reading
codewords from one end of the track to the other gives such an order, and
conversely each neuron's block of consecutive words is its interval.  See
``docs/theory/interval-codes.md`` and Rosen and Zhang, *Convex neural codes
in dimension 1* (arXiv:1702.06907), Proposition 2.1 and Corollary 3.2.

The C1P is decided with a **PQ-tree** (Booth and Lueker 1976).  The
implementation below uses the standard reduction templates but relabels the
tree on every reduction instead of Booth and Lueker's amortised bookkeeping,
so it takes O(n_neurons x n_words) time rather than linear time.  That is
milliseconds for the codes met here (at most a few hundred words).

Noisy codes are never exactly interval codes, because noise adds stray words.
:func:`greedy_interval_subcode` keeps the most frequent words that are
jointly an interval code, and :func:`fit_intervals` fits one interval per
neuron along a fixed word order with the fewest bit flips (exact, by a
maximum-subarray scan); :func:`fit_k_intervals` allows up to k intervals
per neuron (cells with two place fields).  ``docs/theory/interval-codes.md`` gives the
consistency results and why the exact "fewest changes" problems are hard.
"""

from __future__ import annotations

import itertools
from collections.abc import Hashable, Iterable, Sequence
from dataclasses import dataclass, field

import numpy as np

from .code import NeuralCode

# ---------------------------------------------------------------------------
# PQ-trees
# ---------------------------------------------------------------------------


class _Node:
    __slots__ = ("kind", "children", "leaf")

    def __init__(self, kind: str, children: list | None = None, leaf=None):
        self.kind = kind  # "L" (leaf), "P" (any order), "Q" (fixed order up to reversal)
        self.children = children or []
        self.leaf = leaf

    def leaves(self) -> list:
        if self.kind == "L":
            return [self.leaf]
        out = []
        for c in self.children:
            out += c.leaves()
        return out

    def __repr__(self) -> str:
        if self.kind == "L":
            return repr(self.leaf)
        inner = " ".join(map(repr, self.children))
        return f"{{{inner}}}" if self.kind == "P" else f"[{inner}]"


class _Fail(Exception):
    pass


_EMPTY, _FULL, _PARTIAL = 0, 1, 2


def _p(children: list) -> _Node:
    return children[0] if len(children) == 1 else _Node("P", children)


def _q(children: list) -> _Node:
    if len(children) == 1:
        return children[0]
    if len(children) == 2:
        return _Node("P", children)  # a 2-child Q-node allows both orders, like a P-node
    return _Node("Q", children)


class PQTree:
    """All orders of ``items`` in which given subsets are consecutive.

    >>> t = PQTree("abcd")
    >>> t.reduce({"a", "c"}) and t.reduce({"c", "d"})
    True
    >>> t.frontier() in (["b", "a", "c", "d"], ["d", "c", "a", "b"], ["a", "c", "d", "b"], ["b", "d", "c", "a"])
    True
    """

    def __init__(self, items: Iterable[Hashable]):
        items = list(items)
        if len(set(items)) != len(items):
            raise ValueError("items must be distinct")
        self.items = items
        leaves = [_Node("L", leaf=x) for x in items]
        self.root: _Node | None = _p(leaves) if leaves else None

    # ------------------------------------------------------------- queries
    def frontier(self) -> list:
        """One admissible order (left to right)."""
        return self.root.leaves() if self.root else []

    def random_frontier(self, rng: np.random.Generator) -> list:
        """An admissible order chosen by permuting P-nodes and flipping Q-nodes at random."""

        def walk(nd):
            if nd.kind == "L":
                return [nd.leaf]
            ch = list(nd.children)
            if nd.kind == "P":
                ch = [ch[i] for i in rng.permutation(len(ch))]
            elif rng.random() < 0.5:
                ch = ch[::-1]
            return [x for c in ch for x in walk(c)]

        return walk(self.root) if self.root else []

    def all_frontiers(self) -> set[tuple]:
        """Every admissible order (exponential; for testing small trees)."""

        def walk(nd):
            if nd.kind == "L":
                return [(nd.leaf,)]
            subs = [walk(c) for c in nd.children]
            if nd.kind == "P":
                orders = itertools.permutations(range(len(subs)))
            else:
                k = len(subs)
                orders = [tuple(range(k)), tuple(range(k - 1, -1, -1))]
            out = []
            for o in orders:
                for combo in itertools.product(*[subs[i] for i in o]):
                    out.append(tuple(x for part in combo for x in part))
            return out

        return set(walk(self.root)) if self.root else {()}

    # ----------------------------------------------------------- reduction
    def reduce(self, subset: Iterable[Hashable]) -> bool:
        """Restrict to orders where ``subset`` is consecutive.  Returns False (tree unchanged) if impossible."""
        S = set(subset)
        unknown = S - set(self.items)
        if unknown:
            raise ValueError(f"unknown items {sorted(map(repr, unknown))}")
        if len(S) <= 1 or len(S) == len(self.items):
            return True
        count: dict[int, tuple[int, int]] = {}

        def label(nd):
            if nd.kind == "L":
                c = (int(nd.leaf in S), 1)
            else:
                cs = [label(ch) for ch in nd.children]
                c = (sum(a for a, _ in cs), sum(b for _, b in cs))
            count[id(nd)] = c
            return c

        label(self.root)

        def status(nd):
            s, tot = count[id(nd)]
            return _EMPTY if s == 0 else _FULL if s == tot else _PARTIAL

        def group(nodes):
            return _p(nodes)

        def partial_seq(nd) -> list:
            """Children of a singly-partial node as a Q-sequence ordered empty -> full."""
            if nd.kind == "P":
                E = [c for c in nd.children if status(c) == _EMPTY]
                F = [c for c in nd.children if status(c) == _FULL]
                Pa = [c for c in nd.children if status(c) == _PARTIAL]
                if len(Pa) > 1:
                    raise _Fail
                seq = [group(E)] if E else []
                if Pa:
                    seq += partial_seq(Pa[0])
                if F:
                    seq.append(group(F))
                return seq
            if nd.kind == "Q":
                for ch in (nd.children, nd.children[::-1]):
                    st = [status(c) for c in ch]
                    if _is_e_pa_f(st):
                        seq = []
                        for c, s in zip(ch, st):
                            seq += partial_seq(c) if s == _PARTIAL else [c]
                        return seq
                raise _Fail
            raise _Fail  # a leaf is never partial

        def process_root(nd) -> _Node:
            if status(nd) == _FULL:
                return nd
            st = [status(c) for c in nd.children]
            if nd.kind == "P":
                E = [c for c, s in zip(nd.children, st) if s == _EMPTY]
                F = [c for c, s in zip(nd.children, st) if s == _FULL]
                Pa = [c for c, s in zip(nd.children, st) if s == _PARTIAL]
                if len(Pa) > 2:
                    raise _Fail
                if not Pa:
                    return _p(E + [group(F)])
                q = partial_seq(Pa[0]) + ([group(F)] if F else [])
                if len(Pa) == 2:
                    q += partial_seq(Pa[1])[::-1]
                qn = _q(q)
                return _p(E + [qn]) if E else qn
            # Q-node: E* [Pa] F* [Pa] E*
            nonempty = [i for i, s in enumerate(st) if s != _EMPTY]
            lo, hi = nonempty[0], nonempty[-1]
            if any(st[i] != _FULL for i in range(lo + 1, hi)):
                raise _Fail
            seq = []
            for i, c in enumerate(nd.children):
                if i == lo and st[i] == _PARTIAL:
                    seq += partial_seq(c)
                elif i == hi and st[i] == _PARTIAL:
                    seq += partial_seq(c)[::-1]
                else:
                    seq.append(c)
            return _q(seq)

        # pertinent root: deepest node containing all of S
        path = [self.root]
        while True:
            nxt = [c for c in path[-1].children if count[id(c)][0] == len(S)]
            if not nxt:
                break
            path.append(nxt[0])
        try:
            new = process_root(path[-1])
        except _Fail:
            return False
        if len(path) == 1:
            self.root = new
        else:
            parent = path[-2]
            parent.children = [new if c is path[-1] else c for c in parent.children]
        return True


def _is_e_pa_f(st: list[int]) -> bool:
    """Statuses of the form EMPTY* PARTIAL? FULL*."""
    i, k = 0, len(st)
    while i < k and st[i] == _EMPTY:
        i += 1
    if i < k and st[i] == _PARTIAL:
        i += 1
    while i < k and st[i] == _FULL:
        i += 1
    return i == k


def consecutive_ones_order(items: Sequence[Hashable], subsets: Iterable[Iterable[Hashable]]) -> PQTree | None:
    """PQ-tree of all orders of ``items`` making every subset consecutive, or None if there is none."""
    t = PQTree(items)
    for s in subsets:
        if not t.reduce(s):
            return None
    return t


def has_c1p_bruteforce(items: Sequence[Hashable], subsets: Iterable[Iterable[Hashable]]) -> set[tuple]:
    """All orders making every subset consecutive, by enumeration (for tests)."""
    subsets = [set(s) for s in subsets]
    ok = set()
    for perm in itertools.permutations(items):
        pos = {x: i for i, x in enumerate(perm)}
        if all(not s or max(pos[x] for x in s) - min(pos[x] for x in s) + 1 == len(s) for s in subsets):
            ok.add(perm)
    return ok


# ---------------------------------------------------------------------------
# Interval codes
# ---------------------------------------------------------------------------


def _neuron_sets(words: Iterable[frozenset], n: int) -> list[list[frozenset]]:
    words = list(words)
    return [[w for w in words if i in w] for i in range(n)]


def interval_tree(code: NeuralCode | Iterable[frozenset], n: int | None = None) -> PQTree | None:
    """PQ-tree of all interval orders of the nonempty codewords, or None if the code is not an interval code.

    The empty word, if present, can always go at either end and is left out.
    """
    if isinstance(code, NeuralCode):
        n, words = code.n, code.codewords
    else:
        words = {frozenset(w) for w in code}
        n = n if n is not None else 1 + max((max(w) for w in words if w), default=-1)
    words = sorted((w for w in words if w), key=lambda w: (len(w), sorted(w)))
    return consecutive_ones_order(words, _neuron_sets(words, n))


def circular_tree(code: NeuralCode | Iterable[frozenset], n: int | None = None) -> PQTree | None:
    """PQ-tree whose frontiers, read cyclically, are the arc orders of the words on a circle (None if none).

    Uses Tucker's reduction: a family has the circular-ones property iff,
    after complementing every set that contains a fixed item, it has the
    consecutive-ones property; a linear order for the new family is a cyclic
    order for the old one.  Here the empty word is an ordinary item, because
    on a circle silence has to sit somewhere between the arcs.
    """
    if isinstance(code, NeuralCode):
        n, words = code.n, code.codewords
    else:
        words = {frozenset(w) for w in code}
        n = n if n is not None else 1 + max((max(w) for w in words if w), default=-1)
    items = sorted(words, key=lambda w: (len(w), sorted(w)))
    if not items:
        return PQTree([])
    pivot = items[0]
    sets = []
    for i in range(n):
        s = [w for w in items if i in w]
        sets.append([w for w in items if i not in w] if i in pivot else s)
    return consecutive_ones_order(items, sets)


def is_circular_interval_code(code, n: int | None = None) -> bool:
    """Is the code realisable by arcs of a circle observed at finitely many points (sensor-sparse)?"""
    return circular_tree(code, n) is not None


def interval_order(code, n: int | None = None) -> list[frozenset] | None:
    """One order of the nonempty codewords along a line, or None if the code is not an interval code."""
    t = interval_tree(code, n)
    return None if t is None else t.frontier()


def is_interval_code(code, n: int | None = None, dense: bool = False) -> bool:
    """Is the code realisable by intervals on a line?

    ``dense=False`` (default): observed at finitely many points (sensor-sparse;
    the setting of a discretised track).  ``dense=True``: every point of the
    real line is observed and the intervals are open (sensor-dense, the usual
    setting of convex codes).  The dense test follows Rosen and Zhang,
    Theorem 3.11: take any interval order and, between neighbours that are
    incomparable, the intersection must be a codeword.
    """
    words = code.codewords if isinstance(code, NeuralCode) else {frozenset(w) for w in code}
    if not dense:
        return interval_tree(words, n if not isinstance(code, NeuralCode) else code.n) is not None
    nn = (
        code.n
        if isinstance(code, NeuralCode)
        else (n if n is not None else 1 + max((max(w) for w in words if w), default=-1))
    )
    items = sorted(words, key=lambda w: (len(w), sorted(w)))  # here the empty word is an ordinary column
    t = consecutive_ones_order(items, _neuron_sets(items, nn))
    if t is None:
        return False
    order = t.frontier()
    for x, y in zip(order, order[1:]):
        if not (x <= y or y <= x) and (x & y) not in words:
            return False
    return True


def incompatibility_bipartite(code, n: int | None = None) -> bool:
    """McConnell's certificate: C1P holds iff the incompatibility graph is bipartite (independent check for tests)."""
    words = code.codewords if isinstance(code, NeuralCode) else {frozenset(w) for w in code}
    nn = (
        code.n
        if isinstance(code, NeuralCode)
        else (n if n is not None else 1 + max((max(w) for w in words if w), default=-1))
    )
    words = sorted((w for w in words if w), key=lambda w: (len(w), sorted(w)))
    k = len(words)
    adj: dict[tuple, set] = {(a, b): set() for a in range(k) for b in range(k) if a != b}
    for a, b in adj:
        adj[(a, b)].add((b, a))
    for i in range(nn):
        for a in range(k):
            if i not in words[a]:
                continue
            for c in range(k):
                if c == a or i not in words[c]:
                    continue
                for b in range(k):
                    if b != a and b != c and i not in words[b]:
                        adj[(a, b)].add((b, c))
                        adj[(b, c)].add((a, b))
    color: dict[tuple, int] = {}
    for s in adj:
        if s in color:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if v not in color:
                    color[v] = 1 - color[u]
                    stack.append(v)
                elif color[v] == color[u]:
                    return False
    return True


# ---------------------------------------------------------------------------
# Noisy codes
# ---------------------------------------------------------------------------


@dataclass
class IntervalFit:
    """Result of :func:`greedy_interval_subcode`."""

    kept: list[frozenset]  # nonempty words kept, in an interval order
    rejected: list[frozenset]  # words whose addition would break the interval property, most frequent first
    tree: PQTree
    counts: dict  # word -> count for every word considered
    total: int  # observations in the code (including words not considered)
    first_rejected_count: int  # count of the most frequent rejected word (0 if none)

    @property
    def rejected_mass(self) -> float:
        """Share of observations whose word was rejected."""
        return sum(self.counts[w] for w in self.rejected) / self.total if self.total else float("nan")

    def neuron_blocks(self, n: int, order: Sequence[frozenset] | None = None) -> np.ndarray:
        """(n, 2) first and last index of each neuron's block in the order (NaN for neurons in no kept word)."""
        order = self.kept if order is None else order
        out = np.full((n, 2), np.nan)
        for k, w in enumerate(order):
            for i in w:
                if np.isnan(out[i, 0]):
                    out[i, 0] = k
                out[i, 1] = k
        return out

    def components(self) -> list[list[frozenset]]:
        """Kept words split into the blocks whose relative order and orientation the data leave free.

        These are the children of the PQ-tree root when the root is a P-node,
        otherwise the whole order.  Within a block the order is determined up
        to reversal and to the freedom of deeper P-nodes.
        """
        root = self.tree.root
        if root is None:
            return []
        if root.kind == "P":
            return [c.leaves() for c in root.children]
        return [root.leaves()]

    def neuron_components(self, n: int, order: Sequence[frozenset] | None = None) -> tuple[np.ndarray, np.ndarray]:
        """(component id, mean position within its component) per neuron; -1 / NaN for neurons in no kept word.

        ``order`` is any admissible order (default: :attr:`kept`), e.g. from
        ``self.tree.random_frontier(rng)``.
        """
        order = self.kept if order is None else list(order)
        comp_of = {w: c for c, words in enumerate(self.components()) for w in words}
        comp = np.full(n, -1)
        pos = np.full(n, np.nan)
        idx: dict[int, list[int]] = {}
        seen: dict[int, int] = {}
        for w in order:
            c = comp_of[w]
            k = seen.get(c, 0)
            seen[c] = k + 1
            for i in w:
                comp[i] = c
                idx.setdefault(i, []).append(k)
        for i, ks in idx.items():
            pos[i] = float(np.mean(ks))
        return comp, pos


def greedy_interval_subcode(
    code: NeuralCode, min_count: int = 1, max_words: int | None = None, circular: bool = False
) -> IntervalFit:
    """Add words in decreasing frequency, keeping each one whose addition leaves an interval code.

    Under the margin condition of ``docs/theory/interval-codes.md`` (every true
    word more frequent than every noise word) this keeps the whole true code
    when it is an interval code, and its rejected mass is then a lower bound
    for how far the true code is from being one when it is not.  The exact
    "fewest deletions" problem is NP-hard, so this is a heuristic outside that
    regime.  With ``circular=True`` the words must instead be arcs of a
    circle (the empty word then takes part, since it marks gaps between arcs).
    """
    cand = [(w, k) for w, k in code.counts.most_common() if (w or circular) and k >= min_count]
    if max_words is not None:
        cand = cand[:max_words]
    kept: list[frozenset] = []
    rejected: list[frozenset] = []
    tree = PQTree([])
    first = 0
    for w, _k in cand:
        trial = kept + [w]
        t = circular_tree(trial, code.n) if circular else consecutive_ones_order(trial, _neuron_sets(trial, code.n))
        if t is None:
            rejected.append(w)
            first = first or code.counts[w]
        else:
            kept, tree = trial, t
    return IntervalFit(
        kept=tree.frontier(),
        rejected=rejected,
        tree=tree,
        counts={w: code.counts[w] for w, _ in cand},
        total=code.total,
        first_rejected_count=first,
    )


def max_subarray(scores: np.ndarray) -> tuple[int, int, float]:
    """Kadane: (start, stop, value) of the best contiguous block, stop exclusive; (0, 0, 0.0) when all scores < 0."""
    best, best_lo, best_hi = 0.0, 0, 0
    cur, lo = 0.0, 0
    for i, s in enumerate(scores):
        if cur <= 0:
            cur, lo = s, i
        else:
            cur += s
        if cur > best:
            best, best_lo, best_hi = cur, lo, i + 1
    return best_lo, best_hi, float(best)


@dataclass
class OrderedIntervalFit:
    """Intervals along a fixed order of positions, fitted by :func:`fit_intervals`."""

    intervals: np.ndarray  # (n, 2) start, stop (exclusive) per neuron; start == stop means empty
    flips: float  # total weighted bit changes needed
    weight: float  # total weight (observations)
    n: int = 0
    extra: dict = field(default_factory=dict)

    @property
    def flips_per_observation(self) -> float:
        return self.flips / self.weight if self.weight else float("nan")

    def words(self, m: int) -> list[frozenset]:
        """Codeword at each of the m positions under the fitted intervals."""
        return [
            frozenset(i for i in range(self.n) if self.intervals[i, 0] <= k < self.intervals[i, 1]) for k in range(m)
        ]


def fit_intervals(
    B: np.ndarray, weights: np.ndarray | None = None, log_odds: np.ndarray | None = None
) -> OrderedIntervalFit:
    """Best interval per neuron along the row order of a 0/1 matrix.

    ``B`` is (positions x neurons), rows in the order along the line; ``weights``
    are row multiplicities.  By default each neuron's interval minimises the
    number of bit flips (weighted), which is exact: flips = ones outside +
    zeros inside, and the best block maximises sum(+1 for ones, -1 for zeros).
    With ``log_odds`` = (n, 2) array of (log((1-delta)/eps), log(delta/(1-eps)))
    per neuron the interval maximises the bit-flip likelihood instead.
    """
    B = np.asarray(B, dtype=bool)
    m, n = B.shape
    w = np.ones(m) if weights is None else np.asarray(weights, dtype=float)
    iv = np.zeros((n, 2), dtype=int)
    flips = 0.0
    for i in range(n):
        if log_odds is None:
            s = np.where(B[:, i], 1.0, -1.0) * w
        else:
            s = np.where(B[:, i], log_odds[i, 0], log_odds[i, 1]) * w
        lo, hi, _ = max_subarray(s)
        iv[i] = lo, hi
        inside = np.zeros(m, dtype=bool)
        inside[lo:hi] = True
        flips += float((w * (B[:, i] != inside)).sum())
    return OrderedIntervalFit(intervals=iv, flips=flips, weight=float(w.sum()), n=n)


def max_k_subarrays(scores: np.ndarray, k: int) -> tuple[list[tuple[int, int]], float]:
    """Best set of at most ``k`` disjoint, non-adjacent blocks of a sequence (largest total score).

    Returns ``(blocks, value)`` with blocks ``(start, stop)`` (stop exclusive), in
    order along the sequence; two returned blocks are always separated by at
    least one position.  ``k = 1`` is :func:`max_subarray`.  Exact dynamic
    programme in O(len(scores) * k) time (``interval-codes.md``, Proposition 12).
    """
    s = np.asarray(scores, dtype=float)
    m = len(s)
    if k < 1 or m == 0:
        return [], 0.0
    NEG = -np.inf
    # out[j]: best value with j blocks used, currently outside a block; inn[j]: inside block j
    out = np.full(k + 1, NEG)
    out[0] = 0.0
    inn = np.full(k + 1, NEG)
    # back-pointers: for inn, whether block j was opened at this position (True) or continued
    opened = np.zeros((m, k + 1), dtype=bool)
    # for out, whether the state came from closing a block (True) or staying outside
    closed = np.zeros((m, k + 1), dtype=bool)
    for t in range(m):
        new_inn = np.full(k + 1, NEG)
        new_out = np.full(k + 1, NEG)
        for j in range(1, k + 1):
            cont, start = inn[j], out[j - 1]
            if start > cont:
                new_inn[j], opened[t, j] = start + s[t], True
            else:
                new_inn[j] = cont + s[t]
        for j in range(k + 1):
            stay, close = out[j], inn[j]
            if close > stay:
                new_out[j], closed[t, j] = close, True
            else:
                new_out[j] = stay
        inn, out = new_inn, new_out
    # final: best of out[j] and inn[j] (a block may run to the end)
    best_j, best_v, best_in = 0, 0.0, False
    for j in range(k + 1):
        if out[j] > best_v + 1e-12:
            best_j, best_v, best_in = j, float(out[j]), False
        if inn[j] > best_v + 1e-12:
            best_j, best_v, best_in = j, float(inn[j]), True
    # backtrack
    blocks: list[tuple[int, int]] = []
    j, inside, stop = best_j, best_in, m
    for t in range(m - 1, -1, -1):
        if inside:
            if opened[t, j]:
                blocks.append((t, stop))
                j -= 1
                inside = False
        else:
            if closed[t, j]:
                inside, stop = True, t
    return blocks[::-1], best_v


@dataclass
class MultiIntervalFit:
    """At most ``k`` intervals per neuron along a fixed order, from :func:`fit_k_intervals`."""

    blocks: list  # per neuron, list of (start, stop) blocks (stop exclusive)
    k: int
    flips: float  # total weighted bit changes against the fitted blocks
    weight: float
    n: int = 0

    @property
    def flips_per_observation(self) -> float:
        return self.flips / self.weight if self.weight else float("nan")

    @property
    def n_components(self) -> np.ndarray:
        return np.array([len(b) for b in self.blocks], dtype=int)

    def masks(self, m: int) -> np.ndarray:
        """(m, n) 0/1 matrix: is position ``x`` in a fitted block of neuron ``i``."""
        M = np.zeros((m, self.n), dtype=bool)
        for i, bl in enumerate(self.blocks):
            for lo, hi in bl:
                M[lo:hi, i] = True
        return M


def fit_k_intervals(
    B: np.ndarray, k: int, weights: np.ndarray | None = None, log_odds: np.ndarray | None = None
) -> MultiIntervalFit:
    """At most ``k`` intervals per neuron along the row order of a 0/1 matrix.

    Like :func:`fit_intervals` (``k = 1``), but each neuron may have up to ``k``
    separated blocks: the exact fewest-flip (or, with ``log_odds``, maximum
    bit-flip likelihood) fit, by :func:`max_k_subarrays`.  Deciding whether a
    code *has* an order with at most ``k >= 2`` blocks per neuron is NP-complete
    (Goldberg, Golumbic, Kaplan and Shamir 1995), so the order must be given.
    """
    B = np.asarray(B, dtype=bool)
    m, n = B.shape
    w = np.ones(m) if weights is None else np.asarray(weights, dtype=float)
    blocks, flips = [], 0.0
    for i in range(n):
        if log_odds is None:
            s = np.where(B[:, i], 1.0, -1.0) * w
        else:
            s = np.where(B[:, i], log_odds[i, 0], log_odds[i, 1]) * w
        bl, _ = max_k_subarrays(s, k)
        blocks.append(bl)
        inside = np.zeros(m, dtype=bool)
        for lo, hi in bl:
            inside[lo:hi] = True
        flips += float((w * (B[:, i] != inside)).sum())
    return MultiIntervalFit(blocks=blocks, k=k, flips=flips, weight=float(w.sum()), n=n)


def fit_piecewise_rate(
    on: np.ndarray, total: np.ndarray, k: int, n_iter: int = 20, floor: float = 1e-3
) -> tuple[list[tuple[int, int]], float, float]:
    """One neuron along a fixed order of positions: at most ``k`` blocks with rate ``p_in``, rate ``p_out`` elsewhere.

    ``on[x]`` and ``total[x]`` are the number of active and of all observations
    at position ``x``.  Alternates the exact block fit for given rates (bit-flip
    log-likelihood scores, :func:`max_k_subarrays`) with the pooled rates for
    given blocks; the profile likelihood never decreases, so the loop stops at a
    fixed point.  Returns ``(blocks, p_in, p_out)``.  Rates are clipped to
    ``[floor, 1 - floor]``.
    """
    on = np.asarray(on, dtype=float)
    total = np.asarray(total, dtype=float)
    off = total - on
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(total > 0, on / np.maximum(total, 1), 0.0)
    p_out = float(np.clip(on.sum() / max(total.sum(), 1), floor, 1 - floor))
    p_in = float(np.clip(np.quantile(r[total > 0], 0.9) if (total > 0).any() else 0.5, floor, 1 - floor))
    blocks: list[tuple[int, int]] = []
    for _ in range(n_iter):
        if p_in <= p_out:
            return [], p_out, p_out
        a, b = np.log(p_in / p_out), np.log((1 - p_in) / (1 - p_out))
        new, _ = max_k_subarrays(on * a + off * b, k)
        inside = np.zeros(len(on), dtype=bool)
        for lo, hi in new:
            inside[lo:hi] = True
        tin, tout = total[inside].sum(), total[~inside].sum()
        q_in = float(np.clip(on[inside].sum() / tin, floor, 1 - floor)) if tin else p_in
        q_out = float(np.clip(on[~inside].sum() / tout, floor, 1 - floor)) if tout else p_out
        if new == blocks and abs(q_in - p_in) < 1e-9 and abs(q_out - p_out) < 1e-9:
            break
        blocks, p_in, p_out = new, q_in, q_out
    return blocks, p_in, p_out


def bernoulli_loglik(on: np.ndarray, total: np.ndarray, rate: np.ndarray) -> float:
    """Log-likelihood of ``on`` successes in ``total`` trials at each position under per-position ``rate``."""
    on, total, rate = (np.asarray(a, dtype=float) for a in (on, total, rate))
    return float((on * np.log(rate) + (total - on) * np.log1p(-rate)).sum())


def decode_positions(
    code_rows: np.ndarray, order: Sequence[frozenset], n: int, counts: dict | None = None
) -> np.ndarray:
    """Index in ``order`` of the nearest word (Hamming) for each row of a 0/1 matrix; -1 when the empty word is nearest.

    Ties go to the more frequent word when ``counts`` is given.
    """
    rows = np.asarray(code_rows, dtype=bool)
    W = np.zeros((len(order) + 1, n), dtype=bool)
    for k, w in enumerate(order):
        W[k, list(w)] = True
    # last row of W is the empty word
    d = (rows[:, None, :] != W[None, :, :]).sum(axis=2).astype(float)
    if counts is not None:
        freq = np.array([counts.get(w, 0) for w in order] + [counts.get(frozenset(), 0)], dtype=float)
        d -= 1e-6 * freq / (freq.max() + 1)
    k = d.argmin(axis=1)
    k[k == len(order)] = -1
    return k


@dataclass
class CodeIntervalAnalysis:
    """Interval structure of a noisy code, from :func:`analyze_code_intervals`."""

    greedy: IntervalFit
    intervals: np.ndarray  # (n, 2) fitted interval per neuron in order coordinates [start, stop), NaN if empty
    fitted_code: NeuralCode  # code of the fitted intervals (one word per order position, plus the empty word)
    flips: float  # bit changes that turn every observation into a word of fitted_code (upper bound on d_H)
    total: int

    @property
    def flips_per_observation(self) -> float:
        return self.flips / self.total if self.total else float("nan")

    @property
    def neuron_positions(self) -> np.ndarray:
        """Centre of each neuron's fitted interval along the recovered order (NaN if empty)."""
        return self.intervals.mean(axis=1)


def analyze_code_intervals(code: NeuralCode, min_count: int = 2, max_words: int | None = 400) -> CodeIntervalAnalysis:
    """Greedy interval subcode, then the fewest-flip intervals along its order.

    1. :func:`greedy_interval_subcode` orders the frequent words along a line.
    2. Every observed word is placed at its nearest kept word (Hamming).
    3. Along that order each neuron gets the interval with the fewest bit flips (:func:`fit_intervals`).

    The fitted intervals define an interval code; ``flips`` is the number of
    bit changes that move every observation into it, so it bounds the
    fewest-flip distance d_H of ``docs/theory/interval-codes.md`` from above.
    """
    g = greedy_interval_subcode(code, min_count=min_count, max_words=max_words)
    n, order = code.n, g.kept
    words = [w for w in code.counts]
    counts = np.array([code.counts[w] for w in words], dtype=float)
    rows = np.zeros((len(words), n), dtype=bool)
    for r, w in enumerate(words):
        rows[r, list(w)] = True
    iv = np.full((n, 2), np.nan)
    flips = 0.0
    if order:
        idx = decode_positions(rows, order, n, counts=g.counts)
        placed = idx >= 0
        flips += float((rows[~placed].sum(axis=1) * counts[~placed]).sum())  # mapped to the empty word
        srt = np.argsort(idx[placed], kind="stable")
        B, wts, pos = rows[placed][srt], counts[placed][srt], idx[placed][srt]
        f = fit_intervals(B, wts)
        flips += f.flips
        for i, (lo, hi) in enumerate(f.intervals):
            if hi > lo:
                iv[i] = pos[lo], pos[hi - 1] + 1
    else:
        flips = float((rows.sum(axis=1) * counts).sum())
    m = len(order)
    fitted_words = {frozenset()}
    for k in range(m):
        fitted_words.add(frozenset(i for i in range(n) if not np.isnan(iv[i, 0]) and iv[i, 0] <= k < iv[i, 1]))
    return CodeIntervalAnalysis(
        greedy=g,
        intervals=iv,
        fitted_code=NeuralCode(fitted_words, n=n, labels=code.labels),
        flips=flips,
        total=code.total,
    )


def rank_correlation(a, b) -> float:
    """Spearman correlation of two 1-D arrays (average ranks for ties), ignoring NaN pairs."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ok = ~(np.isnan(a) | np.isnan(b))
    a, b = a[ok], b[ok]
    if len(a) < 3:
        return float("nan")

    def ranks(x):
        order = np.argsort(x, kind="stable")
        r = np.empty(len(x))
        r[order] = np.arange(len(x), dtype=float)
        for v in np.unique(x):
            m = x == v
            r[m] = r[m].mean()
        return r

    ra, rb = ranks(a), ranks(b)
    if ra.std() == 0 or rb.std() == 0:
        return float("nan")
    return float(np.corrcoef(ra, rb)[0, 1])


def order_agreement(
    fit: IntervalFit, n: int, reference: np.ndarray, min_size: int = 3, n_orders: int = 20, seed: int = 0
) -> dict:
    """How well the recovered order matches reference positions (e.g. place-field peaks on the track).

    The data fix the order only up to the freedom of the PQ-tree: blocks
    (children of a P-node root) can be permuted and reversed, and deeper
    P-nodes permuted.  So for each of ``n_orders`` random admissible orders the
    Spearman correlation is computed per block with at least ``min_size``
    neurons, as an absolute value, averaged over blocks weighted by size, and
    then averaged over the orders.  ``coverage`` is the share of neurons in
    such blocks.  ``triples`` is :func:`cyclic_triple_agreement` (chance 0.5),
    averaged the same way.
    """
    reference = np.asarray(reference, dtype=float)
    rng = np.random.default_rng(seed)
    rhos_all, trip_all, cov = [], [], float("nan")
    for _ in range(n_orders):
        order = fit.tree.random_frontier(rng)
        comp, pos = fit.neuron_components(n, order)
        rhos, sizes = [], []
        for c in np.unique(comp[comp >= 0]):
            m = comp == c
            if m.sum() >= min_size:
                r = rank_correlation(pos[m], reference[m])
                if r == r:
                    rhos.append(abs(r))
                    sizes.append(int(m.sum()))
        cov = sum(sizes) / n if n else float("nan")
        if rhos:
            rhos_all.append(float(np.average(rhos, weights=sizes)))
        trip_all.append(cyclic_triple_agreement(fit.neuron_blocks(n, order).mean(axis=1), reference))
    return dict(
        order_rho=float(np.mean(rhos_all)) if rhos_all else float("nan"),
        triples=float(np.nanmean(trip_all)) if trip_all and not np.all(np.isnan(trip_all)) else float("nan"),
        coverage=cov,
    )


def neuron_angles(order: Sequence[frozenset], n: int) -> np.ndarray:
    """Each neuron's position on a circle from a cyclic order of words: circular mean of its words' angles."""
    m = len(order)
    out = np.full(n, np.nan)
    if not m:
        return out
    z = np.zeros(n, dtype=complex)
    for k, w in enumerate(order):
        for i in w:
            z[i] += np.exp(2j * np.pi * k / m)
    has = np.abs(z) > 1e-12
    out[has] = np.angle(z[has]) % (2 * np.pi)
    return out


def cyclic_triple_agreement(a, b) -> float:
    """Share of neuron triples with the same cyclic orientation under positions ``a`` and ``b``, up to reflection.

    Positions are read as points on a circle (a line is a special case:
    gluing its ends does not change the cyclic order of its points).  Chance
    level is 0.5; triples with tied or missing positions are skipped.
    """
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    idx = np.flatnonzero(~(np.isnan(a) | np.isnan(b)))
    if len(idx) < 3:
        return float("nan")
    same = total = 0
    for i, j, k in itertools.combinations(idx, 3):
        oa = _orient(a[i], a[j], a[k])
        ob = _orient(b[i], b[j], b[k])
        if oa and ob:
            total += 1
            same += oa == ob
    if not total:
        return float("nan")
    return max(same, total - same) / total


def _orient(x: float, y: float, z: float) -> int:
    """+1 if x -> y -> z is counter-clockwise (increasing cyclically), -1 if clockwise, 0 on ties."""
    if x == y or y == z or x == z:
        return 0
    # the cyclic order of three distinct reals is the parity of their permutation
    inv = int(x > y) + int(x > z) + int(y > z)
    return 1 if inv % 2 == 0 else -1


# ---------------------------------------------------------------------------
# Helly-type test of 1-D convexity (no global margin needed)
# ---------------------------------------------------------------------------


@dataclass
class HellyTriple:
    """Evidence that three cells cannot have interval fields; see :func:`helly_test`."""

    cells: tuple[int, int, int]
    n_triple: int  # bins with all three active
    n_pairs: tuple[int, int, int]  # bins with each pair active: (i,j), (i,k), (j,k)
    pairs_intersect: bool  # every pair certified to overlap (above false-positive co-firing)
    pair_violations: tuple[bool, bool, bool]  # triple co-firing certified below the 1-D floor, per pair
    margin: float  # min over pairs of (1-D floor lower bound) / (triple upper bound); > 1 needed

    @property
    def rejects(self) -> bool:
        """True when the three cells are certified not to have interval fields (implies ``pairs_intersect``)."""
        return all(self.pair_violations)

    @property
    def helly_ratio(self) -> float:
        """Triple co-firing over the smallest pair co-firing (near 1 - dropout for interval fields)."""
        m = min(self.n_pairs)
        return self.n_triple / m if m else float("nan")

    def describe(self, labels=None) -> str:
        name = (lambda i: str(labels[i])) if labels is not None else str
        i, j, k = self.cells
        return (
            f"cells {name(i)}, {name(j)}, {name(k)}: pairs co-fire in {self.n_pairs} bins, "
            f"all three in {self.n_triple} (ratio {self.helly_ratio:.2f}, margin {self.margin:.2f})"
        )


def _per(x, n) -> np.ndarray:
    return np.broadcast_to(np.asarray(x, dtype=float), (n,)).copy()


def helly_test(
    code: NeuralCode,
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    block: int = 1,
    min_pair: int = 1,
) -> list[HellyTriple]:
    """Test every triple of cells for the 1-D Helly property, allowing bit-flip noise.

    In one dimension the overlap of any three intervals *equals* the overlap
    of two of them (Lemma 11 of ``docs/theory/interval-codes.md``).
    So for interval fields, when cells p and q fire together inside their
    overlap, the third cell r is in its field and fires with probability
    1 - delta_r.  With false-positive rates ``false_positive`` (upper bounds
    eps_i) and dropout rates ``dropout`` (upper bounds delta_i), Theorem H of
    ``docs/theory/interval-codes.md`` gives, for some pair (p, q),

        P(i, j, k on) >= (1 - delta_r) * (P(p, q on) - eps_p P(q on) - eps_q P(p on)).

    A triple is rejected when, for all three pairs, an upper confidence bound
    for P(i, j, k on) is below a lower confidence bound for the right-hand
    side.  (``pairs_intersect`` reports whether each pair co-fires more than
    false positives alone allow, eps_q P(p on) + eps_p P(q on); a rejection
    implies it.)  The rates only need to bound the truth: s_i(x) >= 1 - delta_i
    inside the field and <= eps_i outside, so dropout may vary along the track.
    Each triple's test has level ``alpha`` for independent bins, or for (block - 1)-dependent bins with ``block``; a
    family-wise level needs ``alpha`` divided by the number of triples.

    Only triples whose three pairs each co-fire in at least ``min_pair`` bins
    are returned (others cannot be rejected).
    """
    from .convexity import binomial_lower, binomial_upper

    n, N = code.n, code.total
    eps, dlt = _per(false_positive, n), _per(dropout, n)
    single = np.zeros(n)
    pair: dict[tuple[int, int], int] = {}
    trip: dict[tuple[int, int, int], int] = {}
    for w, c in code.counts.items():
        s = sorted(w)
        for i in s:
            single[i] += c
        for p in itertools.combinations(s, 2):
            pair[p] = pair.get(p, 0) + c
        for t in itertools.combinations(s, 3):
            trip[t] = trip.get(t, 0) + c
    a = alpha / 4  # four bounds are used by the designated pair (see the proof of Theorem H)
    up_single = [binomial_upper(single[i], N, a, block) for i in range(n)]
    lo_pair = {p: binomial_lower(c, N, a, block) for p, c in pair.items() if c >= min_pair}
    nbrs: dict[int, set[int]] = {}
    for i, j in lo_pair:
        nbrs.setdefault(i, set()).add(j)
        nbrs.setdefault(j, set()).add(i)
    out = []
    for i in sorted(nbrs):
        for j in sorted(x for x in nbrs[i] if x > i):
            for k in sorted(x for x in nbrs[i] & nbrs[j] if x > j):
                pairs = [(i, j), (i, k), (j, k)]
                third = [k, j, i]
                nt = trip.get((i, j, k), 0)
                up_t = binomial_upper(nt, N, a, block)
                inter = all(lo_pair[(p, q)] > eps[q] * up_single[p] + eps[p] * up_single[q] for p, q in pairs)
                viol, ratios = [], []
                for (p, q), r in zip(pairs, third):
                    floor = (1 - dlt[r]) * (lo_pair[(p, q)] - eps[p] * up_single[q] - eps[q] * up_single[p])
                    viol.append(up_t < floor)
                    ratios.append(floor / up_t if up_t > 0 else float("inf"))
                out.append(
                    HellyTriple(
                        cells=(i, j, k),
                        n_triple=nt,
                        n_pairs=tuple(pair[p] for p in pairs),
                        pairs_intersect=inter,
                        pair_violations=tuple(viol),
                        margin=float(min(ratios)),
                    )
                )
    return out


def helly_test_thinned(
    active: np.ndarray,
    false_positive=0.0,
    dropout=0.0,
    alpha: float = 0.05,
    spacing: int | None = None,
    rho0: float = 0.1,
    offset: int = 0,
) -> list[HellyTriple]:
    """:func:`helly_test` on time-ordered activity, thinned to (nearly) independent bins.

    Following W1 (``neurocodes.calibrated``, Theorem 11 of
    ``docs/theory/calibration.md``), each triple is tested on every
    ``s``-th bin, where ``s`` is ``spacing`` or, by default, the largest
    autocorrelation time (lag where autocorrelation falls to ``rho0``) of
    its three cells.  For stationary (s-1)-dependent activity the kept bins
    are independent and the level-``alpha`` guarantee of :func:`helly_test`
    applies.  (A data-chosen spacing is not covered by that theorem; W1
    checks it numerically.)  Counts in the result refer to the kept bins.
    """
    from .calibrated import autocorrelation_times

    A = np.asarray(active, dtype=bool)
    n = A.shape[1]
    tau = np.full(n, spacing) if spacing is not None else autocorrelation_times(A, rho0=rho0)
    out = []
    for s in sorted(set(int(x) for x in tau)):
        kept = helly_test(
            NeuralCode.from_binary_matrix(A[offset :: max(1, s)]),
            false_positive=false_positive,
            dropout=dropout,
            alpha=alpha,
        )
        out += [t for t in kept if int(max(tau[list(t.cells)])) == s]
    return sorted(out, key=lambda t: t.cells)
