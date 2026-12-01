"""Combinatorial neural codes.

A neural code on ``n`` neurons is a set of codewords, each codeword being the
set of neurons that are co-active.  We store a codeword as a ``frozenset`` of
neuron indices (its *support*), which scales to many neurons, and keep how
often each codeword was observed so that noise can be handled explicitly.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping, Sequence

import numpy as np

Codeword = frozenset


class NeuralCode:
    """A neural code with optional observation counts.

    Parameters
    ----------
    codewords:
        Either an iterable of codewords (sets of neuron indices, or 0/1
        strings such as ``"0110"``), or a mapping ``codeword -> count``.
    n:
        Number of neurons.  Required when codewords are given as sets;
        inferred from string length otherwise.
    labels:
        Optional names for the neurons (e.g. NWB unit ids).
    """

    def __init__(
        self,
        codewords: Iterable | Mapping,
        n: int | None = None,
        labels: Sequence | None = None,
    ):
        counts: Counter = Counter()
        items = codewords.items() if isinstance(codewords, Mapping) else ((c, 1) for c in codewords)
        for word, k in items:
            if isinstance(word, str):
                if any(ch not in "01" for ch in word):
                    raise ValueError(f"codeword {word!r} must contain only 0 and 1")
                if n is None:
                    n = len(word)
                elif len(word) != n:
                    raise ValueError(f"codeword {word!r} has length {len(word)}, expected {n}")
                word = frozenset(i for i, ch in enumerate(word) if ch == "1")
            else:
                word = frozenset(int(i) for i in word)
            counts[word] += int(k)
        if n is None:
            n = 1 + max((max(w) for w in counts if w), default=-1)
        for w in counts:
            if w and (min(w) < 0 or max(w) >= n):
                raise ValueError(f"codeword {sorted(w)} uses a neuron outside 0..{n - 1}")
        self.n = int(n)
        self.counts: Counter = counts
        self.labels = list(labels) if labels is not None else list(range(self.n))
        if len(self.labels) != self.n:
            raise ValueError("labels must have one entry per neuron")

    # ------------------------------------------------------------------ build
    @classmethod
    def from_binary_matrix(cls, B: np.ndarray, labels: Sequence | None = None) -> NeuralCode:
        """Build a code from a (time bins x neurons) 0/1 matrix, counting rows."""
        B = np.asarray(B).astype(bool)
        if B.ndim != 2:
            raise ValueError("B must be 2-dimensional (bins x neurons)")
        rows, k = np.unique(B, axis=0, return_counts=True)
        counts = {frozenset(np.flatnonzero(r).tolist()): int(c) for r, c in zip(rows, k)}
        return cls(counts, n=B.shape[1], labels=labels)

    # ------------------------------------------------------------- accessors
    @property
    def codewords(self) -> set[frozenset]:
        return set(self.counts)

    def __len__(self) -> int:
        return len(self.counts)

    def __iter__(self):
        return iter(self.counts)

    def __contains__(self, word) -> bool:
        return frozenset(word) in self.counts

    def __eq__(self, other) -> bool:
        return isinstance(other, NeuralCode) and self.n == other.n and self.codewords == other.codewords

    def __repr__(self) -> str:
        return f"NeuralCode(n={self.n}, {len(self)} codewords, {self.total} observations)"

    @property
    def total(self) -> int:
        return sum(self.counts.values())

    def to_strings(self) -> list[str]:
        """Codewords as sorted 0/1 strings (neuron 0 first)."""
        return sorted("".join("1" if i in w else "0" for i in range(self.n)) for w in self.counts)

    def frequencies(self) -> list[tuple[frozenset, int]]:
        """Codewords with their counts, most frequent first."""
        return self.counts.most_common()

    def maximal_codewords(self) -> set[frozenset]:
        words = sorted(self.counts, key=len, reverse=True)
        maximal: list[frozenset] = []
        for w in words:
            if not any(w < m for m in maximal):
                maximal.append(w)
        return set(maximal)

    def is_simplicial(self) -> bool:
        """True when the code is closed under taking subsets (and contains the empty word)."""
        words = self.codewords
        return all(w - {i} in words for w in words for i in w) and (frozenset() in words or not words)

    def restrict(self, neurons: Sequence[int]) -> NeuralCode:
        """Project the code onto a subset of neurons (re-indexed 0..k-1)."""
        index = {old: new for new, old in enumerate(neurons)}
        counts: Counter = Counter()
        for w, k in self.counts.items():
            counts[frozenset(index[i] for i in w if i in index)] += k
        return NeuralCode(counts, n=len(neurons), labels=[self.labels[i] for i in neurons])

    # ----------------------------------------------------------------- noise
    def filter(self, min_count: int = 1, min_fraction: float = 0.0, keep_empty: bool = True) -> NeuralCode:
        """Drop rare codewords, which are the usual signature of noise.

        A codeword is kept when it was seen at least ``min_count`` times *and*
        in at least ``min_fraction`` of all observations.  The empty codeword
        (no neuron active) is kept by default because it records the part of
        the stimulus space outside every receptive field.
        """
        total = self.total or 1
        kept = {
            w: k
            for w, k in self.counts.items()
            if (k >= min_count and k / total >= min_fraction) or (keep_empty and not w)
        }
        return NeuralCode(kept, n=self.n, labels=self.labels)
