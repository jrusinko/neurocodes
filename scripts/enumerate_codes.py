#!/usr/bin/env python3
"""Counterexample search over small neural codes, with the searched range recorded.

    python scripts/enumerate_codes.py --n 3 --predicate builtin:cf_matches_bruteforce
    python scripts/enumerate_codes.py --n 4 --predicate docs/theory/my_checks.py:holds --iso --stop-first
    python scripts/enumerate_codes.py --n 6 --predicate mod.py:holds --random 20000 --seed 1

A predicate is a Python function `holds(code: NeuralCode) -> bool` (True: the
claimed property holds for this code). Exhaustive mode visits every code on n
neurons (every set of codewords; n <= 4, i.e. at most 65,536 codes); with --iso
only one code per relabelling class is tested. Random mode samples codes with
each word present independently with probability --density. Codes always
contain the empty word unless --no-empty.

The record (printed, and written to --out as JSON) states exactly what was
searched: n, mode, number of codes tested, seed, the predicate's file and its
sha256, git commit, and the first counterexamples as 0/1 strings. A search that
finds nothing supports the claim only on that range: report it as
"checked exhaustively for n <= N" or "no counterexample in K random codes",
never as a proof.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import itertools
import json
import random
import sys
import time
from pathlib import Path

from nclib import ROOT, git

sys.path.insert(0, str(ROOT / "src"))
from neurocodes import NeuralCode  # noqa: E402
from neurocodes.algebra import canonical_form, canonical_form_bruteforce  # noqa: E402


def builtin_cf_matches_bruteforce(code: NeuralCode) -> bool:
    return set(canonical_form(code)) == set(canonical_form_bruteforce(code))


BUILTINS = {"cf_matches_bruteforce": builtin_cf_matches_bruteforce}


def load_predicate(spec: str):
    if spec.startswith("builtin:"):
        name = spec.split(":", 1)[1]
        return (
            BUILTINS[name],
            f"scripts/enumerate_codes.py:{name}",
            hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        )
    path, _, fn = spec.rpartition(":")
    p = Path(path)
    p = p if p.is_absolute() else ROOT / p
    s = importlib.util.spec_from_file_location("predicate_module", p)
    mod = importlib.util.module_from_spec(s)
    s.loader.exec_module(mod)
    return (
        getattr(mod, fn),
        f"{p.relative_to(ROOT) if p.is_relative_to(ROOT) else p}:{fn}",
        hashlib.sha256(p.read_bytes()).hexdigest(),
    )


def word_str(mask: int, n: int) -> str:
    return "".join("1" if mask >> i & 1 else "0" for i in range(n))


def canon(words: tuple[int, ...], n: int, perms) -> tuple[int, ...]:
    best = None
    for p in perms:
        img = tuple(sorted(sum(1 << p[i] for i in range(n) if w >> i & 1) for w in words))
        if best is None or img < best:
            best = img
    return best


def codes_exhaustive(n: int, with_empty: bool, iso: bool):
    nonempty = list(range(1, 1 << n))
    perms = list(itertools.permutations(range(n))) if iso else None
    seen = set()
    for bits in range(1 << len(nonempty)):
        words = tuple(w for k, w in enumerate(nonempty) if bits >> k & 1)
        if with_empty:
            words = (0,) + words
        if not words:
            continue
        if iso:
            c = canon(words, n, perms)
            if c in seen:
                continue
            seen.add(c)
        yield words


def codes_random(n: int, k: int, density: float, seed: int, with_empty: bool):
    rng = random.Random(seed)
    for _ in range(k):
        words = tuple(w for w in range(1, 1 << n) if rng.random() < density)
        words = ((0,) + words) if with_empty else words
        if words:
            yield words


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--predicate", required=True, help="builtin:NAME or path/to/file.py:function")
    ap.add_argument("--random", type=int, default=0, help="sample this many codes instead of enumerating")
    ap.add_argument("--density", type=float, default=0.3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--iso", action="store_true", help="one code per relabelling class (exhaustive mode)")
    ap.add_argument("--no-empty", action="store_true")
    ap.add_argument("--stop-first", action="store_true")
    ap.add_argument("--keep", type=int, default=5, help="counterexamples to keep in the record")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    if not a.random and a.n > 4:
        ap.error("exhaustive search is limited to n <= 4; use --random K for larger n")
    pred, pred_name, pred_hash = load_predicate(a.predicate)
    gen = (
        codes_random(a.n, a.random, a.density, a.seed, not a.no_empty)
        if a.random
        else codes_exhaustive(a.n, not a.no_empty, a.iso)
    )
    t0, tested, bad, errors = time.time(), 0, [], []
    for words in gen:
        code = NeuralCode([word_str(w, a.n) for w in words])
        tested += 1
        try:
            ok = pred(code)
        except Exception as exc:  # a crash is a finding too
            errors.append({"code": [word_str(w, a.n) for w in words], "error": repr(exc)[:200]})
            ok = True
        if not ok:
            bad.append([word_str(w, a.n) for w in words])
            if a.stop_first:
                break
    rec = {
        "predicate": pred_name,
        "predicate_sha256": pred_hash,
        "git_commit": git("rev-parse", "HEAD"),
        "n": a.n,
        "mode": f"random (density {a.density}, seed {a.seed})"
        if a.random
        else ("exhaustive up to relabelling" if a.iso else "exhaustive"),
        "empty_word_included": not a.no_empty,
        "codes_tested": tested,
        "stopped_early": bool(a.stop_first and bad),
        "counterexamples_found": len(bad),
        "counterexamples": bad[: a.keep],
        "predicate_errors": len(errors),
        "errors": errors[:3],
        "seconds": round(time.time() - t0, 2),
    }
    verdict = (
        "COUNTEREXAMPLE"
        if bad
        else f"no counterexample among {tested} codes ({rec['mode']}, n = {a.n}); this is evidence on that range only"
    )
    print(verdict)
    print(
        json.dumps(
            {
                k: rec[k]
                for k in (
                    "predicate",
                    "n",
                    "mode",
                    "codes_tested",
                    "counterexamples_found",
                    "counterexamples",
                    "predicate_errors",
                    "seconds",
                )
            },
            indent=1,
        )
    )
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
        print(f"record written to {a.out}")
    return 2 if errors else (1 if bad else 0)


if __name__ == "__main__":
    sys.exit(main())
