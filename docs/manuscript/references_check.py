#!/usr/bin/env python3
"""Check the project bibliography and the citations that point into it.

    python docs/manuscript/references_check.py              # run all checks; exit 1 on any error
    python docs/manuscript/references_check.py --summary    # counts by status, reading depth and topic
    python docs/manuscript/references_check.py --scan       # author-year mentions in the repository
                                                            # that match no bibliography entry (advisory)
    python docs/manuscript/references_check.py --where KEY  # where the repository mentions one entry

What the default run checks (each failure is one line starting with ERROR):

1. ``references.bib`` parses, keys are unique and lower-case, and every entry has the
   fields its type needs (Definition 12.2 of chapter 12).
2. Identifiers are well formed: ``doi`` looks like ``10.xxxx/...``, ``eprint`` like an arXiv
   id, ``url`` starts with ``https://``, ``year`` has four digits; no DOI appears twice.
3. The project fields hold allowed values: ``x-status`` (verified, partial, unverified),
   ``x-read`` (its first word), ``x-topic``. A verified or partial entry has a DOI, an arXiv
   id or a URL, and says in ``x-checked`` where it was checked.
4. The annotated list ``textbook/12-references.md`` has exactly one entry
   (``<a id="KEY"></a>``) for every key in the BibTeX file, and no others.
5. Every in-text citation ``[@key]`` (or ``[@key1; @key2]``) in ``docs/`` and ``README.md``
   names a key of the BibTeX file. Fenced code blocks and inline code are skipped.

Deterministic and offline: it reads files only and never contacts a server. Whether a
reference exists is recorded in ``x-status`` and ``x-checked`` by the person or session
that checked it; this script checks that the record is complete and consistent.
"""

from __future__ import annotations

import argparse
import re
import sys
import unicodedata
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
BIB = HERE / "references.bib"
CHAPTER = HERE / "textbook" / "12-references.md"

STATUSES = {"verified", "partial", "unverified"}
READS = {"full", "partial", "statement", "abstract", "title", "secondary", "not-recorded"}
TOPICS = {"codes", "topology", "statistics", "neuroscience", "data"}

REQUIRED = {
    "article": ["author", "title", "journal", "year"],
    "book": ["author", "title", "publisher", "year"],
    "incollection": ["author", "title", "booktitle", "year"],
    "inproceedings": ["author", "title", "booktitle", "year"],
    "phdthesis": ["author", "title", "school", "year"],
    "mastersthesis": ["author", "title", "school", "year"],
    "misc": ["author", "title", "year", "howpublished"],
}
PROJECT_FIELDS = ["x-status", "x-checked", "x-read", "x-topic"]

KEY_RE = re.compile(r"^[a-z][a-z0-9]*$")
DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")
ARXIV_RE = re.compile(r"^(\d{4}\.\d{4,5}(v\d+)?|[a-z\-]+(\.[A-Z]{2})?/\d{7}(v\d+)?)$")
YEAR_RE = re.compile(r"^\d{4}$")
CITE_RE = re.compile(r"\[(@[^\[\]]+)\]")
CITE_KEY_RE = re.compile(r"@([A-Za-z0-9_:\-]+)")
ANCHOR_RE = re.compile(r'<a id="([^"]+)"></a>')


@dataclass
class Entry:
    type: str
    key: str
    line: int
    fields: dict[str, str] = field(default_factory=dict)


# ---------------------------------------------------------------------------- parsing


def _read_value(text: str, i: int) -> tuple[str, int]:
    """Read a braced, quoted or bare value starting at text[i]; return (value, next index)."""
    if text[i] == "{":
        depth, j = 0, i
        while j < len(text):
            if text[j] == "{":
                depth += 1
            elif text[j] == "}":
                depth -= 1
                if depth == 0:
                    return text[i + 1 : j], j + 1
            j += 1
        raise ValueError("unbalanced braces")
    if text[i] == '"':
        j = text.index('"', i + 1)
        return text[i + 1 : j], j + 1
    m = re.match(r"[A-Za-z0-9_\-.]+", text[i:])
    if not m:
        raise ValueError(f"cannot read value near {text[i : i + 20]!r}")
    return m.group(0), i + m.end()


def parse_bib(text: str) -> tuple[list[Entry], list[str]]:
    """Parse BibTeX entries. Comment lines (starting with %) are ignored."""
    clean = "\n".join("" if ln.lstrip().startswith("%") else ln for ln in text.splitlines())
    entries: list[Entry] = []
    errors: list[str] = []
    for m in re.finditer(r"@([A-Za-z]+)\s*\{\s*([^,\s]+)\s*,", clean):
        etype, key = m.group(1).lower(), m.group(2)
        line = clean.count("\n", 0, m.start()) + 1
        if etype in {"comment", "string", "preamble"}:
            continue
        e = Entry(etype, key, line)
        i = m.end()
        try:
            while True:
                while i < len(clean) and clean[i] in " \t\r\n,":
                    i += 1
                if clean[i] == "}":
                    break
                fm = re.match(r"([A-Za-z][A-Za-z0-9_\-]*)\s*=\s*", clean[i:])
                if not fm:
                    raise ValueError(f"expected a field near {clean[i : i + 30]!r}")
                name = fm.group(1).lower()
                i += fm.end()
                value, i = _read_value(clean, i)
                if name in e.fields:
                    errors.append(f"{key} (line {line}): field {name!r} given twice")
                e.fields[name] = " ".join(value.split())
        except (ValueError, IndexError) as exc:
            errors.append(f"{key} (line {line}): parse error: {exc}")
        entries.append(e)
    return entries, errors


# ---------------------------------------------------------------------------- checks


def check_entries(entries: list[Entry]) -> list[str]:
    errors: list[str] = []
    keys = Counter(e.key for e in entries)
    for k, n in keys.items():
        if n > 1:
            errors.append(f"{k}: key used {n} times")
    dois: dict[str, str] = {}
    for e in entries:
        where = f"{e.key} (line {e.line})"
        f = e.fields
        if not KEY_RE.match(e.key):
            errors.append(f"{where}: key must be lower-case letters and digits")
        if e.type not in REQUIRED:
            errors.append(f"{where}: entry type @{e.type} is not one of {sorted(REQUIRED)}")
            continue
        for name in REQUIRED[e.type] + PROJECT_FIELDS:
            if not f.get(name):
                errors.append(f"{where}: missing field {name!r}")
        if f.get("year") and not YEAR_RE.match(f["year"]):
            errors.append(f"{where}: year {f['year']!r} is not four digits")
        if f.get("doi"):
            if not DOI_RE.match(f["doi"]):
                errors.append(f"{where}: doi {f['doi']!r} is malformed (write it without https://doi.org/)")
            low = f["doi"].lower()
            if low in dois:
                errors.append(f"{where}: doi also used by {dois[low]}")
            dois[low] = e.key
        if f.get("eprint") and not ARXIV_RE.match(f["eprint"]):
            errors.append(f"{where}: eprint {f['eprint']!r} is not an arXiv id")
        if f.get("url") and not f["url"].startswith("https://"):
            errors.append(f"{where}: url must start with https://")
        status = f.get("x-status", "")
        if status and status not in STATUSES:
            errors.append(f"{where}: x-status {status!r} not in {sorted(STATUSES)}")
        read = f.get("x-read", "")
        if read and read.split(":")[0].split()[0] not in READS:
            errors.append(f"{where}: x-read must start with one of {sorted(READS)}")
        topic = f.get("x-topic", "")
        if topic and topic not in TOPICS:
            errors.append(f"{where}: x-topic {topic!r} not in {sorted(TOPICS)}")
        if status in {"verified", "partial"} and not (f.get("doi") or f.get("eprint") or f.get("url")):
            if "openalex" not in f.get("x-checked", "").lower():
                errors.append(f"{where}: a {status} entry needs a doi, eprint, url or an OpenAlex record in x-checked")
        if status in {"verified", "partial"} and f.get("x-checked", "").lower().startswith("not "):
            errors.append(f"{where}: x-status is {status} but x-checked says it was not checked")
    return errors


def chapter_anchors(text: str) -> list[str]:
    return ANCHOR_RE.findall(strip_code(text))


def check_chapter(entries: list[Entry], chapter_text: str) -> list[str]:
    errors: list[str] = []
    keys = {e.key for e in entries}
    anchors = Counter(chapter_anchors(chapter_text))
    for k in sorted(keys - set(anchors)):
        errors.append(f"{k}: in references.bib but has no entry in {CHAPTER.name}")
    for k in sorted(set(anchors) - keys):
        errors.append(f"{k}: entry in {CHAPTER.name} but not in references.bib")
    for k, n in anchors.items():
        if n > 1:
            errors.append(f"{k}: {n} entries in {CHAPTER.name}")
    return errors


def strip_code(text: str) -> str:
    """Blank out fenced code blocks and inline code, keeping line numbers."""
    out, fenced = [], False
    for ln in text.splitlines():
        if re.match(r"^\s*(>\s*)*```", ln):
            fenced = not fenced
            out.append("")
            continue
        out.append("" if fenced else re.sub(r"`[^`]*`", "", ln))
    return "\n".join(out)


def citations(text: str) -> list[tuple[int, str]]:
    """(line, key) for every [@key] citation outside code."""
    found = []
    for n, ln in enumerate(strip_code(text).splitlines(), 1):
        for m in CITE_RE.finditer(ln):
            for k in CITE_KEY_RE.findall(m.group(1)):
                found.append((n, k))
    return found


def markdown_files(root: Path) -> list[Path]:
    files = sorted((root / "docs").rglob("*.md"))
    readme = root / "README.md"
    return files + ([readme] if readme.exists() else [])


def scanned_files(root: Path) -> list[Path]:
    """Markdown files plus theory check scripts and package code (for --scan and --where)."""
    return markdown_files(root) + sorted((root / "docs" / "theory").glob("*.py")) + sorted((root / "src").rglob("*.py"))


def check_citations(entries: list[Entry], root: Path) -> tuple[list[str], int]:
    keys = {e.key for e in entries}
    errors, n = [], 0
    for p in markdown_files(root):
        for line, k in citations(p.read_text(encoding="utf-8")):
            n += 1
            if k not in keys:
                errors.append(f"{p.relative_to(root)}:{line}: citation [@{k}] has no entry in references.bib")
    return errors, n


# ---------------------------------------------------------------------------- scan / where


def ascii_fold(s: str) -> str:
    s = re.sub(r"\\[`'\"^~=.uvHckb]\s*\{?([A-Za-z])\}?", r"\1", s)  # LaTeX accents
    s = s.replace("{", "").replace("}", "").replace("\\", "")
    return unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode()


def surnames(entry: Entry) -> list[str]:
    out = []
    for a in re.split(r"\s+and\s+", entry.fields.get("author", "")):
        a = ascii_fold(a).strip()
        if not a or a == "others":
            continue
        last = a.split(",")[0] if "," in a else a.split()[-1]
        out.append(last.split()[-1].lower())
    return out


NAME = r"[A-Z][a-z'\u00C0-\u017F][A-Za-z'\u00C0-\u017F\-]+"
MENTION_RE = re.compile(
    rf"\b({NAME}(?:'s)?(?:(?: et al\.?)|(?:,? (?:and|&) {NAME})|(?:[,\u2013\-] ?{NAME}))*),? \(?((?:19|20)\d\d)\)?"
)
NOT_NAMES = set(
    "December Dec November October September The Checkpoint Generated Reports Theory Archive Matematica "
    "Selecta Version Data Rounds Round Merged Nature Science Neuron Cell Joe Mind OpenAlex Started".split()
)


def scan(entries: list[Entry], root: Path) -> list[str]:
    """Author-year mentions that no entry explains (some named surname, year within one)."""
    index: dict[str, set[int]] = {}
    for e in entries:
        y = int(e.fields.get("year", "0") or 0)
        for s in surnames(e):
            index.setdefault(s, set()).add(y)
    files = scanned_files(root)
    out = []
    for p in files:
        text = strip_code(p.read_text(encoding="utf-8")) if p.suffix == ".md" else p.read_text(encoding="utf-8")
        for n, ln in enumerate(text.splitlines(), 1):
            for m in MENTION_RE.finditer(ln):
                year = int(m.group(2))
                names = [re.sub(r"'s$", "", x) for x in re.findall(NAME, m.group(1))]
                names = [x for x in names if x not in NOT_NAMES]
                if not names or year > 2030:
                    continue
                if any(abs(year - y) <= 1 for x in names for y in index.get(ascii_fold(x).lower(), ())):
                    continue
                out.append(f"{p.relative_to(root)}:{n}: {m.group(0).strip()}")
    return out


def where(entry: Entry, root: Path) -> list[str]:
    pats = []
    f = entry.fields
    if f.get("doi"):
        pats.append(re.escape(f["doi"]))
    if f.get("eprint"):
        pats.append(re.escape(f["eprint"]))
    m = re.match(r"dandi(\d{6})$", entry.key)
    if m:
        pats.append(rf"\b{m.group(1)}\b")
    names = surnames(entry)
    if names and f.get("year") and not m:
        pats.append(rf"{re.escape(names[0])}[^\n]{{0,80}}?\b{f['year']}\b")
    rx = re.compile("|".join(pats), re.I) if pats else None
    out = []
    if rx is None:
        return out
    files = scanned_files(root)
    for p in files:
        if p == CHAPTER:
            continue
        for n, ln in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            if rx.search(ascii_fold(ln)):
                out.append(f"{p.relative_to(root)}:{n}")
    return out


# ---------------------------------------------------------------------------- main


def load(bib_path: Path = BIB) -> tuple[list[Entry], list[str]]:
    return parse_bib(bib_path.read_text(encoding="utf-8"))


def run_checks(root: Path = ROOT, bib_path: Path = BIB, chapter_path: Path = CHAPTER) -> tuple[list[str], dict]:
    entries, errors = load(bib_path)
    errors += check_entries(entries)
    if chapter_path.exists():
        errors += check_chapter(entries, chapter_path.read_text(encoding="utf-8"))
    else:
        errors.append(f"{chapter_path} is missing")
    cite_errors, n_cites = check_citations(entries, root)
    errors += cite_errors
    return errors, {"entries": len(entries), "citations": n_cites}


def summary(entries: list[Entry]) -> str:
    lines = [f"{len(entries)} entries"]
    for name, fld in (("status", "x-status"), ("topic", "x-topic")):
        c = Counter(e.fields.get(fld, "?") for e in entries)
        lines.append(f"  by {name}: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
    c = Counter(e.fields.get("x-read", "?").split(":")[0].split()[0] for e in entries)
    lines.append("  by reading depth: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--scan", action="store_true")
    ap.add_argument("--where", metavar="KEY")
    a = ap.parse_args(argv)
    entries, _ = load()
    if a.where:
        e = next((x for x in entries if x.key == a.where), None)
        if e is None:
            print(f"no entry {a.where!r}")
            return 1
        hits = where(e, ROOT)
        print("\n".join(hits) if hits else "no mentions found")
        return 0
    if a.scan:
        hits = scan(entries, ROOT)
        print("\n".join(hits))
        print(f"{len(hits)} author-year mention(s) match no entry (advisory: names, not errors)")
        return 0
    if a.summary:
        print(summary(entries))
        return 0
    errors, info = run_checks()
    for e in errors:
        print("ERROR", e)
    print(f"references: {info['entries']} entries, {info['citations']} in-text citation(s), {len(errors)} error(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
