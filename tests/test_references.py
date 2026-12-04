"""Tests for the bibliography checker (docs/manuscript/references_check.py)."""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
_spec = importlib.util.spec_from_file_location("references_check", ROOT / "docs" / "manuscript" / "references_check.py")
rc = importlib.util.module_from_spec(_spec)
sys.modules["references_check"] = rc  # dataclasses look the module up while the class is created
_spec.loader.exec_module(rc)

GOOD = """
% a comment line with @article{ignored, }
@article{curto2013neural,
  author = {Curto, Carina and Itskov, Vladimir and Veliz-Cuba, Alan and Youngs, Nora},
  title = {The Neural Ring: An Algebraic Tool for {Analyzing} Neural Codes},
  journal = {Bulletin of Mathematical Biology},
  year = {2013},
  doi = {10.1007/s11538-013-9860-3},
  x-status = {verified},
  x-checked = {OpenAlex, 2026-12-04},
  x-read = {statement: Lemma 4.2},
  x-topic = {codes},
}
"""


def _repo(tmp_path: Path, bib: str, chapter: str, docs: dict[str, str]) -> tuple[Path, Path, Path]:
    (tmp_path / "docs" / "manuscript" / "textbook").mkdir(parents=True)
    bib_path = tmp_path / "docs" / "manuscript" / "references.bib"
    bib_path.write_text(bib, encoding="utf-8")
    chapter_path = tmp_path / "docs" / "manuscript" / "textbook" / "12-references.md"
    chapter_path.write_text(chapter, encoding="utf-8")
    for name, text in docs.items():
        (tmp_path / "docs" / name).write_text(text, encoding="utf-8")
    return tmp_path, bib_path, chapter_path


def test_repository_bibliography_passes():
    errors, info = rc.run_checks()
    assert errors == [], "\n".join(errors)
    assert info["entries"] >= 90


def test_parser_reads_nested_braces_and_skips_comments():
    entries, errors = rc.parse_bib(GOOD)
    assert errors == []
    assert [e.key for e in entries] == ["curto2013neural"]
    assert entries[0].fields["title"].startswith("The Neural Ring: An Algebraic Tool for {Analyzing}")
    assert rc.surnames(entries[0]) == ["curto", "itskov", "veliz-cuba", "youngs"]


def test_good_toy_repository_passes(tmp_path):
    root, bib, ch = _repo(
        tmp_path, GOOD, '<a id="curto2013neural"></a>', {"note.md": "As shown in [@curto2013neural, Lemma 4.2]."}
    )
    errors, info = rc.run_checks(root, bib, ch)
    assert errors == []
    assert info["citations"] == 1


def test_detects_each_kind_of_error(tmp_path):
    bad = GOOD.replace("  journal = {Bulletin of Mathematical Biology},\n", "").replace(
        "10.1007/s11538-013-9860-3", "https://doi.org/10.1007/s11538-013-9860-3"
    )
    bad = bad.replace("x-status = {verified}", "x-status = {probably}")
    docs = {"note.md": "See [@curto2013neural; @nosuch2020] and `[@incode2021]`.\n```\n[@fenced2022]\n```\n"}
    root, bib, ch = _repo(tmp_path, bad, '<a id="other2000"></a>', docs)
    errors, _ = rc.run_checks(root, bib, ch)
    text = "\n".join(errors)
    assert "missing field 'journal'" in text
    assert "doi" in text and "malformed" in text
    assert "x-status 'probably'" in text
    assert "curto2013neural: in references.bib but has no entry" in text
    assert "other2000: entry in 12-references.md but not in references.bib" in text
    assert "[@nosuch2020]" in text
    assert "incode2021" not in text and "fenced2022" not in text


def test_verified_entry_needs_an_identifier():
    bib = GOOD.replace("  doi = {10.1007/s11538-013-9860-3},\n", "").replace("OpenAlex, 2026-12-04", "by hand")
    entries, _ = rc.parse_bib(bib)
    assert any("needs a doi" in e for e in rc.check_entries(entries))


def test_scan_reports_unknown_author_year(tmp_path):
    root, _, _ = _repo(
        tmp_path, GOOD, "", {"n.md": "Curto et al. 2013 is known; Smith and Jones (1999) is not; 12 December 2026."}
    )
    entries, _ = rc.parse_bib(GOOD)
    hits = rc.scan(entries, root)
    assert len(hits) == 1 and "Smith and Jones (1999)" in hits[0]
