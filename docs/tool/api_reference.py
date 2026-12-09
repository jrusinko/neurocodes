"""Regenerate the reference part of ``docs/tool/api.md`` from the package's docstrings and signatures.

::

    python docs/tool/api_reference.py          # rewrite the part of api.md between the markers
    python docs/tool/api_reference.py --check  # exit 1 if api.md is out of date (nothing written)

Only the text between ``<!-- reference:start -->`` and ``<!-- reference:end -->`` is generated; the guide above it
is written by hand.  Each public name gets a heading, its signature and the first paragraph of its docstring.
"""

from __future__ import annotations

import argparse
import dataclasses
import importlib
import inspect
import sys
from pathlib import Path

API_MD = Path(__file__).with_name("api.md")
START, END = "<!-- reference:start -->", "<!-- reference:end -->"

# Groups for the top-level namespace, in reading order.  A name exported later and not listed here lands in "Other".
GROUPS = {
    "Codes and the neural ideal": [
        "NeuralCode",
        "PseudoMonomial",
        "RFRelation",
        "canonical_form",
        "rf_relations",
        "in_neural_ideal",
        "variety",
        "approximate_canonical_form",
    ],
    "Relations from noisy spikes": [
        "significant_relations",
        "relation_tests",
        "CalibratedRelation",
    ],
    "Place cells end to end": [
        "analyze_place_cells",
        "PlaceAnalysis",
        "shuffle_test",
    ],
    "Simulation": ["simulate_linear_track", "simulate_open_field", "SimulatedSession"],
    "Shape of the map": ["track_topology", "TrackTopology"],
    "Embedding dimension": ["dimension_lower_bound", "DimensionReport"],
    "Convexity and its certificates": [
        "convexity_report",
        "certify_convexity",
        "certify_obstruction",
        "local_obstructions",
        "denoised_code",
        "supported_words",
        "noise_rate_bounds",
        "split_bins",
    ],
    "Threshold sweeps": ["threshold_sweep", "spike_threshold_sweep", "type1_persistence"],
    "Overlap pictures (convex realizations in 1-D, 2-D, 3-D)": ["realize_code", "Realization"],
}


# Data (not functions or classes) cannot carry a docstring; their one-line notes live here.
CONSTANTS = {
    "KNOWN": "Datasets the report tool knows by name (`dandi:<id>`), with their geometry and default session.",
    "RELATION_TESTS": "The relation tests `--relation-test` accepts; the package default is "
    "`neurocodes.pipeline.DEFAULTS['relation_test']`.",
    "SECTIONS": "The report's sections, each with a one-line description (`neurocodes sections` prints them).",
}


def is_constant(obj) -> bool:
    return not (inspect.isclass(obj) or inspect.isroutine(obj) or inspect.ismodule(obj))


def first_paragraph(obj, name: str = "") -> str:
    if is_constant(obj):
        return CONSTANTS.get(name, "")
    doc = inspect.getdoc(obj) or ""
    if inspect.isclass(obj) and dataclasses.is_dataclass(obj) and doc.startswith(obj.__name__ + "("):
        doc = ""  # the automatic dataclass docstring repeats the signature
    para = doc.split("\n\n")[0].strip()
    return " ".join(line.strip() for line in para.splitlines())


class _Raw(str):
    """An annotation kept as text (the package uses postponed annotations); printed without quotes."""

    def __repr__(self) -> str:
        return str(self)


def signature(name: str, obj) -> str:
    if is_constant(obj):
        shown = list(obj) if isinstance(obj, dict) else obj
        return f"{name}: {type(obj).__name__}  # {shown!r}"
    if inspect.isclass(obj) and issubclass(obj, BaseException):
        return f"class {name}({', '.join(b.__name__ for b in obj.__bases__)})"
    try:
        sig = inspect.signature(obj)
    except (TypeError, ValueError):
        return name
    params = []
    for p in sig.parameters.values():
        if isinstance(p.annotation, str):
            p = p.replace(annotation=_Raw(p.annotation))
        if p.default is not p.empty and callable(p.default):  # show a function default by name, e.g. progress=print
            p = p.replace(default=_Raw(getattr(p.default, "__name__", repr(p.default))))
        params.append(p)
    ret = sig.empty if inspect.isclass(obj) else sig.return_annotation
    sig = sig.replace(parameters=params, return_annotation=_Raw(ret) if isinstance(ret, str) else ret)
    prefix = "class " if inspect.isclass(obj) else ""
    text = f"{prefix}{name}{sig}"
    if len(text) <= 110:
        return text
    # one parameter per line, as a formatter would
    tail = text[text.rindex(")") :]
    parts, star = [], any(p.kind is p.VAR_POSITIONAL for p in sig.parameters.values())
    values = list(sig.parameters.values())
    for i, p in enumerate(values):
        if p.kind is p.KEYWORD_ONLY and not star:
            parts.append("*")
            star = True
        parts.append(str(p))
        if p.kind is p.POSITIONAL_ONLY and (i + 1 == len(values) or values[i + 1].kind is not p.POSITIONAL_ONLY):
            parts.append("/")
    body = ",\n".join(f"    {part}" for part in parts)
    return f"{prefix}{name}(\n{body},\n{tail}"


def entry(qualname: str, name: str, obj) -> list[str]:
    lines = [f"#### `{qualname}`", "", "```python", signature(name, obj), "```", ""]
    text = first_paragraph(obj, name)
    if not text:
        text = (
            "A result record; its fields are the arguments above."
            if dataclasses.is_dataclass(obj)
            else "(No docstring.)"
        )
    lines += [text, ""]
    if inspect.getmodule(obj) is not None:
        lines += [f"Defined in `{inspect.getmodule(obj).__name__}`.", ""]
    return lines


def namespace(module_name: str, names: list[str]) -> list[str]:
    mod = importlib.import_module(module_name)
    out = []
    for n in names:
        out += entry(f"{module_name}.{n}", n, getattr(mod, n))
    return out


def public_functions(module_name: str) -> list[str]:
    mod = importlib.import_module(module_name)
    return [
        n
        for n, obj in vars(mod).items()
        if not n.startswith("_") and inspect.isfunction(obj) and obj.__module__ == module_name
    ]


def generate() -> str:
    import neurocodes
    import neurocodes.data
    import neurocodes.report

    lines = [START, "", "<!-- Generated by docs/tool/api_reference.py; edit the docstrings, then rerun it. -->", ""]
    lines += [f"### `neurocodes` (version {neurocodes.__version__})", ""]
    listed = set()
    for group, names in GROUPS.items():
        names = [n for n in names if n in neurocodes.__all__]
        listed |= set(names)
        lines += [f"**{group}**", ""] + namespace("neurocodes", names)
    other = [n for n in neurocodes.__all__ if n not in listed]
    if other:
        lines += ["**Other**", ""] + namespace("neurocodes", other)
    lines += ["### `neurocodes.report`", ""] + namespace("neurocodes.report", neurocodes.report.__all__)
    lines += ["### `neurocodes.data` (needs `neurocodes[data]` to read NWB files)", ""]
    lines += namespace("neurocodes.data", neurocodes.data.__all__)
    lines += ["### `neurocodes.viz` (needs `neurocodes[viz]`)", ""]
    lines += namespace("neurocodes.viz", public_functions("neurocodes.viz"))
    lines += [END]
    return "\n".join(lines)


def updated(text: str) -> str:
    head, rest = text.split(START, 1)
    _, tail = rest.split(END, 1)
    return head + generate() + tail


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="report whether api.md is current; write nothing")
    a = ap.parse_args(argv)
    text = API_MD.read_text(encoding="utf-8")
    new = updated(text)
    if a.check:
        print("api.md is current" if new == text else "api.md is out of date: run python docs/tool/api_reference.py")
        return 0 if new == text else 1
    API_MD.write_text(new, encoding="utf-8")
    print(f"wrote {API_MD}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
