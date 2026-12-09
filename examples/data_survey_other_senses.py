"""Data survey for senses beyond place / grid / head direction, and for cross-lab copies of those models.

Three steps, each reading only public metadata and file headers (no spike trains, no raw voltage):

    python examples/data_survey_other_senses.py index  --out results/data_survey_senses
    python examples/data_survey_other_senses.py open   --out results/data_survey_senses
    python examples/data_survey_other_senses.py recheck --out results/data_survey_senses   # after open
    python examples/data_survey_other_senses.py crcns  --out results/data_survey_senses

``index``  reads the metadata of every dandiset from the DANDI S3 bucket and sorts them into sense
           categories by regular expressions on name, description and keywords (a coarse screen: a match
           means the words occur, not that the data suit us).
``open``   opens one NWB file per hand-picked dandiset (the median-size ``.nwb`` asset) and records: sorted
           units, imaging ROIs, the interval tables (trials, stimulus epochs) and their columns, stimulus
           series, behaviour series, species and whether raw voltage is present.
``recheck`` re-opens up to three other files of each dandiset whose first file held no units and no ROIs.
``crcns``  lists the CRCNS archive mirror on AWS (bucket ``crcnsarchive``, readable without an account)
           and extracts the title line of each data set's description document.

Each step merges its compact result into ``docs/results/data_survey_other_senses.json``.  Nothing from this
repository is sent anywhere; only public buckets are contacted.
"""

from __future__ import annotations

import argparse
import json
import re
import subprocess
import tempfile
import urllib.parse
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from neurocodes.data import dandi

SUMMARY = Path("docs/results/data_survey_other_senses.json")

# Coarse category screen for the index step (case-insensitive).
CATEGORIES = {
    "vision": r"visual cortex|\bV1\b|retina|\bLGN\b|geniculate|superior colliculus|visual stimul"
    r"|natural (image|scene|movie)|grating|optic tectum|\bvision\b",
    "audition": r"auditory|cochlea|inferior colliculus|tonotop|\bsounds?\b|songbird|vocali|hearing",
    "olfaction": r"olfact|\bodou?rs?\b|piriform|glomerul|antennal lobe|mushroom body",
    "touch_whisker": r"somatosens|barrel|whisker|vibriss|tactile|\btouch|mechanorecep",
    "vestibular_selfmotion": r"vestibul|semicircular|otolith|self-motion|angular velocity|optic flow",
    "pain_temperature": r"\bpain|nocicep|thermosens|thermoreg|\bheat\b|\bcold\b|\bitch",
    "proprioception": r"propriocep|muscle spindle|limb kinematics|area 2",
    "taste": r"gustat|\btaste|tastant",
    "interoception": r"vagal|vagus|nodose|intero|baroreceptor|breathing|respirat",
    "place": r"place cell|hippocamp|\bCA1\b|\bCA3\b|dentate",
    "grid_hd": r"grid cell|entorhinal|head.direction|postsubic",
    "non_mammal": r"drosophila|fruit fly|zebrafish|danio|elegans|honey ?bee|\bants?\b alarm|locust|zebra finch|aplysia",
}

# Dandisets opened in the `open` step: id -> (category, short label).
TARGETS = {
    # vision
    "000253": ("vision", "Allen OpenScope global/local oddball, mouse Neuropixels"),
    "000690": ("vision", "Allen OpenScope Vision2Hippocampus, mouse Neuropixels"),
    "001568": ("vision", "Allen OpenScope cross-species V2, mouse Neuropixels"),
    "001637": ("vision", "Allen OpenScope predictive processing, mouse Neuropixels"),
    "000231": ("vision", "mouse object recognition, behaviour + units"),
    "001431": ("vision", "same neurons across days, stimulus-evoked spikes"),
    "001838": ("vision", "macaque global/local oddball, multi-area"),
    "000628": ("vision", "macaque ventral stream, natural image free viewing"),
    "000716": ("vision", "macaque IT PSTHs"),
    "002028": ("vision", "anaesthetised LGN, natural and noise stimuli"),
    "001677": ("vision", "rat retinal ganglion cells, MEA"),
    "000870": ("vision", "rat retina, white light, MEA"),
    "000296": ("vision", "Drosophila visual neurons, stochastic stimuli"),
    "001205": ("vision", "Drosophila visual sparsity adaptation"),
    "001453": ("vision", "zebrafish / Danionella visuomotor"),
    "000402": ("vision", "MICrONS two-photon functional imaging"),
    "001532": ("vision", "mouse visual cortex gratings + natural movies, 2p"),
    # audition
    "000986": ("audition", "mouse auditory cortex Neuropixels, pure tones"),
    "001197": ("audition", "gerbil auditory nerve fibres, young vs aging"),
    "001419": ("audition", "mouse auditory cortex linear probe"),
    "001420": ("audition", "mouse inferior colliculus linear probe"),
    "001421": ("audition", "mouse MGN linear probe"),
    "001867": ("audition", "basal forebrain PV, auditory detection"),
    "000249": ("audition", "auditory cortex, maternal behaviour (pup calls)"),
    # olfaction
    "000167": ("olfaction", "mouse piriform 2p, passive odours"),
    "000785": ("olfaction", "olfactory cortex projection-specific routing"),
    "000930": ("olfaction", "olfactory cortex mechanosensory feedback"),
    "001170": ("olfaction", "mouse olfactory bulb mesoscale 2p"),
    "000560": ("olfaction", "Drosophila mushroom body odour imaging"),
    "000773": ("olfaction", "ant antennal lobe odour imaging, age"),
    "000467": ("olfaction", "ant alarm pheromone glomerulus"),
    "001252": ("olfaction", "olfactory bulb, breathing and place"),
    "002133": ("olfaction", "honeybee mushroom body output, odour + visual"),
    "000555": ("olfaction", "conserved olfactory dynamics across species"),
    "001470": ("olfaction", "hippocampus, odour sequences"),
    # touch, whisker, proprioception
    "000013": ("touch_whisker", "layer 4 barrel cortex, active touch"),
    "000005": ("touch_whisker", "thalamic and cortical neurons, somatosensation"),
    "000226": ("touch_whisker", "Merkel-cell afferents, active touch + self-motion"),
    "001341": ("touch_whisker", "barrel cortex, tactile VR navigation"),
    "000301": ("touch_whisker", "superior colliculus, whisker-guided VR navigation"),
    "001091": ("touch_whisker", "tactile coding in Cntnap2-/- mice"),
    "000880": ("touch_whisker", "forepaw S1, vibrotactile"),
    "001788": ("touch_whisker", "Abeta mechanoreceptor synchrony to S1"),
    "001530": ("touch_whisker", "whisker responses gated by frontal cortex"),
    "001687": ("touch_whisker", "peri-head distance coding, mouse brainstem"),
    "000401": ("touch_whisker", "human S1, tactile stimuli on arm and finger"),
    "000127": ("proprioception", "macaque area 2 during reaching with bumps"),
    # pain, temperature
    "001337": ("pain_temperature", "hot/cold stimuli, medulla"),
    "001339": ("pain_temperature", "hot/cold stimuli, trigeminal ganglion"),
    "001708": ("pain_temperature", "rat RVM ON/OFF cells, noxious stimuli"),
    "001946": ("pain_temperature", "peripheral neuron types and pain in the brain"),
    "000235": ("pain_temperature", "zebrafish thermoregulatory responses, forebrain"),
    "000486": ("pain_temperature", "zebrafish thermal plaid replay"),
    # other / non-mammalian senses / interoception
    "000981": ("non_mammal", "C. elegans whole-brain chemosensory responses"),
    "000776": ("non_mammal", "C. elegans brain-wide behaviour"),
    "001542": ("non_mammal", "Drosophila LC15 distance estimation"),
    "000289": ("non_mammal", "Drosophila EPG compass, cue reliability"),
    "000727": ("non_mammal", "Drosophila brain-wide locomotion"),
    "001619": ("interoception", "brainstem map of orofacial rhythms"),
    "001527": ("taste", "orosensory-motor cortex 3D tuning, feeding and drinking"),
    "001754": ("place", "hippocampus 3D selectivity in space flight"),
    # place cells from other labs
    "000054": ("place", "Plitt & Giocomo 2021 CA1 2p VR"),
    "000115": ("place", "Gillespie 2021 replay, rat"),
    "000165": ("place", "Aery Jones 2021 DG/CA3 interneurons"),
    "000213": ("place", "hippocampus to lateral septum spatial map, rat"),
    "000447": ("place", "novel-familiar W-track CA1-PFC"),
    "001361": ("place", "Sosa 2025 CA1 relative to reward, 2p"),
    "002030": ("place", "CA1 1p calcium, circular open field"),
    "002047": ("place", "CA1 1p calcium, WT and 5xFAD"),
    "000552": ("place", "hippocampus preconfigured dynamics, mouse"),
    "001880": ("place", "CA1 and CA3, spatial memory task"),
    "001942": ("place", "Comrie 2024 alternative possibilities, rat"),
    "000405": ("place", "Gonzalez & Giocomo 2022 parahippocampal"),
    "001710": ("place", "Plitt & Kaganovsky 2026 CA1 place code plasticity"),
    "001775": ("place", "mouse hippocampus, spatial working memory"),
    "001335": ("place", "hippocampus Neuropixels, odour presentation"),
}


def _s(x) -> str:
    return x.decode() if isinstance(x, bytes) else str(x)


# ---------------------------------------------------------------------------------------------- index
def run_index(out: Path) -> dict:
    ids = dandi.list_dandisets()
    with ThreadPoolExecutor(32) as ex:
        metas = dict(zip(ids, ex.map(dandi.dandiset_metadata, ids)))
    metas = {k: v for k, v in metas.items() if v}
    (out / "dandi_meta.json").write_text(json.dumps(metas))
    res = {"n_dandisets_listed": len(ids), "n_with_metadata": len(metas), "categories": {}}
    for cat, rx in CATEGORIES.items():
        r = re.compile(rx, re.I)
        hits = [
            i
            for i, m in metas.items()
            if r.search(" ".join([m.get("name", ""), m.get("description") or "", " ".join(m.get("keywords") or [])]))
        ]
        res["categories"][cat] = {"n": len(hits), "ids": hits}
        print(f"{cat:24s} {len(hits)}", flush=True)
    return res


# ----------------------------------------------------------------------------------------------- open
def _ophys_rois(f) -> list[int]:
    import h5py

    sizes = []

    def visit(name, o):
        if isinstance(o, h5py.Group) and _s(o.attrs.get("neurodata_type", "")) == "PlaneSegmentation" and "id" in o:
            sizes.append(int(o["id"].shape[0]))

    if "processing" in f:
        f["processing"].visititems(visit)
    return sizes


def open_file(url: str) -> dict:
    import h5py
    import remfile

    out: dict = {}
    f = h5py.File(remfile.File(url), "r")
    try:
        u = f.get("units")
        out["n_units"] = int(u["id"].shape[0]) if u is not None and "id" in u else 0
        if out["n_units"]:
            out["unit_columns"] = [c for c in sorted(u.keys()) if not c.endswith("_index")][:25]
            for c in ("location", "brain_area", "region", "area", "structure_acronym"):
                if c in u and u[c].dtype.kind in "SOU":
                    out["unit_areas"] = dict(Counter(_s(x) for x in u[c][:]).most_common(6))
                    break
        out["roi_counts"] = _ophys_rois(f)
        out["intervals"] = {}
        for k, t in (f.get("intervals") or {}).items():
            cols = [c for c in t.keys() if not c.endswith("_index") and c != "id"]
            out["intervals"][k] = {"n": int(t["id"].shape[0]) if "id" in t else None, "columns": cols[:20]}
        out["stimulus"] = list((f.get("stimulus/presentation") or {}).keys())[:15]
        acq = f.get("acquisition") or {}
        out["acquisition"] = [f"{k}:{_s(acq[k].attrs.get('neurodata_type', ''))}" for k in list(acq.keys())[:15]]
        out["processing"] = {k: list(v.keys())[:12] for k, v in (f.get("processing") or {}).items()}
        out["has_raw_voltage"] = any("ElectricalSeries" in x for x in out["acquisition"])
        sp = f.get("general/subject/species")
        out["species"] = _s(sp[()]) if sp is not None else None
        d = f.get("session_description")
        out["session_description"] = _s(d[()])[:200] if d is not None else ""
    finally:
        f.close()
    return out


def survey_dandiset(ds: str) -> dict:
    cat, label = TARGETS[ds]
    row: dict = {"category": cat, "label": label}
    try:
        assets = dandi.list_assets(ds)
    except Exception as e:  # noqa: BLE001
        return row | {"error": f"list_assets: {e!r}"[:200]}
    nwb = sorted((a for a in assets if a.path.endswith(".nwb")), key=lambda a: a.size)
    row |= {
        "n_assets": len(assets),
        "n_nwb": len(nwb),
        "size_gb": round(sum(a.size for a in assets) / 1e9, 1),
    }
    if not nwb:
        return row | {"error": "no .nwb assets in the S3 manifest"}
    a = nwb[len(nwb) // 2]
    row |= {"opened": a.path, "opened_mb": round(a.size / 1e6, 1)}
    try:
        row |= open_file(a.url)
    except Exception as e:  # noqa: BLE001
        row["error"] = f"open: {e!r}"[:200]
    return row


def recheck_dandiset(ds: str, first: str) -> dict:
    """Open up to three more files of a dandiset whose first file held no units and no ROIs.

    Prefers session-level files over per-probe or per-image files (names without ``probe-`` or ``image``),
    taken at even spacing in size order.  Returns the best counts seen and the file they came from.
    """
    nwb = [a for a in dandi.list_assets(ds) if a.path.endswith(".nwb") and a.path != first]
    nwb.sort(key=lambda a: a.size)
    pref = [a for a in nwb if not re.search(r"probe-|image", a.path)] or nwb
    picks = [pref[int(i)] for i in sorted({round(x * (len(pref) - 1) / 2) for x in range(3)})] if pref else []
    best: dict = {"rechecked": [a.path for a in picks]}
    for a in picks:
        try:
            r = open_file(a.url)
        except Exception as e:  # noqa: BLE001
            best.setdefault("recheck_errors", []).append(repr(e)[:120])
            continue
        score = r.get("n_units", 0) + sum(r.get("roi_counts", []))
        if score > best.get("score", 0):
            best |= {"score": score, "from": a.path, "n_units": r.get("n_units", 0), "roi_counts": r.get("roi_counts")}
            best |= {"intervals": r.get("intervals"), "acquisition": r.get("acquisition")}
    return best


def run_recheck(out: Path, workers: int = 12) -> dict:
    rows = json.loads((out / "open_rows.json").read_text())
    todo = [
        ds
        for ds, r in rows.items()
        if "error" not in r and not r.get("n_units") and not sum(r.get("roi_counts") or [])
    ]
    with ThreadPoolExecutor(workers) as ex:
        res = dict(zip(todo, ex.map(lambda d: recheck_dandiset(d, rows[d]["opened"]), todo)))
    (out / "recheck_rows.json").write_text(json.dumps(res, indent=1))
    for ds, r in res.items():
        print(ds, "units", r.get("n_units", 0), "rois", r.get("roi_counts"), "from", r.get("from"), flush=True)
    return res


def run_open(out: Path, workers: int = 12) -> dict:
    with ThreadPoolExecutor(workers) as ex:
        rows = dict(zip(TARGETS, ex.map(survey_dandiset, TARGETS)))
    (out / "open_rows.json").write_text(json.dumps(rows, indent=1))
    for ds, r in rows.items():
        print(
            ds,
            r["category"],
            r.get("n_nwb"),
            "units",
            r.get("n_units"),
            "rois",
            r.get("roi_counts"),
            "intervals",
            list(r.get("intervals", {}))[:4],
            r.get("error", ""),
            flush=True,
        )
    return rows


# ---------------------------------------------------------------------------------------------- crcns
CRCNS = "https://crcnsarchive.s3.amazonaws.com/"


def _crcns_keys(prefix: str, delimiter: str | None = None):
    keys, prefixes, tok = [], [], None
    while True:
        u = f"{CRCNS}?list-type=2&prefix={urllib.parse.quote(prefix)}"
        u += f"&delimiter={delimiter}" if delimiter else ""
        if tok:
            u += "&continuation-token=" + urllib.parse.quote(tok)
        with urllib.request.urlopen(u, timeout=60) as r:  # noqa: S310 (fixed public bucket)
            x = r.read().decode()
        prefixes += re.findall(r"<Prefix>([^<]+)</Prefix>", x)
        keys += [(k, int(s)) for k, s in re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", x)]
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", x)
        if not m:
            return keys, prefixes
        tok = m.group(1)


def _crcns_one(name: str) -> dict:
    keys, _ = _crcns_keys(name + "/")
    row = {"n_files": len(keys), "size_gb": round(sum(s for _, s in keys) / 1e9, 2)}
    docs = [k for k, _ in keys if re.search(r"(description|readme|summary)", k, re.I) and k.endswith((".pdf", ".txt"))]
    if docs:
        row["doc"] = docs[0]
        try:
            with tempfile.TemporaryDirectory() as td:
                p = Path(td) / Path(docs[0]).name
                urllib.request.urlretrieve(CRCNS + urllib.parse.quote(docs[0]), p)  # noqa: S310
                if p.suffix == ".pdf":
                    txt = subprocess.run(["pdftotext", "-l", "1", str(p), "-"], capture_output=True, text=True).stdout
                else:
                    txt = p.read_text(errors="ignore")
            txt = re.sub(r"\s+", " ", txt)
            m = re.search(r"\(\s*[A-Z][a-z]+\.? ?\d{1,2},? \d{4}\)\s*(.{20,260}?)(?: Summary| Introduction|$)", txt)
            row["title"] = (m.group(1) if m else txt[:220]).strip()
        except Exception as e:  # noqa: BLE001
            row["title_error"] = repr(e)[:120]
    return row


def run_crcns(out: Path) -> dict:
    _, prefixes = _crcns_keys("", "/")
    names = [p.rstrip("/") for p in prefixes if p.strip("/")]
    with ThreadPoolExecutor(16) as ex:
        rows = dict(zip(names, ex.map(_crcns_one, names)))
    (out / "crcns_rows.json").write_text(json.dumps(rows, indent=1))
    print(len(rows), "CRCNS data sets listed;", sum("title" in r for r in rows.values()), "titles read", flush=True)
    return {"n_datasets": len(rows), "datasets": rows}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["index", "open", "recheck", "crcns"])
    ap.add_argument("--out", default="results/data_survey_senses")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res = {"index": run_index, "open": run_open, "recheck": run_recheck, "crcns": run_crcns}[a.step](out)
    cur = json.loads(SUMMARY.read_text()) if SUMMARY.exists() else {}
    cur[a.step] = res
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text(json.dumps(cur, indent=1))


if __name__ == "__main__":
    main()
