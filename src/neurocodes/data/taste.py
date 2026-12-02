"""Load trial-aligned calcium activity and tastant labels from DANDI 002009.

DANDI 002009 (*Locus coeruleus activation transforms cortical taste
representations*, CC-BY-4.0) holds miniscope calcium imaging of mouse
gustatory cortex.  Each NWB file stores, under ``processing/ophys``:

* ``trial_aligned_calcium_activity``: a time x trial x neuron array of CNMF-E
  activity in ΔF/noise units, 151 samples at 10 Hz from 5 s before to 10 s
  after tastant delivery (stored time 0-15 s, delivery at stored time 5 s);
* ``trial_metadata``: one row per trial with the tastant, its index, the trial
  number within that tastant, and ``stimulation_status`` (LC optogenetic
  stimulation or not).

Trials are stored in an analysis order (tastant-major, then trial within
tastant), **not** in acquisition order, and within each tastant trials 1-12
are control and 13-24 are stimulation trials.  So nothing here can separate
an effect of stimulation from an effect of time in the session.

Only ``h5py`` is needed (``remfile`` as well for streaming a URL): the
files are small (5-40 MB), so downloading them first is usually simplest.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

DANDISET = "002009"
ONSET_STORED_TIME = 5.0  # seconds; tastant delivery in the stored time base
_OPHYS = "processing/ophys"


def _text(x) -> str:
    if isinstance(x, bytes):
        return x.decode()
    if isinstance(x, np.ndarray) and x.shape == ():
        return _text(x[()])
    return str(x)


@dataclass
class TasteSession:
    """One imaging session: activity, time axis and per-trial labels."""

    activity: np.ndarray  # time x trial x neuron, ΔF/noise
    times: np.ndarray  # seconds relative to tastant delivery, one per sample
    tastant: np.ndarray  # tastant name per trial
    stim: np.ndarray  # bool per trial: LC stimulation
    tastes: list[str]  # tastant names ordered by tastant_index
    trial_within_tastant: np.ndarray = None
    neuron_ids: np.ndarray = None
    subject: str = ""
    session_id: str = ""
    protocol: str = ""  # e.g. "phasic-palatability", from the file name
    group: str = ""  # "ChrimsonR" or "tdTomato control", from the subject description
    description: str = ""
    extra: dict = field(default_factory=dict)

    @property
    def n_neurons(self) -> int:
        return self.activity.shape[2]

    @property
    def n_trials(self) -> int:
        return self.activity.shape[1]

    @property
    def taste_index(self) -> np.ndarray:
        """Index into ``tastes`` for every trial."""
        lookup = {t: k for k, t in enumerate(self.tastes)}
        return np.array([lookup[t] for t in self.tastant])

    def trials(self, stim: bool | None = None, taste: str | None = None) -> np.ndarray:
        """Boolean mask of trials, optionally restricted to a stimulation condition and a tastant."""
        mask = np.ones(self.n_trials, dtype=bool)
        if stim is not None:
            mask &= self.stim == bool(stim)
        if taste is not None:
            mask &= self.tastant == taste
        return mask

    def window_mean(self, window: tuple[float, float]) -> np.ndarray:
        """Mean activity over ``window`` (seconds, half-open) for every trial and neuron: trials x neurons."""
        sel = (self.times >= window[0] - 1e-9) & (self.times < window[1] - 1e-9)
        if not sel.any():
            raise ValueError(f"window {window} contains no samples")
        return self.activity[sel].mean(axis=0)

    @property
    def is_control_animal(self) -> bool:
        return "control" in self.group.lower()


def load_taste_session(source: str, onset: float = ONSET_STORED_TIME) -> TasteSession:
    """Read one DANDI 002009 NWB file (a local path or an https URL)."""
    import h5py

    if isinstance(source, str) and source.startswith(("http://", "https://")):
        import remfile

        f = h5py.File(remfile.File(source), "r")
    else:
        f = h5py.File(source, "r")
    try:
        ts = f[f"{_OPHYS}/trial_aligned_calcium_activity"]
        activity = np.asarray(ts["data"][:], dtype=float)
        st = ts["starting_time"]
        rate = float(st.attrs.get("rate", 10.0))
        times = float(st[()]) + np.arange(activity.shape[0]) / rate - onset
        tm = f[f"{_OPHYS}/trial_metadata"]
        tastant = np.array([_text(x) for x in tm["tastant"][:]])
        stim = np.array([_text(x) == "stimulation" for x in tm["stimulation_status"][:]])
        tidx = np.asarray(tm["tastant_index"][:])
        tastes = [tastant[tidx == k][0] for k in sorted(set(tidx.tolist()))]
        within = np.asarray(tm["trial_within_tastant"][:]) if "trial_within_tastant" in tm else None
        nm = f.get(f"{_OPHYS}/neuron_metadata")
        neuron_ids = np.asarray(nm["id"][:]) if nm is not None else np.arange(activity.shape[2])
        subj = f.get("general/subject")
        subject = _text(subj["subject_id"][()]) if subj is not None and "subject_id" in subj else ""
        group = _text(subj["description"][()]) if subj is not None and "description" in subj else ""
        group = re.sub(r"^Experimental group:\s*", "", group)
        session_id = _text(f["general/session_id"][()]) if "general/session_id" in f else ""
        description = _text(f["session_description"][()]) if "session_description" in f else ""
    finally:
        f.close()
    name = source.rsplit("/", 1)[-1]
    m = re.search(r"ses-\d+-([a-z]+-[a-z]+)", name)
    protocol = m.group(1) if m else ""
    if activity.shape[1] != len(tastant):
        raise ValueError("trial axis of the activity does not match trial_metadata")
    return TasteSession(
        activity=activity,
        times=times,
        tastant=tastant,
        stim=stim,
        tastes=tastes,
        trial_within_tastant=within,
        neuron_ids=neuron_ids,
        subject=subject,
        session_id=session_id,
        protocol=protocol,
        group=group,
        description=description,
    )


def taste_assets(kind: str = "palatability", dandiset: str = DANDISET):
    """DANDI 002009 assets whose path contains ``kind`` (palatability, mixture or sucrose)."""
    from .dandi import list_assets

    return [a for a in list_assets(dandiset) if kind in a.path]
