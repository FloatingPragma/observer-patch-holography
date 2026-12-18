"""Open the two post-settlement inboxes and check the laboratory readings."""

import json
from pathlib import Path

import numpy as np

from ..unison import observer, versions
from ..unison.round_screen import geometry
from . import phase

ROOT = Path(__file__).parent / "records"
RUNS = (
    "rise",
    "positive",
    "turn",
    "outward",
    "negative",
    "equilibrium",
    "frozen",
    "detuned",
    "early",
    "late",
    "quiet",
    "vacuum",
    "horizon",
)


def load(name):
    if name not in RUNS and name not in ("panel", "reach", "pair", "duplex"):
        raise ValueError("unknown recording")
    folder = ROOT / name
    shared = ROOT / (
        "early" if name in ("early", "late", "horizon", "reach") else "rise"
    )
    if name in ("quiet", "panel"):
        shared = ROOT / "quiet"
    if name in ("pair", "duplex"):
        shared = folder
    log = json.loads((folder / "home.json").read_text())
    with np.load(folder / "lab.npz", allow_pickle=False) as f:
        book = dict(f)
    with np.load(shared / "field.npz", allow_pickle=False) as f:
        data = dict(f, lab=book.pop("lab"))
    versions.audit(log, data, book)
    common, tape, hands, here = observer.delivered(
        log, data, book, 0, corner_bundle=True
    )
    there = observer.delivered(log, data, book, 15, corner_bundle=True)[-1]
    if here["active_sha256"] != there["active_sha256"]:
        raise ValueError("receivers disagree")
    lab = tape.pop("lab")
    return common, tape, hands, dict(home=here, relay=there), lab


def laboratory(log, lab):
    faces = np.asarray(log["faces"])
    surface = geometry.chart(faces)
    if lab.shape != (log["passes"], len(faces), 14) or lab.dtype != np.dtype("<i4"):
        raise ValueError("expected 14 integer laboratory entries")
    status = lab[:, 0, 0]
    active = status == 1
    order = np.repeat([0, 1, -1], [sum(status == s) for s in (0, 1, -1)])
    if (
        not np.array_equal(order, status)
        or not active.any()
        or np.any(lab[:, :, 0] != status[:, None])
        or lab[~active, :, 1:].any()
    ):
        raise ValueError("invalid release or service markers")
    counts = lab[active, :, 1:5]
    if np.any(counts < 0) or np.any(counts > phase.COPIES):
        raise ValueError("invalid trial totals")
    copies = lab[active, :, 5:].reshape(len(counts), -1, 3)
    unique, idx = np.unique(faces, return_index=True)
    wave = copies[:, idx]
    if not np.array_equal(unique, np.arange(len(surface.area))) or not np.array_equal(
        wave[:, faces.ravel()], copies
    ):
        raise ValueError("inconsistent corner reports")
    du = np.sqrt(1.5) / (3 * surface.radius)
    return surface, du, active, counts, wave
