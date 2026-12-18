"""Read an Unison Arc inbox, with corner columns for the two pins, rate and drive."""

import json
from pathlib import Path

import numpy as np

from .. import observer, reader

ROOT = Path(__file__).parent / "records"


def load(seed, who=0, *, folder=None):
    source = ROOT / str(seed) if folder is None else Path(folder)
    log = json.loads((source / "home.json").read_text())
    with np.load(source / "versions.npz", allow_pickle=False) as data:
        book = dict(data)
    with np.load(source / "pass.npz", allow_pickle=False) as data:
        tape = dict(data)
    received, columns, _, receipt = observer.delivered(
        log, tape, book, who, corner_bundle=True
    )
    return received, columns, receipt


def loads(log, tape):
    return reader.verify(log, dict(tape, rate=tape["rate"][:, :, 1]))[0]


def both(seed, *, folder=None):
    log, tape, receipt = load(seed, folder=folder)
    other = load(seed, len(log["faces"]) - 1, folder=folder)[2]
    if other["active_sha256"] != receipt["active_sha256"]:
        raise ValueError("two different receipts")
    return log, tape, dict(first=receipt, last=other)
