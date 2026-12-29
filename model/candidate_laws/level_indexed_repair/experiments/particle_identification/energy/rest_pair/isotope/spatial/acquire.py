"""Apply two independent gratings to the previously commissioned pulsed outputs."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.linalg import solve_banded
from scipy.sparse import diags


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
CHAMBER = LAW / "openwave/chamber"
PULSE = run_path(str(CHAMBER / "line_weights/pulsed/acquire.py"))
ENERGY = run_path(str(LAW / "experiments/energy_closure/acquire.py"))
PREVIOUS = run_path(str(CHAMBER / "read.py"))
LABELS = {"red": 3, "higher": 4, "level 6": 6}


def acquire():
    r, p, off = ENERGY["original_radial"]()
    size = len(r)
    cooler = np.zeros((3, size))
    cooler[0, 1:] = cooler[2, :-1] = off
    cooler[1] = p + 0.26
    ref = np.zeros(size)
    ref[31] = 1
    for _ in range(108):
        ref = solve_banded((1, 1), cooler, ref)
        ref /= np.linalg.norm(ref)
    applied = p * ref
    applied[1:] += off * ref[:-1]
    applied[:-1] += off * ref[1:]
    origin = np.vdot(ref, applied).real
    packet = r * ref
    packet /= np.linalg.norm(packet)
    shape = run_path(str(CHAMBER / "bands.py"))["unit_potential"](
        np.arange(1, size + 1)
    )
    stagger = np.ones(size)
    stagger[1::2] = -1
    grating = np.exp(24j * r)
    frequency = PULSE["OPTICAL"]["red_frequency"](
        PULSE["OPTICAL"]["books"]()["fillable"]
    )
    archive = json.loads(
        gzip.decompress((CHAMBER / "line_weights/pulsed/books.json.gz").read_bytes())
    )
    old = json.loads((CHAMBER / "books.json").read_bytes())["arms"]
    levels = (4, 202)
    codes = {}
    for label, n in LABELS.items():
        centre = origin + float(
            F(4, 3) * frequency * (F(1, 4) - F(1, n * n)) / F(5, 36)
        )
        parts, matrices = {}, {}
        for ell, angular in ((0, 5 / 9), (2, 4 / 9)):
            diagonal = p + (ell * (ell + 1) / 2 - 1) / r**2
            assert np.max(abs(diagonal)) + 2 * abs(off) < 1280
            matrices[ell] = diags(
                [off, diagonal, off], [-1, 0, 1], shape=(size, size), format="csr"
            )
            parts[ell] = PULSE["pump"](diagonal, off, np.sqrt(angular) * packet, centre)
        old_codes = PULSE["encode"](parts, shape)
        for level in levels:
            for book in archive[str(level)][label]["books"].values():
                assert PREVIOUS["decode"](book) == old_codes
        norm = np.sqrt(sum(np.vdot(v, v).real for v in parts.values()))
        marks = [(label, np.ones(size))]
        if label == "higher":
            marks.append(("higher staggered", stagger))
        for name, prior in marks:
            signals = np.zeros((4, 2))
            for ell, part in parts.items():
                initial = prior * part / norm
                states = np.column_stack(
                    [
                        initial,
                        stagger * initial,
                        grating * initial,
                        grating.conj() * initial,
                    ]
                )
                for j, delay in enumerate((1 / 8192, 1 / 16384)):
                    motion = ENERGY["propagate"](matrices[ell], states, delay)
                    signals[:, j] -= np.sum(states.conj() * motion, axis=0).imag
            scaled = PREVIOUS["GAIN"] * signals.ravel()
            measured = np.rint(scaled).astype(int)
            assert np.min(0.5 - abs(scaled - measured)) > 1e-6
            codes[name] = measured.tolist()
    out = {}
    for level in levels:
        opening = next(
            a["books"] for a in old if a["level"] == level and a["label"] == "original"
        )
        out[str(level)] = {
            name: ENERGY["capture"](level, words, opening)
            for name, words in codes.items()
        }
    return out


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Reproduced every enrolled pulsed word and the new signed impulse books on both mounts."
    )
