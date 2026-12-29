"""Read independent spatial gratings and temporal survival after the pump ends."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.fft import dst
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
CH = LAW / "openwave/chamber"
PULSE = run_path(str(CH / "line_weights/pulsed/acquire.py"))
G = 2**23 - 1
T = 1 / 8192
CENTRES = (0.07710, 0.30836, 0.69364, 1.23271, 4.91897, 43.14378, 113.77402, 206.05688)


def instruments():
    radial, _, off = PULSE["original_radial"]()
    n = len(radial)
    diagonal = np.full(n, -2 * off)
    matrix = diags([off, diagonal, off], [-1, 0, 1], shape=(n, n), format="csr")
    source = np.zeros(n)
    source[0] = 1
    packets = []
    for centre in CENTRES:
        field = PULSE["pump"](diagonal, off, source, centre)
        packets.append(field / np.linalg.norm(field))
    mixture = packets[4] + packets[7]
    packets.append(mixture / np.linalg.norm(mixture))
    fields = np.column_stack(packets)
    # The spatial analyzer measures the squared overlap with each calibrated
    # standing grating. Its numbering counts half-waves between the two walls.
    overlaps = dst(fields, type=1, axis=0, norm="ortho")
    populations = np.abs(overlaps) ** 2
    winner = populations.argmax(axis=0)
    peaks = populations[winner, np.arange(len(packets))]
    assert np.max(np.abs(populations.sum(axis=0) - 1)) < 2e-14
    labels = np.arange(1, n + 1)
    cosine = -2 * off * (1 - np.cos(np.pi * labels / (n + 1)))
    x = (labels / 256) ** 2
    comparator = np.sqrt(512**2 + 5040 * x) - 512
    panels = {}
    for apparatus, spectrum in (("free", cosine), ("standard", comparator)):
        observations = [winner + 1, G * peaks]
        for dwell in (T, T / 2):
            modal = dst(
                overlaps * np.exp(-1j * dwell * spectrum[:, None]),
                type=1,
                axis=0,
                norm="ortho",
            )
            if apparatus == "free":
                evolved = expm_multiply((-1j * dwell) * matrix, fields)
                assert np.max(np.abs(modal - evolved)) < 1e-13
            else:
                evolved = modal
            observations.append(-G * np.sum(fields.conj() * evolved, axis=0).imag)
        panels[apparatus] = (
            np.rint(np.column_stack(observations)).astype(int).ravel().tolist()
        )
    return panels


def acquire():
    instruments_data = instruments()
    old = json.loads((CH / "books.json").read_bytes())["arms"]
    result = {}
    for level in (4, 202):
        (commission,) = [
            row["books"]
            for row in old
            if row["level"] == level and row["label"] == "original"
        ]
        result[str(level)] = {
            label: PULSE["capture"](level, codes, commission)
            for label, codes in instruments_data.items()
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Free and reference spectra reacquired on complete Level 4 and bounded Level 202."
    )
