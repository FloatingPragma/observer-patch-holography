"""Transmit three complex radial phase readings for each scalar preparation."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
optical = runpy.run_path(str(HERE.parents[3] / "joint/spectroscopy/native.py"))


def record():
    r, radial, hop = optical["original_radial"]()
    links = np.full(len(r) - 1, hop)
    es, s = optical["modes"](radial - 1 / r**2, links, 0, 0)
    bare, shift, extra = F(0), F(1, 144), F(1, 240)
    preparations = {
        "off": [bare],
        "positive": [shift],
        "negative": [-shift],
        "balanced": [shift, -shift],
        "common": [extra],
        "balanced common": [extra + shift, extra - shift],
    }
    lines = {}
    for detuning in {x for phases in preparations.values() for x in phases}:
        ep, p = optical["modes"](radial + float(detuning), links, 0, 0)
        dipole = abs(p[:, 0] @ (r * s[:, 0])) ** 2
        assert dipole > 1
        signals = np.array(
            [
                optical["quadratures"](es[0], ep[0], n * 32 * optical["DWELL"])
                for n in range(3)
            ]
        )
        lines[detuning] = (dipole, signals)
    assert max(abs(d - lines[bare][0]) for d, _ in lines.values()) < 1e-9
    calibration = optical["original"]()["books"]
    books = {}
    for name, detunings in preparations.items():
        signals = sum(lines[x][0] * lines[x][1] for x in detunings)
        signals /= sum(lines[x][0] for x in detunings)
        codes = np.rint(optical["GAIN"] * signals.ravel()).astype(int)
        assert len(codes) == 6 and np.all(abs(codes) <= optical["GAIN"])
        books[name] = optical["capture"](202, codes.tolist(), calibration)
    return books


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(record(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched six scalar preparations on the bounded Level 202 carrier.")
