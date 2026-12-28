"""Measure the radial dipole responses of six spinless, scalar preparations."""

import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
optical = runpy.run_path(str(HERE.parent / "native.py"))
SETUPS = {
    "off": ((0, 2), (0, 1)),
    "positive alone": ((1, 1),),
    "negative alone": ((-2, 1),),
    "on": ((1, 2), (-2, 1)),
    "reversed offsets": ((-1, 2), (2, 1)),
    "reversed weights": ((1, 1), (-2, 2)),
}


def collect():
    radius, p_radial, hop = optical["original_radial"]()
    links = np.full(len(radius) - 1, hop)
    es, s = optical["modes"](p_radial - 1 / radius**2, links, 0, 0)
    r_s = radius * s[:, 0]
    lines = {}
    for shift in (0, 1, -2, -1, 2):
        ep, p = optical["modes"](p_radial + shift / 192, links, 0, 0)
        strength = float(abs(p[:, 0] @ r_s) ** 2)
        assert strength > 1
        quadratures = np.array(
            [
                optical["quadratures"](es[0], ep[0], n * 32 * optical["DWELL"])
                for n in range(9)
            ]
        )
        lines[shift] = (strength, quadratures)
    assert max(abs(x[0] - lines[0][0]) for x in lines.values()) < 1e-9
    commission = optical["original"]()["books"]
    records = {}
    for name, settings in SETUPS.items():
        response = sum(n * lines[shift][0] * lines[shift][1] for shift, n in settings)
        response /= sum(n * lines[shift][0] for shift, n in settings)
        codes = np.rint(optical["GAIN"] * response.ravel()).astype(int)
        assert len(codes) == 18 and np.all(abs(codes) <= optical["GAIN"])
        records[name] = optical["capture"](202, codes.tolist(), commission)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced the six spinless dipole response books on bounded Level 202.")
