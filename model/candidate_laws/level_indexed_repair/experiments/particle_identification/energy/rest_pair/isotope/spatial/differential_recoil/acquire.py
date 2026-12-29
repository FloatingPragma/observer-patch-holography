"""Date grating phase and actual centroid motion for three outputs of the same chamber."""

import gzip
import json
from math import fsum
from pathlib import Path
from runpy import run_path
import sys
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
TAG = run_path(
    str(PI / "photon/loss/work/frequency/colour_batches/blind_tag/acquire.py")
)
SOURCE, PULSED, GAIN = (TAG[k] for k in ("SOURCE", "PULSED", "GAIN"))
STEP = 1 / 2**18
BASE = 2**20


def impulse(field, radius, q):
    return {ell: y * np.exp(1j * q * radius) for ell, y in field.items()}


def phase_meter(field):
    # A fixed adjacent-bin s aperture and complementary two-path analysers.
    z = field[0][159:161]
    throughput = np.vdot(z, z).real
    assert throughput > 1e-5
    a, b = z / np.sqrt(throughput)
    x = (abs(a + b) ** 2 - abs(a - b) ** 2) / 2
    y = (abs(a - 1j * b) ** 2 - abs(a + 1j * b) ** 2) / 2
    return [round(GAIN * v) for v in (throughput, x, y)]


def centroid_change(field, matrices, radius, t):
    terms = []
    for ell, y in field.items():
        matrix = matrices[ell]
        delta = np.zeros_like(y)
        term = y
        for j in range(1, 11):
            term = (-1j * t / j) * (matrix @ term)
            delta += term
        # Measure populations after actual propagation. The product with
        # delta avoids subtracting two nearly equal mean positions.
        change = fsum(radius * (2 * (y.conj() * delta).real + abs(delta) ** 2))
        independently = expm_multiply((-1j * t) * matrix, y)
        check = fsum(radius * (abs(independently) ** 2 - abs(y) ** 2))
        assert abs(change - check) < 2e-13
        terms.append(change)
    return fsum(terms)


def capture():
    outputs = TAG["actual_outputs"]()  # includes rechecking every earlier source word
    radius, p, coupling = SOURCE["original_radial"]()
    matrices = {}
    for ell in (0, 2):
        diag = p + (ell * (ell + 1) / 2 - 1) / radius**2
        assert max(abs(diag)) + 2 * abs(coupling) < 1280
        matrices[ell] = diags(
            [coupling, diag, coupling], [-1, 0, 1], shape=(len(p), len(p)), format="csr"
        )
    fields = {s: TAG["normalized"](outputs[s]) for s in ("red", "higher", "level 6")}
    sign = np.where(np.arange(len(radius)) % 2, -1, 1)
    fields["higher staggered"] = {ell: y * sign for ell, y in fields["higher"].items()}
    standard = np.zeros_like(radius, dtype=complex)
    standard[159:161] = 1 / np.sqrt(2)
    codes = {}
    for q in (0, -8, 8, -16, 16):
        codes["standard/" + str(q)] = phase_meter(impulse({0: standard}, radius, q))
    for name, field in fields.items():
        for q in (0, -8, 8) if name == "higher staggered" else (0, -8, 8, -16, 16):
            offered = impulse(field, radius, q)
            initial = fsum(fsum(radius * abs(y) ** 2) for y in offered.values())
            words = [round(2**14 * initial), *phase_meter(offered)]
            for j in (1, 2, 3, 4, 0.5, 1.5):
                change = centroid_change(offered, matrices, radius, j * STEP)
                words.extend(divmod(round(2**48 * change), BASE))
            assert all(-(2**23) <= c < 2**23 for c in words)
            codes[f"{name}/{q}"] = words
    earlier = json.loads((PULSED.parents[1] / "books.json").read_bytes())["arms"]
    result = {}
    for level in (4, 202):
        (calibration,) = [
            a["books"]
            for a in earlier
            if a["level"] == level and a["label"] == "original"
        ]
        result[str(level)] = {
            k: SOURCE["capture"](level, v, calibration) for k, v in codes.items()
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
