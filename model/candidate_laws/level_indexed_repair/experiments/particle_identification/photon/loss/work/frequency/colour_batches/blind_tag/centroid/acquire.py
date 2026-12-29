"""Read a dispersive interferometer and spatial energy on the very same two accepted ports."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from types import FunctionType
import numpy as np
from scipy.linalg import solve_banded

HERE = Path(__file__).resolve().parent
TAG = run_path(str(HERE.parent / "acquire.py"))
SOURCE, PULSED, GAIN = (TAG[k] for k in ("SOURCE", "PULSED", "GAIN"))
DWELLS = (32, -32, 64, -64)


def instrument(reference):
    radius, p, off = SOURCE["original_radial"]()
    applied = p * reference
    applied[1:] += off * reference[:-1]
    applied[:-1] += off * reference[1:]
    base = np.vdot(reference, applied).real
    red = SOURCE["OPTICAL"]["red_frequency"](SOURCE["OPTICAL"]["books"]()["fillable"])
    centres = [base + float(F(4, 3) * red * ratio) for ratio in (1, F(27, 20))]
    diagonals = {ell: p + (ell * (ell + 1) / 2 - 1) / radius**2 for ell in (0, 2)}

    def measure(fields, port):
        if TAG["power"](fields) < 1e-6:
            return [0] * (2 * len(DWELLS))
        state = TAG["normalized"](fields)
        words = []
        for t in DWELLS:
            powers = np.zeros(2)
            for ell, y in state.items():
                diag = diagonals[ell] - centres[port]
                assert max(abs(diag)) + 2 * abs(off) < 1600
                band = np.zeros((3, len(y)), dtype=complex)
                band[1] = 1 + (0.5j * t) * diag
                band[0, 1:] = band[2, :-1] = (0.5j * t) * off
                z = solve_banded((1, 1), band, y)
                residual = band[1] * z - y
                residual[:-1] += band[0, 1:] * z[1:]
                residual[1:] += band[2, :-1] * z[:-1]
                # Inverse singular values are at most one. The allowance
                # covers floating-point tridiagonal matvec and norm rounding.
                assert np.linalg.norm(residual) + 1e-10 < 2e-10
                evolved = 2 * z - y
                for i, sign in enumerate((1, -1)):
                    arm = (y + sign * 1j * evolved) / 2
                    powers[i] += np.vdot(arm, arm).real
            assert abs(sum(powers) - 1) < 2e-9
            words.extend(round(GAIN * w) for w in powers)
        return words

    return measure


def acquire():
    outputs = TAG["actual_outputs"]()
    states = TAG["preparations"](outputs)
    reference = outputs["p reference"][1]
    measure = instrument(reference)
    accepted = []

    def retain(fields, shape):
        accepted.append(fields)
        return SOURCE["encode"](fields, shape)

    # Retain the exact arrays passed into each established spatial encoder.
    setup = TAG["commission"]
    capture_fields = FunctionType(setup.__code__, {**setup.__globals__, "SOURCE": {**SOURCE, "encode": retain}})
    receiver = capture_fields(reference)
    codes = {}
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    for label in ("balanced", "balanced reversed", "red", "higher", "higher d reversed",
                  "red-rich", "higher-rich", "blank"):
        accepted.clear()
        original = receiver(states[label])
        for level in ("4", "202"):
            for book in previous[level][label]["books"].values():
                assert TAG["READ"]["PREVIOUS"]["decode"](book) == original
        assert len(accepted) == 2
        codes[label] = original + measure(accepted[0], 0) + measure(accepted[1], 1)
    earlier = json.loads((PULSED.parents[1] / "books.json").read_bytes())["arms"]
    result = {}
    for level in (4, 202):
        (standard,) = [r["books"] for r in earlier if r["level"] == level and r["label"] == "original"]
        result[str(level)] = {label: SOURCE["capture"](level, word, standard) for label, word in codes.items()}
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
