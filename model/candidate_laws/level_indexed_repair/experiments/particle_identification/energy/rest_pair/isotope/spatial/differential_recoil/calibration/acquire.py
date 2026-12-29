"""Read port populations and survival signals on copies of three enrolled packets."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
PI = HERE.parents[5]
TAG = run_path(
    str(PI / "photon/loss/work/frequency/colour_batches/blind_tag/acquire.py")
)
SOURCE, PULSED, GAIN = (TAG[k] for k in ("SOURCE", "PULSED", "GAIN"))
LABELS = ("red", "higher", "level 6")


def port_powers(fields):
    values = []
    for start in (0, 1):
        pairs = [
            y[start : start + 2 * ((len(y) - start) // 2)].reshape(-1, 2)
            for y in fields.values()
        ]
        for sign in (1, -1):
            combined = [pair[:, 0] + sign * pair[:, 1] for pair in pairs]
            values.append(sum(np.vdot(z, z).real for z in combined) / 2)
    return values


def survival(fields, matrices):
    # Measure the imaginary survival amplitude of each copy at eight separate delays.
    signals = np.zeros((8, 2))
    for ell, y in fields.items():
        signs = np.ones(len(y))
        signs[1::2] = -1
        states = np.column_stack((y, signs * y))
        step = (-1j / 2048) * matrices[ell]
        evolved = expm_multiply(step, states, start=0, stop=8, num=9, endpoint=True)
        for j in range(1, 9):
            # Independent single-dwell polynomial, with ||j step|| <= 5.
            term = states.copy()
            check = term.copy()
            for k in range(1, 41):
                term = step @ term * (j / k)
                check += term
            assert np.max(np.linalg.norm(evolved[j] - check, axis=0)) < 2e-12
            signals[j - 1] -= np.sum(states.conj() * evolved[j], axis=0).imag
    return list(signals[:, 0]) + list(signals[:, 1])


def acquire():
    outputs = TAG["actual_outputs"]()
    radius, potential, off = SOURCE["original_radial"]()
    matrices = {}
    for ell in (0, 2):
        diag = potential + (ell * (ell + 1) / 2 - 1) / radius**2
        assert max(abs(diag)) + 2 * abs(off) < 1280
        matrices[ell] = diags(
            [off, diag, off], [-1, 0, 1], shape=(len(diag), len(diag)), format="csr"
        )
    fields = {name: TAG["normalized"](outputs[name]) for name in LABELS}
    signals = {
        name: port_powers(y) + survival(y, matrices) for name, y in fields.items()
    }
    sign = np.where(np.arange(len(radius)) % 2, -1, 1)
    signals["higher staggered"] = port_powers(
        {ell: sign * y for ell, y in fields["higher"].items()}
    )
    # The same interior pair sees both signs and a single-bin blank.
    for name, vals in (("single", (1, 0)), ("plus", (1, 1)), ("minus", (1, -1))):
        std = np.zeros(len(radius), dtype=complex)
        std[158:160] = vals / np.linalg.norm(vals)
        signals[name] = port_powers({0: std})

    # Exact half-counts on the ideal standards can round either way.
    counts = {
        name: np.rint(GAIN * np.array(x)).astype(int).tolist()
        for name, x in signals.items()
    }
    for name in (*LABELS, "higher staggered"):
        x = np.array(signals[name]) * GAIN
        assert min(0.5 - abs(x - np.rint(x))) > GAIN * 1e-11
    prior = json.loads((PULSED.parents[1] / "books.json").read_bytes())["arms"]
    data = {}
    for level in (4, 202):
        (opening,) = [
            a["books"]
            for a in prior
            if a["level"] == level and a["label"] == "original"
        ]
        data[str(level)] = {
            k: SOURCE["capture"](level, words, opening) for k, words in counts.items()
        }
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
