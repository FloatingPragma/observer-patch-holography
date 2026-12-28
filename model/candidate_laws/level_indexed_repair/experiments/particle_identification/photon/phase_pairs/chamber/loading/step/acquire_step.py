"""Supply a half-line phase mask to the commissioned chamber and encode its work."""

import argparse
import gzip
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import diags

HERE = Path(__file__).resolve().parent
ENERGY = HERE.parents[5] / "energy_closure"
sys.path.insert(0, str(ENERGY))
from acquire import (  # noqa: E402
    G,
    T,
    capture,
    columns,
    original,
    original_radial,
    propagate,
)


def preparations():
    for name, upper in (
        ("real-plus", 1),
        ("real-minus", -1),
        ("imag-plus", 1j),
        ("imag-minus", -1j),
    ):
        yield name, {31: 1 / sqrt(2), 32: upper / sqrt(2)}
    for name, e in (
        ("below", 0.09),
        ("threshold", (1 - sqrt(2 / 3)) / 2),
        ("above", 0.10),
    ):
        yield name, {31: sqrt(1 - e), 32: 1j * sqrt(e)}
    yield "left-spill", {30: sqrt(0.1), 31: 1j * sqrt(0.9)}
    yield "right-spill", {32: sqrt(0.9), 33: 1j * sqrt(0.1)}
    yield "cancel-uniform", {30: 0.5, 31: -1j / sqrt(2), 32: 0.5}


def run():
    radii, diag, hop = original_radial()
    assert hop == -128 and max(abs(diag)) + 2 * abs(hop) < 1024
    links = np.full(len(radii) - 1, hop)
    matrix = diags([links, diag, links], [-1, 0, 1], format="csr")
    commission = original()["books"]
    cases = {}
    for name, amplitudes in preparations():
        state = np.zeros(len(radii), dtype=complex)
        for site, value in amplitudes.items():
            state[site] = value
        assert abs(np.vdot(state, state) - 1) < 1e-14
        # Columns are +i, -i, unchanged, high-side sign flip, and old +8, -8.
        prepared = np.tile(state[:, None], (1, 6))
        prepared[32:, :4] *= np.array([1j, -1j, 1, -1])
        prepared[:, 4:] = columns(state, radii, [8, -8])
        assert np.max(abs(np.abs(prepared) ** 2 - abs(state[:, None]) ** 2)) < 1e-15
        measurements = []
        for delay in (T, T / 2):
            advanced = propagate(matrix, prepared, delay)
            readings = -np.sum(prepared.conj() * advanced, axis=0).imag
            measurements.append(readings)
        scaled = G * np.stack(measurements, axis=1).ravel()
        assert all(abs(scaled) < G)
        assert np.min(0.5 - abs(np.rint(scaled) - scaled)) > 1e-7
        codes = np.rint(scaled).astype(int).tolist()
        cases[name] = capture(202, codes, commission)
    return json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = run()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Ten phase-step preparations reacquired on the native chamber carrier.")
