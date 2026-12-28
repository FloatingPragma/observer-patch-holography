"""Acquire signed optical quadratures and transport them on the existing paid carrier."""

import argparse
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from acquire import original_radial, capture, original
from readout import GAIN, STEP, STRENGTH_GAIN, inspect


def advance(matrix, vector, time):
    operator = (-1j * time) * matrix
    evolved = expm_multiply(operator, vector)
    term = vector.astype(complex)
    series = term.copy()
    for n in range(1, 19):
        term = operator @ term / n
        series += term
    assert np.linalg.norm(series - evolved) <= 2e-13 * max(1, np.linalg.norm(vector))
    return evolved


def samples(state, r, matrices, resolved):
    # Mounted z-dipole angular strengths for p,m=0. The reader knows neither.
    strengths = (1 / 3, 4 / 15)
    assert sum(strengths) <= 1 and abs(np.vdot(state, state) - 1) < 2e-14
    prepared = r * state
    K = np.dot(prepared, prepared)
    samples = []
    for k in range(1, 5):
        t = float(k * STEP)
        reference = r * advance(matrices[1], state, t)
        assert np.linalg.norm(reference) < 8 and np.linalg.norm(prepared) < 8
        resolved_values = [
            -a * float(np.vdot(reference, advance(matrices[l], prepared, t)).imag)
            for l, a in zip((0, 2), strengths)
        ]
        samples.append([*resolved_values, sum(resolved_values)])
    data = np.array(samples)
    scaled = (data.T.flatten() if resolved else data[:, -1]) * GAIN
    if resolved:
        scaled = np.r_[K * STRENGTH_GAIN, scaled]
    codes = np.rint(scaled).astype(np.int64)
    assert np.all((-(2**23) <= codes) & (codes < 2**23))
    assert np.min(0.5 - abs(codes - scaled)) > 1e-7
    return codes.tolist()


def collect():
    r, p, hop = original_radial()
    h = 1 / 16
    assert len(r) == 4095 and r[-1] < 256 and hop == -(1 / (2 * h * h))
    links = np.full(len(p) - 1, hop)
    _, basis = eigh_tridiagonal(p, links, select="i", select_range=(0, 0))
    bound = basis[:, 0]
    staggered = bound.copy()
    staggered[1::2] *= -1
    assert np.array_equal(staggered**2, bound**2)
    plus = np.zeros_like(r)
    plus[31:33] = 1 / sqrt(2)
    minus = plus.copy()
    minus[32] *= -1
    commission = original()["books"]
    output = {}
    for changed in (False, True):
        matrices = []
        for l in (0, 1, 2):
            diagonal = p + (l * (l + 1) / 2 - 1) / r**2 - 512
            if changed and l == 2:
                diagonal = diagonal + 1 / 16
            assert np.max(abs(diagonal)) + 2 * abs(hop) < 1024
            matrices.append(diags([links, diagonal, links], [-1, 0, 1], format="csr"))
        if not changed:
            codes = samples(plus, r, matrices, False) + samples(
                minus, r, matrices, False
            )
            output["calibration"] = capture(202, codes, commission)
        for name, state in (("bound", bound), ("staggered", staggered)):
            output[name + (" detuned" if changed else "")] = capture(
                202, samples(state, r, matrices, True), commission
            )
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    books = collect()
    result = inspect(books)
    for name, data in [("books.json", books), ("readings.json", result)]:
        target = HERE / name
        if args.record:
            target.write_text(json.dumps(data, indent=2) + "\n")
        assert json.loads(target.read_bytes()) == data
    print("Verified five native optical query books and the held readings.")
