"""Local colour preparation, readout and calibration for overlapping triples."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from . import pair_ruler as wave, six_radii as six

OUT = Path(__file__).with_suffix(".json")
UNIT = 73 * 6 * 128


def rays():
    for size, numerator in enumerate((3, 8, 9), 1):
        for support in combinations(range(3), size):
            for phases in product((1, 1j, -1, -1j), repeat=size - 1):
                v = np.zeros(3, complex)
                v[list(support)] = (1, *phases)
                yield v / sqrt(size), numerator / (20 * comb(3, size) * 4 ** (size - 1))


def power(x, n):
    y = x
    for _ in range(n - 1):
        y = np.kron(y, x)
    return y


def weights(q):
    z = 10 + 16 * q + q * q
    return np.array([2 * (1 - q) * (5 - 3 * q), 32 * q * (1 - q), 27 * q * q]) / z


def read_scale(p):
    # Positive solution of (1-p) q^2 + (8-16p) q -10p=0.
    q = 20 * p / (8 - 16 * p + sqrt((8 - 16 * p) ** 2 + 40 * p * (1 - p)))
    return q, log((1 - p) / (2 * p)), -2 * log(q) / 3


@lru_cache(maxsize=6)
def prepare(n, q=0.5):
    w1, w2, w3 = weights(q)
    rho = w3 * np.eye(3**n, dtype=complex) / 3**n
    for ray, fraction in rays():
        b = np.outer(ray, ray.conj())
        rho += fraction * (w1 * power(b, n) + w2 * power((np.eye(3) - b) / 2, n))
    assert abs(rho.imag).max() < 2e-15
    return rho.real


def swaps(n):
    idx = np.arange(3**n).reshape((3,) * n)
    return {(i, j): idx.swapaxes(i, j).ravel() for i, j in combinations(range(n), 2)}


def sector(n):
    # Spectral projectors of the total odd sign on the indicated register.
    energies = {2: (0, 1), 3: (0, 1.5, 3), 4: (0, 2, 3, 4)}[n]
    eye = np.eye(3**n)
    c = sum((eye - eye[ii]) / 2 for ii in swaps(n).values())

    def projector(e):
        h = eye
        for b in energies:
            if e != b:
                h = h @ (c - b * eye) / (e - b)
        return h

    return [(e, projector(e)) for e in energies]


def marginal(rho, sites):
    cols = (
        np.moveaxis(six.GRID, sites, range(len(sites))).reshape(3 ** len(sites), -1).T
    )
    return sum(rho[np.ix_(c, c)] for c in cols)


def frequencies(rho, n):
    return np.array([np.vdot(proj, rho).real for _, proj in sector(n)])


def derivative(rho, change, n):
    # Entropy of the complete label list at equal probabilities within sectors.
    if n not in (2, 3):
        raise ValueError("Sector totals do not fix the fourth entropy derivative")
    blocks = sector(n)
    f = frequencies(rho, n)
    degeneracy = np.array([np.trace(p) for _, p in blocks])
    return -np.log(f / degeneracy) @ frequencies(change, n)


def pack(x):
    return wave.integers(np.asarray(x), UNIT)


def report():
    raw = wave.OUT.read_bytes()
    rho = prepare(6)
    regions = {}
    for n in (2, 3, 4):
        regions[str(n)] = pack(frequencies(marginal(rho, tuple(range(n))), n))
    p = regions["2"][-1] / UNIT
    q, s, beta = read_scale(p)
    derivatives = {}
    for key, chg in six.launches():
        if key == "dephased":
            continue
        d = np.zeros_like(rho)
        d[np.ix_(wave.IDS, wave.IDS)] = chg - np.eye(6) / 6
        vals = []
        for i in range(6):
            ids = (0, 1) if i == 0 else (4, 5) if i == 5 else (i - 1, i, i + 1)
            n = len(ids)
            rate = derivative(marginal(rho, ids), marginal(d, ids), n)
            vals.append(rate * (2 / s if n == 2 else 1 / beta))
        derivatives[key] = pack(vals)
    return dict(
        chart=json.loads(raw)["chart"],
        impulses_sha256=sha256(raw).hexdigest(),
        denominator=UNIT,
        weights=pack(weights(q)),
        sector_probabilities=regions,
        gap_nanonats=[round(x * 10**9) for x in (s, beta)],
        converted_changes=derivatives,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
