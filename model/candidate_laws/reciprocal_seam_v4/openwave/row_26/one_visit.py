"""One common colour basis on 290 and 481 reads a stationary six-guide score."""

from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
from . import six_radii as s

OUT = Path(__file__).with_suffix(".json")
UNIT = 3456
RING = s.RING
COEFFICIENTS = (0, 0, -1, 1, 1, 0, -1, 0, -1, 1, -1, 1, 0, 1, 0, -1, -1, 1, 0, 0)


def bases():
    yield np.eye(3)
    x = np.arange(3)
    w = np.exp(2j * np.pi / 3)
    for j in range(3):
        yield w ** ((j * x[:, None] ** 2 + np.outer(x, x)) % 3) / np.sqrt(3)


def effects():
    # Local order 1,2,3. At the final stop only holder 2 is measured.
    words = np.arange(27).reshape(3, 3, 3)
    turn = (np.eye(27) + 1j * np.eye(27)[words.swapaxes(0, 1).ravel()]) / (1 + 1j)
    out = np.zeros((3, 27, 27), complex)
    eye = np.eye(3)
    for basis in bases():
        p = [np.outer(v, v.conj()) for v in basis.T]
        for a, b, c in product(range(3), repeat=3):
            start = np.kron(eye, np.kron(p[a], p[b]))
            end = np.kron(eye, np.kron(p[c], eye))
            v = end @ turn @ start
            out += (
                np.array([a == b, a == c, b == c])[:, None, None] * (v.conj().T @ v) / 4
            )
    return out


def decode(u, r, h):
    return np.array([1 + 2 * u - 4 * h, 3 - 4 * r, 1 - 2 * u])


def pack(q):
    v = UNIT * np.asarray(q)
    assert np.max(np.abs(v - np.rint(v))) < 1e-8
    return np.rint(v).astype(int).tolist()


def three():
    x = np.zeros(729, complex)
    for sites, n in zip(combinations(range(6), 3), COEFFICIENTS, strict=True):
        x[sum(3 ** (5 - i) for i in sites)] = n
    assert np.vdot(x, x) == 12
    return x


def tables():
    for name, rho in s.launches():
        value, v = np.linalg.eigh(rho)
        z = np.zeros((729, 6), complex)
        z[3 ** np.arange(5, -1, -1)] = v * np.sqrt(np.clip(value, 0, 1))
        yield name, z
    yield "three", three()[:, None] / np.sqrt(12)
    yield "unmoved_marker_at_288", np.eye(729, dtype=complex)[:, [243]]


def trial(z, detector):
    # Local reduced input is used only for the detector simulation.
    paths = z.reshape(3, 27, 9, -1).swapaxes(0, 1).reshape(27, -1)
    rates = np.einsum("ijk,kj->i", detector, paths @ paths.conj().T).real
    o, m, i = decode(*rates)
    q = np.array([2 * o, 2 * o + m, o + m + i])

    def odd(j, v):
        return np.linalg.norm(v - v[s.SWAP[j]]) ** 2 / 4

    p = [odd(j, z) for j in range(5)]
    scores = []
    for start in (1, 0):
        row = [2 * p[0]]
        for k in range(1, 5):
            a = k - (k - start) % 2
            b = 2 * k - 1 - a
            row.append(p[a] + 2 * odd(b, (z + 1j * z[s.SWAP[a]]) / (1 + 1j)))
        scores.append(row + [2 * p[-1]])
    return dict(
        matches=pack(rates),
        inferred=pack([o, m, i]),
        observed_links=pack(p),
        inferred_sites=pack(np.r_[q, q[::-1]]),
        direct_sites=pack(scores),
        Q=pack(2 * sum(q)),
        D=pack(s.RADII * (s.COUNTS[:, :3] @ q) / 2),
    )


def read():
    e = effects()
    return dict(
        chart=s.chart(),
        units_per_one=UNIT,
        three_numerators=list(COEFFICIENTS),
        cases={k: trial(z, e) for k, z in tables()},
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
