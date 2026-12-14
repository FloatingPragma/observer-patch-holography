"""Clear the denominators of every three-colour trajectory on the fixed inventory."""

import json
import numpy as np
from sympy import Matrix
from . import history_stress as h
from .history_check import compare

U, X, Y = h.m.launches()
WORDS = np.flatnonzero(U)
V = np.stack([U, X, Y], axis=1)[WORDS].astype(complex)
Q = np.array([[0, 0, 0], [0, 70, 10], [0, 10, 60]])
TRACE = np.diag([0, 40, 40])


def layer(v, parity):
    # Four times one layer of the exact native turns, before common phase.
    for i in (parity, parity + 2):
        shift = 3 ** (3 - i)
        swapped = WORDS + 2 * shift * (
            (WORDS // shift) % 3 - (WORDS // (3 * shift)) % 3
        )
        v = (1 - 1j) * v + (1 + 1j) * v[np.searchsorted(WORDS, swapped)]
    return v


def effects(site, stops):
    z = WORDS // 3 ** (4 - site) % 3
    paths = {"": V}
    for t in range(max(stops) + 1):
        if t:
            paths = {key: layer(v, (t - 1) % 2) for key, v in paths.items()}
        if t in stops:
            paths = {
                key + str(c): v * (z == c)[:, None]
                for key, v in paths.items()
                for c in range(3)
            }
    return {k: v.conj().T @ v for k, v in paths.items()}


def test_decoder_whole_subspace():
    data = json.loads(h.OUT.read_bytes())
    compare(
        h.read(),
        data,
        ("bins", "score", "pressure", "trace", *data["cases"]["U"]["paths"]),
    )
    records = effects(0, [0, 1, 3])
    identity = sum(records.values())
    assert np.array_equal(identity, 4**6 * (V.T @ V))
    other = str.maketrans("12", "21")
    bins = np.array(
        [
            sum(v for k, v in records.items() if k == s or k.translate(other) == s)
            for s in h.KEYS
        ]
    )
    assert np.array_equal(3 * identity + np.einsum("i,ijk->jk", h.COST, bins), 4**6 * Q)
    assert np.array_equal(
        4 * (-identity + np.einsum("i,ijk->jk", h.OCC, bins)), 4**6 * TRACE
    )
    for name, vector in {
        "U": [1, 0, 0],
        "X": [0, 1, 0],
        "Y": [0, 0, 1],
        "Z": [0, 1, 1j],
    }.items():
        total = np.vdot(vector, identity @ vector).real
        for key, effect in records.items():
            p = np.vdot(vector, effect @ vector).real / total
            assert abs(p - data["cases"][name]["paths"][key] / h.m.UNIT) < 1e-10


def test_full_census_erases_difference():
    for order in (0, 1):
        assert np.array_equal(layer(V, order), 4 * V * [1, -1j, -1j])
    assert np.array_equal(abs(V[:, 0]), abs(V[:, 1] + 1j * V[:, 2]))
    assert np.vdot([0, 1, 1j], Q @ [0, 1, 1j]) == 130


def components(z):
    raw = np.r_[z.real.ravel(), z.imag.ravel()]
    assert np.array_equal(raw, raw.round())
    return list(map(int, raw))


def test_no_shorter_fixed_schedule():
    for site in range(5):
        for bits in range(1, 8):
            stops = [j for j in range(3) if bits & (1 << j)]
            rows = Matrix([components(e) for e in effects(site, stops).values()])
            assert rows.rank() < rows.col_join(Matrix([components(Q)])).rank(), (
                site,
                bits,
            )
