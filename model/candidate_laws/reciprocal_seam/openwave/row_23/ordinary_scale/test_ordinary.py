"""Independent reconstruction via charge, chart powers and conditional odds."""

import json
from itertools import combinations

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_23.ordinary_scale import (
    study as s,
)


def load():
    return json.loads(s.FILE.read_bytes())


def test_replay():
    assert load() == s.run()


def test_independent_records():
    R = load()
    t, C, A, D, _, _ = s.acquire.chart(1)
    D = D.toarray()
    C = C.toarray()
    q = np.zeros(80)
    q[R["colours"]] = 1
    kicks = np.zeros((9, 105))
    for k, (a, b) in enumerate(R["openings"]):
        q[a] = -3
        idx = t.seams.index(tuple(sorted((a, b))))
        kicks[k, idx] = 3 * np.sign(b - a)
    base = np.linalg.lstsq(D, q, rcond=None)[0]
    k, U = np.linalg.eigh((C / A) @ C.T)
    k, U = k[-26:], U[:, -26:]
    phi = np.arccos(1 - k / 18)
    np.testing.assert_allclose(
        phi, np.array(R["angles"]) / R["unit"], rtol=0, atol=1e-12
    )
    # Enumerate all 512 readings, both values of the bridge included.
    W = (np.arange(512)[:, None] >> np.arange(8, -1, -1)) & 1
    e = base + W @ kicks
    v = e @ U
    projected = e - v @ U.T
    stationary = np.sum(projected**2, axis=1) / 18
    ν = 3 * np.sin(phi)
    means = v**2 / (36 * ν)
    gain = 1 - 0.4 * k / (9 + k)
    shifted = projected + (v * np.sqrt(gain)) @ U.T
    np.testing.assert_allclose(shifted @ D.T, e @ D.T, atol=1e-12)
    assert np.max(abs(v[1::2] - v[::2])) < 1e-12
    # Use direct energy subtraction and products of independent line probabilities.
    b, c = 8, 17
    none = np.exp(-means)
    data = [
        stationary,
        np.sum(e**2, axis=1) / 18,
        none.prod(axis=1),
        none[:, :b].prod(axis=1),
        none[:, b:c].prod(axis=1),
        none[:, c:].prod(axis=1),
        np.sum(shifted**2, axis=1) / 18,
        (none**gain).prod(axis=1),
    ]
    given = np.repeat(np.array(R["records"], float), 2, axis=0)
    given[1::2] += R["bridge_shift"]
    np.testing.assert_allclose(
        np.stack(data, axis=1), given / R["unit"], rtol=0, atol=1e-12
    )


def test_rectangle_all_contexts():
    R = load()
    records = np.array(R["records"]) / R["unit"]
    bits = np.arange(256)
    p = np.log(records[:, 2:6])
    U = np.array(R["profiles"]) / R["unit"]
    profile = np.array([-U[i] * U[j] for i, j in combinations(range(8), 2)])
    frequency = 3 * np.sin(np.array(R["angles"]) / R["unit"])

    def cross(x, y):
        off = bits[(bits & (x | y)) == 0]
        return p[off] + p[off + x + y] - p[off + y] - p[off + x]

    responses = []
    for k, (i, j) in enumerate(combinations(range(8), 2)):
        value = cross(128 >> i, 128 >> j)
        assert abs(value - value[0]).max() < 6e-12
        assert abs(value[:, 0] - value[:, 1:].sum(axis=1)).max() < 1e-11
        assert (
            abs(value[:, 1:] - np.array(R["bands_predicted"][k]) / R["unit"]).max()
            < 1e-10
        )
        responses.append(value[:, 0].mean())
    solution = np.linalg.lstsq(profile, np.array(responses), rcond=None)[0]
    assert abs(2 * frequency * solution - 1).max() < 1e-8
    assert sum(min(row) < 0 < max(row) for row in R["bands_predicted"]) == 25
    assert abs(R["marginal_log"] / R["unit"] - responses[0]) > 3e-6


def test_controls_and_rank():
    R = load()
    powers = 18 * (1 - np.cos(np.array(R["angles"]) / R["unit"]))
    injected = 1 - 0.4 * powers / (9 + powers)
    for key, x in R["gains"].items():
        assert (
            abs(
                np.array(x["silence"]) / R["unit"]
                - (1 if key == "ordinary" else injected)
            ).max()
            < 1e-9
        )
        assert (
            abs(
                np.array(x["work"]) / R["unit"] - (injected if key == "changed" else 1)
            ).max()
            < 1e-9
        )
    j = np.arange(256)
    residual = np.log(np.array(R["parity"]) / np.array(R["records"])[:, 2])
    for i, n in combinations(range(8), 2):
        signs = (-1.0) ** (((j >> i) ^ (j >> n)) & 1)
        assert abs(signs @ residual / 256) < 1e-12
    assert (
        abs(residual @ ((-1.0) ** (((j >> 5) ^ (j >> 6) ^ (j >> 7)) & 1)) / 256 - 0.01)
        < 1e-12
    )
    # An independent prime and face-side propagation verify the rank.
    t, C, A, _, _, _ = s.acquire.chart(1)
    C = C.toarray().astype(np.int64)
    prime = 10000019
    scale = np.array([6 * pow(round(6 * a), -1, prime) % prime for a in A])
    B = np.stack([C[t.seams.index(tuple(sorted(e)))] for e in R["openings"][:8]])
    M = (C.T @ C) * scale[:, None] % prime
    X = B * scale % prime
    rows = []
    for _ in range(26):
        rows.append((X @ B.T)[np.triu_indices(8, 1)] % prime)
        X = X @ M % prime
    from sympy.polys.matrices import DomainMatrix
    from sympy import GF

    assert DomainMatrix.from_list(np.array(rows).tolist(), GF(prime)).rank() == 26
