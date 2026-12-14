"""Verify the five-holder echo against settings and native evolution."""

import json
import numpy as np

from ...dynamics import Sector
from .live_echo import (
    OUT,
    PAIRS,
    PATH,
    SWAPS,
    UNIT,
    WORDS,
    read,
    reductions,
    roundtrip,
    simulate,
    v,
    wiring,
    witness,
)


def test_exact_comparison():
    assert read() == json.loads(OUT.read_bytes())
    rays = list(v.settings())
    switch = np.eye(9).reshape((3,) * 4).swapaxes(0, 1).reshape(9, 9)
    np.testing.assert_allclose(
        sum(np.kron(x, x) for x in rays), np.eye(9) + switch, atol=1e-14
    )
    for i, j in [(0, 2), (1, 3), (2, 0)]:
        for wait in (0, 1):
            w = witness(i, j)
            data = simulate(i, j, w, wait)
            delta = data[1, 1] - data[1, 0] - data[0, 1] + data[0, 0]
            np.testing.assert_allclose(delta[:-1], 0, atol=1e-13)
            score = np.vdot(w, roundtrip(i, j, wait) @ w) / (np.vdot(w, w) * UNIT)
            assert abs(delta[-1] - score) < 1e-13


def test_raw_rates():
    data = json.loads(OUT.read_bytes())
    for i, j in [(1, 3), (3, 1)]:
        first = (i - (i > j)) % 2
        rho = next(reductions(i, first))
        row = data["cases"][PAIRS.index((i, j))]
        for wait in [0, 1]:
            result = simulate(i, j, rho, wait)
            saved = row["controls"][wait]["hit_and_match"][0]
            np.testing.assert_allclose(
                result[:, :, -1], np.array(saved) / 10**12, atol=1e-12, rtol=0
            )


def test_native_step():
    fields = wiring()["optional_flux_thirds"][:4]
    edges = [(fields[k][0], fields[k][1]) for k in (0, 2, 1, 3)]
    word = (1, 2, 3, 1, 2)
    sector = Sector(edges, dict(zip(PATH, word, strict=True)), (1, 1, 2, 2))
    assert sector.layers == ((0, 1), (2, 3))
    order = [sector.owners.index(i) for i in PATH]
    ids = [WORDS[tuple(w[i] - 1 for i in order)] for w in sector.words]
    x = np.zeros(243, complex)
    x[ids[0]] = 1
    for n in range(5):
        for k in (n % 2, n % 2 + 2):
            x = (x + 1j * x[SWAPS[k]]) / np.sqrt(2)
        np.testing.assert_allclose(
            np.exp(-1j * (n + 1) * (10 / 108 + np.pi / 2)) * x[ids],
            sector.evolve(n + 1),
            atol=1e-14,
            rtol=0,
        )
