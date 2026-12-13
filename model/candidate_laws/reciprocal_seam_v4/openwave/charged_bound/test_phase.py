"""Independent sign, charge, direction and uncertainty checks."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import Sector
from . import phase as p
from .test_sweep import blocks


@pytest.mark.parametrize("beta", [p.THETA, -p.THETA])
def test_one_seam_sign_at_a_time(beta):
    edges = [(0, 1), (2, 3), (4, 5), (1, 2), (3, 4)]
    sector = Sector(edges, dict(enumerate([1, 0, 5, 2, 0, 3])), [1, -2, -1, 1, -1])
    space = p.b.Space(0, 5)
    n = len(sector.words)

    def instrument(phi):
        h = np.diag(sector.electric).astype(complex)
        for i, (a, b) in enumerate(edges):
            move = np.array(
                [int(word[a] != 0) - int(word[b] != 0) for word in sector.words]
            )
            swap = np.zeros((n, n), complex)
            swap[sector.swaps[i], np.arange(n)] = np.exp(1j * phi * move)
            np.testing.assert_allclose(swap, swap.conj().T, atol=1e-14, rtol=0)
            h += p.b.RATE / len(sector.layers) * (np.eye(n) - swap)
        return h

    h = instrument(beta)
    a, c, d = map(instrument, (0.0, np.pi / 2, np.pi))
    avg = (a + d) / 2
    np.testing.assert_allclose(
        avg + (a - avg) * np.cos(beta) + (c - avg) * np.sin(beta), h, atol=1e-14, rtol=0
    )
    for key, q in blocks(sector, space).items():
        kind = key.rstrip("01")
        base = p.sw.hamiltonian(space, kind, len(sector.layers), exits=False)
        z = np.exp(1j * beta * space.x.sum(axis=0)).repeat(8 if kind == "mixed" else 4)
        cost = z[:, None] * base.toarray() * z.conj()
        np.testing.assert_allclose(q @ cost, h @ q, atol=1e-14, rtol=0)


def test_sharp_angle_and_mixed_bound():
    rng = np.random.default_rng(94)
    z = np.linspace(0.1, 0.9, 21)
    target = np.array([np.sqrt(p.FIDELITY), -np.sqrt(1 - p.FIDELITY)])
    for prob in z:
        axis = np.array([np.sqrt(prob), np.sqrt(1 - prob)])
        assert abs(abs(axis @ target) ** 2 - p.lower(prob)) < 1e-14
        for _ in range(10):
            m = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
            random = m @ m.conj().T / np.linalg.norm(m) ** 2
            state = np.diag([p.FIDELITY, 0]) + (1 - p.FIDELITY) * random
            assert p.lower(prob) <= np.real(axis @ state @ axis) <= p.upper(prob)


def test_first_extremum_ignores_tied_last_digits():
    table = np.array([[0.0, 0.0], [1.0, -1.0], [1.0 + 1e-14, -1.0 - 1e-14]])
    assert p.first_at(table, table.max(axis=0)) == [1, 0]
    assert p.first_at(table, table.min(axis=0)) == [0, 1]


def test_price_control():
    record = p.run()
    p.b.check(record, json.loads(Path(p.__file__).with_suffix(".json").read_bytes()))
    limits = record["limits"]
    assert limits["compact"] > 0.59 and limits["charge"] < -0.077
    assert (
        limits["initial"] < 0.088
        and limits["forward"] > 0.452
        and limits["opposite"] < 0.041
    )
    plus, minus, still, rapid = record["comparisons"]
    assert plus["settings"][0] == pytest.approx(minus["settings"][0])
    assert plus["settings"][1] < minus["settings"][1] - 0.36
    assert plus["positive"] < p.PRICE < minus["positive"]
    assert minus["negative"] < p.PRICE < plus["negative"]
    assert still["positive"] > 0.178 and rapid["positive"] > 1.0
    direct = json.loads(Path(p.__file__).with_name("joint.json").read_bytes())[
        "trials"
    ]["symmetric"]
    inferred, _ = p.sw.joint.decode(direct["launch"], direct["before"], direct["after"])
    assert abs(min(inferred) - record["minima"][0][0]) < 1e-10
