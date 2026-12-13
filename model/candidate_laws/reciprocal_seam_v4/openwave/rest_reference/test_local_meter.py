"""Tests of the reference-free gradients, visit contrasts and branch controls."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import local_meter as m
from .energy_index import Catalogue

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
PUB = json.loads((m.ROOT / "consensus/three_way.json").read_bytes())
SOURCE = json.loads((m.ROOT / "slice202/long_13952.json").read_bytes())


def test_public_inputs_and_address():
    m.verify(m.read(), DATA)
    published = [
        "f03216855d00dced0e2d637e95d991e4eb291bc70132589d116fdcbc8f301eef",
        "ecc1a29162387a7330aec060055aeeb60d207bacccd8fb48ebb801b9f159ee9d",
        "79462698ff233b9b87841ae9d6c3215a2839272efdd18ea348eb07f0c0b74b77",
    ]
    assert list(DATA["inputs"].values())[:3] == published
    index = Catalogue()
    first = index.issuer(1442341204)
    assert first == index.lookup("release/0", 4967)
    assert first["owners_A_H_B"] == [1442341204, 1442341236, 1442341207]
    assert DATA["issuers"] == sum(map(len, index.releases.values())) == 164592
    assert {k for group in index.two_link.values() for k in group} == set(
        DATA["panels"]
    )


def test_loop_and_no_zero():
    for name, row in DATA["panels"].items():
        s, _ = m.l.launch_floor.setup(SOURCE["panels"][name])
        x = [m.ratio(r) for r in row["calibration"]]
        assert abs(sum(x)) < 1e-9
        assert abs(sum(x[:5]) + m.ratio(row["altered"]) - 0.025) < 1e-9
        assert abs(x[-1]) > 0.035
        assert max(map(abs, x)) < 0.107
        v = m.recover(row, "first")[0]
        assert max(abs(v)) < 0.213
        price = s.electric / m.l.RATE
        np.testing.assert_allclose(v - v[0], price - price[0], rtol=0, atol=1e-9)
        # Verify the real part of the harmonic on each known calibration.
        for (i, j, _), cal in zip(row["cycle"], row["calibration"], strict=True):
            z = m.TURNS ** (row["code"][i] - row["code"][j])
            coeff = 2 * (np.array(cal[1:]) @ z) / 3 / m.UNIT
            assert abs(coeff) > 0.499
            assert abs(coeff.real - (cal[1] / m.UNIT - 0.5)) < 1e-9


def test_frequency_branch_and_errors():
    eps = 1e-5
    for row in DATA["panels"].values():
        cal = row["calibration"][:5]
        assert min(r[0] for r in cal) / m.UNIT - eps > 0.499
        assert any(r[:2] == [m.UNIT // 2] * 2 for r in cal)
        assert any(
            abs(abs(m.ratio(r)) - 0.1061033) < 1e-8 and r[0] == 4996980763 for r in cal
        )
    assert (2 + 0.107) / 0.499 < 4.3
    # Near the neutral turn. Even an unresolved small residual is harmless.
    delta = (4.3 * eps) ** 2 / 8
    assert np.arcsin(2 * (eps + 2 * delta)) / 2 + 500 * delta < 1.1 * eps
    assert 0.001405 < np.hypot(1, (0.1061033 - 4.3 * eps - 1e-8) / 2) - 1
    assert np.hypot(1, (0.1061033 + 4.3 * eps + 1e-8) / 2) - 1 < 0.001408
    assert (0.4996980763 + eps) * 1.001408**2 < 0.5012
    assert (0.4996980763 - eps) * 1.001405**2 > 0.5
    assert (3 * np.pi / 4 - 1.1 * eps) * 0.001405 - 1.1 * eps > 0.0032
    assert 500 * 0.001408 + 1.1 * eps < np.pi / 4
    assert np.sin(2 * 0.0032) / 2 > 0.003
    # Local signal inversion, price per visit, contrast per sweep.
    assert 2 / (0.499 - 2 * eps) < 4.1
    assert 5 * 4.3 + 6 * 0.213 + 2 * 3 * 4.1 < 48
    assert 4 * 48 * 0.786 + 5 * 1.1 < 157


def test_signs_and_conserved_contrast():
    for name, row in DATA["panels"].items():
        s, _ = m.l.launch_floor.setup(SOURCE["panels"][name])
        reference = PUB["panels"][name]
        basis = np.eye(6)
        a, b = basis[0], basis[reference["order"][1]]
        inputs = np.array([a, (a + 1j * b) / np.sqrt(2), (a - 1j * b) / np.sqrt(2)]).T
        probs = np.array(row["first"]["before"])
        assert np.array_equal(probs[:, 1], probs[:, 2])
        for stage, weights in (("first", [1]), ("delayed", m.l.blind())):
            _, odd, prices = m.recover(row, stage)
            visited = np.zeros_like(odd)
            x = inputs.copy()
            gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
            for weight in weights:
                for k, gate in enumerate(gates):
                    visited[k] += (
                        weight * np.sum(abs(x - x[s.swaps[k]]) ** 2, axis=0) / 4
                    )
                    x = gate @ x
            np.testing.assert_allclose(visited, odd, atol=1e-9, rtol=0)
            costs = prices.sum(axis=0) * np.pi / 4
            if stage == "first":
                assert abs(odd[0, 1] - odd[0, 2]) < 1e-9
                assert 0.779 < abs(costs[1] - costs[2]) < 0.786
            else:
                expected = np.array(
                    [
                        reference[t]["conserved_duration"]
                        for t in ("sharp", "plus", "minus")
                    ]
                )
                np.testing.assert_allclose(
                    costs - costs[0], expected - expected[0], rtol=0, atol=3e-9
                )
                assert 0.448 < abs(costs[1] - costs[2]) < 0.455
