"""Check historical transfer, physical two-order probabilities and the held sign bit."""

import json
from fractions import Fraction
from itertools import product

import numpy as np
import pytest

from . import profile as p


def test_actual_release():
    run = p.report()
    old = json.loads((p.HERE / "profile.json").read_bytes())
    for key in ("N", "P"):
        new = run.pop(key)
        prev = old.pop(key)
        assert new.keys() == prev.keys()
        assert new.pop("vacancy") == prev.pop("vacancy")
        for col, values in new.items():
            np.testing.assert_allclose(values, prev[col], rtol=0, atol=2)
    assert run == old


def test_every_equal_load_and_recorded_vacancy():
    for a, b in product(range(1, 6), repeat=2):
        for e in range(-6, 7):
            [arm] = p.v5.write(a, b, e)
            assert (arm.left, arm.right, arm.flux, arm.amplitude) == (a, b, e, 1)
    # Input load records distinguish orientations. Opposite signs give
    # identical sharp statistics on every released copy.
    responses = []
    for phase in (1, -1):
        state = {
            ((0, 4), (0,), ()): 1 / np.sqrt(2),
            ((4, 0), (0,), ()): phase / np.sqrt(2),
        }
        primary = p.v5.visit(state, (0, 1, 0))
        assert len({tape for _, _, tape in primary}) == 4
        responses.append(
            [p.v5.distribution(p.v5.release(primary, [(0, 1)], t)) for t in range(5)]
        )
    assert responses[0] == responses[1]
    for key, m in (("N", 2), ("P", 3)):
        r = json.loads((p.HERE / "profile.json").read_bytes())[key]["vacancy"]
        assert Fraction(r["equal_mix_up"]) == Fraction(1, 2 * m)
        assert Fraction(r["symmetric_weight"]) == Fraction(1, m)
        assert r["first_cut_up"][0] == "0"


def test_move_to_even_odd():
    order = [6, 2, 7, 1, 5, 4, 0, 3]
    for k in (6, 2, 7, 5, 4, 6, 1, 3, 7, 5):
        assert all(abs(k - j) > 1 for j in order[: order.index(k)])
        order.remove(k)
        order.append(k)
    assert order == [0, 2, 4, 6, 1, 3, 7, 5]


@pytest.mark.parametrize("group", ["N", "P"])
def test_pre_only_predicts_bit(group):
    # Compare each straddling bin with the native v5 finite release,
    # including the flux on the common cut. Non-straddling bins are unchanged.
    run = json.loads((p.HERE / "profile.json").read_bytes())
    rec = run[group]
    table = {tuple(row[:3]): np.array(row[3:]) / run["unit"] for row in rec["bins"]}
    assert len(table) == 26
    np.testing.assert_allclose(sum(table.values()), 1, atol=15e-9, rtol=0)
    tags = {-3: 5, 0: 4, 1: 1}
    for (f, a, b), (before, after, marked) in table.items():
        assert abs(before - after) < 2e-9
        expected = before
        if (f + a < 0) != (f + b < 0):
            pair = (tags[a], tags[b])
            link = (f + a,)
            state = p.v5.primary(pair, [(0, 1)], link)
            out = p.v5.distribution(p.v5.release(state, [(0, 1)], 1))
            stay = out[pair, link]
            hop = out[pair[::-1], (f + b,)]
            expected = stay * before + hop * table[f, b, a][0]
        assert abs(marked - expected) < 2e-9
    means = np.array(rec["centre_t0_to_4"]) / run["unit"]
    pre_only = [(v[0], v[0]) for v in table.values()]
    assert abs(p.forecast(table, pre_only) - means[3, 2]) < 15e-9
    np.testing.assert_allclose(means[:3], means[0, 0], atol=2e-9, rtol=0)
    assert means[3, 1] == pytest.approx(means[0, 0], abs=2e-9, rel=0)
    assert means[3, 2] < means[3, 1] - 0.003
    shell = np.array(rec["shell"]) / run["unit"]
    assert sum(shell) == pytest.approx(int(group == "P"), abs=3e-9)
    if group == "N":
        assert shell[0] > 0.0085 and shell[1] < -0.239 and shell[2] < -0.299
        assert shell[3] > 0.149 and shell[4] > 0.38
        assert means[3, 2] < -0.085 and means[4, 1] < -0.033
    else:
        assert shell[0] > 0.152 and shell[1] > 0.173 and means[3, 2] > 0.148


def test_calibration_and_order():
    record = json.loads((p.HERE / "profile.json").read_bytes())
    price, phase = [
        (n - q) / record["unit"]
        for n, q in zip(
            record["N"]["duration_and_phase"],
            record["P"]["duration_and_phase"],
            strict=True,
        )
    ]
    assert 0.18970 < price < 0.18971
    assert -0.01277 < phase < -0.01275 and phase + 1 / 3 > 0
    # In the uniform inventory control the mobile charge means are
    # 0 for N and 1/9 for P. The identity in each signed sector stays fixed.
    g = p.source.guide(False)
    q = np.array(p.v5.Q)[g.data[0]]
    for c in (4, 5):
        block = q[g.data[0][:, 9] == c, :9]
        assert block.shape == (252, 9)
        assert np.all(block.sum(0) == (c - 4) * 84)
    # Bound the error in a forecast from 26 inputs and a direct charge test.
    assert (26 + 4 / 3) * 0.00005 < 0.003
