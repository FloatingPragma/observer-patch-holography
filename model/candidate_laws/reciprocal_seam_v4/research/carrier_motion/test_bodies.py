"""Check the same two trials with analytic two-level transfers and a scalar ruler."""

from collections import Counter
from itertools import pairwise
from math import sqrt

import numpy as np
import pytest

from . import bodies, registration, support
from .registration import GUIDE
from .test_motion import same, saved


def links():
    return np.array(
        [[int(i <= k) - 3 * int(j <= k) for k in range(4)] for i, j in bodies.PAIRS]
    )


def scatter(k):
    # Build the two-by-two rotations directly, without a Sector,
    # any field lookup from the runner, or a matrix exponential.
    f = links()
    energy = np.sum(f**2, axis=1) / 108
    g = np.pi / 4
    u = np.zeros((20, 20), complex)
    for i, pair in enumerate(bodies.PAIRS):
        out = tuple(2 * k + 1 - x if k <= x <= k + 1 else x for x in pair)
        j = bodies.PAIRS.index(out)
        if i == j:
            u[i, i] = np.exp(-1j * energy[i])
        else:
            d = (energy[i] - energy[j]) / 2
            w = np.hypot(g, d)
            m = np.exp(-1j * (g + (energy[i] + energy[j]) / 2))
            u[i, i] = m * (np.cos(w) - 1j * d * np.sin(w) / w)
            u[j, i] = 1j * g * m * np.sin(w) / w
    np.testing.assert_allclose(u.conj().T @ u, np.eye(20), atol=1e-14, rtol=0)
    return u


def test_integer_certificate():
    bounds = support.run()
    assert bounds == saved("support")
    measurements = saved("bodies")
    assert bounds["pair_indices"] == [list(p) for p in bodies.PAIRS]
    assert bounds["guide"] == measurements["guide"]["names"]
    assert bounds["terminal_write"] == measurements["local_records"]
    expected = [row["joint"]["arrival"] for row in measurements["terminal"]]
    expected.extend(
        measurements["controls"][k] for k in ("lower_vacancy", "lower_colour")
    )
    numerators = bounds["terminal_numerators"] + bounds["isolated_numerators"]
    for n, p in zip(numerators, expected, strict=True):
        assert abs(int(n) / int(bounds["common_denominator"]) - p) < 3e-12


def test_joint_records():
    records = saved("bodies")
    same(bodies.run(), records)
    source, g, contact, _ = registration.source(2)
    assert source == records["source"]
    assert [contact[x, y][1] for x, y in pairwise(GUIDE)] == [25, 24, 23, 4]
    assert bodies.STOP == 19
    # The exterior is the same for all placements. The two stationary
    # compensators each feed 158, which sends two units to 153.
    fields = {(146, 158): 1, (159, 158): 1, (158, 153): 2}
    v = np.eye(20)
    for t in range(19):
        v = scatter(3 - t % 4) @ v
    p = abs(v[:, bodies.PAIRS.index((0, 4))]) ** 2
    assert p.min() > 0.01175 and abs(p.sum() - 1) < 1e-13
    for (i, j), f, y, row in zip(
        bodies.PAIRS, links(), p, records["terminal"], strict=True
    ):
        fields.update(dict(zip(pairwise(GUIDE), f, strict=True)))
        assert all(g.has_edge(a, b) for a, b in fields)
        charge = Counter()
        for (a, b), count in fields.items():
            charge[a] += count
            charge[b] -= count
        assert {a: v for a, v in charge.items() if v} == {
            146: 1,
            159: 1,
            GUIDE[i]: 1,
            GUIDE[j]: -3,
        }
        assert row["presence"] == [GUIDE[i], GUIDE[j]]
        assert row["electric"] == np.stack([f, -f], axis=1).tolist()
        for key in ("normal", "joint"):
            assert abs(row[key]["arrival"] - y) < 1e-13
            assert min(row[key]["plus"] + row[key]["minus"]) >= 0
            assert max(row[key]["plus"] + row[key]["minus"]) <= y + 1e-13


def test_direct_ranges_force_both_tetrahedra():
    data = saved("bodies")
    d, x = bodies.positions(data["terminal"])
    c = 1 / sqrt(5)
    a = (1 + c) / 2
    sq = np.array(
        [
            [0, 1, 1 + 3 * a, 1 + 5 * a, 3 * a],
            [1, 0, a, 3 * a, 1 + a],
            [1 + 3 * a, a, 0, a, 1 + a],
            [1 + 5 * a, 3 * a, a, 0, 1],
            [3 * a, 1 + a, 1 + a, 1, 0],
        ]
    )
    np.testing.assert_allclose(d**2, sq, atol=1e-11, rtol=0)
    # A fixed detector normal to the first two steps sees only the
    # third step, with a sign given by the relative order of the tags.
    for row, (i, j) in zip(data["terminal"], bodies.PAIRS, strict=True):
        val = bodies.response(row, "normal")
        assert abs(val + sqrt((1 - c) / 8) * (int(i <= 2) - int(j <= 2))) < 1e-11
    for base in (0, 4):
        m = x[1:4] - x[base]
        assert abs(np.linalg.det(m) ** 2 - (1 - c) / 40) < 1e-11
        assert np.linalg.eigvalsh(m @ m.T).min() > 0.00347
    assert abs(data["comparison"]["six_displacements_abs_det"] - (1 - c) / 40) < 1e-11
    assert max(data["comparison"]["max_error_position_velocity_range_normal"]) < 1e-10
    # 4 links, two half-weighted signed answers each. A Gram entry
    # uses three squared ranges and the matrix has three rows.
    eps = 1e-7
    err = 12 * eps / (0.01175 - eps)
    assert d.max() < 2.15 and 4.5 * err * (4.30 + err) < 0.002
    wrong = data["terminal"][0]
    wrong["joint"]["plus"], wrong["joint"]["minus"] = (
        wrong["joint"]["minus"],
        wrong["joint"]["plus"],
    )
    with pytest.raises(AssertionError):
        bodies.positions(data["terminal"])


def test_same_local_records_different_coincidences():
    records = saved("bodies")["controls"]
    u = scatter(1) @ scatter(2) @ scatter(3)
    arms = []
    for pairs, arm in zip(bodies.ARMS, records["mixtures"], strict=True):
        ids = [bodies.PAIRS.index(pair) for pair in pairs]

        # Compare the full initial local stock and both incident readings.
        def local(i, pair, f):
            label = 1 if i == pair[0] else 5 if i == pair[1] else 0
            return label, (-f[i - 1] if i else 0), (f[i] if i < 4 else -2)

        arms.append(
            [
                Counter(local(i, bodies.PAIRS[k], links()[k]) for k in ids)
                for i in range(5)
            ]
        )
        prob = abs(u[:, ids]) ** 2
        joint = prob[links()[:, 1] == -3].sum(axis=0)
        np.testing.assert_allclose(
            joint, arm["individual_minus_three"], atol=1e-14, rtol=0
        )
    assert arms[0] == arms[1]
    g = np.pi / 4

    def rate(n):
        w = np.hypot(g, n / 216)
        return (g * np.sin(w) / w) ** 2

    assert abs(rate(3) - records["lower_vacancy"]) < 1e-14
    assert abs(rate(8) - records["lower_colour"]) < 1e-14
    a, b = records["mixtures"]
    assert b["observed"] - a["observed"] > 0.062
    assert abs(a["mean_squared_range"] - b["mean_squared_range"] - 1) < 1e-11
