"""Independent checks of end enrolments, local colours, positions and controls."""

from copy import deepcopy
from fractions import Fraction as F
from itertools import permutations, product

import numpy as np
import pytest

from . import four_sources as f
from . import meetings as m
from .test_motion import same, saved


def test_registered_bridges():
    raw = m.source.read()
    assert raw["candidate_links"] == 615 and raw["disjoint_links"] == 599
    assert len({k for row in raw["links"] for k in row}) == 136
    for leaf in (raw["guide"][0], raw["fork"][0]):
        bad = deepcopy(raw)
        bad["facts"][bad["names"].index(leaf)][3] = 0
        with pytest.raises(AssertionError):
            m.source.inspect(bad)


def test_every_two_site_transfer():
    raw, r = m.read()
    contact = m.source.inspect(raw)
    partner = {k: v for line in raw["links"] for k, v in (line, line[::-1])}
    table = r["links"]
    cases = table["classes"]
    for ref, (left, right) in zip(
        table["pattern_index"], product(*raw["teams"]), strict=True
    ):
        slots = left[1:] + right[1:]
        assert [
            slots.index(partner[i]) if partner[i] in slots else -1 for i in slots
        ] == cases[ref]["partners"]
    # Compare every local arm to the free law. The exterior reading
    # stays zero at the leaf and two at the other participant.
    for u, v in raw["links"]:
        if len(contact[u]) != 1:
            u, v = v, u
        assert len(contact[u]) == 1
        for a, b in product((1, 2), repeat=2):
            op = m.Sector([(u, v)], {u: a, v: b}, [1])
            assert op.exterior[op.owners.index(u)] == 0
            for n in range(3):
                here = op.distribution(n)[op.initial]
                assert abs(here - (1 if a == b else (1, 0.5, 0)[n])) < 1e-12
    for row in cases:
        counts = np.array(row["counts"])
        joint = all(k >= 0 for k in row["partners"])
        for step in range(3):
            norm = counts[step].sum(axis=-1)
            for i, j in product(range(2), repeat=2):
                weights = counts[step, i, j] / norm[i, j]
                assert np.allclose(weights @ m.BITS[:16, 1:], 0)
                odd = weights @ (m.BITS[:16, 3] * m.BITS[:16, 4])
                mix = [0, 0.25, 1][step]
                assert odd == (-1) ** j * [1, 0.25, 0][step] + joint * (-1) ** i * mix


def test_positions_directions_and_ambiguity():
    raw, r = m.read()
    result = m.arms(raw, r["links"])
    same(result, saved("meetcheck")["links"])
    assert result["pairs"] == [59, 46] and result["unit"] == 54
    assert len(result["responses"]) == 28 and result["nearest_wrong"] > 1.2
    assert result["directions"] == [
        [0, 0, 0, 1],
        [1, -1, 0, 9],
        [1, 0, -1, 3],
        [1, 0, 1, 11],
        [1, 1, 0, 4],
    ]
    assert len(result["same_centre"]) == 1
    start, hit, miss, small, big = result["same_centre"][0]
    assert (start[0], hit[0], miss[0]) == (5145, 4274, 330)
    np.testing.assert_allclose([small, big], [1, 1 + 24 * m.aligned.B**2])
    (x, y), (forward, _) = m.prepare(raw)
    good, _, _, _ = m.predict(x, y, forward)
    # Reverse the association of bearings with the two transverse positions.
    bad = forward[:, ::-1]
    reversed_prediction, _, _, _ = m.predict(x, y, bad)
    assert (good & ~reversed_prediction).sum() == 14


def test_two_connected_exchanges():
    record = m.run()
    same(record, saved("meetcheck"))
    five = record["connected"]["by_count"]
    assert five[5]["uninterrupted"]["joint"] == ["1/32", "-1/16", "0"]
    for name, width in [("connected", 5), ("fork", 7)]:
        rows = record[name]["by_count"]
        nc = 3 if width == 5 else 4
        assert all(set(v["each_visit"]["joint"]) == {"0"} for v in rows)
        assert all(set(v["uninterrupted"]["joint"]) == {"0"} for v in rows[:5])
        for row in rows:
            for col in row.values():
                for k in range(nc):
                    plus, minus, rev, cross = map(F, col["given_both"][k])
                    assert plus + minus + rev + cross == 0
                    assert plus + minus - rev - cross == 4 * F(col["from_sender"][k])
                    assert plus - minus + rev - cross == 4 * F(col["own"])
                    assert plus - minus - rev + cross == 4 * F(col["joint"][k])
    # Test all site permutations, including ones outside the legal schedule.
    # Each receiver sign product is the product of just two original signs.
    for n, starts in [(5, m.INPUTS), (7, f.PREPARATIONS)]:
        signs = m.letters(n)
        src = np.array(
            [signs[:, a] * signs[:, b] * signs[:, 1] * signs[:, 3] for a, b in starts]
        )
        orders = np.array(list(permutations(range(n))))
        received = signs[:, orders[:, 1]] * signs[:, orders[:, 3]]
        assert not (src @ received).any()


def test_geometry_and_interaction_predictions():
    r = saved("meetcheck")
    observations = r["positions"]
    geo = observations["geometry"]
    # The fourth positive direction of the five-point raw comparison is
    # exactly the contribution predicted by the measured two-layer offset.
    raw = np.array(geo["raw_squares"])
    ell = m.aligned.B
    sphere = ell**2 * 4 / 3
    np.testing.assert_allclose(raw[:-1, -1], 1, atol=2e-12)
    assert abs(1 - sphere - m.ends.HEIGHT**2) < 1e-14
    assert geo["raw_spectrum"][0] > 0.099 and abs(geo["spatial_spectrum"][0]) < 1e-12
    assert geo["spatial_spectrum"][1] > 0.56
    coords = np.array(f.SCALED)
    assert abs(round(np.linalg.det(coords[1:] - coords[0]))) == 6
    # Detectors calibrated independently of any chosen mixing weights.
    rows = r["fork"]["by_count"]
    sender = np.array(
        [[F(x) for x in rows[n]["uninterrupted"]["from_sender"]] for n in (3, 4, 5)]
    )
    joint = np.array(
        [[F(x) for x in rows[n]["uninterrupted"]["joint"]] for n in (6, 7, 8)]
    )
    for table, scales, det in (
        (sender, [16, 32, 32], 12),
        (joint, [256, 512, 2048], -4240),
    ):
        matrix = np.vstack([np.array(scales)[:, None] * table, np.ones(4, dtype=int)])
        assert round(np.linalg.det(matrix.astype(float))) == det
    uniform = np.array([F(1, 4)] * 4)
    pure = np.array([0, 1, 0, 0])
    sides = np.array([F(1, 2), 0, F(1, 2), 0])
    gap = joint @ (sides - pure)
    assert gap.tolist() == [0, F(5, 256), 0]
    assert rows[8]["uninterrupted"]["from_sender"][2] == "-29/2048"
    # Include exact off-vertex preparations and a shared randomized trial.
    for w in [
        uniform,
        *[
            np.array([F(q, 11) for q in (a, b, c, 11 - a - b - c)])
            for a in range(12)
            for b in range(12 - a)
            for c in range(12 - a - b)
        ],
    ]:
        x = tuple(w @ coords)
        assert x == f.early(*(sender @ w)) == f.late(*(joint @ w))
        assert tuple(joint @ w) == f.predict(*x)
    # Check the claimed uniform sensitivity to errors of either sign.
    for method, table in [(f.early, sender), (f.late, joint)]:
        nominal = tuple(uniform @ coords)
        for signs in product([F(-1, 10**5), F(1, 10**5)], repeat=3):
            noisy = method(*(table @ uniform + np.array(signs)))
            assert max(abs(x - y) for x, y in zip(nominal, noisy, strict=True)) < F(
                161, 10**5
            )
