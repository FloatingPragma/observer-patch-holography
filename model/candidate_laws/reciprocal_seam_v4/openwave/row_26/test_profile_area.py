"""Falsification controls for the proposed calibration on six holders."""

from fractions import Fraction as Fr
import json

import numpy as np

from . import profile_area as pa
from .crossing_bit import launch_directions


def test_measured_profile_and_common_weight():
    # Source from each actual launch evaluated independently of the kernel.
    q, j, h = pa.frame(1)
    profiles = {}
    for name, z in launch_directions().items():
        profiles[name] = np.array([np.vdot(v, z).real for v in q])
        np.testing.assert_allclose([np.vdot(v, z) for v in (*j, *h)], 0, atol=1e-12)
    np.testing.assert_allclose(profiles["F"], [0, 0, 1, 1, 0, 0], atol=1e-12)
    np.testing.assert_allclose(
        2 * profiles["R"] - profiles["F"], [0, 1, 0, 0, 1, 0], atol=1e-12
    )
    # Extremal nonnegative readings, plus a negative response at a wing.
    for pos in range(6):
        w = np.eye(6)[pos]
        assert 2 * w @ profiles["R"] + 1e-12 >= w @ profiles["F"] >= -1e-12
    signed = np.array([0, -1, 1, 1, -1, 0])
    assert signed @ profiles["F"] > 1 and abs(signed @ profiles["R"]) < 1e-12


def test_translated_balls():
    d = json.loads(pa.GUIDE.read_text())
    for k, g in d["entries"].items():
        sq = g["squares"]
        expected = Fr(1, 2) if k == "1235" else Fr(1)
        for radius in (Fr(8, 3), 3, 7, 51):

            def centred(j):
                nums = [
                    0 if i == j else 4 * sq["".join(map(str, sorted((i, j))))]
                    for i in range(1, 7)
                ]
                return pa.kernels(nums, radius)

            for a, b in ((2, 3), (5, 4)):
                x, y = centred(a), centred(b)
                assert y["F"] - x["F"] == Fr(3, radius)
                assert (y["R"] - x["R"]) / (y["F"] - x["F"]) == expected
        # Two small apertures clip different wings. Radius cancellation fails.
        radius = Fr(1)
        x, y = centred(2), centred(3)
        assert y["R"] - x["R"] == 0 and y["F"] - x["F"] > 0
        ref = pa.kernels(g["midpoint_fourths"], 2)
        assert ref["R"] / ref["F"] == Fr(4, 5)
        straight = pa.kernels([25, 9, 1, 1, 9, 25], 2)
        assert straight["R"] / straight["F"] == Fr(11, 15)


def test_replay_and_count_bounds():
    report = pa.receipt()
    assert report["cases"] == json.loads(pa.OUT.read_text())["cases"]
    assert min(report["required_extra_error_per_arm"].values()) > 1.04e-4
    lo, hi = report["energy_only_control"]["ratio"]
    assert 0.93 < lo < 1 < hi < 1.1
    assert report["energy_only_control"]["minimum_radius_if_identified"] > 3.3


def test_neutral_histories_cannot_resolve_the_turn():
    from ...dynamics import Sector
    from ..row_23.neutral_balance import WORDS, P

    for row in json.loads(pa.bit.INPUTS.read_text())["sources"]:
        names = row["owners"]
        order = sorted(range(5), key=row["priority"].__getitem__)
        contacts = [(names[i], names[i + 1]) for i in order]
        for flux in ((0,) * 5, (-1,) * 5, (1, -2, -1, 2, 0)):
            s = Sector(contacts, dict(zip(names, (0, 4) * 3)), flux)
            ix = [
                s.words.index(tuple(w[names.index(k)] for k in s.owners)) for w in WORDS
            ]
            assert np.ptp(s.electric) == 0 and len(s.layers) == 2
            for group, target in zip(s.layers, ((1, 3), (0, 2, 4)), strict=True):
                assert sorted(order[i] for i in group) == list(target)
                h = s._generator(group)[np.ix_(ix, ix)]
                np.testing.assert_allclose(
                    h - s.electric[0] * pa.ID,
                    np.pi / 2 * sum(P[i] for i in target),
                    atol=1e-14,
                    rtol=0,
                )


def test_anisotropic_sum():
    # 1235 is represented by steps x, x+z, z. Anisotropy can hide one side.
    for z in (np.array([0, 1]), np.array([1, 0])):
        x = np.array([1, 0])
        y = np.array([1, 1])
        u = np.array([x * 0, x, x + y, x + y + z])
        for g in (np.array([[2, -1], [-1, 2]]), np.array([[1, 1], [1, 2]])):
            diff = []
            for point in u:
                d = u - point
                k = 100 - np.sum((d @ g) * d, axis=1)
                assert min(k) > 0
                diff.append(k[1] + k[2] - k.sum() / 2)
            v = diff[1] - diff[0] + diff[2] - diff[3]
            assert v == (x - z) @ g @ (x - z)
            if g[0, 0] == 1:
                assert diff[1] == diff[0]


def test_unscaled_field_sign_and_four_shifts():
    guides = json.loads(pa.GUIDE.read_text())
    data = json.loads(pa.bit.INPUTS.read_text())
    table = pa.by_entry(data, guides)
    for k, d in table.items():
        tap = d["two_sided"]
        assert tap["response"] == ("-1/3" if k == "1235" else "0")
        v = Fr(0)
        for shift in d["shifted_at_three"].values():
            for site, sgn in (("inner", 1), ("outer", -1)):
                v += sgn * (Fr(shift[site]["F"]) - Fr(shift[site]["R"]))
        assert v == 1 if k == "1235" else v == 0
        assert tap["predicted_sum"] == ("positive" if v > 0 else "zero")
