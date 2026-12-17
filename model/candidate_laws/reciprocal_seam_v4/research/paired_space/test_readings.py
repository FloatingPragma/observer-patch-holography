"""Independent phase, timing and propagation checks."""

import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np

from . import echo, readings, reverse, selection, timing

HERE = Path(__file__).resolve().parent


def stored(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def test_face_step_without_stepper():
    raw = stored("pulses")
    assert [a["owners"][0] for a in raw["stations"]] == [416, 1826, 2581, 3152]
    assert [a["gains"] for a in raw["stations"]] == [[1 / 9] * 6] * 4
    for arm in raw["arms"]:
        c, s = np.moveaxis(arm["phase_pairs"], -1, 0)
        u, v = np.arctan2(s, c).T
        eigen = 2 * (3 - np.cos(u) - np.cos(v) - np.cos(u - v))
        b2 = 1 - eigen / 9
        b3 = (2 - eigen / 9) * b2 - 1
        one = np.ones_like(b2)
        for record, cols in (
            ("pilot_012", (one, one, b2)),
            ("held_123", (one, b2, b3)),
        ):
            np.testing.assert_allclose(
                arm[record], np.column_stack(cols), rtol=0, atol=2e-14
            )


def test_known_ten_columns_and_blind_checks():
    results = readings.receipt()
    for a, b in zip(results, stored("readings"), strict=True):
        assert a["pilot_error"] < 2e-12 and a["min_singular"] > 0.09
        np.testing.assert_allclose(a["matrix"], b["matrix"], atol=1e-10)
        assert a["spectrum"][0] < 0 and a["spectrum"][1] > 1.98
        assert a["norm_error"] < 0.14 * a["q"] ** 2
        for key, c in a["worst_relative_error"].items():
            for name, e in c.items():
                np.testing.assert_allclose(
                    e, b["worst_relative_error"][key][name], atol=2e-11
                )
    scores = results[-1]["worst_relative_error"]
    assert scores["held"]["three"] < 0.000045
    assert scores["held"]["drop_difference"] > 0.78
    assert scores["detuned"]["three"] > 0.095
    assert scores["detuned"]["surfaces"] < 0.00004


def test_rational_matrix_rank():
    # Exact elimination on ten independent monomials, q_A=q_B=1.
    rows = []
    for k in range(-2, 3):
        for l in range(-2, 3):
            p = [(1 - F(k, 2) ** 2) / 2, (1 - F(l, 2) ** 2) / 2, F(k, 2), F(l, 2)]
            rows.append([p[i] * p[j] for i, j in readings.PAIRS])
    for col in range(10):
        pivot = next(row for row in rows if row[col])
        rows.remove(pivot)
        rows = [
            [s - row[col] * r / pivot[col] for s, r in zip(row, pivot, strict=True)]
            for row in rows
        ]
    assert all(not any(r) for r in rows)


def test_quantized_predictions():
    data = selection.receipt()["scores"]
    for role, table in data.items():
        for name, a in table.items():
            b = stored("selection")["scores"][role][name]
            assert a["within_tolerance_by_scale"] == b["within_tolerance_by_scale"]
            assert a["bits_per_query"] == b["bits_per_query"]
    assert data["held"]["space"]["within_tolerance"] == 24
    assert data["detuned"]["space"]["within_tolerance"] == 0
    assert data["detuned"]["adapt_space"]["within_tolerance"] == 25


def test_independent_planar_order():
    a = (0, 0, 0)
    assert timing.can_report(a, (-1, 0, 0), F(1))
    assert not timing.can_report(a, (-1, 1, 0), F(1))
    assert not timing.can_report(a, (0, 2, 0), F(1))
    assert timing.onset(a, (0, 2, 0)) == 5793
    out = timing.report()
    assert out["clock"] == [-1, 2, 5]
    assert out["onsets"] == stored("timing")["onsets"]

    # Check the joint formula separately, including all boundary bins.
    def spatial(x, u, v):
        return np.array([x, (u + v) / 2, (u - v) / 2])

    pts = np.array(
        [spatial(*a) for a in timing.STATIONS]
        + [spatial(*a) for _, *a in timing.rays()]
    )
    for i, j in combinations(range(len(pts)), 2):
        square = np.sum((pts[i] - pts[j]) ** 2) * timing.UNIT**2
        n = out["onsets"][i][j]
        assert (n - 1) ** 2 < square <= n * n
    for f in out["bounds"]:
        assert f["determinant"][0] > 4000
        for name, val in [
            ("speed_squared", 1),
            ("forecast_squared", 10),
            ("step_dot_final_sightline", 1),
        ]:
            lo, hi = f[name]
            assert lo <= val <= hi and hi - lo < 0.09
    assert out["common_velocity_error"] < 0.00006
    assert out["common_sighting_error"] < 0.00023
    np.testing.assert_allclose(pts[7] - pts[6], [1, 2, -2])


def test_all_guide_delays():
    data = stored("echo")
    assert tuple(data["holders"]) == echo.PATH
    assert data["guide_field"] == [1, 2, 3, 4, -1]
    mat = np.zeros((6, 6))
    for item in data["pairs"]:
        i, j = item["indices"]
        start, hit, reply, end = item["launch_hit_reply_return"]
        assert start == 1 - (i if i < j else i - 1) % 2
        assert end - reply == hit - start == abs(i - j) and reply - hit == 1
        mat[i, j] = (end - start - 1) / 2
        for arm in item["arms"].values():
            a = np.array(arm["hit_and_two_replies"])
            assert np.all(a[:, 0, None] >= a[:, 1:])
            assert np.isclose(echo.contrast(a), arm["contrast"], atol=3e-13, rtol=0)
            assert arm["contrast"] > 0.00218
    g = (mat[0, :, None] ** 2 + mat[0, None, :] ** 2 - mat**2) / 2
    assert np.array_equal(g, np.outer(np.arange(6), np.arange(6)))


def test_longest_echo_and_one_early():
    ref, delta = echo.inputs()
    item = next(a for a in stored("echo")["pairs"] if a["indices"] == [0, 5])
    reverse.compare(0, 5, 1, early=True)
    effect = reverse.compare(0, 5, 1)
    for sign in (-1, 1):
        val = np.sum(effect.T * (ref + sign * delta))
        assert abs(val - item["arms"][str(sign)]["contrast"]) < 1e-12


def test_archive_exterior_and_delivery_ports():
    from . import exterior

    r = exterior.receipt()
    assert r == stored("exterior")
    assert r["multiplicity"] == [5107]
    assert r["offsets_to_483"] == [[4, 3, 2, 1, 0, 1]]
    assert r["common_port"] == r["same_word_481_480"] == 5107
    assert r["contrast_291_481"] == 0 and r["contrast_401_494"] == -4
    at_cut = r["examples"]["483"]
    assert at_cut["via"][3] == 481 and at_cut["via"][5] == 480
    assert at_cut["first"][3] == at_cut["first"][5] == 1
    assert at_cut["packed"][3] != at_cut["packed"][5]
    tags, *_ = exterior.archive()
    raw = stored("pulses")
    for station in raw["stations"]:
        assert (tags[0, station["owners"]] >> 4).tolist() == station[
            "home_versions_at_0"
        ]


def test_tripod_has_two_dimensions_of_ambiguity():
    count = np.asarray(stored("exterior")["tripod_first"])
    gram = (count[0, 1:, None] ** 2 + count[0, None, 1:] ** 2 - count[1:, 1:] ** 2) / 2
    np.testing.assert_allclose(np.linalg.eigvalsh(gram), [-1, 2, 2])
    for off, rank in [(-0.5, 2), (0, 3)]:
        g = np.zeros((4, 4))
        g[1:, 1:] = np.eye(3) * (1 - off) + off
        assert np.linalg.matrix_rank(g) == rank
        d2 = g.diagonal()[:, None] + g.diagonal()[None, :] - 2 * g
        assert np.array_equal(np.ceil(np.sqrt(d2)), count)
