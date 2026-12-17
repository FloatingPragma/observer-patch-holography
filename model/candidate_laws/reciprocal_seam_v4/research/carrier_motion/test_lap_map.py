"""Cross-check the receiver inverse, the pilot comparison and its scope."""

import json
from fractions import Fraction as F

import numpy as np
import pytest

from . import (
    end_history,
    lap_check,
    lap_map,
    lap_record,
    lap_source,
    lap_tapes,
    tap_address,
    tap_records,
)


def saved(name):
    return json.loads((lap_map.HERE / f"{name}.json").read_bytes())


def test_new_launch_key_and_calibration():
    raw = lap_map.samples()
    for level in raw["surveys"]:
        n = len(level["centres"]) // 2
        cap = level["corners_cap"]
        scale = raw["scale"]
        one, other = level["panels"]
        rng = np.random.default_rng(204949)
        perm = rng.permutation(n)
        flips = rng.choice([-1, 1], n)
        private = np.array(one["triples"])[:, :, perm] * flips
        scrambled = {**one, "triples": private.tolist()}
        a, p = lap_map.decode(scrambled, cap, scale)
        b, q = lap_map.decode(other, cap, scale)
        assert p == q
        assert a["unknown_step_given_total"] == b["unknown_step_given_total"]
        assert a["certificate"]["spread"] <= 3e-7
        assert a["certificate"]["continuous_entry_error"] < 2.8e-5
        # With the total removed, doubled corner counts and a doubled
        # scale produce exactly the same P on the same multiplicities.
        k = a["unknown_step_given_total"]["corners_by_canonical_name"]
        for i, row in enumerate(p):
            for y in row:
                m = -y * F(3 * k[i], 2)
                assert m.denominator == 1 and -F(4, 3) * m / (2 * k[i]) == y
        with pytest.raises(ValueError):
            lap_map.scale_free(p, cap - 1)
        with pytest.raises(ValueError, match="support"):
            lap_map.scale_free(p, cap, F(1, 100))


def test_missing_direction_corruption_and_unsupported_response():
    raw = lap_map.samples()
    panel = raw["surveys"][0]["panels"][0]
    arr = np.array(panel["triples"])
    scale = raw["scale"]
    cap = 240
    a, _ = lap_map.decode(panel, cap, scale)
    y = arr * np.array(a["lap_signs"])
    p = lap_map.propose(y[:, 1], 2 * y[:, 1] - y[:, 0] - y[:, 2], cap)
    wrong = y.copy()
    wrong[:, :, 1] *= -1
    with pytest.raises(ValueError):
        lap_map.certify(wrong, p, cap)
    wrong = y.copy()
    wrong[0, 0, :2] += np.array([10000, -10000])
    with pytest.raises(ValueError, match="recurrence"):
        lap_map.certify(wrong, p, cap)
    with pytest.raises(ValueError, match="missing wave"):
        lap_map.inverse(np.zeros_like(y[:, 1]), scale)
    with pytest.raises(ValueError):
        lap_map.certify(y, p, cap, epsilon=F(1, 10000))
    with pytest.raises(ValueError):
        lap_map.colours([[F(1), F(-1)], [F(-1), F(1)]])


def test_first_order_integer_checks_for_scalar_tapes():
    raw = lap_map.samples()
    for table in raw["surveys"]:
        level = table["level"]
        row, links, _, c, _ = tap_address.component(level)
        step = tap_records.Field(c, row["corners"])
        for k, panel in enumerate(table["panels"]):
            idx = links.index(tuple(panel["link"]))
            perm, flips = lap_tapes.program(level, k, len(row["corners"]))
            for f in np.flatnonzero(c[idx]):
                i = list(perm).index(f)
                e, r, b = step.zero()
                curr = e + c[:, f] * int(flips[i]), r, b
                times = {
                    t + d - 1: triple[d][i]
                    for t, triple in zip(
                        table["centres"][:4], panel["triples"][:4], strict=True
                    )
                    for d in range(3)
                }
                for t in range(max(times) + 1):
                    if t in times:
                        e, _, b = curr
                        assert (
                            abs(F(int(e[idx]), b) - F(times[t], raw["scale"]))
                            < lap_map.EPS
                        )
                    curr = step.step(curr)


def test_prediction_on_new_contacts_and_directions():
    recovered = lap_map.make()
    expected = saved("lap_map")
    assert recovered["input_sha256"] == expected["input_sha256"]
    for fresh, old in zip(recovered["levels"], expected["levels"], strict=True):
        assert fresh["canonical_operator"] == old["canonical_operator"]
        for a, b in zip(fresh["panels"], old["panels"], strict=True):
            assert a["canonical_names"] == b["canonical_names"]
            assert a["lap_signs"] == b["lap_signs"]
            assert (
                a["unknown_step_given_total"]["corners_by_canonical_name"]
                == b["unknown_step_given_total"]["corners_by_canonical_name"]
            )
            assert a["certificate"]["defect"] < 0.004
    result = lap_check.make()
    original = saved("lap_check")
    for fresh, old in zip(result["levels"], original["levels"], strict=True):
        for u, v in zip(fresh["held"], old["held"], strict=True):
            assert u["write"] == v["write"]
            assert u["max_difference"] <= 5.01e-8
    previous = original["levels"][1]["material_placement"]["selected_pair"]
    for u, v in zip(
        result["levels"][1]["material_placement"]["selected_pair"],
        previous,
        strict=True,
    ):
        assert u["lap"] == v["lap"]
        np.testing.assert_allclose(u["predicted"], v["predicted"], atol=1e-10, rtol=0)
        np.testing.assert_allclose(
            u["measured"], v["measured"], atol=np.array(v["radii"]).max() * 2, rtol=0
        )
    assert (
        sum(x["held_link_means"] for t in result["levels"] for x in t["held"]) == 164156
    )
    proof = result["levels"][1]["material_placement"]
    assert proof["cross_ratio_lower"] > 36.4
    assert proof["relative_error_floor_one_form"] > 0.715
    assert min(x["minimum_eigenvalue_lower"] for x in proof["selected_pair"]) > 0.00023


def test_pilot_subtraction_and_detectable_control():
    answers = lap_source.make()
    assert json.loads(json.dumps(answers)) == saved("lap_source")
    regs = answers["pilot_off_on"]
    a, b = np.array(regs["parked"])
    c, d = np.array(regs["delivered"])
    assert np.all(abs(c - a) > 4_000_000)
    assert np.all(abs(b - a) > 3000)
    assert np.all(abs((d - c) - (b - a)) <= 2)
    changes = np.array(answers["changed_generator_difference_units"])
    assert np.all(abs(changes[:, 1:]) >= 11)


def test_disturbance_from_the_other_end_and_new_trials():
    result = lap_record.make()
    old = saved("lap_record")
    for a, b in zip(result["followup"], old["followup"], strict=True):
        assert a["monitor_at_sweep"] == b["monitor_at_sweep"]
        for values in ("all_trials_153", "label_units_152"):
            np.testing.assert_allclose(a[values], b[values], atol=1, rtol=0)
    levels = result["written_gain_nats"]
    assert 0.8814453 < levels[0] < levels[1] < 0.8814454
    assert result["surplus_over_one_bit_nats_lower_rounded_down"] > 0.1882981
    assert result["colour_probability_change"] < -0.13556
    assert result["exterior_pilot_change"] == 0
    # The local inverses were calibrated without the launch. Compare
    # them also with an independent rotation in ordered-pair coordinates.
    U = end_history.after(end_history.layers(), 4)
    pairs = np.array(end_history.PAIRS)
    psi = U[:, end_history.PAIRS.index((0, 4))]
    colour = pairs[:, 0] == 0
    lower = pairs[:, 1] == 0
    masks = np.array([~(colour | lower), colour, lower])
    end = np.linalg.matrix_power(U, 4)[pairs[:, 0] == 4]
    observed = [
        *(masks @ abs(psi) ** 2),
        sum(abs(end @ psi) ** 2),
        sum(np.linalg.norm(end @ (m * psi)) ** 2 for m in masks),
    ]
    for panel in result["predicted"].values():
        np.testing.assert_allclose(
            panel["at_152_and_future_colour_at_153"], observed, atol=1e-9, rtol=0
        )
    with pytest.raises(ValueError):
        lap_record.entropy_interval([0, 1, 2], 3)
