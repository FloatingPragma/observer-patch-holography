"""Controls for the local inverse and the common two-tag measurement."""

import json
from fractions import Fraction as F

import numpy as np
import pytest

from . import end_counts as counts
from . import end_history as h
from . import end_path as path
from . import end_records as record
from . import end_span as span
from . import survey


def saved(name):
    return json.loads((h.HERE / (name + ".json")).read_bytes())


def test_certificates_and_control():
    fine = span.powers()
    p = span.path_check(fine)
    assert F(p["probability_lower"]) > F(47541154, 10**10)
    w = span.rounded(fine)
    assert span.limit(11) < 400 <= span.limit(12)
    for site in (0, 4):
        a = span.grid(site, w)
        b = span.propose(a)
        certificate = span.certify(a, b)
        assert F(certificate["row_error_bound"]) < F(9, 100)
        assert certificate["max_probability_error_gain"] < 2020
        U = h.after(h.layers(), 4)
        # Signed coordinates from a separate analytic block rotation.
        np.testing.assert_allclose(a / span.S, h.analysis(site, U), atol=1.2e-7, rtol=0)
        # A small change of basis cannot replace an entirely lost column.
        lost = a.copy()
        lost[:, 0] = 0
        with pytest.raises(ValueError, match="No certified inverse"):
            span.certify(lost, b)
        with pytest.raises(ValueError):
            span.certify(a, np.zeros_like(b))


def test_unknown_coherent_inputs_and_terminal_histories():
    rng = np.random.default_rng(27316)
    s, order, u = record.apparatus()
    U = h.after(h.layers(), 4)
    np.testing.assert_allclose(U, u[np.ix_(order, order)], atol=1e-13, rtol=0)
    for site, home in ((0, 152), (4, 153)):
        matrix = h.analysis(site, U)
        inverse = np.linalg.pinv(matrix)
        assert np.linalg.matrix_rank(matrix[:39]) <= 27
        # Future questions never used to generate the local records.
        probe = h.joint(inverse, h.after(h.layers(), 73))
        for _ in range(3):
            v = rng.normal(size=20) + 1j * rng.normal(size=20)
            v /= np.linalg.norm(v)
            r = (
                np.array(record.report(v, u, record.selections(s, home)))
                / record.DIGITS
            )
            target = abs(s.evolve(73, initial=v)[order]) ** 2
            np.testing.assert_allclose(probe @ r, target, atol=2e-9, rtol=0)
            effects = (r[39:]).reshape(-1, 3, 3)
            for idx, (earlier, _) in enumerate(span.TIMES):
                np.testing.assert_allclose(
                    effects[idx].sum(axis=1),
                    r[3 * earlier : 3 * earlier + 3],
                    atol=2e-12,
                    rtol=0,
                )
            # Reusing the first and final marginals as independent outcomes fails.
            wrong = np.r_[
                r[:39],
                np.array(
                    [
                        np.outer(r[3 * i : 3 * i + 3], r[3 * j : 3 * j + 3])
                        for i, j in span.TIMES
                    ]
                ).ravel(),
            ]
            assert abs(probe @ wrong - target).max() > 0.01


def test_reader_gets_only_one_home_and_private_names():
    raw = saved("end_records")
    fmt = raw["scale"]
    for team in raw["homes"].values():
        assert set(team) == {"marks", "phase_controls"}
        assert all(len(p) == 741 for p in team["marks"].values())
    direct, controls = record.reference()
    p = survey.read()
    for home in (153, 152):
        team = raw["homes"][str(home)]
        old = list(team["marks"].items())
        team["marks"] = {
            str(0 if key == "0" else i + 151): row
            for i, (key, row) in enumerate(reversed(old))
        }
        panel = h.decode(home, team, fmt, survey.recover(p, home)[0])
        assert panel["sweeps"] == [0, 1, 3, 4]
        assert min(panel["clock"]["third_discrepancy_endpoints"]) > 0.22
        assert panel["clock"]["minimum_mark_separation"] > 0.85
        assert min(np.array(panel["motion_singular_values"])[:, -1]) > 0.014
        assert panel["same_initial_placement_error"] < 1e-9
        a, b = np.array(panel["opposite_phase_next"])[:, 2]
        assert abs(a - b) > 0.999
        for n, q in panel["predicted_cuts"].items():
            np.testing.assert_allclose(q, direct[int(n)], atol=1e-9, rtol=0)
        np.testing.assert_allclose(
            panel["opposite_phase_next"], controls, atol=1e-9, rtol=0
        )


def test_measured_path_and_single_stop_ambiguity():
    r = path.make()
    assert max(r["history_law_max_errors"]) < 2e-10
    assert r["control_omit_two_intermediate_reads"] > 0.23
    assert r["geometrically_resolved_strings"] == 168
    top = r["example"]
    assert top["labels"] == ["AE", "BA", "CB", "DC"]
    assert 0.0047541154 < top["probability"] < 0.0047541156
    assert (
        0
        < top["probability"]
        - float(F(saved("end_span")["AE_BA_CB_DC"]["probability_lower"]))
        < 1e-11
    )
    for home in (152, 153):
        dx = np.diff(top["position_" + str(home)], axis=0).transpose(1, 0, 2)
        np.testing.assert_allclose(
            np.linalg.det(dx) ** 2, (1 - 1 / np.sqrt(5)) / 40, atol=1e-11, rtol=0
        )
    blank = r["stationary_control"]
    assert blank["largest_one_stop_difference"] < 1e-12
    assert np.ptp(blank["BC_probabilities"]) > 0.06
    assert min(blank["largest_two_stop_differences"]) > 0.04


def test_sampling_resolution_and_holdout():
    d = counts.make()
    assert d["future_write"] > 4 * (counts.VISITS + h.HORIZON)
    assert d["local_trials"] == 5452595200
    for panel in d["homes"]:
        assert panel["epochs"] == record.NAMES[panel["home"]]
        assert min(panel["simultaneous_motion_lower"]) > 0.001
        assert panel["beat_error_angle"] < 0.025
        assert max(panel["forecast_radius"]) < 0.0023
    v = d["verification"]
    for kind in ("position", "velocity", "forecast"):
        assert v["max_" + kind + "_fraction_of_joint_bound"] < 1
    assert sum(v["reserved_counts"]) == counts.TRIALS
    assert (
        abs(v["AE_BA_CB_DC_count"] / counts.TRIALS - v["AE_BA_CB_DC_probability"])
        < v["reserved_radius"]
    )
