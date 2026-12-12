"""Exact controls for detector coverage and the two charge periods."""

from fractions import Fraction
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.determinant_loop import (
    check as d,
)


def test_receipt():
    assert d.run() == json.loads((d.HERE / "result.json").read_bytes())


def test_bad_chart_rejected():
    cert = json.loads(d.ch.CERT.read_bytes())
    proper = [tuple(r["map"]) for r in cert[d.ch.WORDS]]
    menu, _ = d.signed_menu(cert)
    with np.load(d.ch.SPHERE, allow_pickle=False) as data:
        rows = data["primary_rows"]
        rows[5, 24] ^= 1  # wrong direction in a completed comparison
        with pytest.raises(ValueError, match="signed chart"):
            d.routes(
                rows, data["neighbors"], data["reverse"], data["mouths"], proper, menu
            )


def test_individual_pulses():
    # Independent of quaternion multiplication. Each rank-one pulse has
    # determinant exp(-i t). Check the actual sign convention numerically.
    cert = json.loads(d.ch.CERT.read_bytes())
    pairs, q = d.ch.port_checks(d.ch.frames(), cert)
    t = 2 * np.pi / 5
    for p, r in pairs:
        arm = d.ch.pulse(q[p], t)
        assert abs(np.linalg.det(d.ch.pulse(q[r], -t) @ arm) - 1) < d.ch.TOL
        assert abs(np.linalg.det(arm) - 1) > 1
        for sign in (1, -1):
            gate = d.ch.pulse(q[p], sign * np.pi / 6)
            assert abs(np.linalg.det(gate) - np.exp(-1j * sign * np.pi / 6)) < d.ch.TOL
            assert np.max(abs(np.linalg.matrix_power(gate, 12) - np.eye(2))) < d.ch.TOL


def test_electric_alternatives():
    for triple in d.EXAMPLES.values():
        result = d.circle(*triple)
        a, b = map(Fraction, result["shares"])
        assert a + b == 1
        # Scan for the first repeat directly, including the missed sign.
        times = range(1, 62)
        assert result["turns_to_close"] == next(
            k for k in times if k * a % 1 == k * b % 1 == 0
        )
        assert result["turns_to_close_on_rays"] == next(
            k for k in times if k * (a - b) % 1 == 0
        )
    assert d.circle(2, 3, -9)["shares"] == ["-1/2", "3/2"]
    assert d.circle(2, 3, -9)["turns_to_close_on_rays"] == 1
    assert d.circle(1, 6, -9)["turns_to_close"] == 1
    assert d.circle(1, 6, -9)["shares"] == ["-2", "3"]
    alias = d.circle(61, -180, -3)
    assert alias["same_raw_fifth_and_twelfth_samples"]
    assert alias["colour_intersection"] == 3
    assert alias["turns_to_close"] == 61
    assert not alias["half_in_signed_span"]


@pytest.mark.parametrize("weights", [(0, 1, -1), (2, 0, -6), (1, -1, -1)])
def test_exclude_dark_nonprimitive_and_unbalanced(weights):
    with pytest.raises(ValueError):
        d.circle(*weights)
