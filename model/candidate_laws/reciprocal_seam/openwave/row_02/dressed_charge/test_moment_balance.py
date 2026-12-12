"""Reconstruct the guide moments from matrices and check the free inverse."""

import json

import pytest
from sympy import Matrix, Rational as Q, cos, diag, eye, pi, simplify, sqrt, trace

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import moment_balance as meter


def test_positive_mixed_beam_and_transverse_ambiguity():
    idle, axes = meter.free_control()
    # Check all signs against the expanded, independent squared-energy polynomials.
    for axis, (a, b, d) in zip(axes, ((-2, 2, 1), (0, 8, 4), (6, 0, 9)), strict=True):
        for n, hist in axis.items():
            assert [p for _, p in hist] == [Q(1, 4), Q(3, 4)]
            assert [(h+Q(1, 2))**2 for h, _ in hist] == [6+a*n+d*n*n, 9+b*n+d*n*n]
    result = meter.recover(idle, axes)
    assert result["offset"] == Q(1, 2)
    assert result["initial_squared"] == Q(33, 4)
    assert [a["momentum_squared"] for a in result["axes"]] == [1, 3, Q(1, 4)]
    assert [a["kick_squared"] for a in result["axes"]] == [1, 4, 9]
    assert [a["fourth"] for a in result["axes"]] == [Q(43, 2), 130, Q(477, 2)]
    assert result["rest_energy"] == 2
    partial = meter.recover(idle, axes[:1])
    assert partial["remaining_squared"] == Q(29, 4)
    assert partial["rest_energy"] is None


def test_energy_zero_and_orientation():
    idle, axes = meter.free_control()
    def shift(hist):
        return [(h+12, p) for h, p in hist]
    shifted = [{-n: shift(hist) for n, hist in axis.items()} for axis in axes]
    result = meter.recover(shift(idle), shifted)
    assert result["offset"] == -Q(23, 2) and result["rest_energy"] == 2


def test_held_comparisons_and_failures():
    idle, axes = meter.free_control()
    guide = axes[1]
    original = guide[3]
    # Split one outgoing line in squared energy while keeping its second moment.
    (h, p), other = original
    guide[3] = [(sqrt((h+Q(1, 2))**2+sign)-Q(1, 2), p/2) for sign in (-1, 1)] + [other]
    with pytest.raises(ValueError, match="Fourth moment"):
        meter.recover(idle, axes)
    guide[3], guide[-3] = guide[-3], original
    with pytest.raises(ValueError, match="Signed kick"):
        meter.recover(idle, axes)
    guide[3] = idle
    with pytest.raises(ValueError, match="Second moment"):
        meter.recover(idle, axes)
    guide[3] = original[:1]
    with pytest.raises(ValueError, match="Invalid probability"):
        meter.recover(idle, axes)
    del guide[3]
    with pytest.raises(ValueError, match="Incomplete"):
        meter.recover(idle, axes)
    with pytest.raises(ValueError, match="Unresolved"):
        meter.recover(idle, [{n: idle for n in axes[0]}])


def test_stationary_guide_from_exact_matrices():
    # A stationary state is diagonal in this simple spectrum. The three
    # launch moments uniquely determine its three diagonal weights.
    for row in meter.catalogue():
        g = row["load"]
        h = Matrix([[2, -2, 0], [-2, 5, -2], [0, -2, 4]])/4 + diag(g, 2*g, g)
        rho = (Matrix([[15, 6, 2], [6, 8, 4], [2, 4, 8]])/31 if g == 0 else
               Matrix([[1167, 70, 66], [70, 8, 4], [66, 4, 8]])/1183)
        assert Matrix.hstack(eye(3)[:, 0], h[:, 0], (h**2)[:, 0]).det() != 0
        assert h*rho == rho*h
        for k in range(3):
            assert trace(rho*h**k) == (h**k)[0, 0]
        for n, changes in enumerate(row["changes"], 1):
            after = Matrix(3, 3, lambda i, j: rho[i, j]*cos((i-j)*pi*n/6))
            for k, recorded in enumerate(changes, 1):
                assert abs(trace((after-rho)*h**k) - recorded) < Q(1, 10**8)
        expected = -Q(5, 8)+sqrt(3)/5 if g == 0 else -Q(3353, 296)+33*sqrt(3)/37
        assert abs(row["offset"]-expected) <= row["offset_error"]
        assert abs(row["kick_squared"]-rho[0, 2]*(1+sqrt(3))/4) <= row["kick_error"]
        assert abs(row["residual"]-rho[0, 2]*(1-sqrt(3))/4) <= row["residual_error"]
        assert row["lowest_upper"] < (-.028589 if g == 0 else -1.28260)
        assert row["residual"]+row["residual_error"] < -.01019
        assert row["rest_energy"] is None
        if g == 0:
            assert sum(h)/3 == Q(1, 4)


def test_reader_uses_both_signs_and_ignores_reported_energy():
    doc = json.loads((meter.SOURCE / "impulse.json").read_bytes(), parse_float=str)
    panel = doc["preparations"][0]["arms"]["stationary"]["readings"]
    original = meter.guide(panel, 0)
    for row in panel.values():
        del row["energy"], row["increment"], row["current"]
    assert original == meter.guide(panel, 0)
    for n in ("3", "-3"):
        line = panel[n]
        panel[n] = panel["0"]
        result = meter.guide(panel, 0)
        assert result["offset"] == original["offset"]
        assert simplify(result["residual"] - original["residual"]) != 0
        panel[n] = line
