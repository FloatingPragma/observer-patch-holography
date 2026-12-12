"""Independent checks on deposited observer counters, without a Collider installation."""

import json
from pathlib import Path

import pytest
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.optical_horizon.probe import (
    decode,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.optical_horizon.ring import (
    reconstruct,
)

HERE = Path(__file__).resolve().parent
EVIDENCE = json.loads((HERE / "readings.json").read_text())
R = sp.Rational
PULSE = sp.Matrix([2, -3])


def coordinate(panel, f):
    return sp.Matrix([R(q) for q in panel["coordinates"][str(f)]])


def gamma(row):
    xx, xy, yy = map(R, row["gamma"])
    return sp.Matrix([[xx, xy], [xy, yy]])


def marked(panel):
    return next(
        row for row in panel["cells"] if row["face"] == panel["opposite_faces"][0]
    )


def test_outside_alone_and_fixed_direction():
    for survey in EVIDENCE["surveys"]:
        scales = survey["unchanged_outside_protocol"]["scales"]
        for k, panel in enumerate(survey["panels"][1:]):
            data = panel["outside_oriented_counts"]
            # The outside returns predict the held local pulse. No local
            # launch or mask enters the inference.
            single, rho, forecast = reconstruct(data, scales, survey["owners"])
            assert survey["priority"][single] == panel["closed"]
            assert rho == R(1, 9) and panel["backgrounds"] == (14 if k == 0 else 98)
            for i, f in enumerate(panel["opposite_faces"]):
                z, g = forecast[int(single != i)]
                row = next(c for c in panel["cells"] if c["face"] == f)
                assert z == coordinate(panel, f) and gamma(row) == g
                held = 2 * (PULSE.T * g * PULSE)[0]
                observed = sum(c[-1] for c in row["oriented_counts"])
                assert abs(held * 10**8 * row["scales"][-1] - observed) < 2


def test_one_exterior_seam_and_uniform_control():
    for survey, expected in zip(
        EVIDENCE["surveys"],
        [[-207189542, -129411765, -168300654], [-511111111, -88888889, -322222222]],
        strict=True,
    ):
        direct = [p["outside_oriented_counts"][0][0] for p in survey["panels"][1:]]
        assert [v[2] for v in direct] == expected
        assert len({v[0] for v in direct}) == 1
        assert (
            min(abs(x - y) for x in expected for y in expected if x != y) > 38_000_000
        )


def test_moment_matrix_and_fan_areas():
    def twice(u, v):
        return u[0] * v[1] - u[1] * v[0]

    for survey in EVIDENCE["surveys"]:
        for panel in survey["panels"]:
            for row in panel["cells"]:
                # Use only the list of adjacent oriented pairs and the
                # shot coordinates, independent of the matrix inversion.
                z = coordinate(panel, row["face"])
                spokes = [
                    (coordinate(panel, i) - z, coordinate(panel, j) - z)
                    for i, j in row["spokes"]
                ]
                M = sum((a * a.T for a, _ in spokes), sp.zeros(2))
                mass = R(row["waveform_mass"])
                assert M == 18 * mass * gamma(row)
                W = sum(twice(a, b) for a, b in spokes)
                assert 0 < W**2 <= 4 * M.det()
                assert W**2 / (36 * gamma(row).det()) == R(row["area_squared"])
                assert decode(row["oriented_counts"], survey["owners"], row["scales"])[
                    0
                ] == gamma(row)


def test_absolute_calibration_and_distinct_areas():
    regular, held = EVIDENCE["surveys"]
    ordinary, *arms = regular["panels"]
    assert all(R(c["area_squared"]) == 27 for c in ordinary["cells"])
    for p in arms:
        left, right = sorted(p["cells"], key=lambda c: c["waveform_mass"])
        assert R(left["area_squared"]) == R(45, 2)
        assert R(right["area_squared"]) == R(900, 17)
        assert gamma(left).det() < gamma(right).det()
    a, b, c = [sp.sqrt(R(marked(p)["area_squared"])) for p in held["panels"][1:]]
    assert a < c < b and b - c > R(13, 100)
    reg_loss = 30 / sp.sqrt(17) - 3 * sp.sqrt(10) / 2
    assert R(7, 4) < (b + c) / 2 - a < R(44, 25) < reg_loss < 3
    assert 6 < 4 * sp.log(7)


def test_balanced_donor_wire_to_directional_response():
    survey = EVIDENCE["surveys"][0]
    p = sp.Symbol("p")
    # Turn the 60 degree coordinates into an orthonormal chart.
    P = sp.Matrix([[1, R(1, 2)], [0, sp.sqrt(3) / 2]])
    single, a, b = [P * gamma(marked(t)) * P.T for t in survey["panels"][1:]]
    assert single == sp.diag(R(5, 36), R(1, 6))
    g = sp.simplify(p * single + (1 - p) * (a + b) / 2)
    assert sp.simplify(g - sp.diag(53 - 13 * p, 63 - 15 * p) / 288) == sp.zeros(2)
    frac = -g.diff(p) * g.inv()
    assert (frac[0, 0] / frac[1, 1]).subs(p, R(1, 15)) == R(403, 391)


def test_rejected_counter_mutation_and_unidentifiable_moments():
    s = EVIDENCE["surveys"][0]
    p = s["panels"][1]
    row = marked(p)
    bad = [v[:] for v in row["oriented_counts"]]
    bad[0][-1] += 10**8
    with pytest.raises(ValueError, match="Held pulse mismatch"):
        decode(bad, s["owners"], row["scales"])
    indistinguishable = [p["outside_oriented_counts"][0]] * 3
    with pytest.raises(ValueError, match="No unique first moment"):
        reconstruct(
            indistinguishable, s["unchanged_outside_protocol"]["scales"], s["owners"]
        )
