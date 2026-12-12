"""Independent identities, signs and indistinguishable inputs for the six frames."""

import json

from sympy import Matrix, Rational, diag, expand, sqrt, symbols, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.six import (
    read as six,
)


def test_receipt():
    assert six.run() == json.loads((six.HERE / "readings.json").read_text())


def decode(form):
    d, p, m, a, b, c = (six.U * form * six.U.T).diagonal()
    z = (p + m) / 2
    xy = (a + b + c) / 3
    return ((z + 2 * xy) / 6 - 3 * d / 2, (z - d) / 3, (8 * d - 2 * xy) / 3)


def test_signs_and_arbitrary_currents():
    # Use Ricci and stress directly, including off-diagonal terms.
    def symmetric(name):
        entries = Matrix(4, 4, symbols(name + ":16"))
        return (entries + entries.T) / 2

    ric, stress = symmetric("R"), symmetric("T")
    k, vacuum = symbols("k Lambda")
    g = diag(-1, 1, 1, 1)
    residual = ric - (g * ric).trace() * g / 2 + vacuum * g - k * stress
    lapse, light, gap = decode(residual)
    assert expand(lapse - ric[0, 0] - vacuum + k * stress.trace() / 2) == 0
    assert (
        expand(light - ric[0, 0] - ric[3, 3] + k * (stress[0, 0] + stress[3, 3])) == 0
    )
    d, p, m = list((six.U * residual * six.U.T).diagonal())[:3]
    for sign in (-1, 1):
        ray = Matrix([1, 0, 0, sign])
        prediction = ((2 + sign * sqrt(3)) * p + (2 - sign * sqrt(3)) * m - 4 * d) / 12
        assert expand(prediction - (ray.T * residual * ray)[0]) == 0
    assert expand(gap - light + 2 * lapse) == 0
    assert expand(gap + residual[1, 1] + residual[2, 2]) == 0


def test_sharp_at_boost_cap():
    witness = diag(-1, *[Rational(5, 3)] * 3)
    assert decode(witness) == (2, Rational(2, 3), Rational(-10, 3))
    assert (six.U * witness * six.U.T).diagonal() == Matrix([[-1, 1, 1, 1, 1, 1]])


def test_paper_five_and_axial_three_can_be_blind():
    tetra = Matrix(
        [[1, 0, 0, 0], [2, 1, 1, 1], [2, 1, -1, -1], [2, -1, 1, -1], [2, -1, -1, 1]]
    )
    a = diag(0, -1, 0, 1)
    assert (tetra * a * tetra.T).diagonal() == zeros(1, 5)
    assert decode(a) == (0, 1, 1)
    b = diag(0, 1, 1, 0)
    assert (six.U * b * six.U.T).diagonal()[:, :3] == zeros(1, 3)
    assert decode(b) == (1, 0, -2)


def test_unseen_shear_and_resolved_current():
    off = zeros(4)
    off[1, 3] = off[3, 1] = 1
    assert (six.U * off * six.U.T).diagonal() == zeros(1, 6)
    current = zeros(4)
    current[0, 3] = current[3, 0] = 1
    assert decode(current) == (0, 0, 0)
    ray = Matrix([1, 0, 0, 1])
    assert (ray.T * current * ray)[0] == 2
