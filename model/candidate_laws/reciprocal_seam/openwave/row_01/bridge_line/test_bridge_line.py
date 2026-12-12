"""Independent propagation including each collar term and a copied-order control."""

from cmath import exp, pi
from fractions import Fraction as F
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.bridge_line import check as c


def propagate(a, b, sign=1):
    # Blank plus four separate words, indexed by material order and private coin.
    J = np.eye(5)
    one = J[1] + J[2]
    two = J[3] + J[4]
    blank = J[0]
    strict = (one - two) / 2
    unused = (one + two) / 2
    J -= np.outer(blank - strict, blank - strict)
    J = J.astype(complex) + (sign - 1) * np.outer(unused, unused)
    M = J @ np.diag([1, a, a, b, b])
    np.testing.assert_allclose(M.conj().T @ M, np.eye(5), atol=1e-14)
    v = two / np.sqrt(2)
    p = []
    for _ in range(3):
        v = M @ v
        p.append(sum(abs(v[:3]) ** 2))
    return p


def test_receipt():
    assert c.run() == json.loads((c.HERE / "readings.json").read_bytes())


@pytest.mark.parametrize("sign", [1, -1])
def test_signed(sign):
    for row in c.controls()[0]:
        angles = list(map(F, row["radians"]))
        a, b = [exp(-1j * float(x)) for x in angles]
        measured = propagate(a, b, sign)
        np.testing.assert_allclose(measured, c.readings(angles), rtol=0, atol=1e-14)
        assert (abs(c.determinant(measured)) < 1e-14) == row["exact_zero"]


def test_resonances_and_sign():
    # Antipodal phases give the same line without a silent first order.
    np.testing.assert_allclose(propagate(1j, -1j), [0.75, 0.75, 0], atol=1e-14)
    np.testing.assert_allclose(propagate(1, 1), [0.75, 0, 0.75], atol=1e-14)
    a, b = exp(-0.42j), exp(-1.2j)
    assert c.determinant(propagate(a, b)) > 0.01
    assert abs(c.determinant(propagate(a, b, exp(0.21j)))) < 1e-14
    # The gain 2 pi/5 aliases the entire ordered cycle at integer spectators.
    for x in (0, 1):

        def trial(u):
            return propagate(
                *(exp(-2j * pi * (y * y + 2 * x * y) / 5) for y in [u, -3 - u])
            )

        np.testing.assert_allclose(trial(5), trial(0), rtol=0, atol=1e-14)


def test_copy_order():
    # Leave a sharp copy of the order after each step.
    h = F(1, 2)
    p = []
    x, y, z = F(0), F(0), F(1)
    for _ in range(3):
        x, y, z = (y + z) * h, x * h + (y + z) / 4, x * h + (y + z) / 4
        p.append(1 - z)
    assert c.determinant(p) == h


def test_tamper():
    bank = json.loads(c.BANK.read_bytes())
    bank["rows"][0]["jump"][2] -= 10**7
    with pytest.raises(AssertionError):
        c.audit(bank)


def test_hidden_mixture():
    # A branchwise line with two distinct frequencies gives a strict residual.
    a = [F(3, 4), F(0), F(3, 4)]
    b = [F(3, 4), F(3, 4), F(0)]
    c0 = [F(3, 4), F(5, 8), F(11, 16)]
    for z in [b, c0]:
        avg = [(2 * x + y) / 3 for x, y in zip(a, z, strict=True)]
        assert (
            c.determinant(avg)
            == (2 * c.determinant(a) + c.determinant(z)) / 3
            + 2 * (a[1] - z[1]) ** 2 / 9
        )
        assert c.determinant(avg) > 0


def test_price_controls_fix_labels():
    bank = json.loads(c.BANK.read_bytes())
    assert {F(row["split"]) for row in bank["controls"]} == {
        F(1, 2),
        F(1, 4),
        F(1, 3),
        F(-1, 2),
        F(1),
    }
    for row in bank["controls"]:
        u = -3 * F(row["split"])
        v = -3 - u
        expected = c.readings([u * u / 108, v * v / 108])
        np.testing.assert_allclose(
            np.array(row["jump"]) / bank["unit"], expected, rtol=0, atol=1e-13
        )
