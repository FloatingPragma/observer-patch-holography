"""Independent controls for the weak source decision."""

from fractions import Fraction as R
from itertools import product
import json

from . import short_sort as s


def test_machine_receipt_and_short_likelihoods():
    data = s.read()
    assert data == json.loads(s.OUT.read_bytes())
    # Enumerate unpooled outcomes including every null trial.
    for rival, m in product([13, 256], [1, 3]):
        rates = []
        for j in [499, rival]:
            hit = R(2 * m, 729)
            rates.append([1 - hit, hit * j / 512, hit * (512 - j) / 512])
        p, q = rates
        for n in range(5):
            overlap = R(0)
            for z in product(range(3), repeat=n):
                a = c = R(1)
                for j in z:
                    a *= p[j]
                    c *= q[j]
                overlap += min(a, c)
            lost, false, tail = s.risk(n, m, rival)
            assert overlap == lost + false and tail == 0


def test_signed_thresholds_by_return_probabilities():
    # For opposite arms, only ties lower the next fair-tie error in expectation.
    # Return weights satisfy the constant-term recursion for (a z+b/z+c)^n.
    for m, n in [(1, 939), (3, 313)]:
        den = 729 * 512
        a, b = 2 * m * 499, 2 * m * 13
        c = den - a - b
        prev, tie = 0, 1
        twice = 1
        for j in range(n):
            assert 10 * twice > den**j
            twice = den * twice - (a - b) * tie
            update = (2 * j + 1) * c * tie - j * (c * c - 4 * a * b) * prev
            assert update % (j + 1) == 0
            prev, tie = tie, update // (j + 1)
        assert 10 * twice < den**n
        miss, false, tail = s.risk(n, m, 13)
        assert miss == false and 0 <= R(twice, den**n) - 2 * miss <= tail


def test_discarding_the_letters():
    data = json.loads(s.b.OUT.read_bytes())
    assert s.boundary_risk(data) == R(5, 3623878656)
    tv2 = R(s.read()["coarse_tv_squared_at_13952_at_most"])
    x = s.boundary_risk(data)
    assert ((1 + x) ** 13952 - 1) / 4 <= tv2 < R(22, 10000) ** 2


def test_confirmed_trials_only():
    """Require delivery at both appointments before using the terminal report."""
    from ..row_27 import score_clock_link as link
    from . import test_short_sort as detector
    import numpy as np

    _, success = link.appointments()
    assert success == R(1, 3)
    # Repeat the earlier memory procedure at the last appointment too.
    # Each stored branch preserves the preparation; there is no score stop.
    marker = np.eye(729)[:, detector.MARKERS]
    sorter = detector.circuit(detector.ROUTE, detector.B)
    current = marker
    for z in range(6):  # B A B A B A, appointments at 0 and 4
        active = {0: (2,), 4: (2,)}.get(z, (1, 3) if z % 2 else detector.B)
        for edge in active:
            current = (current + 1j * current[detector.s.SWAP[edge]]) / (1 + 1j)
    final = sorter @ current
    tangent = -(final[:, ::-1] * final.conj()).sum(axis=1).real
    np.testing.assert_allclose(tangent[detector.MARKERS], [-1, 1] * 3, atol=1e-14)

    # Informative probability now 2 / (243 * 9**links).
    # Sum integer overlaps. The omitted k tail contributes at most its mass.
    def below(n, den, rival):
        weight = (den - 2) ** n
        mass = overlap = 0
        for k in range(s.KEEP + 1):
            mass += weight
            overlap += weight * sum(s.conditional(k, rival)) * 512 ** (s.KEEP - k)
            weight, rem = divmod(weight * 2 * (n - k), (k + 1) * (den - 2))
            assert not rem
        total = den**n
        base = 4 * 512**s.KEEP
        target = base * total
        assert (total - mass) * 10**24 < total
        if 20 * overlap > target:
            return False
        assert 20 * (overlap + base * (total - mass)) < target
        return True

    for links, rival, n in [
        (1, 13, 2819),
        (1, 256, 7656),
        (2, 13, 25379),
        (2, 256, 68909),
    ]:
        den = 243 * success.denominator ** (2 * links)
        assert below(n, den, rival) and not below(n - 1, den, rival)


def test_waiting_for_both_links():
    from ..row_27 import score_clock_link as link

    _, p = link.appointments()
    # Renewal at a B appointment. Following exactly one success,
    # one remaining link is geometric with mean 1/p.
    visits = (1 + 2 * p * (1 - p) / p) / (1 - (1 - p) ** 2)
    assert visits == 2 / p - 1 / (1 - (1 - p) ** 2) == R(21, 5)
    assert (2 * (2 * visits + 2 - 1) + 10) * 850 == 24480
