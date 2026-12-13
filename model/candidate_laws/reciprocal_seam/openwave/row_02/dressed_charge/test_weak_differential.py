"""Direct signed routing, clock-order sign and discrimination controls."""

from fractions import Fraction
from itertools import product
from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_differential as d

K, R = 5-sqrt(10)/2, (5-sqrt(5))/2
PRICE = {"line": K, "vector": R, "zero": 0.}


def between(bounds, value):
    assert bounds[0] <= value <= bounds[1]


def route(a, h, flux, steps):
    """Use physical slots 0 and 3. Restore the chart after every pair."""
    m, n = d.p.MOUTHS
    for j in steps:
        a[m], a[j] = a[j], a[m]
        h[n], h[j] = h[j], h[n]
        op = d.meter.swap_term(a[m], h[n], flux)
        op_back = d.meter.swap_term(h[n], a[m], -flux)
        assert op.flux == -op_back.flux
        a[m], h[n], flux = op.left, op.right, op.flux
        a[m], a[j] = a[j], a[m]
        h[n], h[j] = h[j], h[n]
    return a, h, flux


@pytest.mark.parametrize("charged", [False, True])
def test_busy_mouth_and_reciprocal_writes(charged):
    assert d.p.MOUTHS == (0, 3)
    words = d.meter.k.angular.inventory()
    alphabet = np.array([0, 4, 5, 6] if charged else [0, 5, 4, 6])
    rng = np.random.default_rng(77)
    for bias in (0, Fraction(3, 2), Fraction(-3, 2)):
        before, after = d.opening(charged, bias)
        assert (before, after) == (bias-3*charged, bias+3*charged)
        for i, j in rng.integers(len(words), size=(45, 2)):
            x, y = alphabet[words[i]].tolist(), alphabet[3-words[j]].tolist()
            a, h, f = route(x.copy(), y.copy(), before, range(12))
            assert (a, h, f) == (y, x, after)
            assert route(a, h, f, reversed(range(12))) == (x, y, before)


def test_neutral_last_order():
    # The third U instead of L interchanges the first singlet labels.
    r, _ = d.q.z.intermediate()
    permutation = [d.q.w.ob.WORDS.index((j, i)) for i, j in d.q.w.ob.WORDS]
    np.testing.assert_allclose(r[permutation], -r, atol=1e-14)
    issued = d.p.issued(0, r[permutation])
    for key in ("line", "vector"):
        prob, ref = d.q.arm(key)
        assert abs(abs(ref@issued)**2*(3/11)*d.q.z.intermediate()[1]-prob) < 1e-15
    # In the direct preparation the two sharp minority positions have the same overlap.
    v = d.q.arm("zero")[1]
    assert v[d.q.w.WORDS.index((2, 0, 8))] == v[d.q.w.WORDS.index((8, 0, 2))]


def test_complex_overlap_and_pointer_sign():
    # Independent two-history pointer from the analytic energies. Read X and Y.
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    g, h = .5, 1.
    for s, t in product(PRICE, repeat=2):
        for charged in (True, False):
            for bias in (0, Fraction(3, 2), Fraction(-3, 2)):
                wait = 1.37
                order = np.array([g*PRICE[s]+h*PRICE[t]+float(bias-3*charged)**2/36,
                                  g*PRICE[t]+h*PRICE[s]+float(bias+3*charged)**2/36])
                pointer = np.exp(-1j*wait*order)/sqrt(2)
                actual = d.visibility(s, t, wait, (g, h), charged, bias)
                expected = np.vdot(pointer, (x+1j*y)@pointer)
                assert abs(actual-expected) < 1e-13
                assert abs(d.visibility(s, t, wait, (g, h), charged, bias,
                                        common=.75)-actual) < 1e-13
                altered = d.visibility(s, t, wait, (g, h), charged, bias, local=.25)
                assert abs(altered-actual*np.exp(.5j*(g-h)*wait)) < 1e-13
                copied = d.visibility(s, t, wait, (g, h), charged, bias, copied=True)
                assert copied == (0 if charged else actual)


def test_external_charge_response_cancels():
    # A two-level listener accumulates a field phase only. It can reduce contrast.
    wait = .73
    raw = np.array([1., 2.])/sqrt(5)
    responses = []
    for s, t in product(PRICE, repeat=2):
        f, e = d.opening(True)
        late = np.exp(-1j*wait*f*np.array([0., .2]))*raw
        early = np.exp(-1j*wait*e*np.array([0., .2]))*raw
        responses.append(d.visibility(s, t, wait, (1., 1.))*np.vdot(late, early))
    assert 0 < abs(responses[0]) < 1
    np.testing.assert_allclose(responses, responses[0], atol=1.e-13, rtol=0)


def test_three_spectral_checks_and_falsifiers():
    result = d.run()
    for key, price in (("line", K), ("vector", R), ("pair", 2*K)):
        between(result["prices"][key], price)
    for key, delta in (("same", 0.), ("split", .5)):
        panel = result[key]
        between(panel["difference"], delta)
        between(panel["prediction"], (K-R)*delta)
        for bounds in panel["inferred"].values():
            between(bounds, delta)
        for s, t in product(PRICE, repeat=2):
            row = panel["records"][s+"_"+t]
            between(row["slope"], (PRICE[s]-PRICE[t])*delta)
            assert all(sum(count) == d.N and count[0] > 0
                       for pair in row["counts"] for count in pair)
    assert result["same"]["conditional_addition"] is None
    between(result["split"]["conditional_addition"], K)
    with pytest.raises(ValueError, match="Unresolved"):
        d.addition(result["prices"]["pair"], (0, 0), result["same"]["difference"])
    for key, target in (("plus", -.5), ("minus", .5), ("common", 0.), ("neutral", 0.),
                        ("local", .25), ("neutral_local", .25)):
        row = result["controls"][key]
        between(row["slope"], target)
        between(row["uncorrected"], K+target)
        if key in ("plus", "minus"):
            between(row["parked"]["slope"], target)
            between(row["corrected"], K)
    for key, target in (("line_vector", .1/(K-R)), ("line_zero", .1/K), ("vector_zero", 0.)):
        between(result["drift"][key]["apparent"], target)
    with pytest.raises(ValueError, match="No resolved coherence"):
        d.p.price(result["marked"], result["clocks"], d.N)
