"""Cross-check the direction test, including the conditional tail calculation."""

from dataclasses import replace
from itertools import product

import numpy as np

from . import phase_neighbors as pn


def test_fair_tail_encloses_sign_enumeration():
    rng = np.random.default_rng(42)
    for n in range(1, 11):
        signs = np.array(list(product((-1, 1), repeat=n)))
        for v in [np.ones(n), rng.normal(size=n), rng.integers(-1, 4, n)]:
            for e in [np.zeros(n), rng.uniform(0., .05, n)]:
                upper = pn.fair_tail(v, e)
                for tested in [v, v+e, v-e, v+rng.uniform(-e, e)]:
                    a = abs(signs @ tested)
                    assert np.mean(a >= abs(tested.sum())-1.e-10) <= upper <= 1.
        assert pn.fair_tail(np.ones(n), np.zeros(n)) == 2.**(1-n)
    assert pn.fair_tail(np.zeros(4), np.zeros(4)) == 1.


def test_current_errors_do_not_weight_their_own_parity():
    d = pn.group(1)[0]
    for parity in [0, 1]:
        mask = np.arange(len(d.close)-1) % 2 == parity
        c, o = d.close.copy(), d.opening.copy()
        c[:-1][mask] += 3
        o[1:][mask] += 6
        _, m, original = pn.inputs(d)
        _, altered, weights = pn.inputs(replace(d, close=c, opening=o))
        np.testing.assert_allclose((altered-m)[mask], 2.25)
        for old, new in zip(original, weights, strict=True):
            np.testing.assert_array_equal(old[mask], new[mask])


def test_reversed_drift_and_deletion_control():
    series = pn.group(2)
    r = pn.run(series)
    assert r["all"]["pairs"] == 57996
    np.testing.assert_allclose(r["all"]["four_panels"], [[.285, .49]])
    assert r["reversed_check"]["cells"] == 0
    control = r["omit_longest"]["separate"]
    assert control[0][0] == -1
    assert control[0][1] < -.86
    assert control[1][0] < 1/3 < control[1][1]
    previous = pn.run(series, overweight_opening=True)
    assert previous["all"]["four_panels"][0][0] == -1
    result = previous["reversed_check"]
    assert result["cells"] == 21
    assert 0 < result["maximum_tail"] < .000100 < result["per_channel"] == .05/96
    np.testing.assert_allclose(result["full_panel"], [[.2808333333333333, .5233333333333333]])
    assert pn.run(pn.group(1))["all"]["separate"] == [[-1., 1.]]
