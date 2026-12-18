"""Distinguish a source signal at arrival from free running in the receiving guide."""

import numpy as np
import pytest

from .. import charge as c
from .. import meter, spectrum
from . import experiment as e
from . import free, reader, route, wave


@pytest.mark.parametrize("o", (0, 1))
def test_ten_occupations(o):
    times, _, _ = free.front()
    assert list(times) == [15, 14, 13, 12, 11, 10, 9, 6, 3]
    paths, weights, right, landed = free.compare(o)
    assert (paths[:14, 0] == 0).all()
    np.testing.assert_allclose(paths[14, 0], paths[15, 0], atol=1e-14, rtol=0)
    assert np.min(paths[-1, 0]) > .001947 and np.max(paths[-1, 0]) < .001950
    assert min(weights[:2]) > .678 and max(weights[:2]) < .745
    assert min(weights[2:]) > .9997
    # Reading only the arrival rate misses the effect of the intervening phase.
    np.testing.assert_allclose(paths[-1, 0, :2], paths[-1, 0, 2:], atol=1e-14, rtol=0)
    rates = e.series(o, landed, lambda v, n: np.linalg.matrix_power(right, n) @ v)[0]
    assert abs(rates[:2]-rates[2:]).max() > .05


def test_crossing_limits():
    plan = wave.schedule()
    assert list(plan.crossings[8]) == [2, 5, 6, 7, 10, 13, 14, 15, 16]
    assert list(plan.crossings[:, 8]) == [34, 33, 30, 27, 26, 25, 22, 19, 16]
    assert sum(map(len, plan.groups)) == 17


@pytest.mark.parametrize("o", (0, 1))
def test_first_full_arrival(o):
    plan = wave.schedule()
    _, u, work = c.sweep(o, groups=route.GROUPS)
    lines = spectrum.calibrate(u, work)
    pair = lines.vectors[:, [0, 2]]
    x, kept, gate = meter.prepare(o, groups=route.GROUPS)
    x /= np.sqrt(kept[-1])
    v, raw, pulsed = wave.formula(o, plan)
    np.testing.assert_allclose(v, np.linalg.matrix_power(u, 5), atol=1e-13, rtol=0)
    # Compare complex columns including the overall phase, at the scale of success.
    sample = np.column_stack((x, pair))
    actual = wave.native(o, plan, sample)
    expected = np.column_stack((raw @ sample, pulsed @ sample))
    scale = 2**40.5
    np.testing.assert_allclose(actual*scale, expected*scale, atol=1e-11, rtol=0)
    np.testing.assert_allclose(raw.conj().T @ raw*scale**2, pulsed.conj().T @ pulsed*scale**2,
                               atol=1e-12, rtol=0)
    before = np.column_stack([gate.advance(x, n) for n in range(7)])
    sender = e.series(o, v @ before, gate.advance)[0].reshape(7, 2, 12, 2)
    for adjusted, op in enumerate((raw, pulsed)):
        y = op @ before
        prob = np.sum(abs(y)**2, axis=0)
        assert prob.min() > 4.03e-25 and prob.max() < 4.08e-25
        y /= np.sqrt(prob)
        weight = (abs(pair.conj().T @ y)**2).sum(axis=0)
        rates = e.series(o, y, gate.advance)[0].reshape(7, 2, 12, 2)
        for k, row in enumerate(rates):
            for j in (0, 1):
                calls, gap = reader.choices(row[j]*e.N, sender[:, j]*e.N)
                if adjusted:
                    assert calls == [k] and gap[k] < .003
                else:
                    assert k not in calls
        if adjusted:
            assert min(weight) > .9995
        else:
            assert .012 < min(weight) and max(weight) < .061
        # The unnormalized probability at fixed reception still has an
        # interference term when the source date is varied on the pair.
        out = op @ pair*scale
        contrast = abs((out[:, 0].conj()*out[:, 1]) @ e.PANEL)
        assert contrast.min() > .011
