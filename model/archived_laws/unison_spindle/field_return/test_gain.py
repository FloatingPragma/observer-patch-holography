"""Cross-check group separation with unequal gains, arbitrary drives and nuisance fields."""

import json

import numpy as np

from ...unison_loom import reader
from .. import clock_trial as trial
from ..field_forecast import meters
from . import gain, survey


def test_three_rates():
    base = trial.ROOTS['spindle']
    key = 'L2-7093'
    info, tape, _ = trial.read(base, key, json.loads((base/'manifest.json').read_bytes())[key])
    inst = gain.Instrument(survey.Placement(info), info)
    c = meters.Chart.from_report(info).turn
    assert np.any(c.sum(axis=0))
    np.testing.assert_array_equal(inst.c.sum(axis=0), 0)
    np.testing.assert_array_equal(c*inst.sign[:, None], inst.c)
    rng = np.random.default_rng(358)
    factors = {'0': .5, '2': 1.25, '3': -.75}
    f = rng.normal(size=(24, len(c)))
    currents = rng.normal(size=(24, c.shape[1]))
    potentials = rng.normal(size=(24, len(info['faces'])))
    response = rng.normal(size=f.shape)
    for name, group in inst.groups.items():
        response[:, group] = factors[name]*f[:, group]
    # Generate contact increments one ring at a time, with an unrelated
    # additive field on the other rings and a varying potential on every home.
    delta = currents+potentials@inst.incidence
    for ring, row in enumerate(c):
        delta -= 2*response[:, ring, None]*row/np.count_nonzero(row)
    x = delta.cumsum(axis=0)
    opening = x+rng.normal(size=x.shape)
    close = x+rng.normal(size=x.shape[1])
    loops = f+rng.normal(size=f.shape[1])
    measured = inst.observe(opening, currents, close, loops)
    for name, result in gain.report([measured]).items():
        np.testing.assert_allclose(result['estimate'], factors[name], rtol=0., atol=1.e-11)
        w, u = inst.weights(inst.groups[name], opening, currents)
        # Reuse of original errors in overlapping differences and sums.
        a = np.zeros((24, w.shape[1]))
        b = np.zeros_like(close)
        for t in range(20):
            a[t+1:t+5] += w[t]
            b[t+4] += u[t]
            b[t] -= u[t]
        np.testing.assert_allclose(result['var_loop'], 1.56*np.sum(a*a))
        np.testing.assert_allclose(result['var_electric'], 3*np.sum(b*b))

    # A different booking can reorder visits without changing contact addresses.
    layout = reader.layout(info)
    inst.read(layout, info, tape)
    damaged = layout._replace(slot=(layout.slot+1) % 3)
    with np.testing.assert_raises(AssertionError):
        inst.read(damaged, info, tape)
