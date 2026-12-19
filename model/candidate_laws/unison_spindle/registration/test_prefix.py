"""Two-bit blinding, overlap, threshold crossings and sign controls."""
import json

import numpy as np
import pytest

from ...unison_loom import reader
from .. import clock_trial as trial, law
from ..paired_signals import choice
from . import prefix as pf


def test_both_answers_hidden_and_overlap_read_once():
    key = 'L2-7093'
    meta = json.loads((law.HERE/'manifest.json').read_bytes())[key]
    info, tape, h = trial.read(law.HERE, key, meta)
    bits = tape['lo'] > tape['hi']
    pair = choice.choose(info, bits)
    u, t, e = pair
    initial = tape['lo'][0]-tape['hi'][0]
    ledger = choice.disclosed(info, bits, pair)
    times, fields = pf.forecasts(info, initial, pair, ledger)
    np.testing.assert_array_equal(times, np.arange(t+1, u+choice.LONG+1))
    # Both completions with the same first bit agree up to the second send.
    for i in [0, 2]:
        np.testing.assert_array_equal(fields[i, times <= u], fields[i+1, times <= u])
        assert np.max(abs(fields[i, -1]-fields[i+1, -1])) > .1
    truth = 2*int(bits[t, e])+int(bits[u, e])
    actual = reader.replay(info, tape, h, stop=int(times[-1]+1))['loop']
    alternative = pf.alternate(info, initial, pair, ledger, times)
    np.testing.assert_array_equal(alternative[truth], actual[times])
    # Check every cumulative decision with both field calculations allowed.
    # The two drifts need not give numerically identical late fields.
    # Changing both opening signs after disclosure cannot alter the decision.
    outcome = pf.compare(pair, info, tape, ledger)
    swapped = {name:v.copy() for name, v in tape.items()}
    for k in (t, u):
        swapped['lo'][k, e], swapped['hi'][k, e] = tape['hi'][k, e], tape['lo'][k, e]
    control = pf.compare(pair, info, swapped, ledger)
    assert control['decisions'] == outcome['decisions']
    assert control['truth'][2] == 3-outcome['truth'][2]


def test_two_window_decision_controls():
    pair = (34, 2, 0)
    times = np.arange(3, 83)
    fields = np.zeros((4, len(times), 4, 4))
    # Two distinct orthogonal channels, the second uninformative until its send.
    for i, (a, b) in enumerate(pf.WORDS):
        fields[i, :, :, 0] = 4*(2*a-1)
        fields[i, times > 34, :, 1] = 4*(2*b-1)
    for index in range(4):
        for scores in pf.increments(fields, fields[index]):
            hits = pf.decode(times, pair, scores)
            assert all(x[0] > 0 for x in hits)
            assert [x[1] for x in hits] == [*pf.WORDS[index], index]
        zero = pf.increments(np.zeros_like(fields), fields[index])
        assert all(pf.decode(times, pair, s) == [None]*3 for s in zero)
    with pytest.raises(ValueError):
        pf.increments(fields, fields[0, :-1])


def test_likelihood_and_free_gain_bound():
    rng = np.random.default_rng(180)
    fields = rng.normal(size=(4, 48, 7, 4))
    y = rng.normal(size=fields.shape[1:])
    literal, projected = pf.increments(fields, y)
    log = -np.sum((fields-y)**2, axis=(2, 3))/6
    np.testing.assert_allclose(literal, log.T[:, :, None]-log.T[:, None, :], atol=1.e-12)
    for i, j in [(0, 1), (2, 0), (3, 1)]:
        w = pf.remove_common(fields[i]-fields[j], fields[i]+fields[j])
        np.testing.assert_allclose(np.sum(w*(fields[i]+fields[j]), axis=-1), 0.,
                                   atol=1.e-12)
        # Direct Gaussian log moment on a wrong word, even with arbitrary gains.
        gain = rng.uniform(0., 4., size=(48, 7, 1))
        mean = gain*fields[j]
        cost = np.sum(w*w, axis=(1, 2))/24
        assert np.all(pf.increments(fields, mean)[1, :, i, j]+cost < 1.e-12)
        np.testing.assert_allclose(projected[:, i, j]+projected[:, j, i], -2*cost,
                                   atol=1.e-12)
        perturbed = fields+rng.normal(size=fields.shape)
        blend = rng.random(size=gain.shape)
        null = blend*fields[j]+(1-blend)*perturbed[j]
        tested = pf.increments(fields, null, perturbed)
        charge = np.sum((fields[i]-fields[j])**2, axis=(1, 2))/6
        assert np.all(tested[0, :, i, j]+charge < 1.e-12)
        scaled = pf.increments(fields, null*gain, perturbed)[1]
        allowance = -(scaled[:, i, j]+scaled[:, j, i])/2
        assert np.all(scaled[:, i, j]+allowance < 1.e-12)


def test_counts_keep_failures_and_initial_decisions():
    record = json.loads((law.HERE/'registration'/'prefix.json').read_bytes())
    for arm in record.values():
        cases = arm['cases']
        assert len(cases) == pf.SAMPLE and arm['summary'] == pf.summary(cases)
        assert sum(row['union'] < 96 for row in cases.values()) == 7
        assert {row['truth'][2] for row in cases.values()} == {0, 2, 3}
        assert [x['right'] for x in arm['summary']['far_direction']] == [13, 12, 12]
        assert all(not x['wrong'] for test in arm['summary'].values() for x in test)
        for case in cases.values():
            near = case['decisions']['near']['calibrated']
            far = case['decisions']['far']['calibrated']
            assert [v[1] for v in near] == [v[1] for v in far] == case['truth']
            assert all(x[0] < y[0] for x, y in zip(near, far, strict=True))
    assert record['spindle']['summary'] == record['javascript']['summary']
    assert record['javascript']['cases']['L2-315093']['original'] is not None
