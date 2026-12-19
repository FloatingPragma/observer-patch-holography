"""Cross-check the stopped hand, matched waits and three-angle inversion."""
import numpy as np
import pytest

from .. import charged_flight
from ..registration import crossing, replay
from . import journeys, private_contacts, report, turns, waiting


@pytest.fixture(scope='module')
def archive():
    info, tape, h = charged_flight.delivery('L2-7093')
    record = 'reference', info, tape, h, -h
    angles = report.settings()
    contacts = private_contacts.sample(record, forecast=False)[-1]
    result = waiting.sample(record, contacts, angles)
    return record, contacts, result


def test_match_the_turn_before_the_transfer(archive):
    record, contacts, data = archive
    _, info, tape, h, _ = record
    mask = h != 0
    _, roles, owner, _ = journeys.select(info, mask)
    assert len(data['p']) == (abs(roles) == 2).sum()
    assert data['coverage'][:, 1].sum() == np.sum((abs(contacts['role']) == 2) & ~contacts['moving'])
    assert np.all(data['coverage'][:, 0] <= data['age']-1)
    assert data['error'] < 1.e-7
    held = (data['age'] == 2) & (data['coverage'][:, 0] > 0)
    assert held.any()
    np.testing.assert_array_equal(data['bits'][:, 0], ~data['bits'][:, 1])
    for ratio, low, high in ((0., .4, .31), (.3, -.1, 1.42), (1.7, 2.8, -1.16)):
        scale = np.where(mask[:len(owner)], 1., ratio)
        prob = replay.direct(info, tape, np.array([[low, high]]), scale=scale, all_signs=True)
        predicted = turns.probability(data['split'], np.array([ratio*low, low, (1+ratio)*high]))
        np.testing.assert_allclose(predicted, prob[abs(roles) == 2, 0][held], rtol=0., atol=1.e-7)


def test_three_angle_bound_at_unrelated_rotations(archive):
    _, _, data = archive
    terms = data['split']
    use = (data['age'] == 2) & (data['coverage'][:, 0] > 0)
    bits = data['bits'][use, 0]
    centre = np.array([.5, .5, 2.7])
    freq, coef = turns.minorant(terms, bits, centre)
    ref = turns.probability(terms, centre)
    v = np.where(bits, ref, 1-ref)
    for point in (centre, np.zeros(3), np.array([2., .1, -3.])):
        prob = turns.probability(terms, point)
        answer = np.where(bits, prob, 1-prob)
        gap = answer-v
        expected = np.sum(crossing.weight(v)*gap**2-gap/v)
        value, _ = crossing.evaluate(freq, coef, point[None, :])
        assert value[0] == pytest.approx(expected, abs=1.e-8)
        assert expected <= np.log(v/answer).sum()+1.e-8


def test_stopped_power_depends_only_on_settings(archive):
    _, _, data = archive
    use = data['coverage'][:, 0] > 0
    p, terms = data['p'][use], data['terms'][use]
    lengths = abs(terms)
    high = lengths.sum(axis=1)
    low = np.maximum(0., 2*lengths.max(axis=1)-high)
    q = np.clip(p, low**2, high**2)
    result = waiting.power(dict(p=p, terms=terms))
    expected = np.log1p((p-q)**2/(q*(1-q))).sum()
    assert result['log_moments'][15] == pytest.approx(expected)
    assert result['power_at_one_per_thousand'] <= np.sqrt(.001*np.exp(expected))+1.e-12


def test_bad_quiet_address_is_not_a_witness(archive):
    record, contacts, _ = archive
    changed = dict(contacts, role=-contacts['role'])
    with pytest.raises(AssertionError):
        waiting.sample(record, changed, report.settings())
