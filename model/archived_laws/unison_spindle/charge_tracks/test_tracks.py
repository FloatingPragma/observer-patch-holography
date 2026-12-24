"""Cross-check paths, power, invariance to other loads and the scope of each decision."""
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ndtr

from ...chime import sphere
from ...unison_loom import balance
from .. import trial_booking
from ..paired_signals import standalone
from ..registration import local_turn, fresh as paired
from ..reunion_clocks import fresh as prior, study as archive
from . import detector, fresh, reader, study


@pytest.fixture(scope='module')
def original():
    return next(row for row in study.source() if row[0] == 'L2-111093')


def test_walk_one_charge_at_a_time(original):
    _, info, tape, h, alt = original
    tracks, outcomes = detector.read(info, tape)
    words = sphere._codes(info).reshape(320, -1, 3).astype(int)
    peers = info['partners']
    # Follow the current owner's local slots, without the global scheduling order.
    expected = np.flatnonzero(words[:, 4, -1]//3 % 3 != 1)
    assert [r.origin for r in tracks] == expected.tolist()
    for path in tracks:
        moves = []
        site = path.origin
        reason = 'stop'
        for t in range(5, info['passes']):
            slot = 0
            while slot < 3:
                word = words[site, t, slot]
                peer = peers[site][slot]
                assert word//27 == 1+path.sign
                if word//9 % 3 != 1:
                    reason = 'meeting' if word//9 % 3 == word//27 else 'cancel'
                    break
                if word//3 % 3 == 1:
                    moves.append((t+1, peer))
                    slot = peers[peer].index(site)+1
                    site = peer
                else:
                    slot += 1
            if reason != 'stop':
                break
        assert (reason, t+1, moves) == (path.reason, path.end, path.moves)
    index = [r.origin for r in tracks].index(31)
    path, result = tracks[index], outcomes[index]
    assert (path.sign, path.end, path.reason, len(path.moves)) == (-1, 75, 'meeting', 109)
    assert result['complete']['repeat'] and not result['eight']['repeat']
    for small, large in zip(result['eight']['readings'], result['complete']['readings'], strict=True):
        assert large['se'] < small['se']
        assert all(q < 0 for q in large['q'])
    assert not detector.score(result['complete']['readings'], 1)['full']
    ordinary = reader.arrivals(info, tape, h, alt, tracks)
    flipped = reader.arrivals(info, tape, -h, -alt, tracks)
    assert ordinary[index]['arrivals'] == flipped[index]['arrivals'] == 42
    assert ordinary[index]['spindle'] != flipped[index]['spindle']
    with pytest.raises(AssertionError):
        reader.arrivals(info, tape, h, np.zeros_like(alt), tracks)


def test_same_instrument_more_information(original):
    _, info, *_ = original
    d = balance.design(info)[0]
    a, b = detector.instruments(tuple(map(tuple, info['faces'])), tuple(map(tuple, d.astype(int))))
    g, h = d.T@a, d.T@b
    np.testing.assert_allclose(h@(h.T@g), g, atol=1.e-12)
    np.testing.assert_allclose(h.T@balance.loops(info, d), 0., atol=1.e-12)
    # Independent detector offsets and gains on other sources cannot change the reading.
    rng = np.random.default_rng(71)
    u, v = rng.normal(size=(2, 20, 320))
    u -= u.mean(axis=1, keepdims=True)
    v -= v.mean(axis=1, keepdims=True)
    se = []
    for basis in (a, b):
        x, z = u@basis, v@basis
        y = x[:, :, None]*[-1., .25]+z[:, :, None]*[.5, 2.]+rng.normal(size=(1, x.shape[1], 2))
        r = detector.fit(x, z, y)
        np.testing.assert_allclose(r['q'], [-1., .25], atol=1.e-12)
        se.append(r['se'])
        assert detector.fit(0.*x, z, y) is None
        assert detector.fit(z, z, y) is None
    assert se[1] < se[0]


def test_half_tests_are_an_intersection():
    rows = [dict(q=[t, t], se=1.) for t in (9., 7., .01)]
    answer = detector.score(rows, 1)
    assert answer['full'] and not answer['repeat']
    assert answer['tail'] == pytest.approx(ndtr(-.01*np.sqrt(2)))
    assert detector.score([rows[0], None, rows[2]], 1)['tail'] is None
    assert detector.score([rows[0]]*3, -1)['tail'] > .99


def result(name):
    return json.loads((Path(__file__).parent/(name+'.json')).read_bytes())


def test_sources_and_electrical_decisions():
    assert not set(fresh.KEYS).intersection(prior.KEYS+local_turn.KEYS)
    assert result('archive')['sources'] == [trial_booking.digest(archive.HERE/(s+'.json'))
                                            for s in ('archive','repeat')]
    for name, count in [('original', 12), ('archive', 576), ('repeat', 64), ('blind', 96)]:
        row = result(name)
        assert row['starts'] == count
        assert row['calibration'] == trial_booking.digest(local_turn.LEARNED)
        assert row['collider'] == study.ORIGINAL
        if name != 'original':
            assert row['kernel'] == standalone.KERNEL
        assert row['cohort'] == sum(row['endings'].values())
        assert row['tests'] == sum(row[k]['split'] for k in detector.NAMES)
        for key in detector.NAMES:
            col = row[key]
            assert col['repeat'] == len(col['tracks']) == col['repeats']['joint']['tracks']
            assert col['confirmed'] == sum(t[-1] <= .001 for t in col['tracks'])
            assert col['confirmed'] == sum(col['endings'].values())
            assert col['confirmed'] == col['checked']['joint']['tracks']
            assert col['confirmed'] <= col['repeat'] <= min(col['full'], col['split'])
            for label in ('repeats', 'checked'):
                for measure in ('tracks', 'arrivals', 'different', *paired.ARMS):
                    part = col[label]
                    assert part['joint'][measure] == pytest.approx(
                        part['vacancy'][measure]+part['double'][measure])
    known = result('original')
    assert (known['cohort'], known['moving']) == (405, 341)
    assert known['endings'] == dict(meeting=246, cancel=158, stop=1)
    assert known['all_paths']['joint']['arrivals'] == 1864
    assert known['all_paths']['joint']['different'] == 1456
    assert known['eight']['full'] == 1 and known['eight']['repeat'] == 0
    assert known['complete']['full'] == 10 and known['complete']['confirmed'] == 1
    assert known['complete']['tracks'][0][-1] == pytest.approx(.00065399755)
