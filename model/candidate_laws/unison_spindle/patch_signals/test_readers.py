"""One real settlement for replay. Edited inputs challenge the reader only."""

import base64
from hashlib import sha256
import json
from pathlib import Path
import zlib

import numpy as np
import pytest

from ...chime import sphere
from ..field_forecast import signs
from ..field_return import survey
from ..field_return.panel import GROUPS
from ..local_exposure import panel
from ..paired_signals import standalone
from . import audit, clock, records, score, signal, study
from .apparatus import apparatus, layout

HERE = Path(__file__).parent
SAMPLE = HERE.parent/'conditional_entropy'


@pytest.fixture(scope='module')
def pair():
    key = 'L2-826093'
    books = {a: json.loads((SAMPLE/f'{a}.json').read_bytes())[key] for a in ('spindle', 'loom')}
    info, tape, receipts = records.delivered(SAMPLE/'sample', key, books)
    assert info['passes'] >= 31
    assert {r['receiver'] for r in receipts.values()} == {160}
    return info, tape


def test_disjoint_clocks(pair):
    info, tape = pair
    grid, patches = apparatus()
    assert not set(patches[0].origins) & set(patches[1].origins)
    meters = []
    rng = np.random.default_rng(907)
    for p in patches:
        assert len(p.origins) == 160
        assert list(map(len, p.prefix)) == [230, 170, 110]
        disclosed = clock.disclose(info, tape, p)
        meter = clock.predict(p, *disclosed)
        meters.append(meter)
        pad = rng.normal(size=480)
        gain = rng.integers(-1, 2, size=(4, 480))
        a, b, d = p.prefix
        pad[a], gain[0, b], gain[1, d] = disclosed
        loops, _ = survey.predict(grid, pad/np.sqrt(12), gain)
        np.testing.assert_allclose(loops[2, p.corners], meter.early, atol=1e-10, rtol=0)
        assert np.sum((loops[3, p.corners]-meter.early)*meter.weights) >= meter.gap-1e-10
        assert meter.read(meter.early)[0] == 0
        assert meter.read(loops[3, p.corners])[0] == 1
        assert 0 < meter.risk() < .5
        with pytest.raises(ValueError):
            meter.read(loops[2])
        with pytest.raises(ValueError):
            clock.predict(p, pad, *disclosed[1:])
    audit.clocks(info, tape, meters)


def test_late_records_and_polarity(pair):
    info, tape = pair
    rows = tuple(signal.trials(info, tape))
    audit.signals(info, tape, rows)
    # Reverse the actual launch. Destroy the late codes and change every
    # later meter. No prediction for this source should move.
    source = apparatus()[1][0]
    _, even = signs.first(info, tape)
    ids = source.internal[even[source.internal]]
    other = {k: v.copy() for k, v in tape.items()}
    for value in other.values():
        value[1:] = 0
    other['lo'][0, ids], other['hi'][0, ids] = tape['hi'][0, ids], tape['lo'][0, ids]
    codes = sphere._codes(info).copy()
    codes[:, 3*signal.CUT:] = 0
    raw = codes.tobytes()
    changed = dict(info, records=base64.b64encode(zlib.compress(raw)).decode(),
                   records_sha256=sha256(raw).hexdigest())
    pred, held, truth = next(signal.trials(changed, other))
    np.testing.assert_array_equal(pred, rows[0][0])
    assert truth == -rows[0][2]
    assert not held.any()
    with pytest.raises(ValueError):
        signal.drive(layout(info), codes.reshape(320, -1, 3))
    with pytest.raises(ValueError):
        signal.probabilities(pred[:, signal.MARKS-1], held)


def test_flat_scores_split_ties():
    row = np.zeros((2, 31, 99)), np.zeros((4, 99)), -1
    result = score.score([row, row])
    assert result['sign'] == [1]*4 and result['label'] == [.5]*4
    assert result['joint'] == [.25]*4
    assert result['ties'] == [8]*3
    assert result['early_ceiling'] == .5
    assert result['sign_log'] == result['label_log'] == 0


def test_grouping_and_perfect_separation():
    pred = np.zeros((2, 31, 99))
    pred[0, signal.MARKS-1, 0] = [1000, 2000, 3000, 4000]
    pred[1] = -pred[0]
    rows = [(pred, pred[i, signal.MARKS-1], 1-2*i) for i in range(2)]
    result = score.score(rows)
    assert result['joint'] == [2]*4
    assert result['sign_log'] == pytest.approx(2*np.log(2), abs=1e-6)
    assert result['label_log'] == pytest.approx(2*np.log(4), abs=1e-6)


def test_average_within_booking_before_logs_and_cross_to_next():
    # Forecasts of +/- 1/4 at a reading of 6 log(3) give odds of 3 to 1.
    # The sign and the two pairs of marks use separate components.
    amplitude = 6*np.log(3)
    pairs = np.array([1, 1, -1, -1])
    rows = []
    for i in range(3):
        pred = np.zeros((2, 31, 99))
        pred[0, signal.MARKS-1, i] = .25
        pred[1, signal.MARKS-1, i] = -.25
        pred[:, signal.MARKS-1, 3+i] = .25*pairs
        held = np.zeros((4, 99))
        held[:, i] = amplitude
        held[4-i:, i] *= -1
        held[:, 3+i] = amplitude*pairs
        held[0, 3+i] *= -1
        # The next forecast favours the wrong sign and mark pair in all four queries.
        following = (i+1) % 3
        held[:, following] = -amplitude
        held[:, 3+following] = -amplitude*pairs
        rows.append((pred, held, 1))

    matched = score.score(rows)
    crossed = score.score(rows, crossed=True)
    assert matched['sign'] == [3, 3, 2, 1]
    assert matched['label'] == [0, 1.5, 1.5, 1.5]
    assert crossed['sign'] == crossed['label'] == [0]*4
    # Each factor is 3/2 or 1/2. The sign is favoured 4, 3 and 2 times,
    # the correct mark pair three times in each booking.
    assert matched['sign_log'] == pytest.approx(np.log(1.5*1.25*1), abs=1e-6)
    assert matched['label_log'] == pytest.approx(3*np.log(1.25), abs=1e-6)
    for key in ('sign_log', 'label_log'):
        assert crossed[key] == pytest.approx(3*np.log(.5), abs=1e-6)


def test_panel_accounting():
    plan = (HERE/'PLAN.md').read_text(encoding='utf-8')
    data = json.loads((HERE/'findings.json').read_bytes())
    assert sha256(plan.encode()).hexdigest() == data['plan'] == study.PLAN
    assert data['kernel'] == standalone.KERNEL
    assert data['receivers'] == [0, 160, 319]
    groups = list(GROUPS.values())
    for name, residues in [('selection', [0]), ('confirmation', [1, 2, 3]),
                           ('replication', [4, 5, 6, 7])]:
        group = data[name]
        keys = {k for block in groups for i, k in enumerate(block) if i % 8 in residues}
        assert len(keys) == group['starts']
        assert set(group['short']) <= keys
        for direction in ('to160', 'to0'):
            side = group[direction]
            excluded = group['short']+side['missing']
            assert len(set(excluded)) == len(excluded) and set(excluded) <= keys
            for kind in ('matched', 'crossed'):
                res = side[kind]
                n = res['bookings']
                assert n+len(excluded) == len(keys)
                for k in ('sign', 'label', 'joint'):
                    assert len(res[k]) == 4 and all(0 <= v <= n for v in res[k])
    for name in ('initial', 'repeat'):
        group = data[name]
        assert group['starts'] == len(panel.pins(repeat=name == 'repeat'))
        assert group['queries'] == 2*group['starts']
        assert group['agree'] == group['both_right']+group['both_wrong']
        assert sum(group['hits']) == group['queries']+group['both_right']-group['both_wrong']


def test_six_replication_comparisons():
    replication = json.loads((HERE/'findings.json').read_bytes())['replication']
    for direction in ('to160', 'to0'):
        paired = replication[direction]['matched']
        crossed = replication[direction]['crossed']
        for field in ('sign_log', 'label_log'):
            assert paired[field] > np.log(600)
            assert crossed[field] < 0
        n = paired['bookings']
        lower = sum(paired['sign'])/(4*n)-paired['early_ceiling']-np.sqrt(np.log(600)/(2*n))
        assert lower > 0
        assert lower == pytest.approx(paired['lower_advantage'], rel=0, abs=1.1e-8)
        assert paired['ties'] == crossed['ties'] == [0, 0, 0]
