"""An arrival-side reconstruction of the Arc swaps and a sign control."""
from collections import Counter

import numpy as np
import pytest

from model.candidate_laws.chime import sphere
from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import holding, load_phase


def backward(log, hands):
    """Start from the destination. Follow two incoming moves backwards."""
    codes = sphere._codes(log).reshape(len(log['faces']), -1, 3).astype(int)
    changed = (codes//27 != codes//3 % 3)
    incoming = {}
    counts = Counter()
    histogram = np.zeros((3, len(hands), 4), int)
    for h, row in enumerate(hands.T):
        previous = -1
        for t in np.flatnonzero(row):
            slot = np.flatnonzero(changed[h,t])
            q = codes[h,t,0]//27
            histogram[q, t-previous-1, h%2+2*int(row[t]<0)] += 1
            if len(slot) == 1:
                peer = log['partners'][h][slot[0]]
                after = codes[h,t,2]//3 % 3
                if q == 1 and after != 1 and changed[peer,t].sum() == 1:
                    incoming[t,h] = (peer, after)
            previous = t

    def age(t, h):
        before = np.flatnonzero(hands[:t,h])
        return t-before[-1] if len(before) else t+1

    for (t,h),(j,q) in incoming.items():
        prob = (1+np.cos(np.pi*(age(t,h)/6+(h%2)/2)))/2
        if .01 < prob < .99:
            continue
        outcome = int(prob > .5)
        assert outcome == (hands[t,h] > 0)
        code = (j,h,q,age(t,j),*codes[j,t],*codes[h,t])
        counts['one',code,outcome] += 1
        if (t-1,j) not in incoming or age(t,h) == t+1:
            continue
        i, prev = incoming[t-1,j]
        assert prev == q
        if i != h:
            joint = (*code,i,age(t-1,i),*codes[i,t-1],*codes[j,t-1])
            counts['vacancy' if q == 0 else 'double', joint, outcome] += 1
    matches = Counter()
    for (name, code, sign), n in counts.items():
        if sign == 1:
            matches[name] += min(n, counts[name,code,0])
    return matches, histogram


def test_reciprocal_arrivals():
    log, tape, hands, receipts = receive.both_with_hands(1804)
    receive.loads(log, tape)
    assert receipts['first']['active_sha256'] == receipts['last']['active_sha256']
    result, counts = holding.group(log, hands)
    check, other = backward(log, hands)
    np.testing.assert_array_equal(counts, other)
    assert check == {'one':11, 'vacancy':2, 'double':1}
    for k in result:
        assert result[k]['hits'] == result[k]['pairs'] == check[k]
    # Reverse all sign values, preserving triggers and transfers.
    reversed_signs, _ = holding.group(log, -hands)
    for k in result:
        assert reversed_signs[k]['pairs'] == check[k] and reversed_signs[k]['hits'] == 0
    broken = hands.copy()
    broken[np.nonzero(hands)[0][0], np.nonzero(hands)[1][0]] = 0
    with pytest.raises(ValueError, match='triggers'):
        holding.group(log, broken)


def test_matching_key_and_identical_carrier_control():
    r = np.zeros(6, dtype=holding.FIELDS)
    r['age'] = [12,6,6,24,1,6]
    r['plus'] = [True,False,False,True,True,False]
    key = np.array([[0,1],[0,1],[0,2],[0,1],[0,1],[0,1]])
    ix = np.arange(len(r))
    assert holding.pairs(r, ix, key).tolist() == [[0,1],[3,5]]
    r['plus'] = True
    assert holding.compare(r, ix, key)['hits'] == 0
    assert load_phase.contrast(100, 99) == -1
    assert load_phase.contrast(0, 0) == -1
    assert load_phase.contrast(697, 697) > .99


def test_box_upper_and_rate_identification():
    table = np.array([[14,5,2,11],[9,1,5,12],[2,0,3,7],[1,1,4,6]])
    obs = load_phase.observed(table)
    w = np.array([-.52, -2., 0., 1., 3., np.pi])
    k = np.array([-1., 0., .3, -.24, np.pi, .8])
    for h in (1.e-5, .01, .5):
        high = load_phase.upper(obs, w, k, h, h*2)
        for i,j,z in zip(w, k, high, strict=True):
            for r in i+h*np.linspace(-1,1,5):
                for b in j+h*np.linspace(-2,2,5):
                    assert load_phase.logscore(obs, r, b) <= z+1.e-10
    # A hand with no quiet write in any interval cannot fix a quiet rate.
    short = load_phase.cover(table[:1])
    np.testing.assert_allclose(short['arcs'], [[-np.pi, np.pi]], atol=1.e-12)
    table[2,1] += 1
    failed = load_phase.cover(table)
    assert failed['contradictions'] == 1
    assert failed['arcs'] == [[-np.pi, np.pi]]


def test_distinct_shift_and_trigger():
    # A deterministic count fixture with separate known angles, no law run.
    w = .61
    b = np.pi/2-2*w
    p = (1+np.cos(w*np.arange(5)[:,None]+b+np.array([0.,np.pi/2])))/2
    table = np.rint(200*np.column_stack((p, 1-p))).astype(int)
    assert table[2,1] == 0
    result = load_phase.cover(table)
    for name,value in [('arcs',w),('trigger',b)]:
        assert any(lo <= value <= hi for lo,hi in result[name])
