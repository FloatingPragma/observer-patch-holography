"""Cross-check the six simultaneous masks, decision bounds and chart obstruction."""
from itertools import product

import numpy as np
from scipy.special import erf, ndtr

from . import front_delay as fd, ideal_recognition as ir


def test_disclosure():
    # The candidate set and word order do not depend on which half was hidden.
    z = np.linspace(-1.83, 1.77, 12)
    edges = np.arange(0, 12, 2)
    panel, truth = fd.candidates(z, edges)
    np.testing.assert_allclose(panel[truth], z, atol=1.e-10, rtol=0.)
    for k, row in enumerate(panel):
        replica, answer = fd.candidates(row, edges)
        assert answer == k
        np.testing.assert_array_equal(replica, panel)
        u = erf(abs(row[edges])/np.sqrt(2))
        np.testing.assert_array_equal((u >= .5).astype(int), fd.BITS[k])
        np.testing.assert_array_equal(np.sign(row), np.sign(z))


def test_words_and_ties():
    # Independent exhaustive enumeration includes ties and a near tie.
    s = np.array([[0., -3., 1.], [1., 1., 2.], [2., 2.-1.e-8, -1.]])
    sums = [sum(row[i] for row, i in zip(s, pick, strict=True))
            for pick in product(range(3), repeat=3)]
    for pick, value in zip(product(range(3), repeat=3), sums, strict=True):
        assert fd.tail(s, np.array(pick)) == sum(v >= value-1.e-7 for v in sums)
    np.testing.assert_array_equal(fd.pairs(fd.WORDS), np.tile(1 << fd.SPOKES[:, None], 32))


def test_l2_wheel():
    trials = [fd.trial(key, stop=18) for key in fd.delay_readings.KEYS[4:]]
    doc = fd.summary(trials)
    assert [r['truth'] for r in doc['cases']] == [33, 55, 28, 36]
    for meta, means, raw in trials:
        assert meta['hub'] == 12 and meta['edges'] == list(range(60, 66))
        assert meta['rings'] == [0, 1, 13, 14, 17, 18]
        assert meta['smallest'] > .00021 and meta['check'] < 1.e-10
        assert meta['unbinned'] < 1.e-7
        # The six individual responses against an all-low setting.
        changes = np.linalg.norm(means[1 << fd.SPOKES]-means[0], axis=-1)
        first = np.argmax(changes > 1.e-8, axis=1)+1
        np.testing.assert_array_equal(first, 3-np.eye(6))
        # Drop the data-only term in each conditional log likelihood.
        f = means.reshape(64, -1)
        score = (f@raw.ravel()-.5*(f*f).sum(axis=1))/3
        assert score.argmax() == meta['truth']
        recorded = fd.scores(raw, means)[:, -1]
        np.testing.assert_allclose(score-score[0], recorded-recorded[0], atol=1.e-10)
    p = doc['prefixes']
    assert [p[t]['tail'] for t in (1, 2, 3, 6, 12, 18)] == [
        64**4, 5681937, 321661, 363162, 1180, 1]
    assert p[3]['best_bit'] < .5443 and p[18]['ranks'] == [1]*4


def test_independent_clocks():
    eye = np.eye(6)
    rates = np.array([.31, .75, .5, 1., 2., 4.])
    origins = np.arange(6)
    early = origins+np.exp(2*rates)
    late = origins+np.exp(3*rates)
    d = late-eye*(late-early)
    assert np.linalg.matrix_rank(d[1:]-d[0]) == 5
    # After independent column calibration the timing target is I.
    np.testing.assert_allclose((late-d)/(late-early), eye)
    # Exact point delays fail. At quarter-write resolution this control works.
    n = np.concatenate((eye[:3, :3], -eye[:3, :3]))
    prediction = 2.75-.5*n@n.T
    assert np.linalg.matrix_rank(prediction[1:]-prediction[0]) == 3
    np.testing.assert_array_equal(abs(prediction-(3-eye)), np.full((6, 6), .25))


def test_binary_reader():
    # The squared half-distance sets the deadline before the signs are read.
    gap = np.array([[1., 1., 1.], [0., 0., 0.], [2., 1., 0.]])
    obs = np.array([[-1., -2., 1.], [9., 7., 8.], [1., -10., 0.]])
    when = ir.deadline(gap)
    np.testing.assert_array_equal(when, [3, 4, 1])
    np.testing.assert_array_equal(ir.classify(gap, obs, when), [-1, 0, 1])
    assert ndtr(np.sqrt(2)) < .95 < ndtr(np.sqrt(3))
    data = ir.run()
    for meter, expected in [('loops', [556, 20, 0]), ('electric', [550, 24, 2])]:
        shells = data[meter]['shells']
        assert [sum(a[k] for a in shells.values()) for k in ('correct', 'wrong', 'missed')] == expected
        assert shells[12]['first'] == 10 and shells[12]['best_at_first'] < .50000001
        assert data[meter]['witness']['gap'] == 14
