"""Check source reconstruction with hidden clocks, altered data and detector loss."""

from dataclasses import replace

import numpy as np
import pytest

from ..law import Repair
from ..order import WEAK
from .bank import audit, average, challenge, receivers
from .contact import polar
from .neighbours import Calibration, Scale
from .phase import Train, fit, send
from .words import carrier, energy


@pytest.mark.parametrize("level", [1, 2, 3, 4])
@pytest.mark.parametrize("repair,r", [(Repair(), 3), (WEAK, 2)])
def test_all_words_and_one_clock_counterexamples(level, repair, r):
    net = carrier(level)
    final = (polar(1, r),)*len(net.neighbours)
    for direct in (True, False):
        out = audit(net, final, repair, unfiltered=direct)
        assert out["resolved"] == 1024
        assert out["separation"] > out["required"]
        first, second = out["neutral_clock"]
        assert first["work_difference"] == second["phase_difference"] == 0.
        assert first["phase_difference"] > out["required"]
        assert second["work_difference"] > 2*out["work_radius_per_tick"]
        if not direct:
            assert out["work_radius_per_tick"] < 2.2e-6
            assert out["spin_averaged"]["work_radius_per_tick"] < 2.3e-4


def test_withheld_full_word_and_nonstandard_ticks():
    net = carrier(1)
    n = len(net.neighbours)
    a, homes = receivers(net)
    ticks = (.008, .015, .011)
    final = (polar(-1, 3),)*n
    q = np.full(n, -3)
    cal, tests, truth = challenge(net, final, Repair(), ticks)
    baseline = energy(net, q, np.zeros(n, dtype=int))
    for mask in (0, 7, 64, 81, 127, 192, 256, 713, 1023):
        work = np.zeros(n, dtype=int)
        work[a] = mask
        before = energy(net, q, work)
        assert abs(truth[mask]-ticks[0]*(before-baseline)) < 1e-12
        for row, x in enumerate(homes):
            for i in range(10):
                work[x] = 1 << i
                readout = ticks[row]*(energy(net, q, work)-before)
                assert abs(tests[mask, row, i]-readout) < 1e-12
                work[x] = 0
        labels, band = cal.energy(tests[mask])
        assert labels.tolist() == [mask]
        assert band.low <= truth[mask] <= band.high


def test_calibration_only_reader_biased_phase_trains():
    net = carrier(1)
    cal, tests, truth = challenge(net, (polar(1, 2),)*len(net.neighbours), WEAK)

    def decode(phi):
        train = send(phi)
        x = tuple(min(1., v+.019) for v in train.cosine)
        y = tuple(max(-1., v-.019) for v in train.sine)
        return sum(fit(Train(x, y)))/2

    read = np.vectorize(decode)
    actual = Calibration(read(cal.base), read(cal.reverse), read(cal.single), cal.error)
    coarse = Scale(average(actual.base), average(actual.reverse),
                   average(actual.single[0, :, 0]), actual.error)
    for mask in (1, 2, 7, 192, 431, 1023):
        observed = read(tests[mask])
        labels, band = actual.energy(observed)
        assert labels.tolist() == [mask]
        for interval in (band, coarse.weigh(average(observed))):
            assert interval.low <= truth[mask] <= interval.high


def test_controls_keep_ties_and_reject_bad_calibrations():
    net = carrier(1)
    final = (polar(1, 3),)*len(net.neighbours)
    cal, tests, truth = challenge(net, final, Repair())
    rival, other, _ = challenge(net, final, Repair(branch="global"))
    assert np.array_equal(cal.single, rival.single)
    assert np.array_equal(tests, other)
    assert np.allclose(average(tests[1]), average(tests[2]), atol=1e-14, rtol=0.)
    assert truth[1] == truth[2] and not np.array_equal(tests[1], tests[2])
    ambiguous = replace(cal, error=.001)
    assert len(ambiguous.compatible(tests[1])) > 1
    assert ambiguous.energy(tests[1])[1] is None
    invalid = tests[1].copy()
    invalid[1, 0] += .1
    assert not cal.compatible(invalid).size
    zero, rows, _ = challenge(net, final, Repair(0.))
    assert len(zero.compatible(rows[456])) == 1024
    with pytest.raises(ValueError):
        zero.scale()
    with pytest.raises(ValueError):
        cal.energy(tests[1, :2])
    with pytest.raises(ValueError):
        replace(cal, single=cal.single[:, :, :-1])
