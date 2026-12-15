"""Check that no moving records on the changed field enter calibration."""

import json
from math import pi

import numpy as np

from . import line_timing as t


def test_rates_and_blind_predictions():
    data = json.loads(t.OUT.read_bytes())
    again = t.report()
    h, rho, local = t.train()
    base = t.coefficients(h, 7)[2]
    assert abs(abs(base[0]) - abs(base[1])) > 0.38
    bins, abc = t.prospective(h)
    assert list(bins) == [4, 5]
    ft = np.fft.fft(abc, axis=0) / t.N
    old = None
    for key, reading, phase in zip(
        ("plain", "timing_control"), local, (0, t.lv.SHIFT), strict=True
    ):
        z = t.invert(base, reading)
        assert abs(z - np.exp(1j * phase)) < 1e-10
        # All predictions fixed before using any moving target record.
        prediction = t.predict(abc, z)
        rates = data.pop(key)
        assert np.max(abs(np.array(rates) - again.pop(key))) <= 1
        gain = np.array(rates[0]) @ t.lv.m.X.conj() ** 3 / (8 * t.lv.m.SCALE)
        assert abs(gain) > 0.062
        recorded = t.read(rates, rho)
        assert max(abs(prediction - recorded)) < 1e-9
        harmonic = np.fft.fft(recorded) / t.N
        for i in bins:
            x = t.invert(ft[i], harmonic[i])
            assert abs(abs(ft[i, 0]) - abs(ft[i, 1])) > 0.09
            assert abs(x - z) < 1e-9
            if old is not None:
                assert abs(harmonic[i] - old[i]) > 0.010
        old = harmonic
    assert again == data


def test_branch_and_validation():
    # Independent change of detuning from the registered squared cut.
    assert abs(t.detuning(t.TRAIN) - 1 / 36) < 2e-11
    assert abs(t.detuning(t.TARGET) - 1 / 12) < 2e-11
    assert abs(t.detuning(t.TARGET) / t.detuning(t.TRAIN) - 3) < 3e-9
    spacing = np.diff([0.02853378, 1.01267709, 2.26704846]) * t.N / (2 * pi)
    assert np.max(abs(spacing - [4, 5])) < 0.42
    # Equal counter-rotating magnitudes collapse the ellipse to a line.
    abc = np.array([0.4, 0.4, 0.1])
    assert t.predict(abc, 1j) == t.predict(abc, -1j)
    err = 6.1e-6

    def residual(n):
        return n * (err + 3.4e-9) + 2e-10 / 0.062

    assert residual(14) / 0.38 < 0.00023
    assert residual(46) + 0.00023 < 0.00052
    assert residual(46) / 0.09 < 0.0032
