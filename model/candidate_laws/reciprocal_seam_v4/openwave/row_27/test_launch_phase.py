"""Check both timing certificates and the limits of the comparison."""

import json

import numpy as np

from . import launch_phase as v

DATA = json.loads(v.OUT.read_bytes())


def test_both_certificates():
    assert v.read() == DATA
    assert len(DATA["trials"]) == 12
    assert DATA["proper_delay"] is None
    for k, cert in enumerate(DATA["bounds"]):
        w = np.array(cert["weights"])
        smallest, largest = [], []
        for row in DATA["trials"]:
            x, y = np.array(row["signals"])[[k, 1 - k]] / v.UNIT
            n = len(w)
            for delay in range(n):
                signal = np.r_[np.zeros(delay), x][:n]
                if not np.any(signal):
                    continue
                free = np.arange(n) >= np.flatnonzero(signal)[0]
                smallest.append(w @ (signal - v.ERR / v.UNIT * np.sign(w) * free))
            for p in [0, 0.0231, 0.02897, 0.03]:
                held = (1 - p) * y + p * np.r_[0, 0, y[:-2]]
                largest.append(w @ (held[:n] + v.ERR / v.UNIT * np.sign(w)))
        assert len(smallest) == cert["tested_shifts"]
        assert abs(min(smallest) - cert["delayed_lower"]) < 1e-12
        assert abs(max(largest) - cert["other_upper"]) < 1e-12
        assert min(smallest) > 0.015 and max(largest) < -0.046


def test_shift_and_distortion():
    table = {
        (r["sender"], r["receiver"], r["launch"]): np.array(r["signals"])
        for r in DATA["trials"]
    }
    for u, vv, phase in [(291, 481, 0), (480, 481, 1)]:
        assert np.array_equal(
            table[u, vv, phase][:, :-1], table[u, vv, 1 - phase][:, 1:]
        )
    # The early insertion at 290 is followed by a real outward exchange.
    a, b = table[290, 483, 0] / v.UNIT, table[290, 483, 1] / v.UNIT
    assert np.max(a[:, 1]) < 0.13 and np.min(b[:, 0]) > 0.208
    assert a[0, 4] < -0.008 and b[0, 3] > 0.063


def test_late_pulse_other_chart():
    m = v.m
    states, gates = m.refs.model()
    ray = list(m.v.settings())[-1]
    i, j = 1, 3
    oi, oj = [np.argsort(m.ROWS[k].ravel()) for k in (i, j)]
    detector = np.kron(ray, m.EYE)[np.ix_(oj, oj)]
    for entry in DATA["trials"]:
        if (entry["sender"], entry["receiver"]) != (290, 483):
            continue
        launch = entry["launch"]
        for wait in (0, 2):
            rho = states[0]
            for n in range(launch + wait):
                g = gates[n % 2]
                rho = g @ rho @ g.conj().T
            rest = sum(rho[np.ix_(row, row)] for row in m.ROWS[i])
            out = []
            for x in [ray, m.v.MIXED]:
                r = np.kron(x, rest)[np.ix_(oi, oi)]
                rates = []
                for n in range(12):
                    g = gates[(launch + wait + n) % 2]
                    r = g @ r @ g.conj().T
                    rates.append(np.vdot(detector, r).real)
                out.append(np.array(rates))
            np.testing.assert_allclose(out[1], 1 / 3, rtol=0, atol=1e-12)
            np.testing.assert_allclose(
                1.5 * (out[0] - out[1]),
                np.array([0, *entry["signals"][0]]) / v.UNIT,
                rtol=0,
                atol=6e-10,
            )


def test_both_delays_free():
    # Defer processing each launch by the OTHER wave's coefficients/3.
    # Additional probability waits beyond the last tested bin.
    x, y = np.array(DATA["trials"][0]["signals"], dtype=object)
    assert min(*x, *y) > 0 and max(sum(x), sum(y)) < 3 * v.UNIT
    assert np.array_equal(np.convolve(x, y)[:11], np.convolve(y, x)[:11])
    assert x[0] * y[0] > 0.01 * 3 * v.UNIT**2
