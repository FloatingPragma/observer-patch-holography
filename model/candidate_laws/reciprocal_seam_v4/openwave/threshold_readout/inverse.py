"""Remove a measured polarization from every contact, including a transient."""

from math import asin, sqrt

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from ..probe_scale import response
from . import threshold as first


def meter(s, at, v, j):
    right = float(abs(v[at == j + 1][0]) ** 2)
    return np.array([right, response.odd(s, j, v)])


def bank(u, q, control):
    s, fields, at = first.setup(first.BALANCE + u)
    v = np.ones(4, complex) / 2
    out = np.empty((12, 3, 2, 2))
    for n in range(12):
        for t, active in enumerate(s.layers):
            before = v
            if control == "registered":
                v = s.evolve(2 * n + t + 1, np.ones(4) / 2)
            else:
                # Diagnostic price change only. Same matching, launch and reader.
                factor = 1 if control == "short" else (n % 2) * 2
                extra = factor * (fields @ q[:, 2]) ** 2 / 432
                v = expm(-1j * (s._generator(active) + np.diag(extra))) @ before
            for k in active:
                j = response.ORDER[k]
                out[n, j] = [meter(s, at, before, j), meter(s, at, v, j)]
    return out


def reduce_bank(data, g, q, freq):
    # impulse, sign, sweep, measuring contact, channel
    delta = data[:, :, :, :, 1] - data[:, :, :, :, 0]
    w = np.exp(1j * np.outer(freq, first.N)) / 12
    filtered = np.einsum("wk,askjc->wasjc", w, delta)
    move, odd = np.moveaxis(filtered, -1, 0)
    price = -2 * g * odd / move
    k = ((price[:, :, 0] - price[:, :, 1]) / 16).transpose(0, 2, 1)
    modes = 108 * (q.T @ k @ q)
    return move, odd, price, modes


def complex_table(table):
    return dict(real=table.real.tolist(), imag=table.imag.tolist())


def trial(q, g, control, freq):
    data = np.array(
        [[bank(sign * u, q, control) for sign in [1, -1]] for u in first.PULSE]
    )
    move, odd, price, modes = reduce_bank(data, g, q, freq)
    assert abs(move).min() > 0.00025
    assert abs(price).max() < 0.12
    # Infer a static price and its constant offset from the first frequency only.
    static = ((price[0, :, 0] - price[0, :, 1]) / 16).T.real
    center = price[0].real.mean(axis=(0, 1))
    pred = center + 8 * static @ response.HELD
    held = bank(response.HELD, q, control)
    change = held[:, :, 1] - held[:, :, 0]
    forecast = -pred[None, :] * change[:, :, 0] / (2 * g)
    error = abs(forecast - change[:, :, 1]).max()
    # Unit step on the middle link. Its two visits suffice for a time contrast.
    test = data[1, 0, :2, 1]
    delta = test[:, 1] - test[:, 0]
    two = -2 * g * delta[:, 1] / delta[:, 0]
    assert min(abs(delta[:, 0])) > 0.0117
    if control == "switch":
        assert abs(two[1] - two[0]) > 0.018 and error > 0.0001
        assert modes[1, 2, 2].imag > 0.15
    else:
        target = np.diag([1.0, 1.0, 1.25 if control == "short" else 1.0])
        assert abs(modes - target).max() < 1e-11
        assert abs(two[1] - two[0]) < 1e-13 and error < 1e-13
    return dict(
        first_two_middle=test.tolist(),
        middle_slopes=two.tolist(),
        move_min=abs(move).min(axis=(1, 2, 3)).tolist(),
        move_middle=complex_table(move[:, 1, 0, 1]),
        filtered_move=complex_table(move),
        filtered_odd=complex_table(odd),
        modes=complex_table(modes),
        held=held.tolist(),
        predicted_odd_changes=forecast.tolist(),
        max_odd_error=float(error),
    )


def read(mounted=False):
    chart = response.wiring(mounted)
    neutral, q = response.ruler()
    s, _, at = first.setup(first.BALANCE)
    p = float(abs(s.evolve(1, (at == 1).astype(complex))[at == 2][0]) ** 2)
    g = asin(sqrt(p))
    freq = first.predict(p)["gap_per_sweep"]
    # Erase coherence at release. The maximally mixed word stays unchanged.
    for u in (*first.PULSE, response.HELD):
        trial_sector, _, _ = first.setup(first.BALANCE + u)
        for n in range(5):
            mix = np.column_stack([trial_sector.evolve(n, x) for x in np.eye(4)])
            np.testing.assert_allclose(
                mix @ mix.conj().T, np.eye(4), rtol=0, atol=2e-14
            )
    return dict(
        chart=chart,
        neutral=neutral,
        frequencies=freq,
        transfer=p,
        held_u=response.HELD.tolist(),
        **{c: trial(q, g, c, freq) for c in ("registered", "short", "switch")},
    )


if __name__ == "__main__":
    cli(read, __file__)
