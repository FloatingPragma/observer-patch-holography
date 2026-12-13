"""Static connected charge response from a single stationary phase selection."""

import numpy as np
from scipy.linalg import expm, schur

from . import dressing as d, twins

PULSES = np.array([9, 19, 28, 38])
SELECT = (1j, -1j)
PROBES = (d.A + d.B, d.A - d.B)


def window():
    p = np.ones(1)
    for _ in range(8):
        p = np.convolve(p, np.ones(128) / 128)
    return p[:0:-1].cumsum()[::-1]


def weights(beta):
    a = np.arange(1, 5)[:, None] * PULSES
    return np.linalg.solve(np.sin(beta * a), np.arange(1, 5))


def launch(u, z):
    b = np.eye(15) + z * u
    y = b @ b.conj().T / 60
    rate = np.trace(y).real
    return float(rate), y / rate


def forecast(cal, h, z):
    # Independent positions-of-the-lowers representation, without a pulse.
    u, fields = d.prediction(np.zeros(5), cal["g"], cal["chi"])
    a, v = schur(u, output="complex")
    diag = z * np.diag(u)
    lines = z * np.diag(a)
    s = fields @ h / 4
    mean = s @ abs(v) ** 2
    numerator = diag.imag @ s**2 - lines.imag @ mean**2
    return float(1 + 8 * cal["chi"] * numerator / (15 + diag.real.sum()))


def bank(chart, h, steps, observable, rho):
    # Pulse the four idle cuts during the first count only, then undo the loops.
    u = steps[-1]
    out = []
    times = window()
    for amount in np.r_[-PULSES, PULSES]:
        bias = h * amount
        law, _ = d.sector(chart, bias)
        exterior = d.m.exterior_square(chart, chart["paths"], bias)
        first = expm(-1j * law._generator(law.layers[0])) * np.exp(-1j * exterior / 108)
        transfer = u @ steps[1].conj().T @ first
        state = transfer @ rho @ transfer.conj().T
        means = []
        for _ in times:
            means.append(float(observable @ np.diag(state).real))
            state = u @ state @ u.conj().T
        out.append(means)
    return np.array(out)


def summation(trials, beta):
    odd = (trials[4:] - trials[:4]) / 2
    return float(1 + beta * weights(beta) @ odd @ window())


def read(mounted=False):
    chart = d.wiring(mounted)
    cal = d.calibrate(chart)
    beta = 8 * cal["chi"]
    steps, v, left, right, third = twins.spectrum(chart)
    _, fields = d.sector(chart, twins.ZERO)
    u = steps[-1]
    lines = [twins.beat(u, v, left, pair) for pair in twins.LINES]
    control = right - left
    for line in lines:
        a, b = line["pair"]
        amp = abs(np.vdot(v[:, a], control * v[:, b])) ** 2
        assert abs(amp - 4 * line["square"]) < 1e-12
        line["odd_weight"] = float(amp)
    rows = []
    for h, ruler in zip(PROBES, cal["ruler"], strict=True):
        s = fields @ h / 4
        for a, b in twins.LINES:
            assert abs(np.vdot(v[:, a], s * v[:, b])) < 1e-13
        for z in SELECT:
            prediction = forecast(cal, h, z)
            rate, rho = launch(u, z)
            data = bank(chart, h, steps, s, rho)
            held = summation(data, beta)
            assert abs(held - prediction) < 6e-7
            rows.append(
                dict(
                    h=h.tolist(),
                    ruler=float(ruler),
                    sign=int(z.imag),
                    rate=rate,
                    predicted=prediction,
                    held=held,
                    weighted_means=np.round(data @ window(), 7).tolist(),
                    first_three=data[:, :3].tolist(),
                )
            )
    return dict(
        chart=chart,
        calibration=cal,
        lines=lines,
        next_gap=third,
        pulses=PULSES.tolist(),
        weights=weights(beta).tolist(),
        max_delay=len(window()),
        trials=rows,
    )


if __name__ == "__main__":
    d.m.cli(read, __file__)
