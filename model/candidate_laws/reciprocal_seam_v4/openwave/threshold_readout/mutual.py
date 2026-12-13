"""A delayed mutual electric response on either side of a calibrated charge line."""

import numpy as np
from scipy.linalg import expm

from . import susceptibility as s

d = s.d
AXES = (abs(d.A), abs(d.B))
PERIODS = (440, 420)
PORT = 1j


def calibrate(steps, v, sensors):
    u = steps[-1]
    # One sweep compared with a bypass on sharp layouts and on four lines.
    diag = np.diag(u)
    normal = len(u) + (PORT * diag).real.sum()
    baseline = ((PORT * diag).imag @ (sensors[0] * sensors[1])) / normal
    lines = []
    for a, b in s.twins.LINES:
        alpha = np.array([1, -1, 1j, -1j])
        x = (v[:, a, None] + v[:, b, None] * alpha) / np.sqrt(2)
        samples = [
            h @ abs(y) ** 2
            for h, y in [(sensors[0], x), (sensors[1], x), (sensors[0], u @ x)]
        ]
        p, q, r = [(v0[0] - v0[1] + 1j * (v0[3] - v0[2])) / 2 for v0 in samples]
        phase = np.diag(v[:, [a, b]].conj().T @ u @ v[:, [a, b]])
        populations = (1 + (PORT * phase).real) / normal
        lines.append(
            dict(
                pair=[a, b],
                angle=float(-np.angle(r / p)),
                means=np.array(samples).tolist(),
                population=populations.tolist(),
                weight=float(
                    (populations[0] - populations[1]) * (p * q.conjugate()).real
                ),
            )
        )
    return dict(
        baseline=float(baseline),
        normal=float(normal),
        lines=lines,
        one_sweep_ports=((1 + np.column_stack((diag.real, diag.imag))) / 2).tolist(),
    )


def filter_weights(period, lines):
    freq = 2 * np.pi / period
    # Zero the four slow beats, then damp all other gaps.
    p = np.ones(1)
    for _ in range(10):
        p = np.convolve(p, np.ones(128) / 128)
    for line in lines:
        for angle in (line["angle"] - freq, line["angle"] + freq):
            m = int(np.ceil(np.pi / (2 * abs(angle))))
            z = -2 * np.cos(m * angle)
            assert 0 <= z <= 2
            y = np.zeros(len(p) + 2 * m)
            for i, w in enumerate((1, z, 1)):
                y[i * m : i * m + len(p)] += w * p / (2 + z)
            p = y
    return p[:0:-1].cumsum()[::-1] * np.cos(freq * np.arange(1, len(p)))


def predict(period, cal):
    freq = 2 * np.pi / period
    result = cal["baseline"]
    for line in cal["lines"]:
        w = line["angle"]
        result -= (
            line["weight"]
            * np.sin(w)
            * (1 / (np.cos(freq) - np.cos(w)) - 1 / (1 - np.cos(w)))
        )
    error = (
        np.sqrt(128)
        / cal["normal"]
        * (1 - np.cos(freq))
        / (np.cos(freq) - np.cos(0.116))
    )
    return float(result), float(error)


def pulses(chart, steps, h, readout, rho, filters):
    u = steps[-1]
    means = np.empty(max(map(len, filters)))
    probes = []
    for amount in np.r_[-s.PULSES, s.PULSES]:
        field = h * amount
        law, _ = d.sector(chart, field)
        hold = d.m.exterior_square(chart, chart["paths"], field)
        gate = expm(-1j * law._generator(law.layers[0])) * np.exp(-1j * hold / 108)
        transfer = u @ steps[1].conj().T @ gate
        x = transfer @ rho @ transfer.conj().T
        for i in range(len(means)):
            means[i] = readout @ x.diagonal().real
            x = u @ x @ u.conj().T
        probes.append([float(f @ means[: len(f)]) for f in filters])
    return np.array(probes)


def read(mounted=False):
    chart = d.wiring(mounted)
    params = d.calibrate(chart)
    beta = 8 * params["chi"]
    steps, v, _, _, next_gap = s.twins.spectrum(chart)
    u = steps[-1]
    rate, rho = s.launch(u, PORT)
    _, E = d.sector(chart, s.twins.ZERO)
    a, b = AXES
    sensors = [E @ h / 4 for h in AXES]
    assert np.all(np.array(sensors) == np.array(sensors, dtype=int))
    cal = calibrate(steps, v, sensors)
    filters = [filter_weights(m, cal["lines"]) for m in PERIODS]
    predictions = [predict(m, cal) for m in PERIODS]
    raw = np.array(
        [
            pulses(chart, steps, h, sensors[1 - i], rho, filters)
            for i, h in enumerate(AXES)
        ]
    )
    # Round delayed sums before inference. Their error is below 3.2e-6
    # after reconstruction, well below the gap in the held sign test.
    raw = np.round(raw, 6)
    answer = s.weights(beta) @ ((raw[:, 4:] - raw[:, :4]) / 2).mean(0)
    trials = []
    for period, f, (target, err), observed in zip(
        PERIODS, filters, predictions, answer, strict=True
    ):
        assert abs(target - observed) < err < 0.013
        trials.append(
            dict(
                period=period,
                last_delay=len(f),
                absolute_weight=round(float(abs(f).sum()), 6),
                prediction=target,
                remainder=err,
                observed=float(observed),
                mixed_price=float(observed * beta**2),
            )
        )

    def ext(h):
        return d.m.exterior_square(chart, chart["paths"], h)

    return dict(
        chart=chart,
        coefficient=params,
        rate=rate,
        calibration=cal,
        next_gap=next_gap,
        exterior_mixed=ext(a + b) - ext(a) - ext(b) + ext(0 * a),
        pulses=s.PULSES.tolist(),
        responses=raw.tolist(),
        trials=trials,
    )


if __name__ == "__main__":
    d.m.cli(read, __file__)
