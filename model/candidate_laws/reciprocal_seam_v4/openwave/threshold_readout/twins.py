"""Which delayed charge responses survive identical stationary charge records?"""

from itertools import combinations
from math import sin

import numpy as np
from scipy.linalg import expm, schur

from . import dressing as d

COUNT = 8192
TRAIN, HELD = 7, 21
LINES = ((5, 6), (1, 2))
N = 15
ZERO = np.zeros(5, int)
STOP = [3, 16, 128, 512, COUNT - 1]


def spectrum(chart):
    s, fields = d.sector(chart, ZERO)
    turns = [expm(-1j * s._generator(layer)) for layer in s.layers]
    steps = [np.eye(N)]
    for u in turns:
        steps.append(u @ steps[-1])
    t, v = schur(steps[-1], output="complex")
    theta = -np.angle(t.diagonal()) % (2 * np.pi)
    order = theta.argsort()
    v, theta = v[:, order], theta[order]
    # Fix a launch phase on the second word, common to all 15 modes.
    assert np.min(abs(v[1])) > 0.04
    v *= np.exp(-1j * np.angle(v[1]))
    assert np.linalg.norm(steps[-1] @ v - v * np.exp(-1j * theta)) < 1e-13
    left, right = 1 - fields[:, 0] / 4, 1 + fields[:, -1] / 4
    rev = [s.owners.index(i) for i in reversed(d.SITES)]
    positions = [d.SITES.index(i) for i in s.owners]
    mirror = [s.words.index(tuple(word[rev[i]] for i in positions)) for word in s.words]
    parity = np.sign((v.conj() * v[mirror]).sum(0).real)
    np.testing.assert_allclose(v[mirror], v * parity, atol=1e-12, rtol=0)
    assert np.array_equal(left[mirror], right)
    gaps = sorted(
        (abs(np.angle(np.exp(1j * (theta[j] - theta[i])))), (i, j))
        for i, j in combinations(range(N), 2)
    )
    assert tuple(pair for _, pair in gaps[:2]) == LINES
    assert gaps[2][0] > 0.116 and all(parity[i] != parity[j] for i, j in LINES)
    return steps, v, left, right, float(gaps[2][0])


def mixture(histograms, target, suppress):
    # Keep every unpulsed reading and equalize the other line's populations.
    a, b = target
    c, e = suppress
    eye = np.eye(N)
    constraints = np.vstack([histograms, eye[c] - eye[e]])
    kernel = eye - np.linalg.pinv(constraints, rcond=1e-10) @ constraints
    x = kernel @ (eye[a] - eye[b])
    p = (1 + 0.98 * x / abs(x).max()) / N
    assert min(p) > 0.001 and abs(p.sum() - 1) < 1e-13 and abs(p[c] - p[e]) < 1e-13
    assert np.max(abs(histograms @ p - 1 / N)) < 1e-13
    return p


def beat(u, v, left, pair):
    """Independent two-stop charge calibration at the source end alone."""
    a, b = pair
    z = np.array([1, -1, 1j, -1j])
    x = (v[:, a, None] + v[:, b, None] * z) / np.sqrt(2)
    p = np.array([left @ abs(y) ** 2 for y in [x, u @ x]])
    overlap = (p[:, 0] - p[:, 1] + 1j * (p[:, 3] - p[:, 2])) / 2
    omega = -np.angle(overlap[1] / overlap[0])
    assert 0 < omega < 0.017 and 0.116 < min(abs(overlap)) <= max(abs(overlap)) < 0.268
    return dict(
        pair=list(pair),
        ports=p.tolist(),
        omega=float(omega),
        square=float(abs(overlap[0]) ** 2),
    )


def bank(chart, steps, v, right, strength, count):
    """Drive only the first count. Each observation is a fresh terminal copy."""
    out = np.empty((2, count, N))
    for k, pulse in enumerate((-strength, strength)):
        bias = np.array([pulse, 0, 0, 0, 0])
        s, _ = d.sector(chart, bias)
        # First visit touches only the middle cut. Undo the applied circulation
        # before the second visit. The parked return contributes a common phase.
        parked = d.m.exterior_square(chart, chart["paths"], bias)
        first = expm(-1j * s._generator(s.layers[0])) * np.exp(-1j * parked / 108)
        x = steps[-1] @ steps[1].conj().T @ first @ v
        out[k, 0] = right @ abs(v) ** 2
        for j in range(1, count):
            out[k, j] = right @ abs(x) ** 2
            x = steps[-1] @ x
    return out


def fejer(angle):
    x = angle / (2 * np.pi)
    return (np.sinc(COUNT * x) / np.sinc(x)) ** 2


def forecast(lines, p, chi):
    result = []
    for trial in lines:
        omega = trial["omega"]
        value = 0
        for line in lines:
            a, b = line["pair"]
            response = fejer(omega - line["omega"]) - fejer(omega + line["omega"])
            value += (p[a] - p[b]) * line["square"] * response
        result.append(float(4 * sin(8 * HELD * chi) * value))
    return result


def filter_bank(lines, observed):
    t = np.arange(COUNT)
    difference = observed[0] - observed[1]
    return [
        float(4 * ((COUNT - t) * np.sin(t * x["omega"])) @ difference / COUNT**2)
        for x in lines
    ]


def read(mounted=False):
    chart = d.wiring(mounted)
    cal = d.calibrate(chart)
    steps, v, left, right, third = spectrum(chart)
    hist = np.vstack([abs(x @ v) ** 2 for x in steps[:-1]])
    lines = [beat(steps[-1], v, left, pair) for pair in LINES]
    train = bank(chart, steps, v, right, TRAIN, 17)[:, 3:]
    meter = np.vstack([np.ones(N), train[0] - train[1]])
    floor = np.linalg.svd(meter, compute_uv=False)[-1]
    assert floor > 0.0045
    sources = [mixture(hist, pair, LINES[1 - i]) for i, pair in enumerate(LINES)]
    sources.append(np.ones(N) / N)
    runs = []
    for p in sources:
        raw = train @ p
        inferred = np.linalg.solve(meter, np.r_[1, raw[0] - raw[1]])
        assert max(abs(p - inferred)) < 1e-12
        runs.append(
            dict(
                weights=p.tolist(),
                training=raw.tolist(),
                max_word_error=float(np.max(abs(hist @ p - 1 / N))),
                prediction=forecast(lines, inferred, cal["chi"]),
            )
        )
    # Only now compute the held pulse on independently released copies.
    held = bank(chart, steps, v, right, HELD, COUNT)
    for p, run in zip(sources, runs, strict=True):
        raw = held @ p
        run["ports"] = raw[:, STOP].tolist()
        run["observed"] = filter_bank(lines, raw)
    return dict(
        chart=chart,
        calibration=cal,
        lines=lines,
        next_gap=third,
        training_pulse=TRAIN,
        training_ports=train.tolist(),
        sigma_min=float(floor),
        held_pulse=HELD,
        held_sweeps=COUNT,
        example_stops=STOP,
        runs=runs,
    )


if __name__ == "__main__":
    d.m.cli(read, __file__)
