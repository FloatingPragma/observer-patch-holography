"""Finite transmission edge, including pulses with no initial right support."""

import json
from pathlib import Path

import numpy as np

from ..rest_reference import refraction as r
from ..rest_reference import step as s

IV = r.IV
DEPTH = 30
STOP = 80


def saved(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


def local(left, near, g, error="0"):
    x = r.wave(r.frequencies(left, error))
    a, b, c, d = r.frequencies(near, error)
    if not (b > c or c > b):
        raise ValueError("Unresolved local contrast")
    y2 = 0.5 + (b - a + d - c) / (4 * (c - b))
    if not y2 > 0:
        raise ValueError("No positive root")
    y = IV.sqrt(y2)
    t = IV.sin(g)
    h = 2 * (r.angle(t * y) - r.angle(t * x))
    if not 0 < h < 1.4:
        raise ValueError("Outside the price branch")
    return dict(x=x, y=y, normalized_price=h * 108 / (5 * 8 * 3))


def line(layers, index, calibration):
    out, _ = r.launch(layers, 2 / 9, s.G, index)
    p = abs(out) ** 2
    left = p[:3].tolist()
    near = p[s.R : s.R + 4].tolist()
    fit = local(left, near, r.calibrate(calibration)["exchange"])
    bounds = local(left, near, r.calibrate(calibration, r.ERROR)["exchange"], r.ERROR)
    return dict(
        index=index,
        left=left,
        near=near,
        far=float(p[s.R + DEPTH :].sum()),
        inferred={k: float(z.mid) for k, z in fit.items()},
        bounds={k: r.band(z) for k, z in bounds.items()},
    )


def weights():
    # Laurent coefficients of [2(1-F6)]^3 with common denominator 18^3.
    q = np.abs(np.arange(-5, 6)) - 6
    q[5] += 36
    return np.convolve(np.convolve(q, q), q)


def certificate(ports):
    coeff = weights().tolist()
    eps = IV.mpf("0.00001")
    mean = IV.mpf(coeff[15])
    for t, (a, b) in enumerate(ports, 1):
        phase = IV.mpf("0.55") * t
        z = (2 * IV.mpf(a) - 1) * IV.cos(phase) - (2 * IV.mpf(b) - 1) * IV.sin(phase)
        mean += 2 * coeff[15 + t] * z
    assert len(ports) == 15
    mean /= 18**3
    noise = 4 * IV.sqrt(2) * eps * sum(map(abs, coeff[16:])) / 18**3
    leakage = mean + noise
    stationary = 4 * IV.exp(-2 * DEPTH * IV.mpf("0.277"))
    total = (IV.sqrt(leakage) + IV.sqrt(s.N * stationary)) ** 2
    return dict(
        port_error=1e-5,
        polynomial_mean=float(mean.mid),
        spectral_bound=r.band(leakage)[1],
        line_bound=r.band(stationary)[1],
        probability_bound=r.band(total)[1],
    )


def pulse(layers, p, u, calibration):
    # The same programmed launch is used for the prediction and the native release.
    v = s.launch(layers, p, s.G)
    g, f = (float(calibration[k].mid) for k in ("exchange", "price"))
    predicted = np.linalg.matrix_power(s.sweep(layers, u * f, g), STOP) @ v
    value = v[:, None]
    for _ in range(STOP):
        for layer in layers:
            value = s.visit(value, layer, 2 * u / 27, s.G)
    actual = abs(value[:, 0]) ** 2
    far = float(actual[s.R + DEPTH :].sum())
    forecast = float((abs(predicted[s.R + DEPTH :]) ** 2).sum())
    assert abs(forecast - far) < 1e-11
    h = np.angle(np.exp(5j * u * f))
    return dict(
        phase=p,
        winding=u,
        edge=float(np.arccos(np.sin(g - h / 2) / np.sin(g))),
        predicted=forecast,
        far=far,
        right=float(actual[s.R :].sum()),
    )


def read(mounted=False):
    chart = s.wire(mounted)
    layers = chart["layers"]
    data, source = saved(s), saved(r)
    for k in ("manifest_sha256", "archive_sha256", "release"):
        assert data[k] == source[k] == chart[k]
    assert data["holders"] == s.SITES and data["layers"] == layers
    reference = source["registered"][0]
    assert reference["winding"] == 1
    calibration = r.calibrate(reference["visit"])
    fit = r.decode(reference["left"], reference["right"], r.ERROR)
    assert 0.78 < fit["exchange"] < 0.79 and 1.10 < 3 * fit["step"] < 1.13
    src = next(row["initial"] for row in data["trials"] if row["phase"] == 0.81)
    support = np.array(src["locations"]) > 0
    assert np.flatnonzero(support)[[0, -1]].tolist() == [11, 84]
    reached = np.any(s.cone(layers, 15) & support, axis=-1)
    first = (np.argmax(reached, axis=1) + 1).tolist()
    assert first == [10, 7]
    ports = [row[0] for row in src["ports"][:15]]
    cases = [pulse(layers, 0.81, u, calibration) for u in (1, 2, 3, 17)]
    cases.append(pulse(layers, 1.40, 3, calibration))
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        archive_sha256=chart["archive_sha256"],
        near=s.SITES[s.R : s.R + 4],
        depth=DEPTH,
        far_start=s.SITES[s.R + DEPTH],
        counts=STOP * len(layers),
        first_visit=first,
        ports=ports,
        bound=certificate(ports),
        pulses=cases,
        lines=[line(layers, j, reference["visit"]) for j in (39, 45)],
    )


if __name__ == "__main__":
    s.cli(read, __file__)
