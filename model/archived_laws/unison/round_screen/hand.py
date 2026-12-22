"""Causal delayed pulse products and a projective comparison on distinct columns."""

import json
from pathlib import Path
import numpy as np

from . import geometry, receive


def local(signal, delay=51, sigma=4):
    # The phase available at commit n uses nothing later than commit n.
    j = np.arange(-12, 13)
    g = np.exp(-0.5 * (j / sigma) ** 2)
    if len(signal) < len(g) + delay:
        raise ValueError("active segment too short")
    a = np.convolve(signal, g / g.sum(), mode="valid")
    w = a[delay:] * a[: len(a) - delay]
    time = np.arange(25 + delay, len(signal) + 1)
    cumulative = np.r_[0, np.cumsum((w[1:] + w[:-1]) / 2)]
    return time, cumulative, w


def quadratures(log, tape):
    area = geometry.chart(log["faces"]).area
    unit = np.sqrt(area / area.sum())
    return tape["rate"][:, :, 0] @ unit, tape["rate"][:, :, 1] @ unit


def ratio(pair, marks):
    q, p = [np.interp(marks, np.arange(1, len(x) + 1), x) for x in pair]

    def det(i, j):
        return p[i] * q[j] - p[j] * q[i]

    return float(det(0, 1) * det(2, 3) / (det(0, 2) * det(1, 3)))


def report(log, tape, delay=51, sigma=4, uniform=False, start=77, stop=97):
    pair = quadratures(log, tape)
    data = tape["rate"][:, log["faces"][0][0], 2]
    t, phi, w = local(data, delay, sigma)
    i, j = start - t[0], stop - t[0]
    if i < 0 or j >= len(w) or np.min(w[i : j + 1]) <= 0:
        raise ValueError("missing or nonpositive clock")
    scale = w[(i + j) // 2] * 51 / np.pi
    if uniform:
        phi = t
        scale = 51 / np.pi
    phases = np.linspace(phi[i], phi[j], 7)
    marks = np.interp(phases, phi[i : j + 1], t[i : j + 1])
    d = (phases[1] - phases[0]) / scale
    c = [ratio(pair, marks[m : m + 4]) for m in range(4)]
    avg = np.mean(c)
    return dict(
        delay=delay,
        sigma=sigma,
        uniform=uniform,
        marks=marks.tolist(),
        spacing=float(d),
        single=c,
        double=ratio(pair, marks[::2]),
        from_single=float((avg / (1 - 2 * avg)) ** 2),
        ds=[float(0.25 / np.cosh(d * r) ** 2) for r in [0.5, 1]],
        cylinder=[float(0.25 / np.cos(d * r) ** 2) for r in [0.5, 1]],
    )


def compare(log, tape):
    return [
        report(log, tape, **a)
        for a in (
            {},
            {"sigma": 3.5},
            {"sigma": 3},
            {"delay": 41},
            {"uniform": True},
            {"start": 79},
            {"start": 79, "delay": 54},
        )
    ]


if __name__ == "__main__":
    result = {}
    for seed in (1804, 2804, 3804):
        log, tape, receipts = receive.both(seed)
        result[seed] = dict(receipts=receipts, tests=compare(log, tape))
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
