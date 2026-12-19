"""Conditional likelihood over every possible blind direction of a signed triple."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import active, larger, hands, records

SIZE = (65, 129)
CUT = np.log(10 / 0.01)
PAD = 1e-9


def coefficients(v, port, view, bits):
    grid = np.array(list(product(np.arange(5) * 2 * np.pi / 5, repeat=3)))
    k = np.array(list(product(range(-2, 3), repeat=3)))
    p = hands.probability(v, port, grid[:, None, :], view)
    likelihood = hands.smooth(np.where(bits[None, :], p, 1 - p))
    c = likelihood.T @ np.exp(-1j * grid @ k.T) / 125
    np.testing.assert_allclose(c[:, :62], c[:, 124:62:-1].conj(), atol=1e-13)
    # Positive half of the harmonics and the zero term, paired with conjugates.
    c[:, 63:] *= 2
    return k[62:], c[:, 62:]


def inputs(root, key):
    info, tape, signs, _ = larger.read(root, "spindle", key)
    out = []

    def record(t, i, y, v, port, x, bra, z):
        out.append((v, port, x, bra, z > 0))

    active.inspect(info, tape, signs, calibration=record)
    return out[0]


def data(row, slots):
    v, port, x, bra, bits = row
    k, c = coefficients(v, port, bra, bits)
    if not slots:
        order = np.argsort(port, axis=1)
        codes = np.array([25, 5, 1])
        # Expand in both signs for a different permutation per owner.
        all_c = np.column_stack((c[:, 1:][:, ::-1].conj() / 2, c[:, 0], c[:, 1:] / 2))
        ids = (k[:, np.argsort(order, axis=1)].transpose(1, 0, 2) + 2) @ codes
        c = np.take_along_axis(all_c, ids, axis=1)
        c[:, 1:] *= 2
        x = np.take_along_axis(x, order, axis=1)
    a = c * np.exp(1j * x @ k.T)
    observed = hands.smooth(
        np.where(
            bits,
            hands.probability(v, port, row[2], bra),
            1 - hands.probability(v, port, row[2], bra),
        )
    )
    np.testing.assert_allclose(a.real.sum(1), observed, atol=1e-12, rtol=0)
    return x, k, a, observed


def average(x, k, a, axis):
    """Integrate over a normal with unit variance along each column of axis."""
    b = x @ axis
    f = k @ axis
    # Real part of exp(-i (x.n)(k.n) - (k.n)^2/2) times the observed harmonics.
    y = np.zeros_like(b)
    for col, freq in enumerate(f):
        arg = b * freq
        y += (
            a[:, col, None].real * np.cos(arg) + a[:, col, None].imag * np.sin(arg)
        ) * np.exp(-(freq**2) / 2)
    return y


def grid(size):
    t = np.arange(size[0]) * np.pi / size[0]
    p = np.arange(size[1]) * 2 * np.pi / size[1]
    theta, phi = np.meshgrid(t, p, indexing="ij")
    return np.array(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)]
    ).reshape(3, -1)


def tail(x, k, a, size):
    s = 0.64
    norm_x = np.linalg.norm(x, axis=1)[:, None]
    norm_k = np.linalg.norm(k, axis=1)
    area = 0.5 * (norm_k * np.sinh(s)) ** 2 + norm_k * norm_x * np.cosh(s) * np.sinh(s)
    cap = (abs(a) * np.exp(area)).sum(1)

    def bound(period, n):
        b = np.exp(-period * s)
        return 4 * b ** ((n + 1) // 2) / (1 - b)

    return cap * (bound(1, size[1]) + np.sqrt(size[1]) * bound(2, size[0]))


def mesh_bound(x, k, a, observed, size=SIZE):
    """Tangent of the logarithm. Bound the weighted Taylor remainder for each cell."""
    direction = grid(size)
    axes = (1, 2)
    lags = [
        np.fft.fftfreq(n, 1 / n) * scale for n, scale in zip(size, (2, 1), strict=True)
    ]
    w = np.array(np.meshgrid(*lags, indexing="ij"))
    moment = np.linalg.norm(w, axis=0) ** 3
    height = np.zeros(size)
    slope = np.zeros((2, *size))
    second = np.zeros((2, 2, *size))
    third = np.zeros(size)
    er = np.zeros(size)
    for i in range(0, len(x), 24):
        sl = slice(i, i + 24)
        b = average(x[sl], k, a[sl], direction).reshape(-1, *size)
        if np.min(b) <= 0:
            raise ArithmeticError("nonpositive mean")
        height += np.sum(np.log(observed[sl, None, None] / b), axis=0)
        err = tail(x[sl], k, a[sl], size)
        er += np.sum((err[:, None, None] + PAD) / b, axis=0)
        spec = np.fft.fft2(b, axes=axes)
        mag = np.sum(abs(spec) * moment, axis=axes) / np.prod(size)
        third += np.sum(mag[:, None, None] / b, axis=0)

        def derivative(factor):
            return np.sum(np.fft.ifft2(factor * spec, axes=axes).real / b, axis=0)

        for j in range(2):
            slope[j] += derivative(1j * w[j])
            for other in range(j + 1):
                second[j, other] += derivative(-w[j] * w[other])
    return height, slope, second, third, er


def result(block):
    height, slope, second, third, er = block
    h = np.array([np.pi / 2, np.pi]) / height.shape
    d = np.linalg.norm(h)
    upper = 0.5 * (
        second[0, 0]
        + second[1, 1]
        + np.hypot(second[0, 0] - second[1, 1], 2 * second[1, 0])
    )
    cost = (
        er
        + np.einsum("j,jab->ab", h, abs(slope))
        + np.maximum(upper, 0) * d * d / 2
        + third * d**3 / 6
    )
    return dict(
        lower=float(np.min(height - cost)),
        sample=float(np.min(height)),
        between=float(cost.max()),
        alias_and_pad=float(er.max()),
    )


def run(root):
    totals = {}
    cases = {}
    for key in larger.KEYS:
        row = inputs(root, key)
        cases[key] = {}
        for name in ("slots", "ports"):
            block = mesh_bound(*data(row, name == "slots"))
            cases[key][name] = result(block)
            print(key, name, cases[key][name], flush=True)
            totals[name] = (
                block
                if name not in totals
                else tuple(a + b for a, b in zip(block, totals[name], strict=True))
            )
    cases["pool"] = {k: result(b) for k, b in totals.items()}
    return dict(size=SIZE, threshold=CUT, pad=PAD, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    data_out = run(p.parse_args().root)
    (records.HERE / "direction.json").write_text(
        json.dumps(data_out, indent=1, allow_nan=False) + "\n"
    )
