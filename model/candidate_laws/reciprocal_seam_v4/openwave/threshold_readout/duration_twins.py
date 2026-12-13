"""Resolve a delayed charge response at fixed local duration derivatives."""

from math import sin

import numpy as np
from scipy.linalg import expm
import sympy as sp

from . import twins as t

GRID = 10**8
Q = 21
HELD = 7
TARGET = 0.003
N = t.N


def static(law, fields, steps, v):
    """Word and active odd frequencies on separate unpulsed copies."""
    hist = []
    odd = np.empty((5, N))
    impulses = np.zeros((3, 5, N))
    for i, layer in enumerate(law.layers):
        x = steps[i] @ v
        hist.append(abs(x) ** 2)
        impulses[i] = (fields**2).T @ hist[-1] / 108
        for j in layer:
            k = t.d.BONDS.index(law.edges[j])
            odd[k] = (abs(x - x[law.swaps[j]]) ** 2).sum(0) / 4
            impulses[i, k] += np.pi / 2 * odd[k]
        direct = (x.conj() * (law._generator(layer) @ x)).sum(0)
        np.testing.assert_allclose(impulses[i].sum(0), direct, rtol=0, atol=1e-13)
    np.testing.assert_allclose(hist[1], hist[2], rtol=0, atol=1e-13)
    return np.vstack([*hist, odd]), impulses


def pulses(chart, v, receiver, q, reverse=False):
    """Sign ports at every matched count including waits, in physical order."""
    law, _ = t.d.sector(chart, t.ZERO)
    gates = [expm(-1j * law._generator(layer)) for layer in law.layers]
    readings = []
    for signed in (-q, q):
        field = t.ZERO.copy()
        if reverse:
            field[-1] = -signed
        else:
            field[0] = signed
        changed, _ = t.d.sector(chart, field)
        parked = t.d.m.exterior_square(chart, chart["paths"], field)
        first = expm(-1j * changed._generator(changed.layers[0])) * np.exp(
            -1j * parked / 108
        )
        x = v
        p = [receiver @ abs(x) ** 2]
        for i in range(15):
            x = (first if i == 0 else gates[i % 3]) @ x
            p.append(receiver @ abs(x) ** 2)
        readings.append(p)
    return np.array(readings)


def floor(a, minimum):
    """Sylvester test on the rounded bank, before any probability allowance."""
    x = sp.Matrix(a.tolist())
    delta = x.T * x - minimum**2 * sp.eye(N)
    if any(delta[:j, :j].det(method="domain-ge") <= 0 for j in range(1, N + 1)):
        raise ValueError("Unresolved calibration")
    return minimum / GRID


def certify(words, port):
    raw = np.vstack([words, port[:, 9], port[:, 12]])
    assert raw.shape == (54, N) and np.all((raw >= 0) & (raw <= 1))
    bank = np.rint(GRID * raw).astype(np.int64)
    meter = np.vstack([bank[:50], bank[50] - bank[51], bank[52] - bank[53]])
    return dict(
        probability_grid=GRID,
        frequencies=bank.tolist(),
        two_delays_floor=floor(meter, 1405000),
        both_arms_at_nine_floor=floor(bank[:52], 1370000),
    ), meter


def solve(real, meter, sign):
    target = np.r_[np.zeros(50), TARGET, sign * TARGET]
    x = np.linalg.lstsq(real, target, rcond=None)[0]
    assert np.max(abs(real @ x - target)) < 1e-12
    # Certify a nearby population solution for a perturbed but physical meter.
    z = np.rint(GRID * x).astype(np.int64)
    y = np.rint(GRID * target).astype(np.int64)
    residual = meter.astype(object) @ z.astype(object) - GRID * y.astype(object)
    assert 10**12 * sum(r * r for r in residual) < GRID**4
    assert 10000 * sum(int(k) ** 2 for k in z) < 36 * GRID**2
    p = 1 / N + x
    assert min(p) > 0.04 and abs(p.sum() - 1) < 1e-13
    return p, z.tolist()


def read(mounted=False):
    c = t.d.wiring(mounted)
    law, fields = t.d.sector(c, t.ZERO)
    steps, v, left, right, _ = t.spectrum(c)
    bank, impulses = static(law, fields, steps, v)
    ports = pulses(c, v, right, Q)
    reverse = pulses(c, v, left, Q, True)
    np.testing.assert_allclose(ports, reverse, atol=1e-12, rtol=0)
    np.testing.assert_allclose(ports[0, :9], ports[1, :9], atol=1e-13, rtol=0)
    calibration, meter = certify(bank, ports)
    d = ports[0] - ports[1]
    real = np.vstack([bank, d[9], d[12]])
    prices = impulses.mean(axis=2)
    examples = []
    for sign in (1, -1):
        p, z = solve(real, meter, sign)
        np.testing.assert_allclose(impulses @ p, prices, rtol=0, atol=2e-13)
        examples.append(
            dict(
                weights=p.tolist(),
                centered_1e8=z,
                signed_arms=(ports @ p).tolist(),
                forecast=(d[[9, 12, 15]] @ p).tolist(),
            )
        )
    # A second pulse is independent of the population selection.
    chi = t.d.calibrate(c)["chi"]
    ratio = sin(8 * HELD * chi) / sin(8 * Q * chi)
    held = pulses(c, v, right, HELD)
    for result in examples:
        data = held @ result["weights"]
        value = (data[0] - data[1])[[9, 12, 15]]
        np.testing.assert_allclose(
            value, ratio * np.array(result["forecast"]), atol=1e-13, rtol=0
        )
        result["held"] = value.tolist()
    return dict(
        chart=c,
        pulse=Q,
        calibration=calibration,
        held_pulse=HELD,
        held_ratio=ratio,
        by_layer_and_cut=prices.tolist(),
        by_layer=prices.sum(1).tolist(),
        average_duration=float(prices.sum() / 3),
        trials=examples,
    )


if __name__ == "__main__":
    t.d.m.cli(read, __file__)
