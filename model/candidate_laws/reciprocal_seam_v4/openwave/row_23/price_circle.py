"""Alternating electric probes on two mobile lowers with an independently aged start."""

from itertools import product
import json
from math import asin, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from ..probe_scale import response as path

OUT = Path(__file__).with_suffix(".json")
FIELD = (7, 3, -4)
DOSE = 21
LENGTH = 8


def layout(field=FIELD, middle=False):
    labels = [5, 5, 1, 1] if middle else [5, 1, 1, 5]
    return path.guide(
        labels, np.cumsum([-3 if i == 5 else 1 for i in labels])[:3] + field
    )


def calibrate(edge):
    s = layout(middle=edge == 1)
    k = path.ORDER.index(edge)
    v = s.evolve(1 if edge == 1 else 2)
    cut = np.array(s.fluxes)[:, k]
    p = float(abs(v[cut != cut[0]]) @ abs(v[cut != cut[0]]))
    odd = float(np.linalg.norm(v - v[s.swaps[k]]) ** 2 / 4)
    z = (1 - 2 * odd) / p
    factor = sqrt(1 + z**2 / 4)
    angle = asin(sqrt(p) * factor) / factor
    return [p, odd, angle, z * angle / (48, -8, 56)[edge]]


def experiment():
    s = layout()
    outer, middle = [s._generator(active) for active in reversed(s.layers)]
    x = np.array([1 if w[0] == 1 else -1 for w in s.words])
    fields = np.array(s.fluxes)[:, 1]
    assert np.array_equal(fields, 6 + 2 * x)
    turns = {
        d: expm(-1j * outer)
        @ expm(-1j * (middle + np.diag(d * (2 * fields + d) / 108)))
        for d in (0, -1, 1, -DOSE, DOSE)
    }
    # Exact average over a sum of eight independent uniform wait counts.
    powers = np.array([np.linalg.matrix_power(turns[0], k) for k in range(32)])
    rho = np.outer(s.launch(), s.launch())
    for _ in range(8):
        rho = np.mean(powers @ rho @ powers.conj().transpose(0, 2, 1), axis=0)
    return turns, x, rho


def pulses(turns, x, rho):
    """Lower rates at holder 2 for the two signs of a single pulse."""
    rates = []
    for d in (-DOSE, DOSE):
        arm = rho
        bank = []
        for j in range(LENGTH):
            f = turns[d if j == 0 else 0]
            arm = f @ arm @ f.conj().T
            bank.append(float(arm.diagonal().real[x < 0].sum()))
        rates.append(bank)
    return np.array(rates).T


def train(turns, x, rho, length):
    """Choose one slot at random and stop there. Keep both current signs."""
    rates = np.zeros(2)
    for bits in product((-1, 1), repeat=LENGTH // length):
        arm = rho
        for sign in np.repeat(bits, length):
            rates[int(sign > 0)] += arm.diagonal().real[x < 0].sum()
            f = turns[sign]
            arm = f @ arm @ f.conj().T
    return rates / (LENGTH * 2 ** (LENGTH // length - 1))


def gain(rates):
    return float(1 + 2 * (rates[0] - rates[1]))


def forecast(g, chi):
    """The first five impulse readings predict the whole unit-amplitude trains."""
    s = layout()
    price = np.diag(np.sum(np.array(s.fluxes) ** 2, axis=1)) * chi
    terms = g * (np.eye(6) - np.eye(6)[s.swaps])
    f = expm(-1j * (price + terms[1] + terms[2])) @ expm(-1j * (price + terms[0]))
    t, v = schur(f, output="complex")
    angle = -np.angle(t.diagonal()) % (2 * np.pi)
    ix = np.argsort(angle)
    angle, v = angle[ix], v[:, ix]
    x = (np.array(s.fluxes)[:, 1] - 6) / 2
    weight = abs(v.conj().T @ (x[:, None] * v)) ** 2
    gaps = angle[None, :] - angle[:, None]
    r = (weight * np.sin(np.arange(1, 6)[:, None, None] * gaps)).sum(axis=-1)
    turns = {d: f * np.exp(-4j * chi * d * x) for d in (-1, 1)}
    matrix = np.vstack((np.ones(6), r))
    lines = [np.outer(w, w.conj()) for w in v.T]
    table = [[gain(train(turns, x, y, n)) for y in lines] for n in (2, 8)]
    return np.linalg.solve(matrix.T, np.array(table).T).T


def report():
    wiring = path.wiring(False)
    cal = [calibrate(k) for k in range(3)]
    g, chi = cal[0][2:]
    turns, x, rho = experiment()
    rates = pulses(turns, x, rho)
    r = (rates[:, 1] - rates[:, 0]) / sin(8 * chi * DOSE)
    weights = forecast(g, chi)
    panels = []
    for length, row in zip((2, 8), weights, strict=True):
        output = train(turns, x, rho, length)
        total = r[: length - 1] @ np.arange(length - 1, 0, -1)
        panels.append(
            dict(
                block=length,
                impulse_average=float(2 * total / (length * (length - 1))),
                linear=float(1 - 16 * chi * total / length),
                prediction=float(row @ np.r_[1, r[:5]]),
                weights=row.tolist(),
                rates=output.tolist(),
                measured=gain(output),
            )
        )
    return dict(
        scope="Two prepared lowers. Calculated charge rates, minus then plus. Sweep frequencies only.",
        wiring=wiring,
        parked=[[12, 16, 0, 4], [16, 0, 4], [1, 3, 0, 4], [3, 0, 4]],
        offsets=FIELD,
        sharp=cal,
        pulses=rates.tolist(),
        response=r.tolist(),
        trains=panels,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
