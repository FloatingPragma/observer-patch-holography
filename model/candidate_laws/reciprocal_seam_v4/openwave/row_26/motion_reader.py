"""Lower-position readout after supplied handoff from one of the pulse guides."""

from functools import cache
import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import five_sites as five
from . import single_stop as solo

OUT = Path(__file__).with_suffix(".json")
ARM = (2, 1, 5, 1, 1)
COUNTS = (5, 6, 7)


@cache
def amplitudes(count):
    """Two marked launches and the blank lower-position probabilities."""
    s = five.sector(ARM)
    blank = five.sector([1, 1, 5, 1, 1])
    b = np.bincount(five.location(blank), abs(blank.evolve(count)) ** 2)
    other = list(ARM)
    other[0], other[3] = other[3], other[0]
    order = tuple(other[five.PATH.index(i)] for i in s.owners)
    second = np.eye(len(s.words))[s.words.index(order)]
    return b, five.location(s), s.evolve(count), s.evolve(count, second)


def observe(count, x, y, p):
    """Propagate the two E amplitudes for each spectator column with no D reading."""
    b, position, a, c = amplitudes(count)
    weight = p * (np.sum(abs(x) ** 2, axis=1) + np.sum(abs(y) ** 2, axis=1))
    rates = (1 - weight[:, None]) * b
    for k, site in enumerate(position):
        rates[:, site] += p * np.sum(abs(a[k] * x + c[k] * y) ** 2, axis=1)
    return rates


@cache
def calibration(count):
    b = amplitudes(count)[0]
    i, j, plus, phase = observe(
        count,
        np.array([[1], [0], [1 / sqrt(2)], [1 / sqrt(2)]]),
        np.array([[0], [1], [1 / sqrt(2)], [-1j / sqrt(2)]]),
        1.0,
    )
    return b, np.column_stack((i - b, j - b, 2 * plus - i - j, 2 * phase - i - j))


def decode(rates):
    b, g = calibration(5)
    return np.linalg.solve(g[:4], (rates[:, :4] - b[:4]).T).T


@cache
def layout(size):
    i, j = np.triu_indices(size, 1)
    keep = j - i <= 4
    i, j = i[keep], j[keep]
    # Each site uses its right neighbour, except the last uses its left one.
    adj = j == i + 1
    h = solo.forms(size)
    weights = np.zeros((3, len(i), 4))
    weights[:, adj, 0] = h.diagonal(axis1=1, axis2=2)[:, :-1].real
    weights[:, -1, 1] = h[:, -1, -1].real
    weights[:, :, 2] = 2 * h[:, i, j].real
    weights[:, :, 3] = 2 * h[:, i, j].imag
    return i, j, adj, weights


def record(count, packet):
    i, j, _, _ = layout(len(packet))
    p = 1 / (1 + np.vdot(packet, packet).real)
    # Omit exactly zero spectator columns and prepare blank for empty pairs.
    strip = packet[:, np.any(packet != 0, axis=0)]
    hit = np.any(strip != 0, axis=1)
    use = hit[i] | hit[j]
    rates = np.tile(amplitudes(count)[0], (len(i), 1))
    rates[use] = observe(count, strip[i[use]], strip[j[use]], p)
    return rates


def recover(rates, stop):
    coeff = decode(rates)
    _, _, adj, weights = layout(solo.d.SIZE)
    p = 1 - coeff[adj, 0].sum() - coeff[-1, 1]
    scores = np.einsum("lij,ij->l", weights, coeff)
    stamp = solo.d.marks.ORIGIN + stop / solo.d.N
    return p, solo.decode({"blank": p, "scores": scores[:, None]}, stamp)


def run(name, pieces):
    idx, g = solo.d.source(1 / 160 if name == "narrow" else 1 / 80, pieces)
    scan = solo.signs(idx, g)
    appointments = []
    for stop in solo.d.STOPS:
        packet = solo.packet(idx, g, stop)
        rates = record(5, packet)
        p, moments = recover(rates, stop)
        coeff = decode(rates)
        errors = []
        for count in COUNTS:
            b, response = calibration(count)
            actual = rates if count == 5 else record(count, packet)
            errors.append(float(np.max(abs(actual - b - coeff @ response.T))))
        appointments.append(
            dict(stop=stop, blank=float(p), moments=moments.tolist(), max_errors=errors)
        )
    return dict(name=name, scan=scan.tolist(), appointments=appointments)


def example():
    idx, g = solo.d.source(1 / 80, ((0, 1),))
    a = solo.packet(idx, g, 360)
    i, j, _, _ = layout(len(a))
    k = np.flatnonzero((i == solo.d.TAP) & (j == solo.d.TAP + 1))[0]
    rates = [record(t, a)[k] for t in COUNTS]
    coeff = decode(np.array(rates[:1]))[0]
    # Randomizing the phase by 0 or π preserves the same populations.
    p = 1 / (1 + np.vdot(a, a).real)
    dephased = observe(
        5, a[[i[k], i[k]]], a[[j[k], j[k]]] * np.array([[1], [-1]]), p
    ).mean(axis=0)
    return dict(
        sites=[int(i[k]), int(j[k])],
        rates=np.array(rates).tolist(),
        decoded=coeff.tolist(),
        dephased=dephased.tolist(),
    )


def report():
    b, g = calibration(5)
    return dict(
        scope="Supplied coherent E handoff and fresh five-holder releases. D unobserved. Calculated position rates only.",
        path=five.PATH,
        blank=b.tolist(),
        response=g.tolist(),
        det=float(np.linalg.det(g[:4])),
        inverse_gain=float(np.linalg.norm(np.linalg.inv(g[:4]), ord=np.inf)),
        settings=len(layout(solo.d.SIZE)[0]),
        counts=COUNTS,
        example=example(),
        rows=[run(*case) for case in solo.CASES],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
