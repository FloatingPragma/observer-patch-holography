"""A charged two-site mode behind a circulation probe on the Level 1 graph."""

import argparse
from collections import defaultdict
from cmath import exp, phase
from itertools import pairwise
import json
from math import acos
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q
from ...dynamics import PHASE_DENOMINATOR
from ..work.rule import exchange
from ..work.source_check import PINS, RELEASE, SEED, sphere

RIM = (1, 18, 28, 66, 25)
SITES = RIM + (3, 27, 67)
EDGES = tuple(pairwise(RIM + (1,))) + ((3, 1), (27, 25), (67, 66))
INDEX = tuple((SITES.index(i), SITES.index(j)) for i, j in EDGES)
HELD = ((3, 0, 4, 7), (27, 24, 2, 5))
BALANCE = {1: (5, 1, 1), 4: (4, 4, 4), 5: (1, 1, 1)}
A, B = (1 - 1j) / 2, (1 + 1j) / 2
T = np.array([[A, B], [B, A]])
GAMMA = 1 / PHASE_DENOMINATOR
PROBES = ((1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))


def wiring(mounted):
    g, *_ = sphere(1, mounted)
    assert all(g.has_edge(*e) for e in EDGES)
    assert all(g.has_edge(*e) for w in HELD for e in pairwise(w))
    for label, held in BALANCE.items():
        assert sum(Q[i] for i in (label, *held)) == 0
    return dict(
        release=RELEASE,
        level=1,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        archive_sha256=PINS[1][1],
        rim=list(RIM),
        held=[list(w) for w in HELD],
    )


def start(p, s):
    return {((0,) * 5 + (p, s, 0), (0,) * 8): 1.0}


def visit(bank, edge, cap=36, visits=1):
    """One tie, a whole exchange, or an inverse tie. No measurement in flight."""
    i, j = INDEX[edge]
    out = defaultdict(complex)
    for (labels, fields), z in bank.items():
        a, b = labels[i], labels[j]
        if not a and not b:
            out[labels, fields] += z
            continue
        assert bool(a) != bool(b)
        f = fields[edge]
        r = exchange(a, b, f, (cap if edge == 3 else 36) - f * f)
        word, flux = list(labels), list(fields)
        word[i], word[j], flux[edge] = r.term.left, r.term.right, r.term.flux
        assert flux[edge] - f == Q[word[i]] - Q[a] == Q[b] - Q[word[j]]
        assert flux[edge] ** 2 + r.reserve == (cap if edge == 3 else 36)
        stay = (1 + (-1j) ** visits) / 2
        out[labels, fields] += stay * z
        out[tuple(word), tuple(flux)] += (1 - stay) * z
    return {k: v for k, v in out.items() if v != 0}


def winding(bank, orientation, cap):
    for j in range(5) if orientation == 1 else reversed(range(5)):
        bank = visit(bank, j, cap, 2)
    return bank


def relative(x, y):
    """Relative phase from two output quadratures."""
    return phase(
        (abs(x + y) ** 2 - abs(x - y) ** 2)
        + 1j * (abs(x - 1j * y) ** 2 - abs(x + 1j * y) ** 2)
    )


def reference(p, signs, cap, quadratic, linear):
    """Same probe alone, supply a neutral upper at the parked source."""
    bank = visit(start(p, 4), 5)
    for direction in signs:
        bank = winding(bank, direction, cap)
        bank = {
            (w, f): z * exp(-1j * (quadratic * f[3] ** 2 + linear * f[3]))
            for (w, f), z in bank.items()
        }
        bank = winding(bank, -direction, cap)
    assert len(bank) == 2
    x, y = [sum(z for (w, _), z in bank.items() if w[i]) for i in (5, 0)]
    return -relative(x, y / 1j)


def history(p, s, signs, cap=36, quadratic=0, linear=0):
    """Full eight-site evolution including the two parking contacts."""
    bank = visit(start(p, s), 5)
    for direction in signs:
        bank = winding(bank, direction, cap)
        for j in (6, 7):
            bank = visit(bank, j, cap, 2)
        bank = visit(bank, 3, cap)
        bank = {
            (w, f): z * exp(-1j * (quadratic * f[3] ** 2 + linear * f[3]))
            for (w, f), z in bank.items()
        }
        for j in (6, 7):
            bank = visit(bank, j, cap, 2)
        bank = winding(bank, -direction, cap)
    # The reference phase is measured with the source charge switched off.
    ref = reference(p, signs, cap, quadratic, linear)
    bank = {(w, f): z * exp(1j * ref * bool(w[0])) for (w, f), z in bank.items()}
    bank = visit(bank, 5, cap, 3)
    table = np.zeros((2, 2))
    for (w, f), z in bank.items():
        remote = int(bool(w[7]))
        dark = int(bool(w[0]))
        assert (
            sum(bool(x) for x in w) == 2
            and w[7 if remote else 6] == s
            and w[0 if dark else 5] == p
        )
        assert f == (
            0,
            0,
            0,
            remote * Q[s],
            0,
            -dark * Q[p],
            -remote * Q[s],
            remote * Q[s],
        )
        table[dark, remote] += abs(z) ** 2
    np.testing.assert_allclose(table.sum(), 1, atol=1e-14, rtol=0)
    return table


def calibrate(s, gamma):
    """Single-source receiver probabilities and a relative quadrature."""
    bank = visit(start(4, s), 6, visits=2)

    def step(bank):
        return {
            (w, f): z * exp(-1j * gamma * f[3] ** 2)
            for (w, f), z in visit(bank, 3).items()
        }

    def amplitudes(bank):
        return [sum(z for (w, _), z in bank.items() if w[i]) for i in (4, 3)]

    first = step(bank)
    x, y = amplitudes(first)
    _, y2 = amplitudes(step(first))
    d0 = -relative(x, y / 1j)
    gap = acos(abs(y2) ** 2 / (2 * abs(y) ** 2) - 1)
    return d0, gap


def reduced(p, s, signs, d0):
    """Eliminate the source, calibrated with no probe. Assumes no refusals."""

    def run(active):
        v = np.array([1.0, 0.0])
        for direction in signs:
            d = d0 * (1 - 2 * active * direction * Q[p] / Q[s]) if Q[s] else 0
            v = np.array([1, exp(-1j * d)]) * (T @ v)
        return v

    idle, active = run(0), run(1)
    return np.array([abs(idle + active) ** 2 / 4, abs(idle - active) ** 2 / 4])


def trials(p, s, gamma):
    d0, gap = calibrate(s, gamma)
    rows = []
    for signs in PROBES:
        measured = history(p, s, signs, quadratic=gamma)
        predicted = reduced(p, s, signs, d0)
        np.testing.assert_allclose(measured, predicted, atol=1e-14, rtol=0)
        rows.append(
            dict(
                signs=list(signs),
                dark=round(float(measured[1].sum()), 12),
                predicted=round(float(predicted[1].sum()), 12),
                joint=measured.round(12).tolist(),
            )
        )
    return dict(
        probe=p, source=s, d0=round(d0, 12) + 0.0, gap=round(gap, 12), trials=rows
    )


def report(mounted=False):
    return dict(
        source=wiring(mounted),
        fully_funded=trials(1, 5, 0),
        capacity_scan=[
            dict(
                cap=c,
                plus=history(1, 5, (1,), c).round(12).tolist(),
                minus=history(1, 5, (-1,), c).round(12).tolist(),
            )
            for c in range(9, 17)
        ],
        restored_phase=[
            trials(p, s, GAMMA) for p, s in ((1, 5), (1, 4), (4, 5), (1, 1), (5, 5))
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    record = report(parser.parse_args().mounted)
    Path(__file__).with_name("result.json").write_text(
        json.dumps(record, indent=2) + "\n"
    )
