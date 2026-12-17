"""Terminal counts and one electric receiver for a proposed AB split visit."""

import json
from fractions import Fraction as F
from math import pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from numpy.polynomial.legendre import leggauss

from ..row_26 import q_strip as strip

OUT = Path(__file__).with_suffix(".json")
AB, READ = strip.PULSES[1], strip.PULSES[2]
fb = strip.q.fb


def incident():
    """Sharp-word means. Drive is the signed q minus b pulse at record one."""
    p, h, panel, ids = strip.q.apparatus()
    assert p.faces["runs"]["level202-r3000"] == strip.MANIFEST
    g = p.chart
    assert AB == (h["A"], h["B"]) and not set(AB) & set(READ)
    assert [g.index[d] for d in (AB, AB[::-1], READ, READ[::-1])] == [3, 1, 3, 10]
    for name, i in zip(strip.q.NAMES, ids, strict=True):
        e = strip.q.sharp(h, panel, i, False)
        first, z = fb.step(g, (e, [F()] * len(g.area)))
        for drive in (-1, 0, 1):
            zz = z.copy()
            zz[12] += drive
            zz[1] -= drive
            x, mag = fb.step(g, (first, zz))

            def response(turns, x=x, mag=mag):
                field = x.copy()
                for edge in turns:
                    fb.add(field, edge, 1)
                return fb.step(g, (field, mag))[0][READ]

            base = response(())
            # The AB column represents one unit of integrated electric shift.
            column = response((AB,)) - base
            cal = response(g.boundary[12]) - base
            assert column == -F(1, 18) and cal == F(1, 9)
            parts = (x[READ], mag[3] - mag[10], base - x[READ] - mag[3] + mag[10])
            yield name, drive, (4 if "A" in name else -4), x[AB], parts, column, cal


def populations(x, jump, turn=pi / 4, sd=3, electric=1, angle=0, order=20):
    """Diagonalize each two-order factor, integrate populations over exposure."""
    nodes, weights = hermegauss(order)
    a = float(x) + sd * nodes
    h = np.zeros((order, 2, 2))
    h[:, 0, 0] = electric * a**2 / 108
    h[:, 1, 1] = electric * (a + jump) ** 2 / 108
    h[:, 0, 1] = h[:, 1, 0] = -turn
    eig, vec = np.linalg.eigh(h)
    phase = 1j * np.exp(1j * angle)
    inputs = np.array(
        [[1, 1 / sqrt(2), 1 / sqrt(2)], [0, phase / sqrt(2), -phase / sqrt(2)]]
    )
    times, wt = leggauss(order)
    t = np.r_[1, (times + 1) / 2]
    row = np.exp(-1j * t[:, None, None] * eig) * vec[:, 1, :]
    amp = row[:, :, None, :] @ (vec.transpose(0, 2, 1) @ inputs)
    odds = weights @ abs(amp[:, :, 0, :]) ** 2 / sqrt(2 * pi)
    return odds[0], (wt / 2) @ odds[1:]


def infer(jump, hop, contrast, calibration):
    if not hop or not calibration or not contrast:
        raise ValueError("No exchange or reference contrast")
    return -jump * hop * calibration / (4 * contrast)


def trial(case, *, gain=1, bias=0, electric=1, magnetic=1, **options):
    word, drive, jump, x, parts, column, cal = case
    direct, flux, induced = map(float, parts)
    base = direct + magnetic * (flux + electric * induced)
    odds, dwell = populations(x, jump, electric=electric, **options)
    live = jump * float(column) * dwell[1:, None]
    turns = np.array([float(cal), -float(cal)])
    raw = bias + gain * (base + electric * magnetic * (live + turns))
    contrast = (raw[0] - raw[1]).mean() / 2
    calibration = (raw[:, 0] - raw[:, 1]).mean() / 2
    return {
        "word": word,
        "drive": drive,
        "ab": str(x),
        "jump": jump,
        "hop": float(odds[0]),
        "M_to_10": raw.tolist(),
        "phase": float(contrast),
        "calibration": float(calibration),
        "inferred": float(infer(jump, odds[0], contrast, calibration)),
    }


def bounds():
    g = pi / 4
    variance = 27 * sqrt((1 / 6) / (1 - 1 / 3))
    hop = 0.5 - g**2 * (variance + (1 + 247 / 162) ** 2) / (3 * 27**2)
    phase = hop / (9 * g)
    eps = 1e-5
    return {
        "hop_floor": hop,
        "phase_floor": phase,
        "angle_error": eps * (1 / 9 + 0.5 + eps + g) / (phase - eps),
    }


def report():
    return {
        "scope": "Simulated split extension. AB sharp entrance and two phase signs.",
        "manifest": strip.MANIFEST,
        "electric_sd_supplied": 3,
        "nominal": [trial(row) for row in incident()],
        "conditional_bounds": bounds(),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
