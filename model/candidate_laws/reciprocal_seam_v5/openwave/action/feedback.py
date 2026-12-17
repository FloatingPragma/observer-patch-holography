"""Eliminate the two charged intermediate orders on one World line."""

import json
from cmath import exp, phase
from math import cos, hypot, sin, sqrt
from pathlib import Path

from ... import dynamics
from ..echo import compare
from . import polarization, strict_price

OUT = Path(__file__).with_suffix(".json")
PHASES = (1, -1, 1j, -1j)
TONES = (1j, -1)
LATE = range(3, 7)


def endpoint(tag, turns, relative, *, copy=False):
    """Both terminals report the tag. Zero turns selects the right reference."""
    homes = compare.ROUTES["via_A2"]
    contrast = dynamics.Q[1] - dynamics.Q[tag]
    assert tag in (2, 5)
    if turns == 0:
        homes = homes[2:]
    slots = [sorted(homes).index(x) for x in homes]
    order = [1, 2, 0] if turns else [0]
    edges = [(slots[k], slots[k + 1]) for k in order]
    state = {}
    for j, amplitude in enumerate((1, relative)):
        path = [tag, 1, tag, 1] if j == 0 else [tag, 1, 1, tag]
        fields = [-contrast // 2, 0, (2 * j - 1) * contrast // 2]
        path = path[-len(slots) :]
        fields = fields[-len(order) :]
        word = [path[slots.index(i)] for i in range(len(slots))]
        [(key, value)] = dynamics.primary(
            word, edges, [fields[k] for k in order]
        ).items()
        w, e, tape = key
        assert value == 1 and all(t[2:] == (1, 1, None) for t in tape)
        state[w, e, tape + ((j,) if copy else ())] = amplitude / sqrt(2)
    shots = dynamics.distribution(dynamics.release(state, edges, 2 * turns or 1))
    ask = (slots[0], slots[-1]) if turns else (slots[-1],)
    return float(sum(p for (w, _), p in shots.items() if all(w[k] == tag for k in ask)))


def fringe(row):
    plus, minus, i, j = row
    return ((plus - minus) + 1j * (j - i)) / 2


def infer(rates):
    reference, first, second = map(fringe, rates)
    if abs(reference) < 0.4:
        raise ValueError("Unresolved input phase reference")
    a = (2 * first / reference).conjugate()
    m = (-2j * second / reference / (a - 1)).conjugate()
    p = 1 - abs(a) ** 2
    return (a, m, -a.conjugate() * m / p), 2j * reference


def forecast(g, d, wait=True):
    """Independent law calibration. The rival skips the central price while idle."""
    w = hypot(g, d / 2)
    f = exp(-1j * (g + d / 2))
    a = f * (cos(w) + 0.5j * d * sin(w) / w)
    b = f * 1j * g * sin(w) / w
    c = f * (cos(w) - 0.5j * d * sin(w) / w)
    u = exp(-1j * d) if wait else 1
    return a, u * b**2, u * c


def connected(kernel, z):
    a, m, c = kernel
    return (a + z * m / (1 - z * c)) ** 2


def transfer(kernel, y):
    """Visible impulse response. Two internal variables store past input sums."""
    a, m, c = kernel
    x, v, t, left, right = 1 - y, 0, 0, 0, 0
    for _ in range(max(LATE)):
        u, w = a * x + left, a * t + right
        left, right = m * x + c * left, m * t + c * right
        x, y, v, t = (
            (y + v - 1j * (u - w)) / 2,
            (u + w - 1j * (y - v)) / 2,
            (u + w + 1j * (y - v)) / 2,
            (y + v + 1j * (u - w)) / 2,
        )
        yield y


def late(kernel, tone, offset=1):
    a, b = (list(transfer(kernel, y)) for y in (0, 1))
    return (
        sum((offset * tone**n * a[n - 1].conjugate() * b[n - 1]).imag for n in LATE) / 2
    )


def report():
    route = compare.registration()["via_A2"]
    assert route["order"] == [1, 2, 0]
    g, chi = strict_price.decode(*polarization.read(1))
    data = {"manifest": compare.PIN, "homes": list(route["homes"]), "g_chi": [g, chi]}
    for tag, name in ((5, "charged"), (2, "equal_charge")):
        rates = [[endpoint(tag, n, z) for z in PHASES] for n in range(3)]
        kernel, offset = infer(rates)
        d = (dynamics.Q[1] - dynamics.Q[tag]) ** 2 * chi
        rival = forecast(g, d, False)
        held = [
            [[endpoint(tag, n, side * z**n) for side in (-1j, 1j)] for n in LATE]
            for z in TONES
        ]
        data[name] = {
            "calibration": rates,
            "kernel": [[x.real, x.imag] for x in kernel],
            "peak": -phase(kernel[2]),
            "phase": [phase(connected(kernel, z)) for z in TONES],
            "active_only_phase": [phase(connected(rival, z)) for z in TONES],
            "late": held,
            "observed": [sum(x - y for x, y in bank) / 4 for bank in held],
            "prediction": [late(kernel, z, offset) for z in TONES],
            "active_only": [late(rival, z) for z in TONES],
        }
    return data


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
