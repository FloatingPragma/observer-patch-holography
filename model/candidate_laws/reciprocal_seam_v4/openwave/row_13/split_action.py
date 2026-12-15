"""Force a gap with supplied binary turns, then read the same four visits."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import short_selection as s

OUT = Path(__file__).with_suffix(".json")
F = s.F
UNIT = s.UNIT


def norm2(x):
    return float(np.vdot(x, x).real)


def pulse(x, tangent, angle, wave):
    """Apply exp(-i pi P/2) with a supplied coherent rank-one yes projector."""
    p = (1 - np.sqrt(np.cos(2 * angle))) / 2
    a = -1 - 1j
    z = (1 + a * p) / a
    v = np.sqrt(p) * x + np.sqrt(1 - p) * z / abs(z) * tangent
    assert abs(norm2(v) - 1) < 1e-10
    # The test for yes substitutes for the pulse on a fresh copy.
    hit = np.vdot(v, wave)
    return wave + a * hit * v, float(abs(hit) ** 2)


def route(x, gap, count, back):
    """Precompute rays from the free input, with no measurement in flight."""
    assert count >= 2 and count % 2 == 0
    b = gap @ (gap.conj().T @ x)
    t = np.arccos(np.sqrt(norm2(b))) / count
    y = b / np.sqrt(norm2(b))
    z = (x - b) / np.sqrt(norm2(x - b))
    # Frame at the input points towards its normalized projection.
    tangent = np.sqrt(norm2(x - b)) * y - np.sqrt(norm2(b)) * z
    hits = []
    wave = x
    for j in range(count):
        u = (j % 2 if back else j) * t
        v = np.cos(u) * tangent - np.sin(u) * x
        nominal = np.cos(u) * x + np.sin(u) * tangent
        if back and j % 2:
            v = -v
        wave, p = pulse(nominal, v, t, wave)
        hits.append(p)
    target = x if back else y
    assert abs(abs(np.vdot(target, wave)) - 1) < 1e-10
    return wave, np.asarray(hits)


def visits(g, pulse_outputs):
    rows = []
    x = np.column_stack(pulse_outputs)
    for links in F.LAYERS:
        square = (108 * g.y) @ abs(x) ** 2
        odd = [(abs(x - g.gates[k][0] @ x) ** 2).sum(0) / 4 for k in links]
        rows.append(dict(square=s.digits(square), odd=s.digits(odd)))
        x = g.layer(links) @ x
    return rows


def panel(side, parent):
    g, split = F.panel(side)
    gap = split[:, :1440]
    x = s.prepare(g)[:, 0]

    def rate(y):
        return s.digits(norm2(gap.conj().T @ y))

    assert abs(rate(x) + parent["endpoints"][0]["no_gap"][0] - UNIT) <= 3
    results = {}
    for n in [2, 8, 64]:
        success, p = route(x, gap, n, False)
        back, q = route(x, gap, n, True)
        assert max(abs(p - q)) < 1e-10
        results[str(n)] = dict(
            hit=s.digits(p),
            control_hit=s.digits(q),
            forward=rate(success),
            control=rate(back),
        )
    held = {}
    for k in range(9):
        wave = x
        for j, links in enumerate(F.LAYERS * 2):
            active = tuple(i for i in links if i != k or j >= 4)
            wave = g.layer(active) @ wave
        held[str(k)] = rate(wave)
    return dict(
        free=rate(x),
        pulses=results,
        visits=visits(g, [x, success, back]),
        hold_once_then_stop_eight=held,
    )


def read():
    raw = s.OUT.read_bytes()
    parent = json.loads(raw)
    chart = s.calibrated.s.wiring(False)
    assert all(parent[key] == value for key, value in chart.items())
    return dict(
        **chart,
        companion=parent["companion"],
        unit=UNIT,
        short_selection_sha256=sha256(raw).hexdigest(),
        **{side: panel(side, parent[side]) for side in ("N", "P")},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
