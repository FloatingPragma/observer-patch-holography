"""Measure an N→P→N excursion against the identical path with booked crossings."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import diags

from . import charged_ports as c

s = c.h.s
DELAYS = (0, 1, 6)
SETTINGS = ("booked", "native", "conditioned")


def visits(g):
    """Return full ABCD applications with only the third visit varied."""
    a, b, held, d = [g.layer(j) for j in c.h.m.LAYERS]
    native = g.layer(s.LAYERS[2])
    swap = g.gates[8][0]
    booked = swap @ held
    # Changed-law control. Site 7 does not exchange on C. Halve only g8
    # on positive at 7. Keep the electric duration identical on every branch.
    positive = np.repeat(g.data[0][:, 7] == 1, 5)
    electric = np.repeat(g.d[:, 8], 5)
    other = s.drift(-electric) @ held
    m = (electric + np.repeat(g.d[g.gates[8][1], 8], 5)) / 2
    turn = s.G * np.where(positive, 0.5, 1.0)
    w = np.hypot(electric - m, turn)
    y = 1j * np.sin(w) / w
    changed = (
        s.drift(m + turn)
        @ (diags(np.cos(w) - y * (electric - m)) + diags(y * turn) @ swap)
        @ other
    )

    def apply(v, choice=None):
        return d @ ((held if choice is None else choice) @ (b @ (a @ v)))

    return apply, (booked, native, changed)


def records(g, lines, n, p):
    apply, settings = visits(g)
    launch = lines[:, 0]
    forward = [apply(lines, v) for v in settings]
    line_rates, at_p = [], []
    for y in forward:
        # Even sign against an independently supplied line, all outcomes.
        even = (1 + abs(lines.conj().T @ y) ** 2) / 2
        line_rates.append([even[1:, 0], even[0, 1:]])
        at_p.append(np.linalg.norm(y[p, 0]) ** 2)
    assert abs(np.linalg.norm(launch) - 1) < 1e-12
    mid = np.column_stack([p * y[:, 0] for y in forward])
    back = []
    for j in range(max(DELAYS) + 1):
        if j in DELAYS:
            branches = [apply(y, v)[n] for y, v in zip(mid.T, settings, strict=True)]
            # Rates per original launch. A separate matched two-arm control.
            yes = [np.vdot(y, y).real for y in branches]
            bright = [
                [np.linalg.norm(branches[0] + phase * y) ** 2 / 4 for phase in (1, -1j)]
                for y in branches[1:]
            ]
            back.append(dict(yes=c.a.record(yes), bright=c.a.record(bright)))
        mid = apply(mid)
    return dict(first=c.a.record(at_p), even=c.a.record(line_rates), back=back)


def read(mounted=False):
    chart, q, selected = c.inputs(mounted)
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    prev = json.loads(raw)
    assert all(prev[k] == v for k, v in chart.items())
    g = s.Guide()
    n, u = c.sweep(g, 4)
    p, v = c.sweep(g, 5)
    lines = np.zeros((len(n), 3), complex)
    lines[n, 0], ref = c.line(u, q)
    for i, target in enumerate(selected):
        lines[p, i + 1], _ = c.line(v / ref, target - q)
    return dict(
        **chart,
        charged_ports_sha256=sha256(raw).hexdigest(),
        unit=c.a.UNIT,
        settings=list(SETTINGS),
        targets=prev["targets"],
        intermediate_sweeps=list(DELAYS),
        reports=records(g, lines, n, p),
    )


verify = s.replay("reports")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
