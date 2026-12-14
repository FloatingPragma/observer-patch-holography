"""A phase-sensitive closed transfer comparison on the active signed ten."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import third_route as t

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**11


def read():
    raw = t.OUT.read_bytes()
    data = json.loads(raw)
    chart, q, angles = t.m.c.inputs(False)
    assert all(data[k] == v for k, v in chart.items())
    g = t.m.s.Guide()
    n, u = t.m.c.sweep(g, 4)
    p, v = t.m.c.sweep(g, 5)
    x = np.zeros((len(n), 3), complex)
    x[n, 0], ref = t.m.c.line(u, q)
    for j, a in enumerate(angles):
        x[p, j + 1], _ = t.m.c.line(v / ref, a - q)
    sweep, (booked, active, _) = t.m.visits(g)
    # Keep the electric phase, reverse only g8 via time reversal on
    # this factor with reversed electric coefficient as well.
    g.d[:, 8] *= -1
    # Remove the original end generator from C and install its changed copy.
    minus = g.gate(8).conjugate()
    g.d[:, 8] *= -1
    negative = minus @ (g.gate(8).conj().T @ active)
    labels = np.repeat(g.data[0][:, 9], 5)[:, None]
    order = np.array([[1, 4, 4], [5, 1, 1], [4, 5, 5]])

    def route(links, gate):
        y = x
        for keep in links:
            y = sweep(y, gate) * (labels == keep)
        return y

    trials = []
    for links in (order, order[[1, 0, 2]]):
        y = route(links, booked)
        rates = [t.norm(y)]
        for gate in (active, negative):
            z = route(links, gate)
            rates.extend([t.norm(z), t.norm(y + z) / 4, t.norm(y - 1j * z) / 4])
        trials.append(np.rint(UNIT * np.asarray(rates)).astype(int).tolist())
    return dict(
        **chart,
        third_route_sha256=sha256(raw).hexdigest(),
        columns=data["columns"],
        unit=UNIT,
        rows=[
            "booked",
            "native",
            "bright",
            "minus_i",
            "reversed",
            "reversed_bright",
            "reversed_minus_i",
        ],
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
