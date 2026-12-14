"""Compare repeated native and held visits up to the first resolved charge pair."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import matched_return as m

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def read():
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart, q, angles = m.c.inputs(False)
    assert all(prior[k] == v for k, v in chart.items())
    g = m.s.Guide()
    n, u = m.c.sweep(g, 4)
    p, v = m.c.sweep(g, 5)
    x = np.zeros((len(n), 3), complex)
    x[n, 0], ref = m.c.line(u, q)
    for j, t in enumerate(angles):
        x[p, j + 1], _ = m.c.line(v / ref, t - q)
    apply, (_, native, changed) = m.visits(g)
    a, b = np.repeat(g.data[0][:, 8:10], 5, axis=0).T
    pair = a + b == 9
    to_other = b[:, None] != np.array([4, 5, 5])
    quiet = (a == b) & (a != 1)

    def series(gate, miss):
        y = x
        series = []
        for _ in range(4):
            y = apply(y, gate)
            q = abs(y) ** 2
            series.append(
                [np.sum(q[pair], axis=0), np.sum((q * to_other)[pair], axis=0)]
            )
            y = miss[:, None] * y
        return np.rint(UNIT * np.asarray(series)).astype(int).tolist()

    return dict(
        **chart,
        matched_return_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        columns=["N", *prior["targets"]],
        rows=["ordered_pair_either_way", "other_order"],
        full=[series(gate, quiet) for gate in (None, native, changed)],
        reduced=[series(gate, ~pair) for gate in (None, native)],
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
