"""One opening at two times. Keep the sign of the delay interference."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import matched_return as m

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
SIZE = 512
FACTOR = 14000


def delays():
    j = np.arange(SIZE, dtype=np.int64)
    w = np.minimum(j + 1, SIZE - j)
    half = FACTOR // 2
    autocorrelation = np.correlate(w, w, mode="full")
    counts = np.convolve(autocorrelation, [half, 1 - FACTOR, half])[SIZE:]
    counts[1:] *= 2
    assert counts.min() > 0 and counts.sum() == w.sum() ** 2
    return counts


def reports(g, initial, final, phase, apply, gates):
    first, u = initial
    last, v = final
    x = np.zeros(len(first), complex)
    x[first], multiplier = m.c.line(u, phase)
    # Both arms change sector only at the single restored visit.
    # On the early arm propagate just the accepted sector after that visit.
    y = np.column_stack([apply(x, gate)[last] for gate in gates])
    early = y.copy()
    rates = []
    for j in range(SIZE + 1):
        late = multiplier**j * y
        rates.append((abs(early + late) ** 2).sum(0) / 4)
        early = v @ early
    counts = delays()
    observed = np.array([rates[0], rates[1], counts @ rates / counts.sum()])
    return np.rint(UNIT * observed.T).astype(int).tolist()


def read():
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart, q, (_, low) = m.c.inputs(False)
    assert all(prior[k] == v for k, v in chart.items())
    g = m.s.Guide()
    n, p = m.c.sweep(g, 4), m.c.sweep(g, 5)
    apply, gates = m.visits(g)
    return dict(
        **chart,
        matched_return_sha256=sha256(raw).hexdigest(),
        settings=list(m.SETTINGS),
        columns=["transfer", "one_delay_bright", "random_delay_bright"],
        max_delay=SIZE,
        factor=FACTOR,
        delay_denominator=int(delays().sum()),
        unit=UNIT,
        N_to_P=reports(g, n, p, q, apply, gates),
        P_to_N=reports(g, p, n, low, apply, gates),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
