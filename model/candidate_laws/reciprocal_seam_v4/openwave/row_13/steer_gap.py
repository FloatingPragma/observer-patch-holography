"""Two copies with the same initial split frequency exchange active energy."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import paid_gap as p

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def panel(data, y):
    g = p.c.Positive(data)
    hole = p.a.masks(data[0])[-1]
    det = np.outer(g.det, g.det)
    gates = [g.layer(row) for row in p.s.LAYERS]
    x = y.reshape(-1, 2)

    def split(v):
        return ((det @ v.reshape(-1, 5, v.shape[1])) * hole[:, None, None]).reshape(
            v.shape
        )

    def record(v):
        return np.rint(v * UNIT).astype(int).tolist()

    def norm(v):
        return np.sum(abs(v) ** 2, axis=0)

    stops = []
    for j in range(4):
        inputs = x @ p.s.probes()
        piece = split(inputs)
        # Three banks use the same four coherent settings. The split and
        # complement banks retain their probabilities per original trial.
        all_trials = np.column_stack([inputs, piece, inputs - piece])
        visits = []
        for t in range(5):
            k = (j + t) % 4
            fields = g.y @ abs(all_trials) ** 2
            odds = [
                norm(all_trials - g.gates[e][0] @ all_trials) / 4 for e in p.s.LAYERS[k]
            ]
            energy = fields + np.pi / 2 * sum(odds)
            direct = (
                all_trials.conj() * (g.generator(p.s.LAYERS[k]) @ all_trials)
            ).sum(0)
            np.testing.assert_allclose(energy, direct, rtol=0, atol=2e-12)
            visits.append(
                dict(
                    gap=record(norm(split(all_trials))),
                    field=record(fields),
                    odd=list(map(record, odds)),
                )
            )
            all_trials = gates[k] @ all_trials
        stops.append(visits)
        x = gates[j] @ x
    return stops


def read():
    raw = p.OUT.read_bytes()
    chart = p.s.wiring(False)
    assert chart.items() <= json.loads(raw).items()
    n = panel(*p.c.mobile.lift()[:2])
    col = np.column_stack([x for _, _, x in p.c.basis()[-1][:2]])
    return dict(
        **chart,
        paid_gap_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        N=n,
        P=panel(*p.c.lift(col)),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
