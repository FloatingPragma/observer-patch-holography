"""Separate two determinant triples across a vacancy by a heralded guide exchange."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import singlet_cuts as a

c, s = a.c, a.s
OUT = Path(__file__).with_suffix(".json")


def panel(data, y):
    g = c.Positive(data)
    hole = a.masks(data[0])[-1]
    det = np.outer(g.det, g.det)
    x = y[:, :, 0].ravel()
    steps = [g.layer(row) for row in s.LAYERS]

    def split(v):
        return ((det @ v.reshape(-1, 5, 1)) * hole[:, None, None]).ravel()

    def prob(v):
        return float(np.vdot(v, v).real)

    values = []
    for j in range(4):
        t = split(x)
        p = prob(t)
        r = 1 - p
        donor = (x - t) / np.sqrt(r)
        assert prob(split(donor)) < 1e-22
        # Project the second guide on x after the difference port.
        kept = (x * np.vdot(x, donor) - r * donor) / (1 + r)
        assert prob(kept - split(kept)) < 1e-22
        q = prob(kept)
        trials = np.column_stack([x, donor, kept / np.sqrt(q)])
        rates = []
        visits = []
        for i in range(5):
            k = (j + i) % 4
            rates.append([prob(split(v)) for v in trials.T])
            fields = g.y @ abs(trials) ** 2
            odds = [
                np.sum(abs(trials - g.gates[link][0] @ trials) ** 2, axis=0) / 4
                for link in s.LAYERS[k]
            ]
            visits.append([fields.tolist(), *[o.tolist() for o in odds]])
            trials = steps[k] @ trials
        values.append(dict(success=q, gap=rates, visits=visits))
        x = steps[j] @ x
    return values


def read():
    raw = Path(a.__file__).with_suffix(".json").read_bytes()
    source = json.loads(raw)
    chart = s.wiring(False)
    assert all(source[k] == v for k, v in chart.items())
    n = panel(*c.mobile.lift()[:2])
    keep = c.basis()[-1][:2]
    p = panel(*c.lift(np.column_stack([x for _, _, x in keep])))
    return dict(
        **chart,
        companion=source["companion"],
        cuts_sha256=sha256(raw).hexdigest(),
        N=n,
        P=p,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
