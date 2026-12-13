"""Switch work and stationary prices after opposite reversible phases on one cut."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import nine_meter as n
from ..row_13 import nine_release, nine_split

THETA = np.pi / 24
BINS = [-6, -3, -2, 0, 1, 2]


def odd(g, x, k):
    return (abs(x - g.gates[k][0] @ x) ** 2).sum(0) / 4


def local(g, x):
    f = g.data[-1]
    p = (abs(x.reshape(-1, 5, x.shape[1])) ** 2).sum(1)
    return np.column_stack(
        (p.T @ (f[:, 0] ** 2 / 9), p.T @ (f[:, 1] ** 2 / 36), odd(g, x, 2))
    )


def read(mounted=False):
    chart = n.s.wiring(mounted)
    source = Path(n.__file__).with_suffix(".json").read_bytes()
    split = Path(nine_split.__file__).with_suffix(".json").read_bytes()
    assert json.loads(split)["chart"] == chart
    assert all(json.loads(source)[k] == v for k, v in chart.items())
    g = n.s.Guide()
    launch = nine_release.launches()
    f = np.repeat(g.data[-1][:, 1], 5)
    assert np.unique(f).tolist() == BINS
    freq = np.array([(abs(launch[f == k]) ** 2).sum(0) for k in BINS])
    gates = [g.layer(layer) for layer in n.LAYERS]
    ask = nine_release.detector(g)
    pulses = []
    for sign in (0, 1, -1):
        x = np.exp(1j * sign * THETA * f)[:, None] * launch
        np.testing.assert_allclose(local(g, launch), local(g, x), atol=1e-12, rtol=0)
        switches = []
        for i, gate in enumerate(gates):
            x = gate @ x
            old = [odd(g, x, k) for k in n.LAYERS[i]]
            new = [odd(g, x, k) for k in n.LAYERS[(i + 1) % 4]]
            switches.append(n.record(np.vstack((old, new))))
        tags = ask(x)
        pulses.append(
            dict(
                sign=sign,
                switches=switches,
                final=n.record(local(g, x)),
                layout=tags["layout"][:2],
                triples=tags["triples"][:2],
            )
        )
    return dict(
        **chart,
        active=[list(layer) for layer in n.LAYERS],
        unit=n.s.UNIT,
        held_sha256=sha256(source).hexdigest(),
        split_sha256=sha256(split).hexdigest(),
        angle_denominator=24,
        initial=n.record(local(g, launch)),
        bins=BINS,
        field=n.record(freq),
        pulses=pulses,
    )


verify = n.s.replay("initial", "field", "pulses")

if __name__ == "__main__":
    n.s.p.e.cli(read, __file__, verify=verify)
