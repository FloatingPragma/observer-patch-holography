"""A terminal charge comparison and its modular readout on the same launches."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import matched_return as m

c = m.c
PHASES = (1, -1, -1j, 1j)


def calibration(old, key):
    """Use only separate held-link settings from charged_ports."""
    p = old[key]
    n = np.array(p["opening"]) / old["unit"]
    rates = np.array([row["signs"] for row in p["lines"]]) / old["unit"]
    others = 2 * rates[:, 0, 0].sum(-1) - n
    diff = rates[..., 0] - rates[..., 1]
    z = diff[:, :, 0] + 1j * diff[:, :, 1]
    return n, others.mean(0), z


def cancelling(z):
    a, b = z[:, 1].sum(1)
    return np.array([b, -a]) / np.linalg.norm([a, b])


def measure(g, y, flag):
    """Columns x, t1, t2, cancelling. Every setting retains all misses."""
    w = g.data[0]
    read = []
    for t in y.T[1:]:
        columns = (y[:, 0, None] + t[:, None] * PHASES) / np.sqrt(2)
        assert np.max(abs(np.linalg.norm(columns, axis=0) - 1)) < 1e-10
        freq = []
        for i, j in [(5, 4), (4, 5)]:
            keep = np.repeat((w[:, 8] == i) & (w[:, 9] == j), 5)
            freq.append(
                [
                    np.sum(abs(columns[mask & keep]) ** 2, axis=0)
                    for mask in (flag, ~flag)
                ]
            )
        read.append(freq)
    return c.a.record(read)


def read(mounted=False):
    chart, q, chosen = c.inputs(mounted)
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    sha = sha256(raw).hexdigest()
    old = json.loads(raw)
    other = Path(m.__file__).with_suffix(".json").read_bytes()
    assert json.loads(other)["charged_ports_sha256"] == sha
    assert all(old[k] == v for k, v in chart.items())
    v = cancelling(calibration(old, "positive")[2])
    g = m.s.Guide()
    n, u = c.sweep(g, 4)
    p, w = c.sweep(g, 5)
    lines = np.zeros((len(n), 4), complex)
    lines[n, 0], ref = c.line(u, q)
    swap = g.gates[8][0] @ lines[:, 0]
    for i, t in enumerate(chosen):
        y, _ = c.line(w / ref, t - q)
        lines[p, i + 1] = y * np.exp(-1j * np.angle(np.vdot(swap[p], y)))
    lines[:, 3] = lines[:, 1:3] @ v
    apply, (_, native, conditioned) = m.visits(g)
    output = {}
    for key, gate in (("held", None), ("restored", native), ("changed", conditioned)):
        y = apply(lines, gate)
        output[key] = {
            name: measure(g, y, np.repeat(g.data[0][:, 7] == tag, 5))
            for name, tag in (("positive", 1), ("upper", 4))
        }
    return dict(
        **chart,
        charged_ports_sha256=sha,
        matched_return_sha256=sha256(other).hexdigest(),
        counts=4,
        unit=c.a.UNIT,
        targets=[*old["targets"], "cancelling"],
        measurements=output,
    )


verify = m.s.replay("measurements")
if __name__ == "__main__":
    m.s.p.e.cli(read, __file__, verify=verify)
