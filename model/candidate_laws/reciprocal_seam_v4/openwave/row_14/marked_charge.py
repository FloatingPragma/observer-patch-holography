"""Countercontrol. Copy just the local charge and vacancy after each mobile visit."""

from hashlib import sha256
from pathlib import Path

import numpy as np

from . import mobile_charge as m

s = m.s
STOPS = (0, 1, 4, 40, 400)


def launch(name):
    if name == "N":
        return m.mobile.lift()[:2]
    assert name == "P"
    return m.lift(np.column_stack([v for _, _, v in m.basis()[-1][:2]]))


def kernel(data, k):
    """One contact on layout probabilities once the input alternatives are marked."""
    w, stride, codes, cuts = data
    y = w.copy()
    y[:, [k, k + 1]] = w[:, [k + 1, k]]
    ix = np.searchsorted(codes, y @ stride)
    assert np.array_equal(w[ix], y)
    d = (cuts[:, k] ** 2 - cuts[ix, k] ** 2) / 216
    omega = np.hypot(s.G, d)
    hop = (s.G * np.sin(omega) / omega) ** 2
    assert np.array_equal(hop, hop[ix]) and 0.49 < min(hop) <= max(hop) < 0.51
    return ix, hop[:, None]


def scores(data, name):
    w, _, _, cuts = data
    q = np.diff(cuts, axis=1, prepend=-3 if name == "P" else 0) / 3
    assert np.array_equal(3 * q, np.asarray(m.mobile.m.Q)[w])
    dist = abs(np.arange(10) - np.where(w != 0)[1].reshape(-1, 9)[:, 4:5])
    return np.stack([(q * (dist == j)).sum(1) for j in range(6)])


def measured(data, start, name):
    meter = scores(data, name)
    gates = [kernel(data, k) for k in range(9)]
    x = start.reshape(-1, 2) @ s.probes()
    first = m.Positive(data).layer(s.LAYERS[0])
    rows = []
    for t in range(STOPS[-1] + 1):
        if t <= 1:
            if t:
                x = first @ x
            prob = (abs(x.reshape(-1, 5, 4)) ** 2).sum(1)
        else:
            for k in s.LAYERS[(t - 1) % 4]:
                ix, hop = gates[k]
                prob = prob + hop * (prob[ix] - prob)
        if t in STOPS:
            assert min(prob.ravel()) >= 0 and max(abs(prob.sum(0) - 1)) < 1e-10
            rows.append(dict(count=t, shells=m.nanounits(meter @ prob)))
    return dict(
        uniform=m.nanounits(meter.mean(1)),
        records=rows,
    )


def read(mounted=False):
    path = m.mobile.m.route(12, mounted)
    chart = s.wiring(mounted)
    assert path["holders"][2:] == chart["holders"]
    return dict(
        **chart,
        companion=path["holders"][1],
        parked_priority=path["priorities"][1],
        reference_sha256=sha256(
            Path(m.__file__).with_suffix(".json").read_bytes()
        ).hexdigest(),
        unit=s.UNIT,
        **{name: measured(*launch(name), name) for name in ("N", "P")},
    )


verify = s.replay("N", "P")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
