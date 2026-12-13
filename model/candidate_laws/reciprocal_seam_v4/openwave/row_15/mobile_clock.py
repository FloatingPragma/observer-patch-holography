"""Compare four relative phases using one parked holder and one final contact."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_14 import mobile_charge as m

s = m.s
motion = m.mobile.m
STOPS = (0, 1, 4, 9)
MOBILE = Path(m.__file__).with_suffix(".json")
HELD = Path(__file__).with_name("nine_internal.json")


def launches(data):
    """Place the parked U or L and the same two mobile lines on eleven holders."""
    n, x, _ = m.mobile.lift()
    keep = m.basis()[-1][:2]
    p, y = m.lift(np.column_stack([v for _, _, v in keep]))
    w, _, _, cuts = data
    v = np.zeros((len(w), 5, 4), complex)
    for label, sub, cols, start in [(4, n, x, 0), (5, p, y, 2)]:
        use = w[:, 0] == label
        assert np.array_equal(w[use, 1:], sub[0])
        assert np.array_equal(cuts[use, 1:], sub[-1])
        v[use, :, start : start + 2] = cols
    return v


def read(mounted=False):
    guide = motion.route(11, mounted)
    assert guide["layers"][0] == [7, 3, 0]
    held = [tuple(i for i in row if i) for row in guide["layers"]]
    assert tuple(tuple(i - 1 for i in row) for row in held) == s.LAYERS
    chart = s.wiring(mounted)
    raw = MOBILE.read_bytes()
    prior = json.loads(raw)
    assert all(prior[k] == v for k, v in chart.items())
    assert guide["holders"] == [prior["companion"], *chart["holders"]]
    data = motion.sector(11)[0]
    w, _, _, cuts = data
    x = launches(data)
    signs = s.p.e.projection()[0]
    turns = [(np.eye(5) + r - 1j * (np.eye(5) - r)) / 2 for r in signs]
    gates = [motion.gate(k, data, turns) for k in range(10)]
    drift = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    is_lower = w[:, 0] == 5

    def step(v, layer):
        v *= drift
        for i in layer:
            gates[i](v)

    def observe(v):
        u = v[is_lower].reshape(-1, 4)
        return u.conj().T @ u

    records = []
    for t in range(STOPS[-1] + 1):
        if t in STOPS:
            reference = x.copy()
            step(reference, held[0])
            parked = observe(reference)
            y = x.copy()
            step(y, guide["layers"][0])
            joined = observe(y)
            if t == 0:
                # Choose phase zero on separate copies using the local maximum.
                origins = np.exp(-1j * np.angle(joined[:2, 2:]))
            probes = np.zeros((4, 16), complex)
            for a in range(2):
                for b in range(2):
                    k = 4 * (2 * a + b)
                    probes[a, k : k + 4] = 1
                    probes[2 + b, k : k + 4] = origins[a, b] * np.array(
                        [1, -1, 1j, -1j]
                    )
            probes /= np.sqrt(2)

            def rates(e):
                return m.nanounits(
                    np.diag(probes.conj().T @ e @ probes).real.reshape(2, 2, 4)
                )

            # Orthogonal N/P labels copied before opening remove the cross terms.
            copied = joined.copy()
            copied[:2, 2:] = 0
            copied[2:, :2] = 0
            records.append(
                dict(
                    sweeps=t,
                    lower=rates(joined),
                    copied=rates(copied),
                    held=rates(parked),
                    pure=m.nanounits(joined.diagonal().real),
                )
            )
        if t < STOPS[-1]:
            for layer in held:
                step(x, layer)
    return dict(
        **guide,
        manifest=chart["manifest"],
        unit=s.UNIT,
        source_sha256=sha256(raw).hexdigest(),
        held_sha256=sha256(HELD.read_bytes()).hexdigest(),
        records=records,
    )


verify = s.replay("records")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
