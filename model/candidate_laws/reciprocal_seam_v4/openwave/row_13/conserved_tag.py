"""Compare a conserved one-sweep return with neutral gaps at any clock origin."""

import json
from pathlib import Path

import numpy as np

from . import protected_split as p
from .joint_rates import replay

PHASE = 1.8
UNIT = 10**8


def bank(v, step):
    x = v.astype(complex, copy=True)
    for n in range(4):
        step(x, n)
    z = np.exp(1j * PHASE) * (v.conj().T @ x)
    effect = (2 * np.eye(6) + z + z.conj().T) / 4
    return np.rint(p.measure(effect[None])[0] * UNIT).astype(int).tolist()


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    ref = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())
    assert all(ref[k] == val for k, val in chart.items())
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    data, launch = p.layout()
    frame, single, low, probability = p.prepare(data, launch)
    np.testing.assert_allclose(low, ref["low"], atol=1e-9, rtol=0)
    assert probability > 0.688
    step = p.advance(data)
    return dict(
        **chart,
        manifest=ref["manifest"],
        phase=PHASE,
        unit=UNIT,
        prepared=bank(frame, step),
        unfiltered=bank(single, step),
        projected=bank(launch, step),
    )


verify = replay("prepared", "unfiltered", "projected")

if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
