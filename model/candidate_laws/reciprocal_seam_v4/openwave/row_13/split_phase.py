"""Transfer two frozen phase scores to a recorded determinant separation."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import escape as e, phase_witness as scores, rank_gap as gap

UNIT = 10**11


def launches():
    for i in range(6):
        yield np.eye(6)[i]
    for i in range(6):
        for j in range(i + 1, 6):
            for z in (1, 1j):
                yield (np.eye(6)[i] + z * np.eye(6)[j]) / np.sqrt(2)


def bank(a):
    return [int(np.rint(UNIT * (x.conj() @ a @ x).real)) for x in launches()]


def measure(mounted, chart):
    data, _, _ = e.m.sector(12)
    w, _, _, cuts = data
    _, w0, source, _, _, d, _ = next(e.stops(mounted, "release", (20,)))
    np.testing.assert_array_equal(w, w0)
    high = gap.masks(w)["balanced_vacancy"] & ((cuts**2).sum(1) > 12)
    assert high.sum() == 9324
    x = d @ source[high]
    base = x.conj().T @ x
    v = np.zeros_like(source)
    v[high] = d[None, :, None] * x[:, None, :]
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * (cuts**2).sum(1) / 108)[:, None, None]
    arms = []
    for _ in range(20):
        for layer in chart["layers"]:
            v *= phase
            for k in layer:
                gates[k](v)
        h = x.conj().T @ (d @ v[high])
        arms.extend([bank((base + z * h) / 2) for z in (1, -1j)])
    return bank(base), arms


def read(mounted=False):
    chart = e.m.route(12, mounted)
    raw = Path(scores.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    assert data["manifest_sha256"] == e.m.source(mounted)[0]["manifest_sha256"]
    baseline, arms = measure(mounted, chart)
    return dict(
        manifest=data["manifest_sha256"],
        **chart,
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        higher=baseline,
        plus=arms,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
