"""One compact octet comparison and a local electric score on fresh releases."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_13 import intact
from . import fragment_shape as forms

# Weight in 1/500 units at each attainable sum of squares. Calibrated
# on both schedules at counts 48, 52, ..., 76. The fit excludes 44 and 80.
# fmt: off
POINTS = {1:-500, 2:-500, 4:-500, 5:-229, 8:140, 9:500, 10:343, 13:73,
          18:-149, 25:-500, 26:-500, 29:500, 36:-500, 37:-500, 40:283, 45:95}
# fmt: on


def read(mounted=False):
    e = intact.e
    raw = Path(intact.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = e.m.route(12, mounted)
    assert prior["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    assert all(prior[k] == v for k, v in chart.items())
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    launch, cost, _, _ = e.setup(data, spaces, ids)
    swaps, d = e.projection()
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    split = np.logical_or.reduce(
        [(w[:, j] == 0) & (w[:, j + 1] == 0) & (cuts[:, j] == 0) for j in (4, 5, 6)]
    )
    sites = np.nonzero(w == 1)[1].reshape(-1, 6)
    keep = (sites[:, 5] - sites[:, 0] <= 8) & (sites[:, 3] - sites[:, 2] == 1)
    left, right = cuts[keep, 2], cuts[keep, 8]
    levels = left * left + right * right
    assert set(levels) == set(POINTS)
    score = np.array([POINTS[j] for j in levels]) / 500
    labels = ["pass", "score", "charge"]
    weights = np.stack([np.ones_like(score), score, (right - left) / 3])
    v = np.concatenate([launch, launch], axis=2)
    bank = {}
    for t in range(1, 81):
        v *= phase
        for edge in chart["layers"][(t - 1) % 4]:
            gates[edge](v)
        v[split, :, 6:] = 0
        if t < 44 or t % 4:
            continue
        full = v[keep]
        octet = full - d[None, :, None] * (d @ full)[:, None, :]
        bank[str(t)] = {}
        for mode, x in zip(
            ("free", "monitored"), np.split(octet, 2, axis=2), strict=True
        ):
            probs = x.conj().transpose(0, 2, 1) @ x
            measures = (weights @ probs.reshape(len(probs), -1)).reshape(3, 6, 6)
            bank[str(t)][mode] = {
                name: forms.measure(mat)
                for name, mat in zip(labels, measures, strict=True)
            }
            if 48 <= t <= 76:
                original = prior["series"][str(t)]["bounds"][
                    "compact" if mode == "free" else "quiet_compact"
                ]
                np.testing.assert_allclose(
                    intact.ends(measures[0]), original, atol=2e-12, rtol=0
                )
    return dict(
        manifest=prior["manifest"],
        intact_sha256=sha256(raw).hexdigest(),
        holders=chart["holders"],
        unit=forms.UNIT,
        points={str(k): v for k, v in POINTS.items()},
        means=bank,
    )


if __name__ == "__main__":
    intact.e.cli(read, __file__)
