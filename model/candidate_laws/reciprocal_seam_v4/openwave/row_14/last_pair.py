"""One unfiltered terminal question for three positive and sixteen split inputs."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import relative_pulse as p

TIMES = (12, 24, 52, 64)
UNIT = 10**10


def bank(columns):
    """Sharp basis, then all pairs with phases 1 and i, per original attempt."""
    h = columns.conj().T @ columns
    values = h.diagonal().real.tolist()
    for i, j in combinations(range(len(h)), 2):
        base = (h[i, i].real + h[j, j].real) / 2
        values.extend([base + h[i, j].real, base - h[i, j].imag])
    return np.rint(np.array(values) * UNIT).astype(int).tolist()


def read(mounted=False):
    raw = Path(p.r.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = p.e.m.route(12, mounted)
    manifest = p.e.m.source(mounted)[0]["manifest_sha256"]
    assert prior["manifest"] == manifest and all(
        prior[k] == v for k, v in chart.items()
    )
    data, spaces, ids = p.e.m.sector(12)
    words = data[0]
    floor = np.flatnonzero(p.e.setup(data, spaces, ids)[3])
    assert len(floor) == 16
    last = np.sort(words[:, -2:], axis=1)
    passed = np.flatnonzero((last == [0, 5]).all(axis=1))
    np.testing.assert_array_equal(passed, np.sort(p.r.a.layouts(data, 1).ravel()))
    run = p.advance(data, chart["layers"])
    rays = {t: [] for t in TIMES}
    for batch in np.array_split(floor, 4):
        x = np.zeros((len(words), 5, 4), complex)
        x[batch, :, np.arange(4)] = p.e.projection()[1]
        before = 0
        for t in TIMES:
            run(x, t - before)
            before = t
            rays[t].append(x[passed].reshape(-1, 4))
    return dict(
        manifest=manifest,
        **chart,
        relative_profile_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        split_words=words[floor].tolist(),
        split={str(t): bank(np.concatenate(rays[t], axis=1)) for t in TIMES},
        positive={k: v["unfiltered"]["pass_rate"] for k, v in prior["series"].items()},
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
