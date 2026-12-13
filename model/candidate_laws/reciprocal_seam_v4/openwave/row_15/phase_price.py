"""Two calibrated quadratures for each complete return of the signed ten."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import free_beat as f

UNIT = 10**7
SOURCE = Path(f.__file__).with_suffix(".json")


def record(blocks):
    raw = SOURCE.read_bytes()
    old = json.loads(raw)
    z = np.asarray(blocks)
    assert z.shape == (21, 22, 22)
    np.testing.assert_allclose(z[0], np.eye(22), rtol=0, atol=1e-14)
    # Reference column i, free column j. Retain every terminal result of
    # the output arm. Construct its plus rates with all missed returns.
    ports = []
    for a in z[1:]:
        outside = 1 - (abs(a) ** 2).sum(0)
        assert min(outside) >= 0
        rows = []
        for phase in (1, -1j):
            plus = np.eye(22)[:, :, None] + phase * a[None, :, :]
            p = ((abs(plus) ** 2).sum(1) + outside) / 4
            rows.append(np.rint(UNIT * p).astype(int).tolist())
        ports.append(rows)
    return dict(
        release=old["release"],
        manifest_sha256=old["manifest_sha256"],
        free_beat_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        sweep_ports=ports,
    )


def read(mounted=False):
    chart = f.e.m.route(12, mounted)
    old = json.loads(SOURCE.read_bytes())
    assert old["manifest_sha256"] == f.e.m.source(mounted)[0]["manifest_sha256"]
    assert all(old[k] == v for k, v in chart.items())
    return record(list(f.propagate(mounted)))


if __name__ == "__main__":
    f.e.cli(read, __file__)
