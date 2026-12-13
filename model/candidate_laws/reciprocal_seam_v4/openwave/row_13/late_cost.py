"""Does the low release keep its cumulative price advantage over free fragments?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import double_port as d
from . import filtered_split as f
from . import protected_split as p
from .joint_rates import replay


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    source = Path(d.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(source)
    assert all(ref[k] == v for k, v in chart.items())
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert ref["unit"] == p.UNIT and ref["phase"] == f.ANGLE
    data, launch = p.layout()
    step = p.advance(data)
    prices = tuple(p.costs(data))
    a = p.prepare(data, launch, prices)[0]
    c = f.fourth_frame(data, f.filter_frame(data, a))
    v = c[:, 5:6].copy()
    # Four terminal settings. Sample one sweep uniformly within each bank.
    parts = np.zeros((100, 4))
    for row in parts:
        for _ in range(20):
            for j, h in enumerate(prices):
                row[j] += np.vdot(v, h @ v).real / 20
                step(v, j)
    assert abs(np.vdot(v, v) - 1) < 1e-10
    # Repeat the actual phase and two-minus experiments at this last stop.
    origin = v.copy()
    for j in range(4):
        step(v, j)
    z = np.exp(1j * f.ANGLE) * np.vdot(origin, v)
    diff = origin - 2 * np.exp(1j * f.ANGLE) * v
    for j in range(4):
        step(v, j)
    diff += np.exp(2j * f.ANGLE) * v
    joint = np.vdot(diff, diff).real / 16
    return dict(
        **chart,
        manifest=ref["manifest"],
        source_sha256=sha256(source).hexdigest(),
        unit=p.UNIT,
        column=6,
        block_sweeps=20,
        stop_count=8000,
        means=np.rint(parts * (p.UNIT / 32)).astype(int).tolist(),
        final=np.rint(p.UNIT * np.array([(1 + z.real) / 2, (1 + z.imag) / 2, joint]))
        .astype(int)
        .tolist(),
    )


verify = replay("means", "final")

if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
