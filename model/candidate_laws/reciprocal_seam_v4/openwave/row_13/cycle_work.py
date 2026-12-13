"""Can sign changes alone predict the electric work on the 8,000-count flight?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import diags

from . import late_cost as flight
from . import protected_split as p
from .joint_rates import replay


def read(mounted=False):
    raw = Path(flight.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    chart = p.e.m.route(12, mounted)
    assert all(ref[k] == v for k, v in chart.items())
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert ref["column"] == 6 and ref["stop_count"] == 8000
    data, launch = p.layout()
    cuts = data[3]
    square = (cuts**2).sum(1)
    assert max(square) == 244
    prices = tuple(p.costs(data))
    step = p.advance(data)
    a = p.prepare(data, launch, prices)[0]
    c = flight.f.fourth_frame(data, flight.f.filter_frame(data, a))
    v = c[:, 5:6].copy()
    cash = diags(np.repeat(square, 5) / 108)
    signs = [
        (h - cash) / (2 * p.G * len(layer))
        for h, layer in zip(prices, p.LAYERS, strict=True)
    ]

    def odd(j):
        return float(np.vdot(v, signs[j] @ v).real)

    def terminal():
        return [
            float(np.sum(abs(v.reshape(len(cuts), 5)) ** 2, axis=1) @ square / 244),
            odd(0),
        ]

    end = [terminal()]
    bank = []
    for _ in range(100):
        rates = np.zeros((4, 2))
        for _ in range(20):
            for j in range(4):
                rates[j, 0] += odd(j) / 20
                step(v, j)
                rates[j, 1] += odd(j) / 20
        bank.append(rates)
        end.append(terminal())
    assert abs(np.vdot(v, v) - 1) < 1e-10
    unit = 10**11
    return dict(
        **chart,
        manifest=ref["manifest"],
        flight_sha256=sha256(raw).hexdigest(),
        unit=unit,
        column=6,
        block_sweeps=20,
        signs=np.rint(unit * np.array(bank)).astype(int).tolist(),
        ends=np.rint(unit * np.array(end)).astype(int).tolist(),
    )


verify = replay("signs", "ends")

if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
