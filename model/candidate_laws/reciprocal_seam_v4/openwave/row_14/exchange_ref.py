"""Compare a signed nine with its own centred branch on the same clock."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..row_13 import escape as e
from ..row_13.joint_rates import replay
from ..row_13.work import swap

UNIT = 10**10
PROBES = np.array([*np.eye(3), *[np.array([1, z, 0]) / np.sqrt(2) for z in (1j, -1j)]])


def initial(fixed):
    data, spaces, ids = e.m.sector(12)
    signed = e.setup(data, spaces, ids)[0]
    words, stride, codes, cuts = data
    weak = words[:, [2, 5, 8]] >= 4
    centres = weak.all(axis=1)
    ends = ~weak.any(axis=1)
    if fixed:
        keep = (words[:, 0] == 0) & (words[:, 11] == 0) & (words[:, 10] >= 4)
        data = words[keep], stride, codes[keep], cuts[keep]
        signed, centres, ends = signed[keep], centres[keep], ends[keep]
    frames = dict(spread=signed, centre=signed * centres[:, None, None] * np.sqrt(27))
    if not fixed:
        frames["ends"] = signed * ends[:, None, None] * np.sqrt(27 / 8)
    return data, frames


def observe(data, v, launch, layers):
    w, _, _, cuts = data
    flat = v.reshape(-1, 6)
    z = launch.reshape(-1, 6).conj().T @ flat
    weights = np.repeat((cuts**2).sum(1), 5)
    electric = flat.conj().T @ (weights[:, None] * flat) / 244
    effects = [electric, z.conj().T @ z]
    colours = e.m.colour()
    for layer in layers:
        total = 0
        for k in layer:
            odd = (v - swap(w, v, k, colours)).reshape(-1, 6) / 2
            total += odd.conj().T @ odd
        effects.append(total / len(layer))
    p = np.kron(np.eye(2), PROBES)
    bank = np.einsum("pi,aij,pj->pa", p.conj(), np.stack(effects), p).real
    return np.rint(UNIT * bank).astype(int).tolist()


def run(layers, fixed):
    data, frames = initial(fixed)
    if fixed:
        layers = [[k for k in layer if 0 < k < 9] for layer in layers]
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in e.m.colour()]
    gates = {k: e.m.gate(k, data, turns) for layer in layers for k in layer}
    phase = np.exp(-1j * (data[3] ** 2).sum(1) / 108)[:, None, None]
    rows = {}
    for name, start in frames.items():
        v = start.copy()
        readings = [observe(data, v, frames["spread"], layers[:1])]
        if name != "ends":
            for count, layer in enumerate(layers, 1):
                v *= phase
                for k in layer:
                    gates[k](v)
                if count in (1, 4):
                    readings.append(
                        observe(
                            data, v, frames["spread"], layers[: 2 if count == 1 else 1]
                        )
                    )
        rows[name] = readings
    return rows


def read(mounted=False):
    raw = Path(e.__file__).with_suffix(".json").read_bytes()
    source = json.loads(raw)
    chart = e.m.route(12, mounted)
    assert all(source[k] == val for k, val in chart.items())
    assert source["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    return dict(
        **chart,
        manifest=source["manifest"],
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        stops=[0, 1, 4],
        columns=["electric", "all_six_return", "odd_A", "odd_B_at_one"],
        probes=["A", "B", "C", "A+iB", "A-iB"],
        mobile=run(chart["layers"], False),
        parked=run(chart["layers"], True),
    )


verify = replay("mobile", "parked")

if __name__ == "__main__":
    e.cli(read, __file__, verify=verify)
