"""One fixed coherent conversion, followed by free propagation to observer 0."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .....coupled import joint_structure as js
from .....electric import CHARGE_THIRDS, swap_term
from ...light_area.collective import pilot
from .. import read as ball

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[3] / "particles/observer_census/free_modes/photon/readings.json"


@cache
def phases():
    """The simultaneous antipodal generator preserves the weak charge."""
    ports, opposite = js.turns()
    i, j = 1, opposite[1]
    assert j == 2
    p, q = ports[i]
    a, b = ports[j]
    assert js.direct_sum(p + a, -q - b) == js.zero_flux(js.direct_sum(p + a, -q - b))
    assert p * a == a * p and q * b == b * q
    v = js.pulse(ports[i], 30) * js.pulse(ports[j], 30)
    eig = {1: [-js.PHI, 1, 0, 0, 0], 2: [1, js.PHI, 0, 0, 0], 5: [0, 0, 0, 0, 1]}
    signs = {1: -1, 2: 1, 5: -1}
    for label, vector in eig.items():
        column = js.matrix([[value] for value in vector])
        assert v * column == (column if signs[label] == 1 else -column)
    return signs


def convert(g, h, orientation, flux, pulse=True):
    """Retain a,b amplitudes at each actual final (j,w,flux), without a probe read."""
    ops = ball.analyser(h)
    prepared = g @ ball.frame(g, ops, orientation * ball.Z)
    joint = np.kron(prepared, [1, 0]) @ ball.exchange(h).T
    # The analyser basis change maps the two X eigenvectors to the two
    # colour eigenvectors of V. Both carry +1. No branch is selected.
    tensor = joint.reshape(2, 2, 2)
    amplitudes = {
        (1, 5, flux): (tensor[:, :, 0] + tensor[:, :, 1]) / sqrt(2),
        (2, 5, flux): (tensor[:, :, 0] - tensor[:, :, 1]) / sqrt(2),
    }
    for stage in range(2):
        updated = defaultdict(lambda: np.zeros((2, 2), complex))
        for (left, right, f), matrix in amplitudes.items():
            factor = phases()[left] if stage and pulse else 1
            m = swap_term(left, right, f)
            assert m.collar is None
            updated[left, right, f] += factor * matrix / sqrt(2)
            updated[m.left, m.right, m.flux] += (
                1j * factor * m.amplitude * matrix / sqrt(2)
            )
        amplitudes = updated
    return amplitudes


def panel(root):
    src = ball.path(None)
    parent = ball.HERE / "record.json"
    old = json.loads(parent.read_bytes())
    assert all(old[key] == value for key, value in src.items())
    _, cols, n, _, _, _, graph, _, _ = pilot.geometry(root)
    k, a, b, j = src["sites"]
    w = src["reserve"][2]
    assert graph.has_edge(j, w) and j < w and k < a and b < a
    extra = next(v for v in graph[a] if v not in (k, b))
    assert a < extra
    initial = {(x, y): f for x, y, f in src["fields"]}
    assert initial[j, w] == 3
    listen = [(k, a), (b, a), (a, extra)]
    assert {i for e in listen for i in e}.isdisjoint((j, w))
    # Propagate the complete local initial fields and a parked reference.
    histories = {}
    for shift in (0, -4):
        x = initial.copy()
        x[j, w] += shift
        histories[shift] = [x, *pilot.direct(cols, n, x, 2)]
    signals = [
        [str(m.get(e, 0) - blank.get(e, 0)) for e in listen]
        for m, blank in zip(histories[-4], histories[0], strict=True)
    ]
    assert signals[0] == ["0"] * 3
    # The catalogue is a separate launch. Check its pinned local copy.
    other = json.loads(SOURCE.read_bytes())
    assert other["manifest_sha256"] == src["manifests"][other["run"]]
    assert other["release"] == src["release"]
    return dict(
        **src,
        parent_sha256=sha256(parent.read_bytes()).hexdigest(),
        catalogue_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        source=[j, w],
        listeners=list(map(list, listen)),
        pulse_minus_blank=signals,
    )


def trial(h, orientation, receiver):
    g = ball.opening(pi / 3)
    x = ball.signs(ball.marginal(g))
    record = {}
    for arm in ("pulse", "omit_V", "stopped"):
        amplitudes = convert(g, h, orientation, 3, pulse=arm != "omit_V")
        # Index 0 is a blank at the remote meter, 1 is the pulse.
        joint = np.zeros((2, 2, 2), complex)
        sent = 0.0
        for (left, right, f), m in amplitudes.items():
            shift = f - 3
            assert shift == CHARGE_THIRDS[left] - 1 == -3 - CHARGE_THIRDS[right]
            assert shift in (0, -4)
            hit = int(shift == -4)
            sent += hit * float(np.vdot(m, m).real)
            joint[hit if arm != "stopped" else 0] += ball.marginal(m)
        np.testing.assert_allclose(
            joint.sum(axis=0), ball.marginal(g), atol=1e-12, rtol=0
        )
        matrix = joint.diagonal(axis1=1, axis2=2).real
        result = dict(
            emitted=ball.rounded(sent),
            received_Z=[ball.vector(row) for row in matrix],
            mean_increment=ball.rounded(float(receiver) * matrix[1].sum()),
        )
        if arm == "pulse":
            result["steps"] = [
                ball.rounded(ball.optical(x, ball.signs(m / m.trace()))) for m in joint
            ]
        record[arm] = result
    return dict(axis="+Z" if orientation == 1 else "-Z", **record)


def record(root=None):
    src = panel(root)
    first = Q(src["pulse_minus_blank"][1][0])
    return dict(
        **src,
        opening="pi/3",
        turns=[1, 2],
        visits=[
            dict(angle=f"pi/{d}", trials=[trial(pi / d, u, first) for u in (1, -1)])
            for d in (3, 5)
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
