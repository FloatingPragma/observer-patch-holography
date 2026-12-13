"""Can two different costs give identical readings at every bypass phase?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh

from ..row_13 import filtered_split as f
from ..row_13 import protected_split as p
from ..row_13.joint_rates import replay


def encode(x):
    return np.rint(p.UNIT * x).astype(np.int64).tolist()


def delayed(step, launch):
    """Prepare an independent control directly from the uniform launch."""
    weights = np.sin(np.pi * np.arange(1, 12) / 12)
    x = launch.astype(complex)
    raw = np.zeros_like(x)
    for t, a in enumerate(weights / weights.sum()):
        raw += a * np.exp(1j * f.ANGLE * t) * x
        if t < 10:
            for j in range(4):
                step(x, j)
    return f.polar(raw), encode(p.measure((raw.conj().T @ raw)[None])[0])


def port(z):
    return (2 * np.eye(6) + z + z.conj().T) / 4


def bank(step, prices, frame):
    v = frame.copy()
    clock = cost = adj = 0
    for j, h in enumerate(prices):
        cost += v.conj().T @ (h @ v)
        clock += np.exp(1j * j * f.ANGLE / 4) * v / 4
        before = v.copy()
        step(v, j)
        adj += np.exp(1j * f.ANGLE / 4) * (before.conj().T @ v) / 4
    z = np.exp(1j * f.ANGLE) * (frame.conj().T @ v)
    effects = dict(
        real=port(z),
        imag=port(-1j * z),
        visited=cost / 32,
        adjacent=port(adj),
        clock=clock.conj().T @ clock,
    )
    return dict(
        zip(effects, encode(p.measure(np.stack(list(effects.values())))), strict=True)
    )


def late(step, prices, frame):
    """Use only the sixth input, over 140 sweeps without intermediate reads."""
    v = frame[:, 5:6].copy()
    for k in range(139 * 4):
        step(v, k)
    first = v.copy()
    price = []
    for j, h in enumerate(prices):
        price.append(np.vdot(v, h @ v).real)
        step(v, j)
    z = np.exp(1j * f.ANGLE) * np.vdot(first, v)
    return dict(
        start=556,
        parts=encode(np.array(price) / 32),
        real=encode((1 + z.real) / 2),
        imag=encode((1 + z.imag) / 2),
    )


def separate():
    """A feasible price on independent fragments. No optimality required."""
    a = []
    for n, start in ((7, 0), (5, 7)):
        h = p.half(n, start)[1]
        _, x = eigsh(h, k=1, which="SA", v0=np.ones(h.shape[0]), tol=1e-9)
        a.append(np.vdot(x, h @ x).real / np.vdot(x, x).real)
    return encode(np.array(a) / 32)


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    source = Path(f.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(source)
    initial = Path(p.__file__).with_suffix(".json").read_bytes()
    assert sha256(initial).hexdigest() == ref["protected_sha256"]
    assert all(json.loads(initial)[k] == v for k, v in chart.items())
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, p.LAYERS))
    data, launch = p.layout()
    step = p.advance(data)
    prices = tuple(p.costs(data))
    a = p.prepare(data, launch, prices)[0]
    c = f.fourth_frame(data, f.filter_frame(data, a))
    control, success = delayed(step, launch)
    return dict(
        **chart,
        manifest=ref["manifest"],
        source_sha256=sha256(source).hexdigest(),
        unit=p.UNIT,
        angle=f.ANGLE,
        success=success,
        fourth=bank(step, prices, c),
        control=bank(step, prices, control),
        late=late(step, prices, c),
        separate=separate(),
        rest_energy=None,
    )


verify = replay("success", "fourth", "control", "late", "separate")

if __name__ == "__main__":
    p.e.cli(read, __file__, verify=verify)
