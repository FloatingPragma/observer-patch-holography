"""Signed response from sharp first arrivals and a single later charge tally."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from . import mixed_scale as m

STOP = 30
RAMP = 45
EPS = 1e-13


def layout(chart, n):
    s, order = m.sector(chart, np.zeros(n - 1, dtype=int))
    layers = [order[list(group)].tolist() for group in s.layers]
    times = []
    for i in range(1, 3 * n + 1):
        if len(times) in layers[(i - 1) % 3]:
            times.append(i)
    assert len(times) == n - 1
    return layers, times


def pulse(chart, u, altered=False, neutral=False):
    s, order = m.sector(chart, u, neutral=neutral)
    at = np.array(
        [m.GUIDE.index(s.owners[w.index(4 if neutral else 5)]) for w in s.words]
    )
    if altered:
        # Diagnostic rival. Use the complete signed writings, not measured gaps.
        w = np.zeros(len(u), int)
        w[:3] = [1, -2, 1]
        linear = -4 * w * (2 * w.cumsum() - w - w.sum())
        fields = np.asarray(s.fluxes)[:, np.argsort(order)]
        s.electric = s.electric + ((fields @ w) ** 2 + fields @ linear) / 2592
    return s, np.argsort(at)


def first(chart, u, times, altered=False, neutral=False):
    s, ix = pulse(chart, u, altered, neutral)
    p = []
    for j, t in enumerate(times, 1):
        assert abs(s.evolve(t - 1)[ix[j]]) < 1e-13
        p.append(float(abs(s.evolve(t)[ix[j]]) ** 2))
    assert min(p) > 0.0004
    return p


def late(chart, u, altered):
    s, ix = pulse(chart, u, altered)
    return abs(s.evolve(STOP)[ix]) ** 2


def ratios(p):
    return np.asarray(p) / np.r_[1.0, p[:-1]]


def square(tau, g):
    # h is the signed price difference divided by eight.
    def residual(h2):
        return g * g * np.sinc(np.sqrt(g * g + 16 * h2) / np.pi) ** 2 - tau

    if residual(0) < 1e-14:
        # Clip a small overrun from the first-arrival precision budget.
        if residual(0) < -1.2e-9:
            raise ValueError("Transfer exceeds the calibrated maximum")
        return 0.0
    return brentq(residual, 0, 1 / 64, xtol=1e-18)


def settings(size):
    one = np.ones(size, int)
    return [
        0 * one,
        one,
        -one,
        *[v + sign * one for v in np.eye(size, dtype=int)[:-1] for sign in (1, -1)],
    ]


def invert(neutral, fronts):
    g = np.arcsin(np.sqrt(ratios(neutral)))
    table = np.array(
        [[square(t, r) for t, r in zip(ratios(row), g, strict=True)] for row in fronts]
    )
    z = np.sqrt((table[1] + table[2]) / 2 - table[0])
    if np.min(z) < 0.009:
        raise ValueError("Need a resolved reference on every cut")
    offset = (table[1] - table[2]) / (4 * z)
    cols = (table[3::2] - table[4::2]) / (4 * z) - offset
    return g, offset, np.vstack([cols, z - cols.sum(axis=0)]).T


def possible(g, h, layers, t):
    # One candidate per orientation of the unknown gradients.
    bias = 4 * h
    w = np.hypot(g, bias)
    right = 1j * np.sinc(w / np.pi)
    d = np.c_[np.zeros(len(h)), 8 * np.cumsum(h, axis=1)]
    phase = np.exp(-1j * d)
    blocks = np.exp(-1j * (g + (d[:, 1:] + d[:, :-1]) / 2))
    diag = blocks * (np.cos(w) + bias * right)
    other = blocks * (np.cos(w) - bias * right)
    swap = blocks * g * right
    v = np.zeros_like(d, dtype=complex)
    v[:, 0] = 1
    for tick in range(t):
        y = v * phase
        for j in layers[tick % 3]:
            y[:, j] = diag[:, j] * v[:, j] + swap[:, j] * v[:, j + 1]
            y[:, j + 1] = other[:, j] * v[:, j + 1] + swap[:, j] * v[:, j]
        v = y
    return abs(v) ** 2


def orient(g, offset, k, layers, home):
    signs = np.array(list(product((-1, 1), repeat=len(g))))
    values = possible(g, signs * (offset + k.sum(axis=1)), layers, RAMP)
    residual = abs(values[:, 0] - home)
    best, next_best = np.argsort(residual)[:2]
    if residual[best] > 0.00122 or residual[next_best] <= 0.00122:
        raise ValueError("Need exactly one orientation within the return budget")
    s = signs[best]
    return (
        offset * s,
        k * s[:, None],
        dict(
            orientations=len(signs),
            best=s.tolist(),
            rival=signs[next_best].tolist(),
            residual=float(residual[best]),
            rival_home=float(values[next_best, 0]),
            rival_error=float(residual[next_best]),
        ),
    )


def predict(g, h, layers):
    d = np.diag(np.r_[0, 8 * h.cumsum()])
    diff = np.diff(np.eye(len(d)), axis=0)
    mtx = np.eye(len(d))
    for edges in layers:
        b = diff[edges]
        mtx = expm(-1j * (d + b.T @ np.diag(g[edges]) @ b)) @ mtx
    a = np.linalg.matrix_power(mtx, STOP // len(layers))
    angles = np.sort((-np.angle(np.linalg.eigvals(mtx)) + 1) % (2 * np.pi) - 1)
    return abs(a[:, 0]) ** 2, angles


def run(chart, previous, layers, times, neutral, altered):
    size = len(times)
    training = settings(size)
    readings = [first(chart, u, times, altered) for u in training]
    g, offset, k = invert(neutral, readings)
    s, ix = pulse(chart, training[1], altered)
    home = float(abs(s.evolve(RAMP)[ix[0]]) ** 2)
    offset, k, orientation = orient(g, offset, k, layers, home)
    assert orientation["residual"] < 1e-10 and orientation["rival_error"] > 0.0036
    h = np.array(previous["neutral"])
    q = np.sqrt(2 / (size + 1)) * np.sin(
        np.outer(np.arange(1, size + 1), np.arccos(1 - h))
    )
    assert np.max(abs(q.T @ q - np.eye(size))) < 1e-12
    held = {}
    for name in ("broad", "middle", "fine"):
        wave = previous["panels"][name]
        v = np.add(wave["a"], wave["b"])
        samples = []
        spectra = []
        for sign in (1, -1):
            u = sign * v
            pred, angles = predict(g, offset + k @ u, layers)
            measured = late(chart, u, altered)
            assert max(abs(pred - measured)) < 1e-9
            if not altered:
                obs = wave["corners"][3 if sign == 1 else 0]
                assert max(abs(angles - obs["angles"])) < 1e-9
            samples.append(
                dict(sign=sign, forecast=pred.tolist(), observed=measured.tolist())
            )
            spectra.append(angles)
        price = (sum(spectra[0]) - sum(spectra[1])) / (48 * sum(v.cumsum()))
        assert abs(price - 1 / 108) < 1e-10
        held[name] = dict(
            u=v.tolist(),
            first=first(chart, v, times, altered),
            stops=samples,
            trace_price=float(price),
            scaled_price=float(108 * v @ k @ v / (v @ v)),
            lowest_sum=float(spectra[0][0] + spectra[1][0]),
        )
    assert min(k.sum(axis=1)) > 0.0092 and max(abs(offset)) < 1e-10
    assert np.max(abs(k)) < 0.011 and max(abs(g - np.pi / 4)) < 1e-10
    assert all(
        sum(abs(np.array(w["u"][:-1]) - w["u"][-1])) <= 12 for w in held.values()
    )
    return dict(
        first=readings,
        home=home,
        orientation=orientation,
        exchange=g.tolist(),
        offset=offset.tolist(),
        matrix=k.tolist(),
        scaled_modes=(108 * q.T @ k @ q).tolist(),
        held=held,
    )


def read(mounted=False):
    chart, graph = m.wiring(mounted)
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    previous = json.loads(raw)
    assert chart == previous["chart"]
    paths = [nx.shortest_path(graph, j, i) for i, j in m.EDGES]
    guides = {}
    for n in (6, 12):
        layers, times = layout(chart, n)
        neutral = first(chart, np.zeros(n - 1, int), times, neutral=True)
        data = previous["guides"][str(n)]
        guides[str(n)] = dict(
            layers=layers,
            first_counts=times,
            neutral=neutral,
            patterns=np.array(settings(n - 1)).tolist(),
            native=run(chart, data, layers, times, neutral, False),
            altered=run(chart, data, layers, times, neutral, True),
        )
    return dict(
        chart=chart,
        paths=paths,
        previous_sha256=sha256(raw).hexdigest(),
        orientation_count=RAMP,
        held_count=STOP,
        required_precision=EPS,
        guides=guides,
    )


if __name__ == "__main__":
    m.cli(read, __file__)
