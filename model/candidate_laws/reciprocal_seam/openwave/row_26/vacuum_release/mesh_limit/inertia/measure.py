"""Predict a ring release from two spectral probabilities at another station."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import exp
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .....receipts import matches
from ...boundary import G, HEIGHT, KAPPA, TAGS, images
from ...cone.histogram import surveyed
from ...cone.lattice import VERTICES
from ...cone.measure import factor
from ...sphere import Survey, Vacuum

HERE = Path(__file__).resolve().parent
OPENINGS = dict(
    ring=[1] * 6,
    triple=[1, 1, 1, 0, 0, 0],
    peaked=[1, 2, 1, 0, 0, 0],
    pair=[1, 1, 0, 0, 0, 0],
)
SCALE = 10**12


def average(u):
    rotated = np.stack([np.roll(u, i) for i in range(6)])
    return rotated.T @ rotated / (6 * np.dot(u, u))


def arrivals(s, vac, packet, hops):
    """Evolve the three matching choices coherently. Keep all field exits."""
    ends = defaultdict(list)
    for i, start in enumerate(packet):
        paths = [(start, np.zeros(vac.modes.shape[1]))]
        for _ in range(hops):
            more = []
            for a, x in paths:
                assert a not in (3583, 3582, 3579)
                # Undirected matching classes by surveyed coordinate difference.
                directions = set()
                for b in vac.graph[a]:
                    dx, dy = np.subtract(s.coords[b], s.coords[a])
                    directions.add((dx, dy) if dy > 0 else (-dx, -dy))
                    more.append((b, x + vac.kick(a, b)))
                assert directions == {(0, 2), (1, 1), (-1, 1)}
            paths = more
        for end, x in paths:
            ends[end].append((i, x))
    return ends


def cost(x):
    return float(x @ x)


def coins(s, vac, packet, hops):
    """Matrices for the uniform output of one or three control registers."""
    out = {q: np.zeros((6, 6)) for q in TAGS}
    for rows in arrivals(s, vac, packet, hops).values():
        for i, x in rows:
            for j, y in rows:
                if hops == 3 and i != j:
                    continue  # position dephased on this bank
                variance = cost(x - y)
                for q in TAGS:
                    out[q][i, j] += exp(-q * q * variance / (4 * KAPPA)) / 9**hops
    return out


def loop_costs(s, vac, packet):
    """c5 calibration on each of the three faces incident to each site."""
    values = []
    lap = vac.c.T @ vac.c
    for v in packet:
        assert len(s.faces[v]) == 3
        for f in sorted(s.faces[v]):
            assert s.dual.degree(f) == 6
            values.append(cost((lap[f] @ vac.modes)[0]))
    return np.array(values)


def impulse(s, vac, packet, rho, q):
    """Half-exchange endpoint banks after opposite height phase kicks."""
    signs = []
    for theta in (np.pi / 3, -np.pi / 3):
        bins = np.zeros(2)
        for i, a in enumerate(packet):
            b = packet[i - 1]
            j = abs(s.coords[a][1] - s.coords[b][1])
            visibility = exp(-q * q * cost(vac.kick(a, b)) / (4 * KAPPA))
            bins[j - 1] += 2 * rho[i, i - 1] * visibility * np.sin(j * theta) / 3
        signs.append(bins)
    return np.rint(np.array(signs) * SCALE).astype(int)


def mobility(banks):
    delta = (banks[0] - banks[1]) / SCALE
    return (HEIGHT / 3) ** 2 * 3 * (delta[0] + 4 * delta[1]) / (4 * np.sin(np.pi / 3))


def read(p1, p3, loops, corners):
    """No tag label, charge, shape, kick calibration or landing record."""
    raw = (729 * p3 - 87) / 6
    # Clip only a neutral value rounded just above one.
    assert 0 < raw <= 1 + 729 / (12 * SCALE)
    a = brentq(lambda x: np.exp(-x * loops).mean() - min(1, raw), 0, 100, xtol=1e-15)
    b = (9 * p1 - 3) / (2 * np.exp(-a * corners).mean())
    return a, b


def predict(a, b, corners):
    v = np.exp(-a * corners)
    return -b * VERTICES[:, 1] @ (v - v[0]) / 12


def held(vac, packet, y, rho, q):
    """Terminal probabilities differentiated before summing positions."""
    rate = defaultdict(float)
    for i, u in enumerate(packet):
        for v in vac.graph[u]:
            for w in vac.graph[v]:
                if w not in packet:
                    continue
                x = vac.kick(u, v) + vac.kick(v, w)
                term = rho[i, packet.index(w)] * exp(-q * q * cost(x) / (4 * KAPPA)) / 2
                rate[v] += term
                rate[w] -= term
    assert abs(sum(rate.values())) < 1e-14
    return sum((y[packet[0]] - y[w]) * f for w, f in rate.items()) * HEIGHT / 3


def calculate():
    raw = (HERE.parents[1] / "cone/measurements.json").read_bytes()
    bank = json.loads(raw)["spheres"][1]
    manifest = (HERE.parents[4] / "runs/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == bank["manifest_sha256"]
    rows = {r["face"]: r for r in bank["readings"] if r["center"][0] == 0}
    assert set(rows) == {4, 9, 43, 21}
    s = Survey(4)
    vac = Vacuum(s.full)
    y = surveyed(s)
    packet = rows[21]["packet"]
    loops = loop_costs(s, vac, packet)
    corners = {f: np.array(r["costs_two"]) for f, r in rows.items()}
    p1 = coins(s, vac, packet, 1)
    p3 = coins(s, vac, packet, 3)
    k2 = images(576)[0][3]
    const = G * factor(6 / 5) / 192
    results = []
    for q in TAGS:
        for name, opening in OPENINGS.items():
            rho = average(opening)
            counters = [int(round(np.sum(m * rho) * SCALE)) for m in (p1[q], p3[q])]
            kicks = impulse(s, vac, packet, rho, q)
            a, b = read(*(x / SCALE for x in counters), loops, corners[21])
            limit = const * a * b * exp(-a * k2)
            forecast = [predict(a, b, corners[f]) for f in (4, 9, 43)]
            direct = [held(vac, rows[f]["packet"], y, rho, q) for f in (4, 9, 43)]
            np.testing.assert_allclose(forecast, direct, atol=2e-11, rtol=0)
            results.append(
                dict(
                    tag=q,
                    opening=name,
                    uniform_ports=counters,
                    signed_kicks=kicks.tolist(),
                    inverse_inertia=round(float(mobility(kicks)), 11),
                    inferred_scale=round(a, 9),
                    inferred_correlation=round(float(b), 8),
                    cone_coefficient=round(float(limit), 12),
                    predicted=np.round(forecast, 12).tolist(),
                    direct=np.round(direct, 12).tolist(),
                )
            )
    return dict(
        release=bank["release"],
        seed=bank["seed"],
        level=4,
        manifest_sha256=bank["manifest_sha256"],
        archive_sha256=bank["archive_sha256"],
        geometry_sha256=sha256(raw).hexdigest(),
        station=21,
        owners=packet,
        held_faces=[4, 9, 43],
        loop_costs=np.round(loops, 11).tolist(),
        counter=SCALE,
        results=results,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = calculate()
    if args.verify:
        assert matches(HERE / "readings.json", data)
        print("Two spectral counters and held releases verified.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))
