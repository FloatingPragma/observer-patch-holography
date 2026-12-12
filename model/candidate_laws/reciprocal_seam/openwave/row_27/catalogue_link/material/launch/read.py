"""Two released lower markers on the balanced strict opening of 77348."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import nextafter, inf
from pathlib import Path

from mpmath import iv
import networkx as nx
import numpy as np
from sympy import Matrix, zeros

from ...opening import read as flight
from .. import read as star

r = star.r
price = flight.price
HERE = Path(__file__).resolve().parent
CENTRES = (1360241546, 1360241223)
GAIN = Q(4, 54)
ALPHA = GAIN / 513
BETA = GAIN / 19


def real(x):
    return iv.mpf(x.numerator) / int(x.denominator)


def span(x):
    return [nextafter(float(x.a), -inf), nextafter(float(x.b), inf)]


def routes(db, row):
    ids, lo, hi, lap = price.chart(db, 5)
    a, b = row["partners"]
    colours = row["trials"][1]["colours"]
    q = Matrix([int(i in colours) - 3 * int(i == a) for i in ids])
    line = lo * q
    assert line == hi * q
    ext = zeros(lap.rows - len(ids), 1)
    assert lap * line.col_join(ext) == q.col_join(ext)
    assert line[ids.index(a)] - line[ids.index(b)] == Q(-3, 2)
    base = {v: Q(z) for v, z in zip(ids, line, strict=True)}
    keys = {i: k for i, k, *_ in db}
    degree = {k: sum(x != 3 for x in ms) for _, k, _, _, ms, _ in db}
    g = nx.Graph(
        [
            (k, keys[j])
            for _, k, peers, _, ms, _ in db
            for j, t in zip(peers, ms, strict=True)
            if t != 3 and j in keys
        ]
    )
    dist = nx.multi_source_dijkstra_path_length(g, [a, b], weight=None)
    assert max(dist.values()) == 5
    return base, degree, dist, g


def quadrature(n, m, s):
    # A mass n including enough zero spectrum. Interpolate the square root
    # by two quadratics touching at interior nodes and agreeing at 0 or 9.
    x = s / m
    y = (9 * m - s) / (9 * n - m)
    u = m / x
    v = (9 * n - m) / (9 - y)
    assert 0 < x < 9 and 0 < y < 9 and 0 < u < n and 0 < v < n

    def f(t):
        z = real(t)
        return iv.sqrt(z / (1 - z / 36))

    lo = real(u) * f(x)
    hi = real(v) * f(y) + real(n - v) * f(Q(9))
    assert 0 < lo < hi
    return iv.exp(-real(9 * GAIN**2 / 2) * iv.mpf([lo.a, hi.b]))


def spectral(p, C, rows, deg):
    ans = []
    vis = {}
    for i, j in combinations(range(4), 2):
        d = np.array([int(i == k) - int(j == k) for k in (1, 2, 3)])
        n = Q(2) if i else Q(2, 5) if deg[j] == 2 else Q(1, 2)
        v = d @ rows
        w = np.array([Q(6 * int(z), k) for z, k in zip(v, p["corners"], strict=True)])
        m = w @ v
        s = sum(z * z for z in C.astype(object) @ w)
        vis[i, j] = quadrature(n, m, s)
        ans.append(
            dict(
                pair=[i, j],
                moments=list(map(str, [n, m, s])),
                visibility=span(vis[i, j]),
            )
        )
    return vis, ans


def co(z):
    return iv.mpc(z.real, -z.imag)


def readings(V, near, alias):
    theta, phi = real(ALPHA), real(BETA)
    e = iv.exp(iv.mpc(0, -1)) * (-1 if alias else 1)
    z = e * e * e * e
    a, b, w = (1 + 3 * z) / 4, (1 - z) / 4, (3 + z - 4 * e) / 12
    price_phase = iv.exp(iv.mpc(0, -real(GAIN)))
    gain = 2 * (b * co(b)).real
    x, y, z0 = V[0, 1], V[0, 2], V[1, 2]
    u, v = V[1, 3], V[2, 3]
    diff = x - y
    # The three outgoing noise components sum to zero, hence u/v=(x/y)^3.
    factor = v * (x * x + x * y + y * y) / (y**3)
    S, T = x + y, u + v
    one = 1 - iv.cos(theta)
    two = 1 - iv.cos(2 * theta)

    def change(p, q, h):
        return (
            -(
                one * (p.real * S + q.real * T)
                + two * h * z0
                + iv.sin(theta) * (p.imag + q.imag * factor) * diff
            )
            / 2
        )

    centre = change(
        2 * co(a) * co(a) * b * b * price_phase,
        iv.mpc(gain * gain / 2, 0),
        gain * gain / 2,
    )
    silent = change(
        gain * co(a) * w * price_phase, gain * co(e + w) * w, gain * (co(w) * w).real
    )
    mode = co(a) * b * price_phase
    exchange = (one * mode.real * S + iv.sin(theta) * mode.imag * diff) / 2
    assert exchange < 0 if near == 1 else exchange > 0
    h = co(a) * e * price_phase
    k = co(e) * w
    even = gain * (h.real + k.real * factor) * diff
    j1 = gain * (-h.imag * S + k.imag * T)
    j2 = gain * 2 * k.imag * z0
    signed = (-even * one + j1 * iv.sin(theta) + j2 * iv.sin(2 * theta)) / 2
    drag = 2 * (
        iv.sin(phi) * (even * iv.sin(theta) + j1 * one) + iv.sin(2 * phi) * j2 * two
    )
    radius = silent + (-signed if near == 1 else signed)
    assert signed < 0 if alias else signed > 0
    assert radius < 0 if (near == 1) != alias else radius > 0
    assert centre < 0 if near == 1 else centre > 0
    assert drag < 0 if near == 1 else drag > 0
    # Absolute final range is distinct from the strict-minus-parked
    # contrast. Each final probability is affine in the six visibilities.
    parked = iv.mpf(4)
    for leaf in (1, 2, 3):
        amp = [b * a] + [(w + e * int(leaf == j)) * b * price_phase for j in (1, 2, 3)]
        prob = sum((t * co(t)).real for t in amp)
        for i, j in combinations(range(4), 2):
            prob += 2 * (amp[i] * co(amp[j])).real * V[i, j]
        parked += (-1 if leaf == near else 1) * prob
    assert 4 < parked < 5 and 4 < parked + radius < 5
    real_tap = drag * 7 / 849
    imag_tap = -drag * 19 * iv.sqrt(3) / 849
    turn = iv.atan2(imag_tap, 1 + real_tap)
    norm = real_tap**2 + imag_tap**2
    lag = 2 * (real_tap + norm) / (1 + 2 * real_tap + norm)
    assert lag < 0 < turn if near == 1 else turn < 0 < lag
    return {
        name: span(x)
        for name, x in dict(
            exchange=exchange,
            centre=centre,
            silent=silent,
            signed=signed,
            x=(-centre - silent + signed) / 2,
            y=(-centre - silent - signed) / 2,
            hops=radius,
            parked_range=parked,
            strict_range=parked + radius,
            pilot_write=drag,
            turn_A=turn,
            lag=lag,
        ).items()
    }


def panel(center, position, d, p, C, f, g, listeners, arms):
    base, degree, dist, graph = position
    src = [3 * int([a[0], a[3]] == d["formed"]) for a in p["taps"]]
    assert sum(src) == 3
    field = r.send.step(p, src)
    second = [
        u - v - w for u, v, w in zip(src, field, r.send.step(p, field), strict=True)
    ]
    pilot = r.send.step(p, arms[1])
    # second is minus the incident step. X is positive on the pilot.
    edges, rows, gains = star.star(p, C, center, pilot, second)
    assert gains == [Q(1, 513), Q(1, 19)]
    assert all(not field[j] for j, _, _ in edges)
    owners = [center, *[x for _, _, x in edges]]
    assert all(not base.get(i, 0) for i in owners)
    assert set(graph[center]) == set(owners[1:])
    radii = [dist[i] for i in owners]
    assert sorted(radii) == [3, 4, 5, 5] and radii[0] == 4
    deg = [degree[i] for i in owners]
    near = radii.index(3)
    assert deg[0] == 3 and deg[near] == 2
    prep, gradient = flight.star(p, C, f, flight.CENTRES[77348][0])
    assert not any(gradient[j] for j, _, _ in edges)
    busy = (
        set(prep["neighbours"] + prep["rim"])
        | set(d["formed"])
        | set(price.COLOURS[1][1])
    )
    assert busy.isdisjoint(owners)
    returns = []
    for j, k, _ in edges:
        u = [0] * len(C)
        u[j] = 3 * k
        returns.append(r.send.step(p, u))
    for j, tap in enumerate(p["taps"]):
        if set(listeners) & {tap[0], tap[3]}:
            assert returns[0][j] == -returns[1][j] and not returns[2][j]
    taps = [r.rays(p, i, busy | set(owners), pilot, returns[0]) for i in listeners]
    assert [(t["real"], t["imag_over_sqrt3"]) for t in taps] == [
        ("7/849", "-19/849"),
        ("7/849", "19/849"),
    ]
    V, cert = spectral(p, C, rows, deg)
    return dict(
        owners=owners,
        hops=radii,
        degree=deg,
        contacts=[p["taps"][j][:6] for j, _, _ in edges],
        visibility=cert,
        ordinary=readings(V, near, False),
        alias=readings(V, near, True),
        taps=taps,
        hand=flight.hands([center], center)[0],
    )


def run(full=False):
    rec = flight.run(full)
    assert r.m.matches(flight.HERE / "readings.json", rec)
    src = price.run()
    assert r.m.matches(price.HERE / "readings.json", src)
    item = src["cases"][1]
    assert item["trials"][1]["field_change_if_moved"] == ["0", "0"]
    db = json.loads((price.HERE / "sample.json").read_bytes())[1]
    position = routes(db, item)
    inputs = list(r.panels())[1]
    assert inputs[0]["face"] == item["faces"] == [77348, 77458]
    return dict(
        release=r.m.RELEASE,
        run=r.m.RUN,
        manifest_sha256=r.m.PIN,
        flight_sha256=sha256((flight.HERE / "readings.json").read_bytes()).hexdigest(),
        source_sha256=rec["source_sha256"],
        partners=item["partners"],
        colours=item["trials"][1]["colours"],
        first_field_work=span(iv.sin(2) ** 2 / 6),
        move_angle=str(-ALPHA),
        pilot_angle=str(BETA),
        cases=[panel(i, position, *inputs) for i in CENTRES],
    )


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--full", action="store_true")
    cmd.add_argument("--verify", action="store_true")
    flags = cmd.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run(flags.full)
    if flags.verify:
        assert r.m.matches(HERE / "readings.json", result)
        print("Verified both released marker comparisons.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
