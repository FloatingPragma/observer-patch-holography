"""Recover a shared comparison clock and test it with directional tags and one charge."""

from cmath import exp
from fractions import Fraction as Q
from math import cos, hypot, sin

import networkx as nx
import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from ...research.observer_clock import echo
from ...research.repair_geometry.geometry import charts
from ..local_energy import branch

A, B, C, D, E = 8, 6, 7, 3, 4
LENGTHS = range(3, 10)


def logs(schedule):
    # Separate local record counts. Display zero on the first home contact.
    seen = {}
    stamps = {}
    for layer in schedule * 3:
        for i, j in layer:
            for a, b in ((i, j), (j, i)):
                seen.setdefault(a, 0)
                stamps.setdefault((a, b), []).append(seen[a])
        for i in seen:
            seen[i] += 1
    return stamps


def fit(stamps, root):
    # Each map sends that owner's reading to the root's displayed units.
    maps = {root: (Q(1), Q(0))}
    graph = nx.Graph(list(stamps))
    for i, j in nx.bfs_edges(graph, root):
        a, b = maps[i]
        x, y = stamps[i, j][:2]
        u, v = stamps[j, i][:2]
        assert y > x and v > u
        slope = a * Q(y - x, v - u)
        maps[j] = (slope, a * x + b - slope * u)
    assert len(maps) == len(graph)
    return maps


def dates(stamps, maps):
    out = {}
    for (i, j), values in stamps.items():
        a, b = maps[i]
        out[i, j] = [a * n + b for n in values]
    return out


def compare(schedule, owners):
    stamps = logs(schedule)
    maps = fit(stamps, A)
    times = dates(stamps, maps)
    rows = []
    for layer in schedule:
        for i, j in layer:
            x, y, z = times[i, j]
            assert times[i, j] == times[j, i] and z == 2 * y - x
            assert all(t.denominator == 1 for t in (x, y, z))
            rows.append([i, j, stamps[i, j], stamps[j, i], list(map(int, (x, y, z)))])
    assert all(a == 1 for a, b in maps.values())
    # Times at the relay are read at its own contacts. No position measurement.
    forward = stamps[B, C][0] - stamps[B, A][0]
    backward = stamps[B, A][1] - stamps[B, C][0]
    assert forward == 2
    counts = forward + backward
    assert counts == len(schedule)
    # Tag launches use the first available departure service. Time from
    # service completion to reception. No need to align the release origins.
    tags = []
    for sender, target, wait in ((A, C, forward), (C, A, backward)):
        arrive, reply, power = echo.echo(schedule, sender, target)
        zero = next(
            i for i, s in enumerate(schedule, 1) if any(target in edge for edge in s)
        )
        stamp = arrive - zero
        expected = maps[sender][1] + wait - maps[target][1]
        assert stamp == expected
        tags.append([sender, target, stamp, reply, power])
    naive = Q(tags[0][2] - tags[1][2], 2)
    direct = maps[A][1] - maps[C][1]
    corrected = naive - Q(forward - backward, 2)
    assert direct == corrected and naive != direct
    return dict(
        owners=owners,
        contacts=rows,
        offsets=[int(maps[i][1]) for i in range(len(owners))],
        relay_waits=[forward, backward],
        tags=tags,
        ac_offset=int(direct),
        equal_delay_offset=float(naive),
        closure_error=float(naive - direct),
        period=counts,
    )


def predict(period, g, chi):
    # Only A,B,C,D and the outgoing D-E contact can affect these two stops.
    # Costs in units of 9 chi are depth from A on this prepared tree.
    d = 9 * chi
    w = hypot(g, d / 2)
    z = exp(-1j * d)
    k = exp(-1j * (g + d / 2))
    a = k * (cos(w) + 1j * d * sin(w) / (2 * w))
    b = k * 1j * g * sin(w) / w
    c = k * (cos(w) - 1j * d * sin(w) / (2 * w))
    # Immediately before A-B's second contact.
    u = a
    v = z ** (period - 1) * b * a * a
    r = z ** (2 * period - 4) * b * a * b
    s = z ** (2 * period - 3) * b * b * a
    left = a * u + b * v
    mid = z * (a * (b * u + c * v) + b * z * z * s)
    right = z * (b * mid + c * z**4 * r)
    return [abs(left) ** 2, abs(right) ** 2]


def released(layout):
    edges = tuple(tuple(e) for e in layout["edges"])
    cell = Sector(edges, dict.fromkeys(range(10), 0) | {A: 5}, [0] * 9)
    schedule = [[edges[j] for j in layer] for layer in cell.layers]
    assert cell.layers == tuple(tuple(v) for v in layout["layers"])
    assert (B, A) in schedule[0] and (D, B) in schedule[1]
    assert (B, C) in schedule[2] and (D, E) in schedule[2]
    assert nx.Graph(edges).degree(A) == nx.Graph(edges).degree(C) == 1
    return cell, schedule


def stop(cell, schedule, i):
    count = [
        n for n, layer in enumerate(schedule * 2, 1) if any(i in pair for pair in layer)
    ][1]
    w = tuple(5 if a == i else 0 for a in cell.owners)
    return float(cell.distribution(count)[w])


def read(mounted=False):
    cal = branch.read(mounted)
    _, _, data = charts(mounted)
    g, chi = cal["g"], cal["chi"]
    dg = max(abs(g - v) for v in cal["intervals"]["g"])
    dc = max(abs(chi - v) for v in cal["intervals"]["chi"])
    bank = [predict(n, g, chi) for n in LENGTHS]
    # In the reduced five-site comparison the electric diagonal is 0..27.
    # Subtract its midpoint. Each disjoint matching has exchange norm <= 2.
    uncertainty = 2 * 12 * (13.5 * dc + 2 * dg)
    separation = min(np.diff([row[0] for row in bank]))
    assert separation > 2 * (uncertainty + 0.006)
    cases = []
    for layout in data["layouts"]:
        cell, schedule = released(layout)
        readings = compare(schedule, layout["keys"])
        left = stop(cell, schedule, A)
        candidates = [
            n
            for n, p in zip(LENGTHS, bank, strict=True)
            if abs(left - p[0]) < 0.006 + uncertainty
        ]
        assert len(candidates) == 1
        n = candidates[0]
        inferred = predict(n, g, chi)
        right = stop(cell, schedule, C)
        np.testing.assert_allclose(inferred, [left, right], atol=1e-12, rtol=0)
        assert n == readings["period"]
        cases.append(
            dict(**readings, charge=[left, right], from_return=n, forecast=inferred[1])
        )
    assert len(cases) == 2
    spread = abs(cases[0]["forecast"] - cases[1]["forecast"])
    assert spread > 2 * (uncertainty + 0.0005)
    no_price = [predict(n, g, 0) for n in LENGTHS]
    np.testing.assert_allclose(
        no_price, np.tile(no_price[0], (len(no_price), 1)), atol=1e-12, rtol=0
    )
    return dict(
        level1=cal["manifest"],
        camera=data["manifest_sha256"],
        window=data["window"],
        g=g,
        chi=chi,
        conditional_error=uncertainty,
        minimum_separation=float(separation),
        forecasts=[[n, *row] for n, row in zip(LENGTHS, bank, strict=True)],
        no_price=no_price[0],
        contact_columns=["i", "j", "local_i", "local_j", "effective"],
        tag_columns=[
            "from",
            "to",
            "arrival_local",
            "reply_count_from_release",
            "minus_log2_reply_weight",
        ],
        cases=cases,
    )


if __name__ == "__main__":
    cli(read, __file__)
