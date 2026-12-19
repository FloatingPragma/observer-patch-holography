"""Timing of the three actual contacts at 397. No state reconstruction."""

from graphlib import TopologicalSorter
import json
from math import asinh, exp, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq

from ...unison.round_screen import geometry
from ..clock_past import pack as past
from ..ring_scale import pack, read as scale

A = 397
H = 0.1334388
Q = 0.06147153
U = 219.97


def orders(info, labels, words):
    """Check every pair and find one admissible contact schedule per write."""
    n = len(info["faces"])
    pair = pack.layout().pair
    low, high = pair.T
    lookup = np.full((n, n), -1, int)
    lookup[low, high] = lookup[high, low] = np.arange(len(pair))
    e = lookup[np.arange(n)[None, :, None], labels]
    assert np.all(e >= 0)
    np.testing.assert_array_equal(
        np.sort(labels, axis=-1),
        np.broadcast_to(np.sort(info["neighbors"], axis=1), labels.shape),
    )

    # The two endpoint words must agree in opposite conventions.
    def view(i, j):
        match = labels[:, i] == j[None, :, None]
        return words[:, i][match].reshape(len(labels), -1).astype(int)

    w = view(low, high)
    np.testing.assert_array_equal(
        view(high, low), 27 * (w // 9 % 3) + 9 * (w // 27) + 3 * (w % 3) + w // 3 % 3
    )
    heights = []
    for rows in e:
        g = TopologicalSorter()
        for a, b, c in rows.tolist():
            g.add(b, a)
            g.add(c, b)
        g.prepare()
        height = count = 0
        while g.is_active():
            ready = g.get_ready()
            count += len(ready)
            height += 1
            g.done(*ready)
        assert count == len(pair)
        heights.append(height)
    return heights


def receive():
    info, old, _ = past.load()
    meta = json.loads((past.HERE / "source.json").read_bytes())
    current = pack.load()["original"]
    hashes = json.loads((pack.VIEW / "hashes.json").read_bytes())["cases"]["original"]
    assert hashes["source"] == meta["history"]
    assert all(s in hashes["seals"] for s in meta["receivers"])

    def joined(k, j):
        np.testing.assert_array_equal(old[k][-2:], current[j][:2])
        return np.concatenate([old[k], current[j][2:4]])

    lab, words = joined("labels", "lab"), joined("words", "words")
    assert lab.shape == (55, 1280, 3)
    return info, meta, lab, words


def altitude(vertices):
    """For each vertex, its distance from the opposite radial plane."""
    axes = np.cross(np.roll(vertices, -1, axis=0), np.roll(vertices, -2, axis=0))
    planes = axes / np.linalg.norm(axes, axis=1)[:, None]
    return abs((planes * vertices).sum(1))


def costs(u, h=H):
    """Lower bounds in log Milne time, with free and equal angular endpoints."""
    open_path = 2 * asinh(u * h / 2)
    return open_path, min(2 * open_path, 6 * asinh(u * h / 4))


def check_step(m):
    b = m["force"]
    d = m["d"]
    assert max(abs(x - 1 / 3) for x in (b, *d)) <= scale.TOL
    base = 8 * pi * sqrt(3) / 1280
    cap = sqrt(base) * (1 / 3 + scale.TOL)
    assert cap < Q
    return dict(b=b, d=d, upper_q=cap, upper_with_inputs=sqrt(base * b * max(d)))


def control(vertices, contacts, heights):
    """Test only the timing inequalities. Locations and speeds are supplied."""
    u = 256
    q = sqrt(8 * pi * sqrt(3) / 1280) / 3
    a, b, c = vertices
    home = 0.998 * a + 0.001 * b + 0.001 * c
    sites = {394: 0.999 * a + 0.001 * b, 389: 0.999 * a + 0.001 * c, 399: (b + c) / 2}

    def length(k):
        route = np.array([home] + [sites[i] for i in k] + [home])
        route /= np.linalg.norm(route, axis=1)[:, None]
        return sum(
            2 * asinh(u * h / 2) / u
            for h in np.linalg.norm(np.diff(route, axis=0), axis=1)
        )

    local = [length(row) for row in contacts]
    assert max(local) < q
    # Opposite points suffice for a common upper bound on every leg.
    slots = max(heights) + 1
    big = 1
    while 2 * slots * asinh(big) / big >= q:
        big *= 2
    return dict(
        q=q,
        local_u=u,
        local_q_used=local,
        all_u=big,
        max_legs=slots,
        all_q_cap=2 * slots * asinh(big) / big,
    )


def report():
    info, meta, labels, words = receive()
    heights = orders(info, labels, words)
    faces = np.array(info["faces"])
    xyz = geometry.chart(faces).xyz
    vertices = faces[A]
    assert vertices.tolist() == [153, 487, 491]
    edges = {
        str(i): sorted(set(vertices.tolist()) & set(info["faces"][int(i)]))
        for i in info["neighbors"][A]
    }
    assert edges == {"394": [153, 487], "389": [153, 491], "399": [487, 491]}
    v = xyz[vertices]
    h = altitude(v)
    assert H + 1e-9 < min(h)
    rows = scale.report()
    steps = {}
    for t in (54, 55):
        lab = labels[t - 1, A]
        steps[str(t)] = dict(
            peers=lab.tolist(),
            words=words[t - 1, A].tolist(),
            **check_step(rows[str(t)]["measurement"]),
        )

    def root(i):
        return brentq(lambda u: costs(u)[i] / u - Q, 1, 1e4)

    opened, closed = costs(U)
    assert closed > U * Q
    x = exp(closed)
    m = x * (1 / 3 - scale.TOL) / (1 / 3 + scale.TOL)
    return dict(
        station=A,
        manifest=meta["manifest"],
        receivers=meta["receivers"],
        ordinary=past.digest(past.HERE / "source.json"),
        calibration=past.digest(pack.VIEW / "hashes.json"),
        vertices=vertices.tolist(),
        edges=edges,
        altitudes=h.tolist(),
        h=H,
        steps=steps,
        clock_q_max=Q,
        shell_aperture=(H - Q) / 4,
        aperture_001=brentq(lambda u: costs(u, H - 0.04)[1] / u - Q, 1, 1e4),
        open_threshold=root(0),
        fixed_threshold=root(1),
        tested_u=U,
        min_log_s=closed,
        available_log_s=U * Q,
        min_s_ratio=x,
        min_weight_factor=m,
        earlier_log10_ratio_52=52 * closed / log(10),
        open_log10_ratio_52=52 * opened / log(10),
        past_schedules=heights,
        control=control(v, labels[53:, A], heights),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
