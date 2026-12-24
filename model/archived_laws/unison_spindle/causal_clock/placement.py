"""Construct schedules for the same ordered exchanges in two or three spatial dimensions."""

import json
import numpy as np

from .. import centred_order as order
from . import records as rec, cones, flight

SPEED = 0.12023
RADIUS = 0.02
LAPSE = 0.95


def settlements():
    for key, info, tape, signs, diff in rec.receipts():
        base = rec.HERE.parent
        if int(key.split("-")[1]) >= 106093:
            base = base / "clock_replica"
        yield key, base / "records" / key, None
    for name, case in json.loads((rec.HERE / "replies.json").read_bytes())[
        "results"
    ].items():
        for flags, row in case["arms"].items():
            if flags != "00":
                yield name + "-" + flags, rec.HERE / "settlements" / name / flags, row


def inspect(folder, row):
    if (
        row
        and {f: rec.booking.digest(folder / f) for f in rec.booking.FILES}
        != row["files"]
    ):
        raise ValueError("file mismatch")
    log, tape, book = order.open_history("spindle", folder)
    info, y, h, seal = order.observer.delivered(log, tape, book, 0, corner_bundle=True)
    if row and seal != row["receipts"][0]:
        raise ValueError("wrong receipt")
    # Shared graph from measured endpoints; no use of the simulator's schedule time.
    graph = order.packet_graph(list(order.observer.packets(log, tape, book)))
    order.topology(info["faces"], graph)
    d = order.ranges(graph)
    root = seal["active_sha256"]
    hist = order.consensus.seals(d, info["passes"], root, book)
    if sum(hist.values()) != 320:
        raise ValueError("incomplete coverage")
    mesh = rec.reader.layout(info)
    words = rec.words(info, mesh)
    active = (words[:, :, 0] != words[:, :, 2]) & (
        (words[:, :, 0] + words[:, :, 1]) % 2 == 1
    )
    corners = flight.kg.chart(info["faces"]).xyz
    x = corners[np.asarray(info["faces"])].sum(1)
    x /= np.linalg.norm(x, axis=1)[:, None]
    a, b = mesh.pair.T
    chord = np.linalg.norm(x[a] - x[b], axis=1)
    arc = 2 * np.arcsin(chord / 2)
    return (
        mesh,
        active,
        chord,
        arc,
        dict(histogram=hist, root=root, swaps=int(active.sum())),
    )


def longest(mesh, cost):
    """Maximum cumulative length along an ordered within-write path with specified endpoints."""
    reach = [{i: np.zeros(len(cost))} for i in range(mesh.n)]
    for group in mesh.visits:
        for e in group:
            i, j = mesh.pair[e]
            left, right = reach[i], reach[j]
            reach[i] = reach[j] = {
                a: np.maximum(left.get(a, -np.inf), right.get(a, -np.inf)) + cost[:, e]
                for a in left.keys() | right.keys()
            }
    out = []
    for j, origins in enumerate(reach):
        for i, value in origins.items():
            out.append((i, j, value.argmax() + 1, value.max()))
    return zip(*out)


def schedule(mesh, cost, off, factor, delay):
    start = np.broadcast_to(off, (len(cost), mesh.n))
    cursor = start.copy()
    for group in mesh.visits:
        i, j = mesh.pair[group].T
        cursor[:, i] = cursor[:, j] = (
            np.maximum(cursor[:, i], cursor[:, j]) + factor * cost[:, group] + delay
        )
    return float((start + 1 - cursor).min())


def interval(mesh, cost):
    i, j, t, w = map(np.array, longest(mesh, cost))
    limit, z, path = cones.certificate(mesh.n, i, j, w)
    f = 0.999 / limit
    slack = schedule(mesh, cost, z * f, f, 0.0005 / len(mesh.visits))
    if slack < 0.0004999:
        raise ArithmeticError("unrealized schedule")
    return dict(
        minimum_speed=limit,
        radius_at_slow_speed=SPEED / limit,
        slack=slack,
        epochs=z.tolist(),
        cycle=[[int(i[e]), int(j[e]), int(t[e]), float(w[e])] for e in path],
    )


def report():
    rows = {}
    for name, folder, row in settlements():
        mesh, active, chord, arc, data = inspect(folder, row)
        # Same time slots in every write, even charging all contacts the longer arc cost.
        slack = schedule(
            mesh, arc[None, :], np.zeros(mesh.n), RADIUS / (SPEED * LAPSE), 0.001
        )
        if slack <= 0:
            raise ValueError("too large")
        data["common_slack"] = slack
        for label, cost in [("ball", chord), ("surface", arc)]:
            data[label] = dict(
                swaps=interval(mesh, active * cost), all=interval(mesh, cost[None, :])
            )
        rows[name] = data
        print(
            name,
            active.sum(),
            slack,
            data["ball"]["swaps"]["minimum_speed"],
            flush=True,
        )
    return dict(
        manifests=rec.PINS, radius=RADIUS, speed=SPEED, lapse=LAPSE, results=rows
    )


if __name__ == "__main__":
    (rec.HERE / "placement.json").write_text(
        json.dumps(report(), separators=(",", ":"), allow_nan=False) + "\n"
    )
