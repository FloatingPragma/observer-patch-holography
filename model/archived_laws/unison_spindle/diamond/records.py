"""Prepare the paired-cut forecast using only public inputs through each closing."""

from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader, relativity as kg
from ..regular_ball import drive, loop, receiver
from ..wall_clock import replication

HERE = Path(__file__).parent
WIDTH = 24


def forecast(layout, differences):
    final = []
    inst, words, x, j, m = drive.drive(layout, differences, next_loop=final.append)
    cal = drive.scales(inst)
    v, _, (_, q, k, B, *_) = cal
    # The cut after a write is also the opening of the next.
    pred = loop.direct(cal, x, j, m)
    electric = pred[:, 2]
    magnetic = np.vstack([pred[1:, 1], final[0]])
    data = np.stack(
        [electric / B, kg.H * B / v * (kg.H * electric / 2 - magnetic / k)], axis=1
    )
    plain = loop.direct(cal, x, j, np.zeros_like(m))
    unwrapped = x + kg.H * plain[:, 2].cumsum(0)
    linear = np.stack([plain[:, 2], plain[:, 2], k * unwrapped], axis=1)
    return inst, words, data, linear


def instrument(cal):
    v, _, (_, _, k, B, *_) = cal
    return np.stack(
        [
            np.column_stack((B, B, kg.H * k * B / 2)),
            np.column_stack((np.zeros_like(k), np.zeros_like(k), -v * k / (kg.H * B))),
        ],
        axis=2,
    )


def independent(info, inst, delta, *, traces=None):
    # Other endpoint. Check every transfer in the primary code separately.
    mesh = kg.layout(info)
    raw = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    high = raw[mesh.pair[:, 1], : len(delta), mesh.slot[:, 1]].T
    gain = high // 27 - high // 3 % 3
    z = delta[0] / np.sqrt(12)
    link = reader.pulses(ports.H[mesh.port], z)
    electric = np.zeros_like(link)
    output = []
    _, gradient = reader.loops_and_gradient(mesh, link)
    for f in gain:
        electric += f[:, None, None] * reader.Y - kg.H * gradient
        link = link @ reader.drift(electric)
        values, gradient = reader.loops_and_gradient(mesh, link)
        if traces is not None:
            traces.append(values)
        signal = electric[:, :3, :3].trace(axis1=1, axis2=2).imag @ inst["P"][:, :8]
        force = ((0.4 * values[:, 1] - 0.6 * values[:, 3]) * inst["sgn"]) @ inst["V"][
            :, :8
        ]
        output.append([signal, signal, force])
    return np.array(output)


def read(info, tape):
    n = min(WIDTH, len(tape["close"]) - 1)
    delta = tape["lo"][:n] - tape["hi"][:n]
    inst, words, data, linear = forecast({k: info[k] for k in drive.LAYOUT}, delta)
    np.testing.assert_array_equal(
        words, sphere._codes(info).reshape(len(words), -1, 3)[:, :n]
    )
    mean = np.einsum("tij,jki->tkj", data, instrument(drive.scales(inst)))
    diff = np.max(abs(independent(info, inst, delta) - mean))
    if diff > 1.0e-6:
        raise ArithmeticError("inconsistent independent reconstruction")
    P = inst["P"][:, :8]
    opening = (tape["lo"][1 : n + 1] + tape["hi"][1 : n + 1]) / 2
    rate = tape["rate"][1 : n + 1]
    G = ((2 * rate[:, :, 1] - 3 * rate[:, :, 3]) / 5 * inst["sgn"]) @ inst["V"][:, :8]
    observation = np.stack([tape["close"][:n] @ P, opening @ P, G], axis=1)
    return inst, mean, linear, observation, diff


def receipts(root):
    key, _, _, info, tape = receiver.frozen()
    yield "selected", key, info, tape
    for panel, key, info, tape in loop.receipts():
        yield "clock" if panel == "clock" else "original", key, info, tape
    books = {}
    for args in replication.tasks(root):
        key, entry, i, y, _, _ = replication.deliveries(args)
        books[key] = entry, None
        yield args[0].name, key, i, y
    replication.combine(books, lambda rows: len(rows))
