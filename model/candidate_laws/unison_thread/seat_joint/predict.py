"""Predict 110's first post-contact sign from the delivered prefix with the readouts covered."""

import json
from math import pi, sqrt

import numpy as np

from ..reader import field, ports, layers, sphere, STEP
from . import run


def angles(archived):
    return [archived, -archived] + [k * pi / 8 for k in (-7, -5, -3, -1, 1, 3, 5, 7)]


def response(info, tape, z):
    # Reconstruct the delivered measurements through 4. Only the
    # three pre-specified slots at 105 and later physical swap matter.
    mesh = field.layout(info)
    i, j = mesh.pair.T
    assert (i[310], j[310]) == (105, 107)
    w = sphere._codes(info).reshape(mesh.n, -1, 3)[:, :4].transpose(1, 0, 2).astype(int)
    hand = np.tile(field.RESET, (mesh.n, 1))
    for t in range(4):
        lab = tape["lab"][t]
        left = (lab[i] == j[:, None]).argmax(1)
        right = (lab[j] == i[:, None]).argmax(1)
        v = w[t, i, left]
        first, second, end = v // 27, v // 9 % 3, v // 3 % 3
        gain = end - first
        phase = (tape["lo"][t] - tape["hi"][t]) / sqrt(12)
        if t == 2:
            assert v[310] == 40 and left[310] == right[310] == 2
            phase[310] = z
        turn = field.pulses(ports.H[mesh.port], phase)
        if not t:
            link = turn.copy()
            electric = np.zeros_like(link)
        hand = hand @ STEP.T
        for edges in layers(mesh, left, right):
            a, b = i[edges], j[edges]
            hand[a] = (turn[edges] @ hand[a, :, None])[..., 0]
            hand[b] = (field.adjoint(turn[edges]) @ hand[b, :, None])[..., 0]
            move = edges[((first[edges] + second[edges]) % 2 == 1) & (gain[edges] != 0)]
            a, b = i[move], j[move]
            hand[a], hand[b] = (
                (field.adjoint(link[move]) @ hand[b, :, None])[..., 0],
                (link[move] @ hand[a, :, None])[..., 0],
            )
        ask = (w[t] // 27 != w[t] // 3 % 3).any(1) & (w[t, :, 2] // 3 % 3 == 1)
        if t == 3:
            assert ask[110] and lab[110, 2] == 105 and w[t, 110, 2] == 12
            a, b = hand[110, [0, 3]]
            return float(abs(a + b) ** 2 / 2), float((abs(a) ** 2 + abs(b) ** 2) / 2)
        hand[ask] = field.RESET
        _, gradient = field.loops_and_gradient(mesh, link)
        electric += gain[:, None, None] * field.Y - field.H * gradient
        link = link @ field.drift(electric)


def prediction():
    info, tape, _ = run.old.prior.read(run.old.KEY)
    z0 = (tape["lo"][2, 310] - tape["hi"][2, 310]) / sqrt(12)
    rows = []
    for z in angles(z0):
        p, d = response(info, tape, z)
        rows.append(dict(phase=float(z), probability=p, dephased=d))
    return rows


if __name__ == "__main__":
    print(json.dumps(prediction(), indent=1))
