"""Second reading. Follow individual lineages through both endpoints' slots."""

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection as c
from ...unison_weave.law import PLUS, TEST, setup
from ..passage.audit import _tick


def forecast(head, tape):
    n = len(head["faces"])
    mesh = c.Mesh(head)
    low, high = mesh.ends.T
    slots = sphere._codes(head).reshape(n, -1, 3).astype(int)
    first, last = _tick(1), _tick(0.5)
    before = first.copy()
    before[3:, 3:] = last[3:, 3:]
    after = np.eye(5, dtype=complex)
    after[3:, 3:] = last[3:, 3:]
    port = setup(head)[-1]
    routes = [
        (
            i,
            i,
            q - 1,
            swap_all,
            PLUS[:, None].copy() if swap_all else np.tile(PLUS[:, None], (1, 3)),
            0,
            0,
        )
        for i, q in enumerate(head["initial_loads"])
        if q != 1
        for swap_all in (False, True)
    ]
    outputs = [{}, {}]
    for k, lab in enumerate(tape["lab"]):
        w = slots[:, k]
        left = (lab[low] == high[:, None]).argmax(1)
        right = (lab[high] == low[:, None]).argmax(1)
        edge = np.full(lab.shape, -1, int)
        edge[low, left] = edge[high, right] = np.arange(len(low))
        if (edge < 0).any():
            raise ValueError("unknown edge")
        gain = (w // 27 - w // 3 % 3)[high, right]
        theta = np.sqrt(c.S) * (tape["lo"][k] - tape["hi"][k]) / 2
        z = np.expm1(1j * theta)[:, None, None]
        turn = np.eye(5) + z * ports.P[port] + z.conj() * ports.Q[port]
        if k == 0:
            link = turn.copy()
            e = np.zeros_like(link)
        survivors = []
        for origin, j, q, exchange, vector, moves, like in routes:
            ops = []
            slot = 0
            moved = False
            live = True
            while slot < 3:
                g = edge[j, slot]
                i = int(lab[j, slot])
                back = int(right[g] if j < i else left[g])
                a, b, x, y = (int(w[j, slot]) // d % 3 for d in (27, 9, 3, 1))
                if w[i, back] != 27 * b + 9 * a + 3 * y + x or a != 1 + q * live:
                    raise ValueError("broken itinerary")
                ops.append(turn[g] if j < i else turn[g].conj().T)
                same = a == b and a != 1
                like += int(same)
                if abs(a - b) == 2:
                    live = False
                if ((a + b) % 2 and a != x) or (same and exchange):
                    ops.append(link[g] if j < i else link[g].conj().T)
                    j, slot = i, back
                    moved |= live
                slot += 1
            split = live and moved and not exchange
            if split:
                vector = np.column_stack(
                    (first @ vector[:, 0], last @ vector[:, 1], before @ vector[:, 2])
                )
            else:
                vector = first @ vector
            for op in ops:
                vector = op @ vector
            if split:
                vector[:, 1] = last @ vector[:, 1]
                vector[:, 2] = after @ vector[:, 2]
            if live:
                survivors.append(
                    (origin, j, q, exchange, vector, moves + int(moved), like)
                )
            else:
                if (k + 1, j) in outputs[exchange]:
                    raise ValueError("repeated sign")
                outputs[exchange][k + 1, j] = (
                    origin,
                    moves,
                    like,
                    abs(TEST[j % 2].conj() @ vector) ** 2,
                )
        routes = survivors
        if k + 1 < len(tape["lab"]):
            link, e = mesh.step(link, e, gain)
    direct, alternate = outputs
    if direct.keys() != alternate.keys():
        raise ValueError("different release locations")
    result = {}
    for slot, (origin, moves, like, z) in direct.items():
        other, _, _, control = alternate[slot]
        result[slot] = dict(
            origin=origin,
            other=other,
            moves=moves,
            like=like,
            p=[z[0], control[0], z[1], z[2]],
        )
    return result
