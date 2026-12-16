"""First colour replies on three registered spokes of holder 4, entry 1235."""

from itertools import permutations
import json
from math import pi
from pathlib import Path

import numpy as np

from ...charts import booked_generators, pulse
from ...dynamics import RATE, Sector
from ..row_26.probe_guide import registration
from . import guide_scale

OUT = Path(__file__).with_suffix(".json")
LETTERS = "435X"
SHOTS = 2**32
SEED = 123504
ERR = 0.0002


def setup():
    homes, edges = registration()["1235"]
    rows = json.loads(guide_scale.OUT.read_bytes())["rows"]["1235"]
    by_name = {r[1]: r for r in rows}
    names = {"4": homes[3]}
    ports, priority = {}, {}
    for char, i in zip("35X", [3, 5, 0], strict=True):
        peer, rank, _, _ = edges[4, i]
        names[char] = peer
        tip = by_name[peer]
        ports[char] = tip[3 + tip[6:9].index(by_name[homes[3]][0])]
        priority[char] = rank
    order = sorted(priority, key=priority.get)
    assert len(set(priority.values())) == 3
    # Give 4 no exterior flux. The corresponding tip needs exterior +2.
    s = Sector(
        [(names["4"], names[j]) for j in order],
        dict.fromkeys(names.values(), 1),
        [int(j == "X") for j in order],
    )
    assert s.exterior[s.owners.index(names["4"])] == 0
    assert s.layers == ((0,), (1,), (2,))
    return dict(names=names, ports=ports, priority=priority, order="".join(order))


def passage(order, i, j):
    start = order.index(j if i == "4" else i)
    route = (order * 2)[start : start + 3]
    return route[:1] if j == "4" else route[: route.index(j) + 1]


def channel(route, i, j):
    # Full four-colour-register propagator, dropping only a common electric phase.
    u = np.eye(81, dtype=complex).reshape((3,) * 4 + (81,))
    for k in route:
        u = np.exp(-1j * RATE) * (
            np.cos(RATE) * u + 1j * np.sin(RATE) * u.swapaxes(0, LETTERS.index(k))
        )
    # Sender and receiver indices explicit. Sum the remaining input/output words.
    a = np.moveaxis(
        u.reshape((3,) * 8), (LETTERS.index(j), LETTERS.index(i) + 4), (0, 1)
    ).reshape(3, 3, -1)
    return np.einsum("abk,cdk->acbd", a, a.conj()) / 27


def turns(ports):
    plus = booked_generators()[:, :3, :3]
    out = {"4": np.eye(3)}
    for char, p in ports.items():
        (q,) = np.flatnonzero(np.max(abs(plus - plus[p].conj()), axis=(1, 2)) < 1e-10)
        pair = pulse(int(q), -pi / 6) @ pulse(p, pi / 6)
        out[char] = np.linalg.matrix_power(pair, 3)[:3, :3]
    return out


def means(process, turns, i, j, reverse=False):
    filters = booked_generators()[:, :3, :3]
    signs = filters - filters.conj()
    values = []
    for n in [0, 1, 2]:
        sender = np.linalg.matrix_power(turns[i], -n if reverse else n)
        receiver = np.linalg.matrix_power(turns[j], n)
        start = sender @ filters @ sender.conj().T
        received = np.einsum("acbd,pbd->pac", process, start)
        end = receiver.conj().T @ received @ receiver
        values.append(np.trace(end @ signs, axis1=1, axis2=2).real.mean())
    idle, quarter, half = values
    return np.array([idle, (4 * quarter - half) / 5, half])


def survey(hits):
    dist = np.zeros((4, 4))
    for (i, j), row in hits.items():
        idle, mixed = 2 * np.asarray(row) / SHOTS - 1
        dist[LETTERS.index(i), LETTERS.index(j)] = 2.25 - 3.75 * mixed / idle
    return dist


def report():
    data = setup()
    rng = np.random.default_rng(SEED)
    t = turns(data["ports"])

    def draw(values):
        return rng.binomial(SHOTS, np.round((1 + values) / 2, 12)).tolist()

    hits, paths = {}, {}
    for i, j in permutations(LETTERS, 2):
        path = passage(data["order"], i, j)
        paths[i + j] = path
        op = channel(path, i, j)
        m = means(op, t, i, j)
        hits[i + j] = draw(m[:2])
        if i + j == "X3":
            control = draw(np.r_[m[1:], means(op, t, i, j, True)[1:]])
    return {
        **data,
        "manifest": json.loads(guide_scale.OUT.read_bytes())["manifest"],
        "shots": SHOTS,
        "seed": SEED,
        "passages": paths,
        "hits_idle_mixed": hits,
        "X3_mixed_half_then_reversed": control,
        "squares_435X": survey(hits).round(7).tolist(),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
