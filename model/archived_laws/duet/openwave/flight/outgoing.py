"""Infer a signed index at 1, then test later face payments on the same L0 preparation."""

from copy import deepcopy
from itertools import pairwise, product
import json
from math import asin, log10, sqrt
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ...receipts import same
from .. import work_phase
from ..radar import release
from ..radar.power import replies
from .matched import close, E, INPUTS, SLOTS

OUT = Path(__file__).with_suffix(".json")
TOUR = (0, 4, 7, 16, 6, 0)
LISTENERS = (7, 16)
M = 10


def reference(mesh, path, t):
    """No bills, link values, or prices. The last 0->1 setting is fixed to zero."""
    F = np.exp(law.BETA * (0.5 - 1j) * np.array([0, 1, 1, law.GAMMA, law.GAMMA]))
    x = (E[0] + E[3]) / sqrt(2)
    for a, b in pairwise(path):
        port = mesh.port[mesh.pair.tolist().index(sorted((a, b)))]
        x = law.pulse(port, -t * np.pi / 6) @ (F * x)
    x[3:] *= -1
    x = law.pulse(1, -np.pi / 6) @ (F * x)
    x /= np.linalg.norm(x)
    eta = (2 + 2 * sqrt(22)) / 15
    return 2 * eta * np.conj(1j * x[0]) * x[3]


def trial(path, t, u):
    loads = np.ones(20, int)
    loads[0] += t
    loads[1] -= t
    sim = release.opening(np.full(20, 38), loads)
    sim.hands[0] = (E[0] + u * E[3]) / sqrt(2)
    before = int(sum(sim.reserve2))
    word = 1.0
    for a, b in pairwise(path):
        _, p = release.crossed(sim, a, b)
        word *= p
    op = event(sim, (0, 1), 0)
    assert sim.electric[op.index] == 0 and sim.mesh.port[op.index] == 1
    assert int(sum(sim.reserve2)) + 2 * int(sim.electric @ sim.electric) == before
    phases = np.zeros(5)
    chosen = None
    total = 0.0
    for seq, row, p, after in replies(sim, op):
        total += p
        if row["outcome"] == "strict":
            assert seq[:2] == (0, 0) and np.all(after.load == 1)
            phases[seq[-1]] += p
            if chosen is None:
                chosen = after
            assert np.array_equal(chosen.electric, after.electric)
    close(total, 1)
    assert chosen is not None and chosen.electric[op.index] == -t
    assert int(sum(chosen.reserve2)) == int(sum(sim.reserve2)) + 2
    word *= phases.sum() * SLOTS[op] / 1200
    assert word > 0
    phases /= phases.sum()
    return phases, log10(word), chosen


def orders(sim, t):
    """All productive face sequences. Each step strictly lowers the integer sum."""
    goal = np.zeros_like(sim.electric)
    goal[event(sim, (0, 1), 0).index] = -t

    def walk(edges, path):
        c = sim.cycles.T @ edges
        active = np.flatnonzero(abs(c) >= 3)
        if not len(active):
            assert np.array_equal(edges, goal)
            yield path
        for i in active:
            nxt = edges - int(np.sign(c[i])) * sim.cycles[:, i]
            w = int(2 * abs(c[i]) - 5)
            assert int(edges @ edges - nxt @ nxt) == w > 0
            yield from walk(nxt, path + [(int(i), w)])

    return list(walk(sim.electric, []))


def replay(opening, path, trace=False):
    """Check actual native transfers. In an example add a wait and a final quiet survey."""
    sim = deepcopy(opening)
    initial = int(sum(sim.reserve2))
    marks = {
        str(h): [0, 0, 0] for h in LISTENERS
    }  # questions, ready, personal receipts
    record = []

    def face(i, k, wait=False):
        homes = sim.face_homes[i]
        key = tuple(int(wait and h == 7) for h in homes)
        row, answers = sim.compare(law.Opportunity("face", i, k), Branch(key))
        gain = np.subtract(row["after"]["reserve2"], row["before"]["reserve2"])
        assert all(x["probabilities"][b] > 0 for x, b in zip(answers, key, strict=True))
        for h in LISTENERS:
            if h in homes:
                counts = marks[str(h)]
                counts[0] += 1
                counts[1] += 1 - key[homes.index(h)]
                counts[2] += int(gain[homes.index(h)]) // 2
        return row["outcome"], gain

    if trace:
        assert face(11, 0, True)[0] == "waiting"
    for j, (i, w) in enumerate(path):
        k = j % 5
        outcome, gain = face(i, k)
        assert outcome == "released" and gain[k] == gain.sum() == 2 * w
        record.append([i, int(sim.face_homes[i][k]), w])
    assert max(abs(sim.cycles.T @ sim.electric)) <= 2
    assert int(sim.electric @ sim.electric) == 1
    paid = (int(sum(sim.reserve2)) - initial) // 2
    assert paid == sum(w for _, w in path)
    if trace:
        for i in range(12):
            assert face(i, 0)[0] == "stable"
    sim.check()
    return dict(payments=record, local_counts=marks, paid=paid)


def closure(sim, t, expected):
    paths = orders(sim, t)
    exposure = {str(h): set() for h in LISTENERS}
    assert set(sim.face_homes[11]) == set(TOUR)
    # Every initially productive face records 0's cancellation first.
    active = np.flatnonzero(abs(sim.cycles.T @ sim.electric) >= 3)
    assert all(0 in sim.face_homes[i] for i in active)
    for path in paths:
        assert sum(i == 11 for i, w in path) == (2 if expected else 0)
        for h in LISTENERS:
            exposure[str(h)].add(sum(w for i, w in path if h in sim.face_homes[i]))
        assert replay(sim, path)["paid"] == expected
    return dict(
        orders=len(paths),
        lengths=sorted(set(map(len, paths))),
        exposure={h: sorted(values) for h, values in exposure.items()},
    ), paths


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    angle = work_phase.verify()["unit_angle"]
    panels = []
    closures = {}
    replays = {}
    for a, b, t in product((1, -1), repeat=3):
        path = TOUR[::a] + TOUR[::b][1:]
        trials = [trial(path, t, u) for u in INPUTS]
        tags, logs, states = zip(*trials, strict=True)
        close(logs, logs[0])
        sim = states[0]
        assert all(np.array_equal(s.electric, sim.electric) for s in states)
        C = np.array(tags)[:, 0] - np.array(tags)[:, 3]
        close(C[:2], -C[2:])
        Z = (C[0] - C[2] - 1j * (C[1] - C[3])) / 2
        base = reference(sim.mesh, path, t)
        ratio = Z / base
        index = round(float(np.angle(ratio)) / angle)
        close(ratio, np.exp(1j * angle * index))
        assert abs(index) <= 5
        expected = M + 2 * t * index
        assert index == (5 * t if a == b else -5 * t)
        assert expected == int(sim.electric @ sim.electric) - 1
        desc, paths = closure(sim, t, expected)
        group = ("forward" if a == 1 else "reverse") if a == b else "retraced"
        assert desc == closures.setdefault(group, desc)
        if a == t == 1:
            for key, choose in (
                (("short", min), ("long", max)) if expected else (("retraced", min),)
            ):
                replays[key] = replay(sim, choose(paths, key=len), True)
        panels.append(
            dict(
                turns=[a, b],
                t=t,
                index=index,
                release=expected,
                contrast=C[:2].tolist(),
                reference=[float(base.real), float(base.imag)],
                orders=len(paths),
                log10_word=logs[0],
            )
        )
    visibility = min(abs(complex(*row["reference"])) for row in panels)
    assert visibility > 0.055
    assert asin(sqrt(2) * 0.004 / 0.055) + 5 * 0.005 < (angle - 0.005) / 2
    return dict(
        launches=4 * len(panels),
        panels=panels,
        closures=closures,
        replays=replays,
        min_visibility=visibility,
    )


def verify():
    result = collect()
    if not same(result, json.loads(OUT.read_text())):
        raise ValueError("Post-cancellation comparison changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
