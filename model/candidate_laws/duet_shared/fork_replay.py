"""Audit Duet draws in the upper sector without invoking the comparison method."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
from math import exp, pi, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import flight, fork_clock as reader, fork_trial as trial


@lru_cache(maxsize=1)
def layout():
    mesh, _, cycles = flight.layout()
    endpoints = mesh.pair.tolist()
    edges = [np.flatnonzero(c).tolist() for c in cycles.T]
    faces = [sorted({h for i in ring for h in endpoints[i]}) for ring in edges]
    turns = {
        (i, j): duet.pulse(int(port), (2 * j - 1) * pi / 6)[3:, 3:]
        for i, port in enumerate(mesh.port)
        for j in (0, 1)
    }
    return endpoints, edges, faces, cycles.T.tolist(), turns


def measure(answers, rng, receivers, rays, booked):
    for h in receivers:
        u = rng.random()
        answers.append(["work", h, 0 if u < 2 / 15 else 1 if u < 4 / 15 else 3, None])
    for h in receivers:
        u = rng.random()
        p = abs(rays[h][0]) ** 2 / float(np.vdot(rays[h], rays[h]).real)
        if booked:
            k = 3 if u < p else 4
            rays[h] = np.eye(2)[k - 3]
        else:
            # At the final motion the native analyser splits the upper
            # level 3 weight equally between the answers 0 and 3.
            k = 0 if u < p / 2 else 3 if u < p else 4
        answers.append(["phase", h, k, None])


def check(r, rows):
    pairs, edges, faces, cycles, turns = layout()
    route = tuple(r["route"])
    assert route == trial.routes()[r["code"]]
    a, b, c = route
    src = r["source"]
    sign = r["sign"]
    load = [1] * 20
    load[a], load[c], load[0] = 1 + src, 1 - src, 1 + sign
    spare = [0] * 20
    spare[a] = spare[b] = 1
    field = [0] * 30
    rays = [np.array([0.0, 1.0]) for _ in load]
    book = iter(trial.booking(route, sign, src))
    event = next(book)
    rng = np.random.default_rng([r["seed"], 0])
    shared = r["law"] == "duet_shared"
    p = exp((sqrt(5) - 3) / 32)
    for n, (kind, i, j, homes, before, after, bits, action) in enumerate(rows):
        booked = n < r["booked"]
        if booked:
            assert event and (event.kind, event.index, event.choice) == (kind, i, j)
        else:
            if n == r["booked"]:
                assert event is None and not any(spare) and load[6] == 1 + sign
                assert sum(x * x for x in field) == 3
                rng = np.random.default_rng([r["seed"], 1])
            u = rng.random()
            assert kind == ("load" if u < 0.65 else ("face" if u < 0.90 else "reserve"))
            assert i == rng.integers(12 if kind == "face" else 30)
            assert j == rng.integers(5 if kind == "face" else 2)
        assert homes == (faces[i] if kind == "face" else pairs[i])
        touched = edges[i] if kind == "face" else [i]

        def snapshot():
            return [
                [load[h] for h in homes],
                [6 + spare[h] for h in homes],
                [field[e] for e in touched],
            ]

        assert before == snapshot()
        draw = rng.random() if shared else None
        answers = []
        for h in homes:
            z = exp(-spare[h] / 32)
            admit = bool(draw < z) if shared else None
            ready = rng.random() < p * (1 if shared else z) and admit is not False
            answers.append(["readiness", h, "ready" if ready else "wait", admit])
        if any(x[2] == "wait" for x in answers):
            predicted = "waiting"
        elif kind == "reserve":
            donor, dest = homes[j], homes[1 - j]
            predicted = "empty_reserve"
            if spare[donor]:
                spare[donor] -= 1
                spare[dest] += 1
                predicted = "transferred"
        elif kind == "face":
            d = sum(field[e] * cycles[i][e] for e in touched)
            predicted = "stable"
            if abs(d) > 2:
                for e in touched:
                    field[e] -= cycles[i][e] * (1 if d > 0 else -1)
                spare[homes[j]] += 2 * (2 * abs(d) - 5)
                predicted = "released"
        else:
            x, y = homes
            l, m = load[x], load[y]
            strict = abs(m - l) == 2
            diff = (m - l) // 2 if strict else m - l
            bill = (field[i] + diff) ** 2 - field[i] ** 2 - 2 * int(strict)
            if bill > min(spare[x], spare[y]):
                predicted = "insufficient_reserve"
            else:
                predicted = "quiet" if l == m else ("strict" if strict else "odd")
                t = turns[i, j]
                rays[x], rays[y] = t @ rays[x], t.conj().T @ rays[y]
                if strict or l != m and (l + m) // 2 + j != l:
                    field[i] += diff
                    load[x] += diff
                    load[y] -= diff
                    spare[x], spare[y] = spare[y] - bill, spare[x] - bill
                    rays[x], rays[y] = rays[y], rays[x]
                    receivers = [h for h in homes if load[h] == 1]
                    measure(answers, rng, receivers, rays, booked)
        assert (predicted, answers, snapshot()) == (action, bits, after), (r["seed"], n)
        if booked and action != "waiting":
            event = next(book, None)
        terminal = not booked and (action == "released" or before[0] != after[0])
        assert terminal == (n + 1 == len(rows))
    return len(rows)


def replay(folder, r):
    rows = reader.packet(folder, r)
    size = check(r, rows)
    last = rows[-1]
    result = "release" if last[0] == "face" else "return" if 0 in last[3] else "forward"
    counts = Counter(
        h
        for row in rows[r["booked"] :]
        for kind, h, bit, _ in row[6]
        if kind == "readiness" and bit == "ready"
    )
    return size, result, counts[6], counts[0]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    folder = Path(sys.argv[1])
    runs = reader.cases(folder)
    with ProcessPoolExecutor(max_workers=4) as pool:
        totals = list(pool.map(partial(replay, folder), runs, chunksize=20))
    print(len(totals), "releases,", sum(x[0] for x in totals), "comparisons")
    for law in flight.LAWS:
        subset = [t for r, t in zip(runs, totals, strict=True) if r["law"] == law]
        print(
            law,
            Counter(t[1] for t in subset),
            "ticks at 6",
            sum(t[2] for t in subset),
            "paired difference",
            sum(t[3] - t[2] for t in subset if t[1] == "return"),
        )
