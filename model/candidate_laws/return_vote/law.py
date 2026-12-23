"""Return Vote. Two balls per contact choose a question and a comparison."""

from random import Random

import numpy as np
from flint import arb, ctx

from .frames import ports, move
from .instrument import P, expose, blank

vertices = (
    (-1, 2, 0),
    (1, 2, 0),
    (-1, -2, 0),
    (1, -2, 0),
    (0, -1, 2),
    (0, 1, 2),
    (0, -1, -2),
    (0, 1, -2),
    (2, 0, -1),
    (2, 0, 1),
    (-2, 0, -1),
    (-2, 0, 1),
)
# A signed 2 in the vertex table denotes a signed golden ratio.


def unit_axes():
    g = (1 + arb(5).sqrt()) / 2
    coeff = {-2: -g, -1: -1, 0: 0, 1: 1, 2: g}
    return tuple(tuple(coeff[v] for v in row) for row in vertices)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def rechart(word, f, g):
    return tuple(move(x, f, g) for x in word)


def transport(slots, f, g):
    return tuple(rechart(x, f, g) for x in slots)


def receive(book, k, slots):
    if k in book:
        if book[k] != slots:
            raise ValueError("inconsistent duplicate")
        return False
    book[k] = slots
    return True


def read(log, through=None):
    book = {}
    for wave, arrivals in log:
        if through is None or wave <= through:
            for k, slots in arrivals.items():
                if not receive(book, k, slots):
                    raise ValueError("duplicate in incremental record")
    return book


def circuit(order, forward, x, change, *, on_hop=None):
    """One signed bit and its origin per edge per step. Return recognition is local to the owner of a vote."""
    packet = {k: (k, x[k]) for k in order}
    sums = dict(x)
    while True:
        inbox = {}
        for k in order:
            origin, sign = packet[k]
            j = forward[k]
            assert j not in inbox
            if on_hop is not None:
                on_hop(origin, k, j)
            inbox[j] = (origin, sign * change[k])
        arrived = {k: inbox[k][0] == k for k in order}
        if any(arrived.values()):
            assert all(arrived.values())
            break
        for k in order:
            sums[k] += inbox[k][1]
        packet = inbox
    result = {}
    for k in order:
        result[k] = 0 if inbox[k][1] != x[k] else (sums[k] > 0) - (sums[k] < 0)
    # Audit of the simultaneous individual decisions, never a majority oracle.
    assert len({v == 0 for v in result.values()}) == 1
    return result, sums, {k: inbox[k][1] for k in order}


def issue(screen, previous=None):
    _, adj, _, _, sides, _ = screen
    parent = {(k[0], g, h): k for k, (g, h) in (previous or {}).items()}
    desk, addresses = {}, {}
    for (a, b), g in sides.items():
        h = sides[b, a]
        k = parent.get((a, g // 4, h // 4), (a, b))
        assert k not in addresses and h in adj[g]
        addresses[k] = (a, b)
        desk[k] = (g, h)
    if previous:
        assert all(tuple(i // 4 for i in desk[k]) == v for k, v in previous.items())
    return (*screen[:-1], addresses), desk


def generate(seed, attempt, key, charts, reverse):
    """Choose q and the winning local signs from the same two independent ball proposals."""
    streams = [Random(f"free/{seed}/{attempt}/{key}/{i}") for i in (0, 1)]
    pieces = [None, None]
    depths = [0, 0]
    while True:
        with ctx.workprec(max(depths) + 112):
            axes = unit_axes()
            draws = {}
            for i in (1, 0) if reverse else (0, 1):
                while True:
                    old = pieces[i] or (0, 0, 0)
                    part = tuple((v << 32) + streams[i].getrandbits(32) for v in old)
                    pieces[i] = part
                    depths[i] += 32
                    L = 1 << depths[i]
                    point = tuple(arb(2 * a + 1 - L, 1) / L for a in part)
                    norm = dot(point, point)
                    if norm > 1:
                        pieces[i] = None
                        depths[i] = 0
                        continue
                    if not 0 < norm < 1:
                        break
                    ds = tuple(dot(point, axes[j]) for j in charts[i])
                    if any(0 in x for x in ds):
                        break
                    draws[i] = norm, ds
                    break
            if len(draws) < 2:
                continue
            a, b = draws[0][0], draws[1][0]
            if not (a > b or b > a):
                continue
            u = 12 * max(a, b) ** 3
            cell = u.floor().unique_fmpz()
            if cell is None:
                continue
            q = int(cell)
            assert 0 <= q < 12
            left = draws[0][1][charts[0].index(q)] ** 2 / a
            right = draws[1][1][charts[1].index(q)] ** 2 / b
            if not (left > right or right > left):
                continue
            w = int(right > left)
            return (
                q,
                tuple(1 if x > 0 else -1 for x in draws[w][1]),
                charts[w],
                tuple(zip(depths, pieces, strict=True)),
            )


def run(
    mesh, desk, seed, setting=P, reverse=False, *, instrument=None, detector=None,
    on_hop=None, admit=None,
):
    """Keep the live service and vote trace separate.

    With no keyword-only arguments this is ordinary Return Vote. Experiments
    can substitute a calibrated detector, listen at pentagon handoffs, require
    an extra acceptance condition or choose an instrument before publication.
    """
    actuate = expose if detector is None else detector
    _, adj, F, at, _, _ = mesh

    def order(items):
        return sorted(items, reverse=reverse)

    homes = order(adj)
    books = {h: {} for h in homes}
    history = {h: [] for h in homes}
    trace = {}
    readings = {}
    pending = {}
    for a in order({k[0] for k in desk}):
        jobs = order(k for k in desk if k[0] == a)
        out = {desk[k][0]: k for k in jobs}
        forward = {k: out[desk[k][1]] for k in jobs}
        assert len(set(forward.values())) == len(jobs) in (5, 6)
        trace[a] = []
        attempt = 0
        while True:
            draws = {
                k: generate(seed, attempt, k, tuple(F[u, a] for u in desk[k]), reverse)
                for k in jobs
            }
            questions = {k: draws[k][0] for k in jobs}
            incoming, change = {}, {}
            trial = {}
            for k in jobs:
                j = forward[k]
                _, h = desk[k]
                _, row, frame, raw = draws[k]

                def measure(key):
                    q = questions[key]
                    sign = row[frame.index(q)]
                    return actuate(F[h, a], sign * np.eye(12)[q], setting)

                start, end = measure(k), measure(j)
                trial[k] = (raw, start, end)
                # These are detector readings. An unresolved pair is inert.
                x, y = start[0][-1], end[0][-1]
                if x == 0 or y == 0:
                    assert x == y == 0
                    assert (
                        rechart(start, F[h, a], ports)
                        == rechart(end, F[h, a], ports)
                        == blank
                    )
                    continue
                incoming[k] = 1 if x > 0 else -1
                change[k] = 1 if x * y > 0 else -1
            if not incoming:
                trace[a].append([(k, *trial[k], 0, 0, 0) for k in sorted(jobs)])
                break
            assert len(incoming) == len(jobs)
            chosen, total, back = circuit(
                jobs, forward, incoming, change, on_hop=on_hop if len(jobs) == 5 else None
            )
            trace[a].append(
                [(k, *trial[k], total[k], back[k], chosen[k]) for k in sorted(jobs)]
            )
            if not any(chosen.values()) or (
                admit is not None and len(jobs) == 5 and not admit(total[jobs[0]])
            ):
                attempt += 1
                continue
            # Optional precommit experiment. The base law never takes this path.
            if instrument is not None and len(jobs) == 5:
                if not instrument.release(a, forward, questions, chosen):
                    attempt += 1
                    continue
                change = {k: chosen[k] * chosen[forward[k]] for k in jobs}
            for k in jobs:
                _, h = desk[k]
                for key, v in ((k, chosen[k]), (forward[k], change[k] * chosen[k])):
                    assert (h, key) not in pending
                    pending[h, key] = actuate(
                        F[h, a], v * np.eye(12)[questions[key]], setting
                    )
            break
        if not incoming:
            continue
        for k in jobs:
            g, h = desk[k]
            local = pending[g, k], pending[h, k]
            slots = tuple(
                rechart(w, F[u, a], ports) for u, w in zip((g, h), local, strict=True)
            )
            if slots[0] != slots[1] or slots[0] == blank:
                raise ValueError("The measured comparison did not close")
            readings[k] = ((g, h), local)
            for u in (g, h):
                if not receive(books[u], k, transport(slots, ports, F[u, a])):
                    raise ValueError("Duplicate originating address")

    def add(wave, delta, corner):
        for h in homes:
            if delta[h]:
                history[h].append(
                    (
                        wave,
                        {
                            k: transport(slots, F[h, k[0]], ports) if corner else slots
                            for k, slots in delta[h].items()
                        },
                    )
                )

    add(0, books, True)

    def advance(front, corner):
        delta = {h: {} for h in homes}
        for h in homes:
            for j in order(adj[h]):
                for k in order(front[h]):
                    a = k[0]
                    if corner and a not in at[j]:
                        continue
                    x = front[h][k]
                    if corner:
                        x = transport(x, F[h, a], F[j, a])
                    if receive(books[j], k, x):
                        delta[j][k] = x
        return delta

    front = {h: dict(b) for h, b in books.items()}
    for wave in (1, 2):
        front = advance(front, True)
        add(wave, front, True)
    # Export each local archive into the comparison alphabet, only after
    # the two contact rounds. No central result or recipient list is sent.
    books = {
        h: {k: transport(x, F[h, k[0]], ports) for k, x in b.items()}
        for h, b in books.items()
    }
    front = {h: dict(b) for h, b in books.items()}
    while any(front.values()):
        front = advance(front, False)
        wave += 1
        add(wave, front, False)
    return (readings, history), trace
