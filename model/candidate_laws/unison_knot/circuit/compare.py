"""Count the carried unit, the simultaneous reads and the two source strokes."""

import json

import numpy as np
from ...unison_reply import front, packet
from .. import predict
from . import read, detour, spaced, exit as depart, seal


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-10)


def trace(arm, path, fixed):
    i, t, h = arm
    words = front._words(i)
    mesh = front.field.layout(i)
    if len(words) != 2 or i["stop_flags"][:2] != [3, 3] or i["stop_flags"][2] == 3:
        raise ValueError("expected exactly two writes")
    f, g = front._gains(mesh, words, t["lab"])
    loads = np.array(i["initial_loads"])
    opening = np.ones(20, int)
    opening[[1, 2, 3, 4, 6, 7, 8, 16, 17]] = 0
    opening[13] = 2
    equal(loads, opening)
    equal(t["lab"][0], i["partners"])
    joints = []
    route = [0]
    for k, row in enumerate(t["lab"]):
        count = 0
        for a, b in front._contacts(row):
            w, v = (words[k, x, list(row[x]).index(y)] for x, y in ((a, b), (b, a)))
            x, y, r, s = (w // lump % 3 for lump in (27, 9, 3, 1))
            if (
                v != 27 * y + 9 * x + 3 * s + r
                or x + y != r + s
                or x != loads[a]
                or y != loads[b]
            ):
                raise ValueError("invalid pair")
            if x == y != 1:
                count += 1
                if not k and route[-1] in (a, b):
                    raise ValueError("joint sign on the travelling single")
            if k == 0 and x != r:
                if (x, y, r, s) == (1, 0, 0, 1):
                    source, target = a, b
                elif (x, y, r, s) == (0, 1, 1, 0):
                    source, target = b, a
                else:
                    raise ValueError("unexpected transfer")
                if source != route[-1]:
                    raise ValueError("different traveller")
                route.append(target)
            loads[a], loads[b] = r, s
        joints.append(count)
        equal(loads, opening if k == 0 else i["final_loads"])
    if route != path or int(f @ f) != len(path) - 1:
        raise ValueError("lost the returning single")
    turns = (t["lo"] - t["hi"]) / np.sqrt(12)
    equal(abs(turns if fixed else turns[0]), 2 * np.pi)
    equal(np.flatnonzero(h[0]), [0])
    initial = np.eye(5, dtype=complex)[:, [0, 3]].sum(axis=1) / np.sqrt(2)
    equal(t["view"][0, 0], initial)
    p0 = float(abs(np.vdot(initial, predict._tick() @ initial)) ** 2)
    if fixed:
        goal = np.zeros(30, int)
        goal[[15, 11]] = [1, -1]
        equal(g, goal)
        equal(np.flatnonzero(h[1]), [12, 13, 17])
        for home in (12, 13, 17):
            equal(t["view"][1, home], np.eye(5)[3])
    # The only inputs to this forecast are the first full turns and
    # two lists of signed transfers. Withhold both closes and both traces.
    z, ring = read.rings(mesh, f)
    u = front.field.drift(f[:, None, None] * front.field.Y)
    loops, grad = front.field.loops_and_gradient(mesh, u)
    equal(loops - [3, 0, 2, 0], ring)
    e = (f + g)[:, None, None] * front.field.Y - front.field.H * grad
    last = e[:, :3, :3].trace(axis1=1, axis2=2).imag
    energy = 0.1 * np.vdot(e, e).real
    end, _ = front.field.loops_and_gradient(mesh, u @ front.field.drift(e))
    potential = 1.2 * (1 - (end[:, 0] + end[:, 2]) / 5).sum()
    a, b = int(f @ f), int(g @ g + 2 * f @ g)
    return dict(
        route=route,
        joints=joints,
        plus0=p0,
        words0=words[0, 0].tolist(),
        signs0=int(h[0, 0]),
        circulation=z.tolist(),
        first=a / 12,
        second=b / 12,
        overlap=int(f @ g),
        total=(a + b) / 12,
        midpoint=float((a + (f + last) @ g) / 12),
        closing_KV=float(energy + potential),
    ), (f, g, ring, last)


def compare(pair, terminal, fixed, symmetric=False):
    i, t, h = short = pair[0]
    j, u, y = long = pair[1]
    for key in ("ballots", "final_loads", "initial_loads", "faces", "partners"):
        if i[key] != j[key]:
            raise ValueError("changed " + key)
    equal(h, y)
    equal(t["view"], u["view"])
    a, (f, g, r, v) = trace(short, detour.SHORT, fixed)
    b, (F, G, R, V) = trace(long, detour.LONG, fixed)
    equal(g, G)
    equal(t["rate"][0], u["rate"][0])
    equal(np.flatnonzero(t["lo"][0] != u["lo"][0]), [3])
    if symmetric:
        for label in ("lo", "hi"):
            equal(abs(t[label][0]), abs(u[label][0]))
        equal(t["lo"][0, 3], u["hi"][0, 3])
        equal(t["hi"][0, 3], u["lo"][0, 3])
    else:
        equal(t["hi"][0], u["hi"][0])
    # Compare measured changes using shared errors, including all later gains.
    dm = ((u["lo"] + u["hi"]) - (t["lo"] + t["hi"]))[1] / 2
    dc = u["close"] - t["close"]
    errors = [
        dm - (F - f),
        dc[0] - (F - f),
        dc[1] - (V - v),
        u["rate"][1] - t["rate"][1] - (R - r),
    ]
    diff = max(float(abs(x).max()) for x in errors)
    if diff > 1e-10:
        raise ValueError("meter forecast")
    measured1 = (F @ F - f @ f) / 12
    measured2 = dm @ g / 6
    measured_mid = measured1 + (dm + dc[1]) @ g / 12
    equal(
        [measured1, measured2, measured_mid],
        [
            b["first"] - a["first"],
            b["second"] - a["second"],
            b["midpoint"] - a["midpoint"],
        ],
    )
    return dict(
        short=a,
        long=b,
        readouts=h.tolist(),
        max_error=diff,
        work_difference=float(measured1 + measured2),
        mid_difference=float(measured_mid),
        different_seals=np.flatnonzero(terminal[0] != terminal[1]).tolist(),
    )


def groups(driver):
    arms = dict(driver.load())
    book = json.loads(driver.BOOK.read_bytes())["cases"]
    if len(arms) != len(book):
        raise ValueError("incomplete delivery")
    for k in range(0, len(arms), 2):
        keys = list(arms)[k : k + 2]
        yield [arms[x] for x in keys], np.array([book[x]["terminal"] for x in keys])


def rows_by_edge(arm, k):
    i, t, _ = arm
    mesh = front.field.layout(i)
    words = front._words(i)[k]
    return np.array(
        [
            [words[a, list(t["lab"][k, a]).index(b)] for a, b in ((x, y), (y, x))]
            for x, y in mesh.pair
        ]
    )


def independent_writes(a, b):
    # Compare the first history across exits at fixed route, then the
    # second edge-indexed load words across routes for each exit.
    for left, right in zip(a, b, strict=True):
        equal(rows_by_edge(left, 0), rows_by_edge(right, 0))
        for k, x in left[1].items():
            equal(x[0], right[1][k][0])
        equal(left[2][0], right[2][0])
    for x, y in (a, b):
        equal(rows_by_edge(x, 1), rows_by_edge(y, 1))


def report():
    failed, _ = next(groups(detour))
    for i, t, h in failed:
        if len(h) != 1 or front._words(i)[0, 12, 0] != 58 or t["lab"][0, 12, 0] != 17:
            raise ValueError("failed placement")
        equal(np.flatnonzero(h[0]), [0, 12, 17])
    independent_writes(next(groups(spaced))[0], next(groups(depart))[0])
    free = compare(*next(groups(spaced)), False)
    held = compare(*next(groups(depart)), True)
    latest = [compare(*pair, True, True) for pair in groups(seal)]
    if len(latest) != 16:
        raise ValueError("repeats")
    return dict(
        receipts={
            x.BOOK.name: packet.digest(x.BOOK) for x in (detour, spaced, depart, seal)
        },
        failed_signs=[h[0, [0, 12, 17]].tolist() for i, t, h in failed],
        free=free,
        separate=held,
        repeats=dict(
            complete_matches=sum(not x["different_seals"] for x in latest),
            different_seals=[x["different_seals"] for x in latest],
            maximum_error=max(x["max_error"] for x in latest),
            differences=[x["work_difference"] for x in latest],
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
