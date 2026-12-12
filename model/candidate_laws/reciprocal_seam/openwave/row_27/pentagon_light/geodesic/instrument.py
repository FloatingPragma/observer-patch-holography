"""First signed mean returns and material hand readings on the complete sphere."""

from math import sqrt
import numpy as np

from ..atlas import direction, first, rim, require
from ..detector import MAX_BANKS, THRESHOLD, UNIT, hands, match


def turn(x, y):
    return round((direction(x) - direction(y) + 180) % 360 - 180, 6)


def vector(n, counts):
    """Resolve integer distances along two adjacent directions from side fractions."""
    v = [max(0, c) for c in counts]
    require(min(counts) >= -1 and sum(v) > 6, "No resolved directional reading")
    k = [round(n * c / sum(v)) for c in v]
    error = 7 * n / (sum(v) - 6)
    require(
        sum(k) == n
        and max(abs(n * c / sum(v) - a) for c, a in zip(v, k, strict=True))
        <= error
        < 0.5,
        "Unresolved sector fraction",
    )
    require(any(k[i] + k[i - 1] == n for i in range(6)), "More than two adjacent sides")
    a = max(k)
    return k, n * n - a * (n - a)


def hand(det, a, start, stop):
    """Hold the same detector cadence across a complete two-stop return."""
    edge = rim(det.s, a)[0]
    require(tuple(sorted(edge)) in det.idx, "Missing local hand")
    t = 17
    banks = hands.hand_counts(start, stop, 1.0, det.rng.uniform(-3, 3), t, det.rng)[
        "moved_and_quarter_turned"
    ]
    det.banks += 2 * t
    require(det.banks <= MAX_BANKS, "Too many comparisons")
    log, unc = hands.read_hand(banks, MAX_BANKS)
    span = log[-1] - log[0]
    require(abs(span - stop + start) <= 2 * unc, "Clock comparison")
    return dict(
        edge=edge, banks=banks, radians=hands.outward([span - 2 * unc, span + 2 * unc])
    )


def instrument(det, f):
    ports = [det.idx[tuple(sorted(s))] for s in rim(det.s, f)]
    i = det.faces[f]
    return i, ports, det.ch.C[:, i].toarray().ravel()


def echo(det, a, via, b):
    """Four legs. A transponder fires after observing both signed marks.
    Adjacent columns isolate each mark from all previously circulating fields.
    """
    path = [a, via, b, via, a]
    ports = [instrument(det, f) for f in path]
    E = np.zeros((det.ch.S, 9))
    B = np.zeros((det.ch.F, 9))
    start = 0
    events = []
    for n in range(32):
        i = len(events)
        j = i // 2
        if n - start in (0, 1):
            k = 2 * j + (n - start)
            E[:, k + 1 :] += (-1) ** (n - start) * ports[j][2][:, None]
        dst, ids, d = ports[j + 1]
        raw = np.rint(UNIT * E[ids, i : i + 2]).astype(np.int64)
        det.step.step(E, B)
        z = np.rint(UNIT * B[dst, i : i + 2]).astype(np.int64)
        level = int((-1) ** i * (z[1] - z[0]))
        if abs(level) <= THRESHOLD:
            continue
        counts = list(map(int, (-1) ** (i + 1) * (raw[:, 1] - raw[:, 0]) * d[ids]))
        require(level > 0 and min(counts) >= -1, "Unexpected sign")
        if i % 2:
            prev = events[-1]
            require(
                prev["at"] == n
                and abs(prev["level"] - level) <= 2
                and max(abs(x - y) for x, y in zip(prev["sides"], counts, strict=True))
                <= 2,
                "Lost return mark",
            )
            events.append(dict(at=n + 1, level=level))
            start = n + 1
        else:
            k, d2 = vector(n + 1 - start, counts)
            events.append(
                dict(at=n + 1, level=level, sides=counts, coeff=k, length_squared=d2)
            )
        if len(events) == 8:
            break
    require(len(events) == 8, "Missing relay")
    for i, (origin, end) in enumerate(zip(path[:-1], path[1:], strict=True)):
        expected = first(det.s, 0, origin, end)
        start_at = events[2 * i - 1]["at"] if i else 0
        e = events[2 * i]
        match(expected, dict(at=e["at"], sides=e["sides"], delta=e["level"]), start_at)
        require(expected["paths"] == expected["bypassing_centre"], "Route touches apex")
    call, receive, reply, home = events[::2]
    require(abs(turn(call["coeff"], reply["coeff"])) == 180, "Steering at relay")
    require(
        call["coeff"] != reply["coeff"]
        and call["length_squared"] == home["length_squared"]
        and receive["length_squared"] == reply["length_squared"],
        "Nonreciprocal leg",
    )
    return dict(
        path=path,
        events=events,
        length=round(sqrt(call["length_squared"]) + sqrt(receive["length_squared"]), 9),
        clock=hand(det, a, 0, start),
    )


def unrelayed(det, a, b, stop):
    """A single signed launch. Keep paired electric samples and magnetic counters."""
    _, _, source = instrument(det, a)
    i, ports, d = instrument(det, b)
    E = source[:, None].copy().astype(float)
    B = np.zeros((det.ch.F, 1))
    marks = []
    for n in range(stop):
        if n == 1:
            E[:, 0] -= source
        sides = list(map(int, np.rint(-UNIT * E[ports, 0] * d[ports])))
        det.step.step(E, B)
        marks.append(dict(at=n + 1, magnetic=round(UNIT * float(B[i, 0])), sides=sides))
    return marks
