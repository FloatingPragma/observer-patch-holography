"""Calibrate only from event records after deleting all cross-home ordering."""

from collections import defaultdict
from fractions import Fraction
import numpy as np
from .tickets import require


def lists(data):
    # No times for silent records. The row address does not survive this function.
    answer = defaultdict(list)
    for t, h, k in zip(*np.nonzero(data[:, :, 1:])):
        reading = int(data[t, h, 0])
        require(reading > 0, "mark without a watch")
        answer[int(k) + 1].append((int(h), reading, int(data[t, h, k + 1])))
    return {col: sorted(v) for col, v in answer.items()}


def one(marks, key):
    require(len(marks.get(key, ())) == 1, "lost or duplicated reading")
    return marks[key][0]


def probe(marks, col, reverse):
    readings = [one(marks, col + i) for i in [0, 4, 1, 2, 5, 3]]
    a, b = (1, 0) if reverse else (0, 1)
    require([h for h, t, x in readings] == [a, 3, b, b, 3, a], "wrong tap")
    require(all(x == 1 for h, t, x in readings), "unresolved probe")
    return [t for h, t, x in readings]


def calibrate(first, second):
    # Map each display into home 0 units. No access to the emitter schedule.
    a, c, b, v, z, r = first
    A, C, B, _, _, _ = second
    require(A > a and B > b and C > c, "clock order")
    f = Fraction(A - a, B - b)
    g = Fraction(A - a, C - c)
    far = (r - a - f * (v - b)) / 2
    near = (r - a - g * (z - c)) / 2
    require(0 < near < far, "range")
    return {0: (Fraction(1), 0), 3: (g, a + near - g * c), 1: (f, a + far - f * b)}, {
        0: 0,
        3: near,
        1: far,
    }


def watch(marks, base):
    model, r = calibrate(probe(marks, base, False), probe(marks, base + 6, False))

    def time(h, x):
        return model[h][0] * x + model[h][1]

    for rev in (0, 1):
        a, b = (1, 0) if rev else (0, 1)
        home = [a, 3, b, b, 3, a]
        for j in range(3):
            u = probe(marks, base + 24 * rev + 6 * j, rev)
            instants = [time(h, x) for h, x in zip(home, u, strict=True)]
            require(
                all(
                    instants[i + 1] - instants[i] == abs(r[home[i + 1]] - r[home[i]])
                    for i in (0, 1, 3, 4)
                ),
                "cross check",
            )
            require(instants[3] - instants[2] == [0, 2, 1][j], "wait")
        require(all(base + 24 * rev + 18 + i not in marks for i in range(6)), "false return")
    return time, r


def score(records, rest):
    answer = []
    for j, width in enumerate([1, 3, 14, 15, 16]):
        base = 221 + 48 * j
        local, range_map = watch(records, base)
        require(range_map[3] == width and range_map[1] == 2 * width, "pulse calibration")
        if not j:
            reference = range_map
        for rev in (0, 1):
            s, t = (1, 0) if rev else (0, 1)
            for n in (0, 1):
                k = 1 + 11 * (4 * j + 2 * rev + n)

                def counter(i):
                    return one(records, k + i)[2]

                f, back = counter(0), counter(3)
                E = rest + f - back
                P = f + back
                require(counter(8) + counter(9) == E and counter(9) - counter(8) == P, "release")
                require(counter(6) == counter(10) - counter(1) == P, "mirror")
                home, begin, _ = one(records, k + 2)
                require(home == s, "wrong origin")
                trace = [(local(home, begin), home, 0)] + sorted(
                    (local(h, tick), h, c - 1) for h, tick, c in records[k + 4]
                )
                require([p[1] for p in trace] == [s, 3, t, 3, s], "journey")
                for phase, col in ((2, 5), (4, 7)):
                    h, d, _ = one(records, k + col)
                    require((local(h, d), h) == trace[phase][:2], "reunion")
                require(all(x[0].denominator == 1 for x in trace), "fraction")
                legs = []
                for (u, h, x), (v, k0, y) in zip(trace, trace[1:]):
                    D = int(v - u)
                    L = int(abs(range_map[k0] - range_map[h]))
                    T = y - x
                    fast = int(abs(reference[k0] - reference[h]))
                    legs.append([D, T, L, D * D - T * T - L * L, D * D - T * T - fast * fast])
                exact = all(d * P == l * E and t0 * P == l * rest for d, t0, l, _, _ in legs)
                require(exact == (width % (3 if n == 0 else 15) == 0), "unexpected timing")
                if width == 15:
                    require(
                        exact and all(z == 0 and alt > 0 for _, _, _, z, alt in legs),
                        "alternate pulse",
                    )
                answer.append(dict(width=width, reverse=bool(rev), input=f, exact=exact, legs=legs))
    return answer
