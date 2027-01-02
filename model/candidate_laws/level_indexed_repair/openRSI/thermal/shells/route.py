"""Read exact round trips and price them on the two raw additive clocks."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fronts.py"))
P = run_path(str(HERE.parent / "past_93.py"))
ROUTE = (19, 8, 3, 10, 23, 40)


def trace(words, raw, start, reverse, source=19):
    """Return each launch and either (turn, return, x, y, segments) or None.

    The echo price is x + c*y. Launch, turn and return count local receipts
    from the supplied cut. The marks used to price each echo are absolute.
    """
    assert source in (19, 40)
    side = int(source == 40)
    path = ROUTE[::-1] if side else ROUTE
    tape = P["decode"](words, reverse)
    data = {u: bytes.fromhex(w) for u, w in zip(P["D"], words, strict=True)}
    for u, v, m in ((19, 8, raw[0]), (40, 23, raw[1])):
        assert tape[u][::2] == [v] * len(m)
        assert len(tape[u]) == 2 * len(m) and max(tape[u][1::2]) <= 0

    # Match directed payments by ordinal, with no schedule dates.
    out, incoming = defaultdict(list), defaultdict(list)
    for u, w in tape.items():
        for pos, s in enumerate(w):
            if s < 0:
                out[u, -s].append(pos)
            if s > 0:
                incoming[s, u].append(pos)
    assert out.keys() == incoming.keys()
    take = {
        (u, p): q
        for (u, v), sends in out.items()
        for p, q in zip(sends, incoming[u, v], strict=True)
    }

    def leg(route, receipt):
        pos = 2 * (receipt - 1)
        segments = []
        for u, v in pairwise(route):
            w = tape[u]
            left = pos
            while left and w[left - 1] > 0:
                left -= 1
            try:
                send = w.index(-v, pos + 1)
            except ValueError:
                return None, ()
            # Include incoming payers before the matched receipt, the matched
            # position, and every entry through the first onward issue.
            segments.append((pos - left, data[u][left : send + 1]))
            pos = take[u, send]
        assert pos % 2 == 0
        return 1 + pos // 2, tuple(segments)

    def fresh(at, j, i):
        if j is None:
            return False
        mark = start[1 - at] + i
        f = raw[at]
        return f[j - 1] == mark and (j == 1 or f[j - 2] < mark)

    result = {}
    for pos, v in enumerate(tape[source]):
        if v != -path[1]:
            continue
        assert pos % 2
        i = 1 + pos // 2
        result[i] = None
        j, first = leg(path, i)
        if not fresh(1 - side, j, i):
            continue
        k, second = leg(path[::-1], j)
        if not fresh(side, k, j):
            continue
        own, other = k - i, raw[side][k - 1] - raw[side][i - 1]
        x, y = (other, own) if side else (own, other)
        result[i] = (j, k, x, y, (first, second))
    return result


def price(echo, c):
    return None if echo is None else echo[2] + c * echo[3]


def forecast(i, known, start40):
    """At launch i use its current carried mark and the opening credit at 40."""
    turn = i + 2
    return turn, i + 5 - Q(start40 + turn - known, 3)


def fit(series):
    a, b = series[5], series[8]
    assert a[:4] == (7, 9, 4, 3) and b[:4] == (10, 11, 3, 6)
    assert a[-1] != b[-1]
    return Q(b[2] - a[2], a[3] - b[3])


def placements():
    # Follow both endpoint marks regardless of path, then require the fixed
    # relay sequence. An absent exact echo is distinct from a wrong date.
    both = run_path(str(HERE / "both.py"))
    name, digest = both["PANELS"][3120]
    data = F["R"]["read"](HERE / (name + ".json.gz"), digest)
    assert [k for k, *_ in data] == [[p, 0, 0, 1, 113, 118] for p in (False, True)]
    expected = {
        (3, 10): (300, 300, 0),
        (3, 38): (300, 300, 0),
        (21, 10): (150, 75, 75),
        (21, 38): (0, 0, 300),
    }
    for key, *rows in data:
        assert [r[0] for r in rows] == [[a, 3120, b, 3120] for a, b in expected]
        for (a, _, b, _), start, (words, raw) in rows:
            f = F["clip"](raw, start)
            at19, at40 = map(both["increases"], f)
            fixed = trace(words, raw, start, key[0])
            right = on_path = absent = 0
            for i in range(5, 903, 3):
                j = at40[i]
                k = at19[j]
                assert j == i + 2
                prediction = forecast(i, raw[0][i - 1], start[1])
                previous = at19[j - 3] - (j - 2)
                current = k - (j + 1)
                assert previous in (0, 1) and current in (0, 1)
                assert prediction[1] == i + 4 - previous
                hit = prediction == (j, k)
                right += hit
                if fixed[i] is None:
                    absent += 1
                else:
                    assert fixed[i][:2] == (j, k)
                    on_path += hit
            assert (right, on_path, absent) == expected[a, b]


def check():
    placements()
    rows = F["read"]()
    key, *trials = rows[1]
    assert not key[0] and key[3] == 1
    balanced = trials[5]
    c = fit(trace(*balanced[2], balanced[1], False))
    assert c == Q(1, 3)
    lengths = (8, 19, 30, 40, 50, 40, 29, 19, 8)
    n = 0
    for key, *trials in rows:
        rev, cmd = key[0], key[3]
        for idx in range(1, 10):
            if not cmd and idx != 5:
                continue
            grants, start, *laps = trials[idx]
            assert grants == [3, 104 * idx, 10, 1040 - 104 * idx]
            assert len(laps) == 3
            for lap, (words, raw) in enumerate(laps):
                a = trace(words, raw, start, rev)
                if cmd:
                    n += 1
                    assert a[2][:4] == (4, 5, 3, 3)
                    assert a[2][-1] == a[8][-1]
                    assert fit(a) == c and price(a[2], c) == 4
                    count = 0
                    for i in list(a)[1:]:
                        if price(a[i], c) != 5:
                            break
                        count += 1
                    assert count == lengths[idx - 1]
                    if idx == 1:
                        assert a[29][:4] == (31, 32, 3, 3)
                    if idx == 3:
                        assert [raw[0][i - 1] for i in (2, 5, 8, 11)] == [
                            v + 180 * lap for v in (123, 126, 126, 132)
                        ]
                if idx == 5:
                    b = trace(words, raw, start, rev, 40)
                    assert list(a) == list(range(2, 156, 3))
                    assert list(b) == list(range(1, 156, 3))
                    pa = [price(t, c) for t in a.values()]
                    pb = [price(t, c) for t in b.values()]
                    if cmd:
                        assert pa == [4] + [5] * 50 + [None]
                        for i in range(11, 153, 3):
                            expected = forecast(i, raw[0][i - 1], start[1])
                            assert a[i][:2] == expected
                        assert forecast(2, raw[0][1], start[1]) == (4, 6)
                        assert pb.count(4) == 26 and pb.count(None) == 26
                    else:
                        assert pa.count(4) == 25 and pa.count(None) == 27
                        assert pb == [Q(11, 3), 4] * 25 + [Q(11, 3), None]
                start = [s + len(z) for s, z in zip(start, raw, strict=True)]
    assert n == 54
    print("c", c, "price 5 after startup, consecutive counts", lengths)
    print(n, "same-word startup controls. Both priorities and three exposures.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
