"""A clock comparison from three replies, with a shorter source control."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "drift.py"))
DIGEST = "9b9118ed094a057f324cf19142150d8973315e5e1a95554862bab2ada0e2fc31"
SIZES = ((120, 360), (120, 240), (80, 160), (40, 240))


def entries(w, u, v, ordinals):
    hits = [j for j, value in enumerate(w[u], 1) if value == v]
    return tuple(hits[i - 1] for i in ordinals)


def fraction(t):
    first, middle, last = t
    assert first < middle < last
    return Q(middle - first, last - first)


def compare(w, rev, a, control):
    pulses = (4, 13, 16)
    replies = (2, 5, 6)
    send = entries(w, 40, -23, replies)
    assert send == tuple(i + 1 for i in entries(w, 40, 23, pulses)) == (8, 26, 32)
    received = entries(w, 23, 40, replies)
    issued = entries(w, 23, -10, pulses)
    arrived = entries(w, 10, 23, pulses)
    gaps = tuple(s - r for s, r in zip(issued, received, strict=True))
    early = tuple(g > 0 for g in gaps)
    X, P, S, Y = map(fraction, (send, received, issued, arrived))
    assert X == Q(3, 4)
    if control:
        if a == 21:
            assert early == (False, False, True)
        # No prediction was registered for Y in the controls.
        assert Y == ((Q(28, 37) if rev else Q(83, 110)) if a == 3 else Q(65, 92))
        return "control", a, Y
    if a == 3:
        assert early == (True, False, True) and Y < X
        assert (P, S, Y) == (Q(7, 9), Q(53, 72), Q(85, 116))
    else:
        assert early == (False, True, False) and Y > X
        assert (P, S, Y) == (Q(13, 18), Q(55, 72), Q(65, 86) if rev else Q(33, 43))
    assert (P > S) == (X > Y) and P != X and S != Y
    residual = arrived[1] - (1 - X) * arrived[0] - X * arrived[2]
    assert residual == (-2 if a == 3 else Q(1 if rev else 3, 2))
    assert abs(residual) >= Q(1, 2)
    if rev and a == 21:
        # An error of a quarter of an entry suffices to reach equality.
        adjusted = [t + Q(sign, 4) for t, sign in zip(arrived, (1, -1, 1), strict=True)]
        assert fraction(adjusted) == X
    # Relative delay spread forced by the issue and receipt clocks.
    assert abs(P - X) == Q(1, 36)
    assert received[2] - received[0] == issued[2] - issued[0] == 72
    # If both end clocks assign 3/4, the middle total delay has this
    # excess over the interpolated delays when 23 counts signed entries.
    excess = (1 - X) * gaps[0] + X * gaps[2] - gaps[1]
    assert excess == (3 if a == 3 else -3)
    return "prediction", a, Y


def check():
    data = D["F"]["R"]["read"](HERE / "three.json.gz", DIGEST)
    assert [k for k, *_ in data] == [[p, 0, 0, 1, 113, 118] for p in (False, True)]
    count = Counter()
    for key, *rows in data:
        assert [q[0] for q in rows] == [
            [a, x, 10, y] for x, y in SIZES for a in (3, 21)
        ]
        for trial in rows:
            D["read"](trial, key[0])
            a, x, _, _ = trial[0]
            w = D["P"]["B"]["P"]["decode"](trial[2][0], key[0])
            result = compare(w, key[0], a, x == 40)
            count[result[0]] += 1
            print(key[0], trial[0], *result)
    assert count == {"prediction": 12, "control": 4}
    print(count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
