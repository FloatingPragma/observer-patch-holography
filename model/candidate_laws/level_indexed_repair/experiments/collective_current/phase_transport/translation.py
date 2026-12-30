"""Signed changes predicted from the prepared receipt pattern alone."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path


lab = run_path(str(Path(__file__).resolve().with_name("opening_chart.py")))
step = lab["STEPS"]
add = lab["add"]
line = lab["line"]


def background(x, parity, second, hands):
    """First door and count on this visit. Odd departures follow even ones."""
    b = x[1] % 2
    n = 1 + b if parity == 0 else arrivals(hands[0], b)
    h = hands[parity][b]
    return ((h + n) % 3, 3 - n) if second else (h, n)


def arrivals(even, b):
    # At an odd destination the even payer on side i lies one step back.
    count = 0
    for i, (_, dy) in enumerate(step):
        stripe = (b - dy) % 2
        count += (i - even[stripe]) % 3 < 1 + stripe
    return count


def repeating(hands):
    for parity, second, b in product(range(2), range(2), range(2)):
        x = (0, b)
        incoming = 0
        for i, delta in enumerate(step):
            u = add(x, delta, 1 - 2 * parity)
            h, n = background(u, 1 - parity, second ^ (1 - parity), hands)
            incoming += (i - h) % 3 < n
        _, needed = background(x, parity, second, hands)
        if needed not in (1, 2) or incoming != needed:
            return False
    return True


def hop(hands, t, x, sign):
    """t starts at zero for the first departure. Return the next marker."""
    h, n = background(x, t % 2, t % 4 >= 2, hands)
    k = (h + n - int(sign < 0)) % 3
    return add(x, step[k], 1 - 2 * (t % 2))


def drift(hands, sign, stripe):
    """Period and translation after the stripe and visit order both recur."""
    x = (0, stripe)
    seen = {}
    t = 0
    while True:
        key = x[1] % 2, t % 4
        if key in seen:
            i, y = seen[key]
            return t - i, add(x, y, -1)
        seen[key] = t, x
        x = hop(hands, t, x, sign)
        t += 1


def catalogue():
    modes = Counter()
    for values in product(range(3), repeat=4):
        hands = values[:2], values[2:]
        if not repeating(hands):
            continue
        positive, negative = (drift(hands, sign, 0) for sign in (1, -1))
        if positive[1] == (0, 0) or negative[1] == (0, 0):
            modes["one_bounded"] += 1
        elif positive[0] == negative[0] and add(positive[1], negative[1]) == (0, 0):
            modes["opposite"] += 1
        else:
            modes["other"] += 1
    return modes


def frames(mode, setting, count):
    """Markers at the two previous senders, then the current one and successors."""
    hands = lab["HANDS"][mode]
    assert repeating(hands)
    frames = [Counter() for _ in range(3 + count)]
    for j, sign in lab["sources"](mode, setting):
        r, y = lab["SOURCE"]["A" if mode == "C" else mode, sign]
        x = line(j)
        for t, z in enumerate((add(x, r), add(x, y), x)):
            frames[t][z] += sign
    for t in range(-2, count):
        expected = Counter()
        for x, sign in frames[t + 2].items():
            if sign:
                assert abs(sign) == 1
                expected[hop(hands, t, x, sign)] += sign
        if t < 0:
            assert frames[t + 3] == expected
        else:
            frames[t + 3] = expected
    return [{x: v for x, v in row.items() if v} for row in frames]


def predicted(mode, index, x, front, old):
    """Ordered contacts after cancellation of the two ends of the cyclic list."""
    h, n = background(x, index % 2, index % 4 >= 2, lab["HANDS"][mode])
    prior = old.get(x, 0)
    count = n + front.get(x, 0) - prior
    assert 0 <= count <= 3
    return tuple((h + prior + j) % 3 for j in range(count))


if __name__ == "__main__":
    print(catalogue())
    for name in lab["HANDS"]:
        for sign in ("+", "-"):
            print(name, sign, frames(name, sign, 8))
