"""Reconstruct three original tables and price the local two-echo comparison."""

from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

D = run_path(str(Path(__file__).resolve().parents[1] / "balance.py"))
R = D["R"]
TESTS = {"published": (48, 32, 3, 31), "short": (2, 38, 2, 4), "long": (2, 38, 2, 16)}


def price(key, name):
    if len(key) == 3:
        return 1
    a, b, c, earlier = key
    turn = a, b, c
    if name == "published":
        words = earlier.replace(bytes([6]), b"")
        if turn == (35, 52, 33) and max(words[-2:]) < 3:
            return 45
        return D["T"]["WITH_MEMORY"].get(turn, 1)
    w = 12 if name == "long" else 0
    if turn == (33, 52, 79) and 6 in earlier:
        return 34 - w
    return {
        (52, 33, 16): 6,
        (33, 16, 29): 10,
        (52, 79, 110): w,
        (33, 54, 33): 12 - w,
        (56, 83, 110): 60,
        (56, 83, 114): 64,
        (35, 18, 35): 6,
    }.get(turn, 0)


def original():
    groups = {name: defaultdict(list) for name in TESTS}
    for label, prefix, roster, sink, cases, paths in R["load"]():
        for u, case in cases.items():
            p = paths[u]
            bill = D["history"](prefix, roster, p)
            words = R["C"]["joined"](prefix, [case["books"]])
            for name, values in TESTS.items():

                def cost(a, b, from_issue=False):
                    return sum(
                        price(k, name) * v
                        for k, v in bill(a, b, from_issue=from_issue).items()
                    )

                if label != R["B"]:
                    for home, launches in ((16, (81, 33)), (83, (33, 52))):
                        if u in launches:
                            i, j, k = D["split"](p, home)[:3]
                            assert cost(i, j) == cost(j, k) > 0
                if u == 52:
                    _, i, j, k = D["split"](p, 52)
                    assert (
                        cost(i, j),
                        cost(j, k),
                        cost(i, j, True),
                        cost(j, k, True),
                    ) == values
                previous = {}
                for pos, (a, b) in enumerate(zip(p, p[1:]), 1):
                    previous[a] = pos - 1
                    if b in previous:
                        base = sum(x >= 3 for x in bytes.fromhex(prefix[str(b)]))
                        key = bytes(
                            D["T"]["receipt_word"](
                                words[b], base + p[1 : pos + 1].count(b)
                            )
                        )
                        groups[name][b, key].append(cost(previous[b], pos, True))
    for panel in groups.values():
        assert len(panel) == 59 and sum(len(group) for group in panel.values()) == 298
        assert all(len(set(group)) == 1 for group in panel.values())


def sharp(x, y):
    # All four small-store comparisons with common X and Y.
    assert y >= 2 * x > 0
    for scale in (10, 1000, 10**6):
        eps = Q(x, scale)
        m = Q(x, 2) - eps
        M = Q(y, 2) + eps
        assert m > 0 and y * m < x * M
        for early in (True, False):
            d = m if early else M
            for n, steps in [(1, [d, M, M]), (2, [d, m, M, M])]:
                # U has date 0. V first issues toward 79. The returns
                # arrive at X and V+Y. Only the local order is tested.
                times = [Q(0)]
                for z in steps:
                    times.append(times[-1] + z)
                hits = [sum(t < r for t in times) for r in (x, d + y)]
                assert x not in times and d + y not in times and 0 < x < d + y
                assert hits == [n + 1 if early else 1, n + 2]
                assert times[1] == d
        # On early two alone the smaller infimum is Y/X - 1/2.
        big = Q(y, 2) - Q(x, 4) + eps
        assert 2 * m < x < 2 * m + big and m + big < y < m + 2 * big
        assert big / m > Q(y, x) - Q(1, 2)


def check():
    original()
    for name, (a, b, x, y) in TESTS.items():
        sharp(x, y)
        print(name, "gaps", a, b, "echoes", x, y, "spread strictly above", Q(y, x))
    # In the restricted two-arm calculation a repeatable 48/32
    # ratio can be realized by repricing only the initial handling.
    for offset in (1, 2):
        new_second = 31 + offset - 3
        new_first = Q(48, 32) * new_second
        assert new_first > 3 and new_second < 31
    # For an early small supply and the shortest original first gap,
    # X/Y itself is already above the original ratio for both tables.
    for name in ("short", "long"):
        a, b, x, y = TESTS[name]
        assert Q(x, y) > Q(a, b)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
