"""Read the returns on the separate 288-setting purchase menu."""

from collections import Counter
from pathlib import Path
from runpy import run_path

BASE = run_path(str(Path(__file__).with_name("read.py")))
PANEL = run_path(str(BASE["FIVE"]["EX"] / "two_readings.py"))
occurrences = BASE["occurrences"]
decode = BASE["decode"]


def compare(row, books, turn):
    (a, b), (h, k) = arms = tuple(BASE["groups"](books[u], row[6], u) for u in (8, 21))
    assert len(a) == 200 and all(19 in x for x in a)
    source = dict(zip(occurrences(h, 8), occurrences(b, 21), strict=True))
    back = dict(zip(occurrences(a, 21), occurrences(k, 8), strict=True))

    def inputs(left, right):
        first = back[turn + left]
        last = back[turn + right]
        assert first < last
        assert all(turn + i not in back for i in range(left + 1, right))
        return tuple(
            source[i] - turn if i in source else None
            for i in range(first + 1, last + 1)
        )

    assert inputs(-17, -13) == (-16, -14)
    assert inputs(-13, -9) == (-12, -10)
    assert inputs(-2, 2) == (-1, 1)
    e = row[4]
    if e == 113:
        assert inputs(-9, -6) == (-8, -7)
        assert inputs(-6, -2) == (None, -5, -3)
        kind = "early"
    else:
        assert inputs(-9, -5) == (-8, -6)
        assert inputs(-5, -2) == ((-4, -3) if e >= 117 else (-5, -3))
        kind = "late" if e >= 117 else "original"
    return kind, arms


def main():
    menu = {tuple(row[:6]): row for row in PANEL["records"]()}
    assert len(menu) == 288
    observed = Counter()
    matches = Counter()
    reversed_orders = 0
    for key, row in menu.items():
        priority, s, route, command, e, f = key
        turn = 82 + 4 * s
        k = 42 + 2 * s
        b = decode(row)
        # Audit grants, both sponsor report lists and the supplied nominal fit.
        z = PANEL["read"](row)[-1]
        i = [t for t, u in enumerate(b[19]) if u == 8][k - 1]
        assert sum(u < 0 for u in b[19][:i]) == 3 * turn
        for sponsor, leaf in ((19, 8), (40, 23)):
            assert tuple(u for u in b[sponsor] if u < 0) == (-42, -42, -leaf) * 200
            assert all(u != sponsor for u, _, _ in row[6])
        kind, arms = compare(row, b, turn)
        observed[kind] += 1
        if not priority:
            other = menu[True, *key[1:]]
            b2 = decode(other)
            k2, other_arms = compare(other, b2, turn)
            assert kind == k2
            for (x, y), (rx, ry) in zip(arms, other_arms, strict=True):
                assert y == ry and [g[::-1] for g in x] == rx
            for path in ((19, 8, 3, 10, 23), (19, 8, 21, 38, 23)):
                p, j = BASE["onward"](b, k, turn, path)
                q, last = BASE["onward"](b2, k, turn, path)
                assert p == q and (j - turn, last - turn) == (3, 4)
            reversed_orders += 1
        if route == command:
            control = menu[priority, s, route, 1 - command, e, f]
            ref = decode(control)
            assert control[8][0][k - 1] == k - 2
            for u in (8, 21):
                assert b[u] == ref[u]
                assert [v for v in row[6] if v[0] == u] == [
                    v for v in control[6] if v[0] == u
                ]
            matches[z] += 1
    assert observed == {"early": 64, "original": 160, "late": 64}
    assert matches == {1: 128, 0: 16} and reversed_orders == 144
    print("Return patterns", dict(sorted(observed.items())))
    print("Matched commands by excess", dict(sorted(matches.items())))
    print("Both paths to 23 cross triple T+4 in", reversed_orders, "priority pairs")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
