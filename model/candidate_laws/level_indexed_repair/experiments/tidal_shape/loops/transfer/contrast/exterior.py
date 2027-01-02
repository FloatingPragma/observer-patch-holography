"""What can local price types change after allowing a different price per contact?"""

from collections import Counter
from pathlib import Path
from runpy import run_path

LAB = run_path(str(Path(__file__).with_name("compare.py")))
HAND = LAB["HAND"]
add, reduce = HAND["add"], HAND["reduce"]
OMIT = {33, 79, 110, 145, 186, 215}
EXCEPTION = (1, 3, 3, 1, 1)


def classify(words, pred, edges):
    """Match the five entries of a type directly in its two ordered books."""
    table = {}
    for x, y in edges:
        (u, k), (v, end) = x, y
        a, h = HAND["width"](words, x), HAND["width"](words, y)
        n = 1
        while n < 3 and k+n+1 < len(words[u]) and not words[u][k+n+1][0]:
            n += 1
        (m,) = [t for t in range(end-h+1, end+1) if words[v][t] == (1, u)]
        (i,) = [t for r, t in pred[v, m] if r == u]
        assert words[u][i] == (0, v) and 1 <= i-k <= n
        assert (x, y) not in table
        table[x, y] = a, i-k, n, h, h+m-end
    return table


def exterior(words, types, handling):
    """Eliminate all station and contact prices before reading off constraints on types."""
    training = {(x, y): s for (x, y), s in types.items()
                if x[0] not in OMIT and y[0] not in OMIT}
    _, _, rows = HAND["forest"](words, training, types=training, handling=handling)
    alphabet = set(training.values())
    assert alphabet == set(types.values())

    def q(a, h):
        key = (a, 1, a, h, 1)
        assert key in alphabet
        return {(-1, *key): 1}

    exceptions = set()
    for s in alphabet:
        a, _, _, h, _ = s
        if handling:
            target = add(add(q(a, 1), q(1, h)), q(1, 1), -1)
        else:
            target = add(add(q(1, 1), q(1, h)), q(1, a), -1)
        if reduce(add({(-1, *s): 1}, target, -1), rows):
            exceptions.add(s)
    assert exceptions <= {EXCEPTION}
    free = len(alphabet) - sum(k[0] == -1 for k in rows)
    assert free == (5 if handling else 3) + len(exceptions)
    return exceptions


def ratios(words, types, rc, n, handling):
    skip = exterior(words, types, handling)
    keep = [edge for edge, s in types.items() if s not in skip]
    path, root, basis = HAND["forest"](words, keep, handling=handling)

    def gap(u, i):
        x, y = rc[u, i], rc[u, i+1]
        assert root[x] == root[y]
        assert HAND["width"](words, x) == HAND["width"](words, y) == 1
        return add(path[y], path[x], -1)

    d, e, j = gap(110, 21), gap(145, 19), gap(186, 7)
    assert not reduce(add(e, j, -1), basis)
    if not reduce(add(d, e, -n), basis):
        return bool(skip), True
    assert handling and n == 1
    diff = add(e, d, -1)
    assert not reduce(add(diff, {(52, -2): 1}), basis)
    assert not reduce(add(diff, {(145, -2): 1}, -1), basis)
    return bool(skip), False


def main():
    stats = Counter()
    for stage in range(3):
        for priority, arm, tag, data, _ in LAB["trials"](stage):
            words, row = data
            pred, succ, rc, edges = LAB["TEST"]["register"](data)
            if stage == 2:
                edges = [(x, y) for x, y in edges if 215 not in (x[0], y[0])]
            types = classify(words, pred, edges)
            # Read the grouping at 79, independent of the forecast.
            x, y = LAB["interval"](words, row, 79, 34)
            n = 1 if y[1] == x[1]+1 else 2
            for handling in (False, True):
                skip, same = ratios(words, types, rc, n, handling)
                assert same == (not handling or arm != "B" or tag not in ("5-5", "14-14-14"))
                stats[priority, handling, skip, same] += 1
    for priority in (0, 1):
        for handling in (False, True):
            misses = 2 if handling else 0
            assert stats[priority, handling, False, True] == 31
            assert stats[priority, handling, True, True] == 19-misses
            assert stats[priority, handling, True, False] == misses
    print("Both priorities. Contact plus type 50/50. With signed local handling 48/50.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
