"""Two independently prepared branches, with one early comparison if necessary."""

from collections import defaultdict
from itertools import product, combinations_with_replacement
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("read.py")))


def key(m, n):
    return tuple(sorted((m % 3, n % 3))), tuple(sorted(((m + 3) % 8, n)))


def classes():
    choices = defaultdict(list)
    for m, n in product(range(8), repeat=2):
        choices[key(m, n)].append((m, n))
    ties = [v for v in choices.values() if len(v) > 1]
    assert len(choices) == 54 and ties == [
        [(i, h + 3), (h, i + 3)] for i in range(4) for h in range(i + 1, 5)
    ]
    return choices


def credit(j, m, n):
    return j + sum(min(j, (k + 2 * j) // 3) for k in (m, n))


def decode(r, a, start):
    # A locates the two missing-payment positions in the period-three regime.
    (base,) = (i for i in range(start, start + 3) if a[i - 1] == 0)
    earlier = tuple(
        sorted(
            (i - base) % 3
            for i in range(start, start + 3)
            for _ in range(3 - r[i + 1] + r[i])
        )
    )
    hit = R["onset"](a, start)
    j = hit + 16
    ref = a[j - 1 : j + 7]
    # Seven aggregate replies on the later regime.
    (later,) = (
        pair
        for pair in combinations_with_replacement(range(8), 2)
        if all(
            sum(ref[(k + t) % 8] for t in pair) == r[j + k + 1] - r[j + k] - 1
            for k in range(7)
        )
    )
    return hit, (earlier, later)


def unmix(r, options):
    if len(options) == 1:
        return options[0]
    first, second = options
    j = first[0] + 1
    assert 1 <= j <= 4
    assert credit(j, *first) == 3 * j - 1 and credit(j, *second) == 3 * j
    assert r[j] in (3 * j - 1, 3 * j)
    return first if r[j] == 3 * j - 1 else second


def check(lab, rows):
    observed = defaultdict(list)
    tail = set()
    complete = set()
    predictions = {}
    model = classes()
    assert len(rows) == 64
    for row in rows:
        m, n = row["m"], row["n"]
        R["check_opening"](lab, row, 224, m, n, "C")
        r, (a, _) = R["observe"](lab, row)
        hit = R["onset"](a, 8)
        # Remove any input past the seventh late difference.
        (report,) = {decode(r[: hit + 24], a[: hit + 23], j) for j in range(8, 27)}
        t, k = report
        x, y = unmix(r[:5], model[k])
        later = R["forecast"](a[: t + 23], t, x, y, "C")
        assert (x, y) == (m, n) and t == hit
        assert all(credit(j, x, y) == r[j] for j in range(1, 6))
        _, pair = R["C"]["buyer"](lab, row, 1, 320)
        assert later == tuple(w[t + 63 : t + 127] for w in pair)
        predictions[m, n] = later
        observed[R["segment"](lab, row, 6, 321)].append((m, n))
        tail.add(R["segment"](lab, row, 6))
        complete.add(R["segment"](lab, row))
    assert sorted(map(sorted, observed.values())) == sorted(model.values())
    for items in model.values():
        if len(items) == 2:
            p, q = (predictions[u] for u in items)
            assert p == q[::-1] and p != q
    assert len(complete) == 64 and len(tail) == 57
    print(
        lab["level"],
        lab["side"],
        len(observed),
        "classes during measurement,",
        len(tail),
        "with late entries,",
        len(complete),
        "with early entries",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for lab, rows in R["panels"]("both"):
        check(lab, rows)
