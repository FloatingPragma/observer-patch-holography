"""Two local phase tests and the information in the complete pair of records."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE.parent / "returns/peer/early.py"))
PEER, CHAIN = PAIR["PEER"], PAIR["CHAIN"]
SPLIT = {"A/0-31": 2, "C/0-31": 2, "A/12-31": 3, "C/12-31": 3}


def local_pair(w, row, key):
    """No purchase label, network digest, later assignments or third observer."""
    _, at170, at131 = PAIR["MEET"][key]
    ports = {int(u): v for u, v in row["roster"].items()}
    records = []
    for u, marks in ((131, at131), (170, at170)):
        opening = bytes.fromhex(PAIR["RAW"]["opening"][key[0]][str(u)])
        prefix = PEER["P"]["READ"]["S"]["answer"](u, opening, ports)
        a, b = row["start"][str(u)][:2]
        assert len(prefix) == a + b and sum(t for t, _ in prefix) == a
        full = prefix + w[u]
        assert sum(t for t, _ in full) == len(marks)
        records.append((tuple(full), tuple(marks)))
    return tuple(records)


def echoes(w, row):
    reg = PEER["TEST"]["register"]((w, row))
    _, _, rc, edges = reg
    back = {event: close for close, event in rc.items()}
    legs = [(back[x], back[y]) for x, y in edges if {x[0], y[0]} == {131, 170}]

    def arrival(u, i):
        (j,) = [b[1] for a, b in legs if a == (u, i)]
        return j

    p, h, q, k = arrival(131, 54), arrival(170, 43), arrival(131, 57), arrival(170, 46)
    assert 42 <= p <= 43 and 44 <= q <= 46 and h in (55, 56) and k in (58, 59)
    gap, check = PEER["equations"]((w, row), reg)

    # Prove each integer against the whole system, without choosing edge prices.
    def rounds(u, i, j, options):
        if i == j:
            assert 0 in options
            return 0
        form = gap(i, j, u)
        for n in options:
            try:
                check(form, n)
            except AssertionError:
                continue
            return n
        raise AssertionError((u, i, j))

    check(gap(28, 29, 131), 1)
    check(gap(19, 20, 170), 1)
    e = rounds(131, 54, h, (1, 2))
    t = rounds(131, 57, k, (1, 2, 3))
    assert rounds(170, p, 43, (0, 1)) == e - 1
    assert rounds(170, q, 46, (0, 1, 2)) == t - 1
    return (e, t), (p, h, q, k)


def phase_limits():
    a = F(1, 3)

    def distance(x):
        return abs(x - round(x))

    for steps, worst in (((1, 2, 3), 5), ((0, 1, 2), 3)):
        pairs = list(combinations(steps, 2))
        assert all(distance((m - n) * a) == a for m, n in pairs)
        assert max(m + n for m, n in pairs) == worst
    # Smallest possible circular miss on the two original windows.
    for m, n, best in (
        (3, 4, F(1, 21)),
        (1, 2, F(1, 9)),
        (2, 1, F(1, 9)),
        (1, 1, F(0)),
    ):
        assert distance((n - m) * a) == (n + m) * best
        assert any(
            max(distance(n * rate - a), distance(m * rate - a)) == best
            for s in (-1, 1)
            for j in range(n)
            for rate in [(a + s * best + j) / n]
        )


def main():
    phase_limits()
    classes = defaultdict(dict)
    with_bit = {}
    seen, totals, controls, issues = set(), Counter(), Counter(), Counter()
    for label, w, row, _ in CHAIN["NEXT"]["records"]():
        key = label.removeprefix("plain/")
        assert key not in seen
        seen.add(key)
        extra = {131: None}
        PEER["history"](
            (w, row),
            PAIR["RAW"]["opening"][key[0]],
            False,
            {(186, 5): PAIR["RAW"]["stress"][key], (170, 131): PAIR["MEET"][key]},
            extra,
        )
        books = local_pair(w, row, key)
        (e, t), (p, h, q, k) = echoes(w, row)
        totals[e, t] += 1
        classes[books][key] = e, t
        # Matched ancestry reconstructs one additional comparison. The peer
        # recorder itself holds only one registration per reader at a time.
        mark = extra[131][57][264]
        assert with_bit.setdefault((books, mark >= 16), (e, t)) == (e, t)
        if key in SPLIT:
            assert mark == t + 13
            assert (p, h, q, k) == (43, 56, 45, 58)
            assert [(len(word), len(marks)) for word, marks in books] == [
                (147, 74),
                (115, 58),
            ]
            assert (e, t) == (1, SPLIT[key])
        # Native per-credit phase in sectors. These gaps never differ by three.
        controls[(h - 54, k - 57) == (e, t), (43 - p, 46 - q) == (e - 1, t - 1)] += 1
        word = books[1][0]
        receipts = [i for i, (inc, _) in enumerate(word) if inc]

        def sent(i, j):
            return receipts[j - 1] - receipts[i - 1] - (j - i)

        assert sent(19, 20) == 1
        issues[(1 + sent(p, 43), 1 + sent(q, 46)) == (e, t)] += 1
        if key in PAIR["CONTRAST"]:
            assert (t, sent(45, 46)) == (PAIR["CONTRAST"][key], t - 1)
    assert len(seen) == 198 and seen == PAIR["MEET"].keys()
    assert totals == {(1, 1): 7, (1, 2): 117, (1, 3): 37, (2, 2): 13, (2, 3): 24}
    assert controls == {(True, True): 2, (False, True): 166, (False, False): 30}
    assert issues[True] == 20 + 37 + 7
    ambiguous = [group for group in classes.values() if len(set(group.values())) > 1]
    assert len(classes) == 122 and ambiguous == [{k: (1, t) for k, t in SPLIT.items()}]
    print("Complete pair histories", len(classes), "ambiguous", ambiguous)
    print("With a bit from 264", len(with_bit))
    print(
        "Directed timing", totals, "credit controls", controls, "issues at 170", issues
    )


if __name__ == "__main__":
    main()
