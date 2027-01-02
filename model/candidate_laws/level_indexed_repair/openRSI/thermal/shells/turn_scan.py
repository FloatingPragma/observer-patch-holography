"""Record-order ambiguity and the fractional frequency test. See TURN_SCAN.md."""

from fractions import Fraction as Q
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def graph(rows, past, rev):
    pred = {}
    final = []
    count = 0
    for _, words, raw in rows:
        _, history = past(words, rev)
        keys = []
        for k, m in enumerate(raw):
            labels = [0] + [v - (121 if k else 122) for v in m]
            keys.append(
                [None]
                + [
                    (k, i, None if i == 1 else labels[i - 1])
                    for i in range(1, len(labels))
                ]
            )
            final.append(keys[-1][-1])
            count += len(m)
        for k, m in enumerate(raw):
            for i, v in enumerate(m, 1):
                j = max(0, v - (121 if k else 122))
                assert history[(19, 40)[k], 2 * i - 1] == ([j, i] if k else [i, j])
                p = pred.setdefault(keys[k][i], set())
                if i > 1:
                    p.add(keys[k][i - 1])
                if j:
                    p.add(keys[1 - k][j])
    assert count == 3288 and len(pred) == 2554
    assert len(set(final)) == 14 and not set(final) & set.union(*pred.values())
    rank = {}
    for v in TopologicalSorter(pred).static_order():
        rank[v] = 1 + max((rank[w] for w in pred[v]), default=0)
    assert max(rank.values()) == 372
    assert {v for v in pred if rank[v] == 1} == {(0, 1, None), (1, 1, None)}
    # A single strictly ordered comparison date by receipt number alone fails.
    collapsed = {}
    for key, p in pred.items():
        collapsed.setdefault(key[:2], set()).update(v[:2] for v in p)
    try:
        tuple(TopologicalSorter(collapsed).static_order())
    except CycleError:
        pass
    else:
        raise AssertionError("A common order on bare receipt numbers was not expected")


def checks():
    # The two uniform-scan moments satisfy x^2 D = 6(1-C).
    # Check the coefficient identity in the power series.
    for j in range(0, 64, 2):
        weight = 3 * (Q(1, j + 1) - Q(2, j + 2) + Q(1, j + 3))
        assert weight == Q(6, (j + 1) * (j + 2) * (j + 3))
    assert Q(2 * 108**2 + 180**2, 3 * 132**2) == Q(129, 121)

    def test(e):
        return 129 * (1 - e) ** 2 - 121 * (1 + e) ** 2

    assert test(Q(16004, 10**6)) > 0 > test(Q(16005, 10**6))
    # Line through the two outer squared counts.
    step = Q(180**2 - 108**2, 3)
    off = 24 * 108**2 / step - 108
    assert off == Q(-135, 2) > -72
    assert Q(108**2 + step, 132**2) == Q(129, 121)
    # Relative gain times predicted angle within one percent of pi.
    assert (Q(22, 7) / 200) ** 2 < Q(1, 4000)


def verify(directory=HERE):
    f = run_path(str(directory / "six_fringes.py"))
    c = run_path(str(directory / "crossed.py"))
    past = run_path(str(directory / "two_returns.py"))["past"]

    def read(name):
        return c["READ"](directory / (name + ".json.gz"), c["DIGESTS"][name])

    checks()
    for rev, (head, start, rows), marks in zip(
        (False, True), read("crossed"), read("crossed_reports"), strict=True
    ):
        assert head == [rev, 0, 0, 0, 113, 118] and start == [121, 122]
        chosen = []
        counts = []
        for g in f["GRANTS"]:
            [(row, signals)] = [
                (row, m) for row, m in zip(rows, marks, strict=True) if row[0] == g
            ]
            pair, (v, _), *_ = c["trial"](row, signals, start, rev)
            chosen.append(row)
            counts.append((*pair, v))
        assert counts == [
            (108 + 24 * (j % 4), 300 + 72 * (j // 4), 234 + 27 * ((j % 4) + (j // 4)))
            for j in range(7)
        ]
        graph(chosen, past, rev)
        print(
            "Reversed",
            rev,
            "3288 receipts, 2554 keys, maximum rank 372, all 14 terminal keys free.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify()
