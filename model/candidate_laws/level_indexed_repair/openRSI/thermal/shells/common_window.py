"""A common question at twelve completed updates. See COMMON_WINDOW.md."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "committed.py"))
T = run_path(str(HERE / "triads.py"))
A = run_path(str(HERE / "extra_ten.py"))
W = T["W"]


def read(r):
    book = C["books"](r)[23]
    ends = [
        i
        for i in range(1, len(book) + 1)
        if i == len(book) or (book[i] > 0) != (book[i - 1] > 0)
    ]
    return ends, [(book[i - 2], book[i - 1], book[:i].count(40) % 2) for i in ends]


def check(inspect_window=None):
    data = A["read"]()
    ext = C["read"](HERE / "external.json.gz", C["EXT"]["DIGEST"])
    seen = {}
    count = 0
    for (key, o, *plain), (key2, o2, *late) in zip(data, ext, strict=True):
        assert key == key2 and o == o2
        rev = key[0]
        for n in (40, 60):
            for cut, arm in [*C["CUTS"].items(), (0, "X")]:
                r = W["Replay"](o, rev, 21, n, 38, n)
                stops = []
                for i in range(48):
                    if i == cut:
                        r.stock[10 if cut == 0 else 40] += 1
                    before = len(r.words[23])
                    r.step()
                    if len(r.words[23]) > before:
                        stops.append(len(r.words[23]))
                assert all(r.full.values()) and r.peak == {21: 38, 38: 39}
                ends, labels = read(r)
                assert stops == ends
                assert ends[24] == (34 if arm == "X" else 33)
                assert ends[35] == (50 if arm == "X" else 48)
                assert ends[38] == (53 if arm in "OX" else 54)
                w = tuple(labels[24:36])
                assert len(set(w)) == 12 and len({x[:2] for x in w}) < 12
                assert w == seen.setdefault((rev, arm), w)
                first = next(i for i in (37, 38, 39) if labels[i - 1] not in w)
                assert (
                    first
                    == {"O": 37, "L": 37, "X": 39, "E": 38, "M": 37 + int(rev)}[arm]
                )
                edges, _ = T["advances"](r, True)
                for u, start, j, k in ((19, 5, 10, 11), (40, 4, 9, 10)):
                    assert edges[u, 23][start] <= ends[24]
                    assert any(
                        i >= ends[35] and pos == j for i, pos in edges[23, u].items()
                    )
                    assert any(
                        i >= ends[38] and pos == k for i, pos in edges[23, u].items()
                    )
                report = r.finish().report()
                if cut in (None, 0):
                    assert [[21, n, 38, n, 10, int(cut == 0)], *report] in plain
                else:
                    assert any(
                        (a, b) == (n, cut) and (s, m) == report
                        for a, b, _, s, m in late
                    )
                if inspect_window is not None:
                    inspect_window(ends, labels, edges)
                count += 1
    assert count == 28
    assert len(set(seen.values())) == len(set(map(frozenset, seen.values()))) == 8
    assert all(seen[r, "O"] == seen[r, "L"] for r in (False, True))

    def distinguish(stops):
        return len({tuple(w[i - 25] for i in stops) for w in seen.values()})

    assert all(distinguish([i]) < 8 for i in range(25, 37))
    assert [pin for pin in combinations(range(25, 37), 2) if distinguish(pin) == 8] == [
        (27, 29),
        (28, 29),
    ]
    # Twelve distinct dates and one further distinguishable date.
    assert Q(22, 39 * 24**2) > Q(1, 10000)
    assert Q(8, 429 * 16) / Q(22, 7) ** 2 > Q(1, 10000)
    assert Q(8, 429 * 9) < Q(121, 12)
    print(
        "28 native trials. Eight sets of twelve. All enclosing receipts and later exclusions pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
