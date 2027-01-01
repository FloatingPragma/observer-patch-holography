"""A held test for predicting the next crossing with zero stock in hand."""

from collections import Counter
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("future.py")))
R = F["R"]
rows = F["P"]["M"]["rows"]


def check():
    test = rows("balance.json.gz")
    assert len(test) == 128
    results = {1: Counter(), 2: Counter()}
    contrary = {}
    covered = Counter()
    for base in rows("moved.json.gz"):
        n, p = base["level"], base["priority"]
        d, slots = R["contacts"](base, 1)
        lookup = F["learn"](d, slots)
        for depth in (1, 2):

            def same(r):
                return (r["level"], r["priority"], r["depth"]) == (n, p, depth)

            (template,) = filter(same, rows("busy.json.gz"))
            cases = list(filter(same, test))
            assert sorted(r["seed"] for r in cases) == list(range(1478, 1494))
            for case in cases:
                row = template | case
                chart = R["contacts"](row, 1)
                assert chart[1][:12] == slots[:12]
                tapes = [bytes.fromhex(v) for v in row["words"]]
                R["settle"](
                    row, chart, [v - 1 for v in row["stock"]], row["first"], 0, tapes, 1
                )
                single = F["separated"](tapes, *chart, require_root=False)
                covered[depth, single] += 1
                if (n, p, depth, case["seed"]) == (2, False, 2, 1492):
                    assert single
                    pair(row, chart, tapes)
                for issue, (clean, outcome, detail) in enumerate(
                    F["windows"](tapes[0], tapes[3], d, slots, lookup), 156
                ):
                    if single and issue >= 185:
                        assert (
                            clean and detail is not None and outcome[:2] == (True, True)
                        )
                    if detail is None:
                        results[depth][clean, outcome] += 1
                        continue
                    hit, match, _ = outcome
                    free = detail[0] == detail[1]
                    results[depth][clean, free, hit, match] += 1
                    if free and not (hit and match):
                        contrary.setdefault(depth, (n, p, case["seed"], detail))
        print(n, p, results, contrary, flush=True)
    print("Isolated journals", covered)
    assert covered == {(1, False): 64, (2, True): 60, (2, False): 4}
    assert all(t.total() == 40960 for t in results.values())
    assert results[1] == {
        (False, "absent"): 40423,
        (False, True, True, True): 525,
        (False, False, False, False): 10,
        (False, True, False, True): 2,
    }
    assert results[2] == {
        (True, True, True, True): 40144,
        (False, "absent"): 398,
        (False, True, True, True): 396,
        (True, "absent"): 18,
        (True, True, True, False): 2,
        (False, False, True, True): 2,
    }
    assert contrary[1][:3] == (2, False, 1487) and contrary[1][-1][:5] == (
        164,
        164,
        56,
        3,
        4,
    )
    assert contrary[2][:3] == (2, False, 1492) and contrary[2][-1][:5] == (
        156,
        156,
        53,
        3,
        3,
    )


def pair(row, chart, tapes):
    other = row | rows("pair.json.gz")
    assert [
        i
        for i, (a, b) in enumerate(zip(row["first"], other["first"], strict=True))
        if a != b
    ] == [7, 9]
    out = [bytes.fromhex(v) for v in other["words"]]
    R["settle"](
        other, chart, [v - 1 for v in other["stock"]], other["first"], 0, out, 1
    )
    assert F["separated"](out, *chart, require_root=False)
    assert tapes[0][:312] == out[0][:312] and tapes[0][312] != out[0][312]
    d, slots = chart
    for books, pos, reply in [(tapes, 138, 8), (out, 142, 6)]:
        sends = [i for i, s in enumerate(books[0]) if s < 3 and d[0][s] == 3]
        hears = [i for i, s in enumerate(books[3]) if s == slots[3][0]]
        assert sends[52] == 317 and hears[52] == pos
        assert d[3][books[3][pos + 1]] == reply


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
