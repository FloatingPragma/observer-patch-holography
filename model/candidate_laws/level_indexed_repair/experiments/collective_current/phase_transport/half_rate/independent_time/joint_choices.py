"""Two choices made after a common P5 exchange on level-indexed repair."""

from collections import Counter
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).resolve().with_name("first_job.py")))

# C membership from P5 through S10 for UC four times, then SC and CS
# (the latter two denote U's partners on P5 and P6).
PATCH = {
    "11": ("101101010101", "101010101010", "101010101010"),
    "10": ("101101010101", "101011001100", "101100110011"),
    "01": ("101010101010", "101010101010", "101010101010"),
    "00": ("110101010101", "101101010101", "110001010101"),
}


def check(panel, first, mixed):
    level, _, flip = panel
    chart, at = F["P"]["layout"](level, flip)
    actors = tuple(at[k] for k in (2034, 2039, 2045, 1941))
    u, c, p, s = actors
    results = {}
    matches = Counter()

    for i in range(96):
        key = (*panel, i, "")
        a, b = first[key], mixed[key]
        free, uc, cu = (
            F["check_arm"](run, chart, actors, c, menu)
            for run, menu in zip(a, ("????", "AAAA", "BBBB"), strict=True)
        )
        sc, cs = (
            F["check_arm"](run, chart, actors, None, menu)
            for run, menu in zip(b, ("SC", "CS"), strict=True)
        )
        # Both tests begin with the same offers, tickets and recorded past.
        assert a[1][0][0][1] == b[1][0][0][1]
        for v in actors:
            lengths = [
                run[0][0][0][list(arm[0]).index(v)]
                for run, arm in zip((*a, *b), (free, uc, cu, sc, cs), strict=True)
            ]
            assert len(set(lengths)) == 1
            first_length = lengths[0]
            assert (
                len({arm[0][v][:first_length] for arm in (free, uc, cu, sc, cs)}) == 1
            )
        assert free[0][u] == cu[0][u]
        words = [F["clock"](arm[0][u], chart, *actors)[0] for arm in (free, uc, sc, cs)]
        if words[0][:4] != "1010":
            continue
        assert words[0] == "10" * 6
        x = str(int(words[1][1] != words[1][3]))
        y = words[3][4]
        results[i] = (x + y, free, uc, cu, sc, cs)
        for protocol, observed, fitted in zip(
            ("UC", "SC", "CS"), words[1:], PATCH[x + y], strict=True
        ):
            assert observed[:5] == fitted[:5]
            matches[protocol] += int(observed == fitted)

    assert Counter(row[0] for row in results.values()) == {
        "11": 14,
        "10": 2,
        "01": 4,
        "00": 17,
    }
    assert matches == (
        {"UC": 37, "SC": 37, "CS": 37}
        if level == 202
        else {"UC": 8, "SC": 22, "CS": 22}
    )
    assert [results[i][0] for i in (0, 3, 5, 6)] == ["11", "10", "01", "00"]
    for v in (u, p, s):
        assert len({results[i][1][0][v] for i in (0, 3, 5, 6)}) == 1

    for i, j, k in ((0, 3, 5), (5, 8, 2)):
        left, right = results[i], results[j]
        assert [a[1] for a in left[1:]] == [a[1] for a in right[1:]]
        for v in actors:
            for index in (1, 3):
                assert left[index][0][v] == right[index][0][v]
        assert left[k][0][c] != right[k][0][c]
        x, y = left[k][0][u], right[k][0][u]
        assert next(a for a, (q, t) in enumerate(zip(x, y), 1) if q != t) == 36 + flip
    assert results[8][0] == "11"
    assert results[5][5][0][u] == results[8][5][0][u]
    if level == 202:
        assert results[0][1][0] == results[3][1][0]
        assert results[0][2][0][u] == results[3][2][0][u]
    assert first[(*panel, 0, "")][1][0][0][1] == first[(*panel, 3, "")][1][0][0][1]
    (t5, t8) = (first[(*panel, i, "")][1][0][0][1][0] for i in (5, 8))
    assert t5[0] == t8[0] and t5[1][1] not in actors
    assert t5[1][:-1] == t8[1][:-1] and t5[1][-1] != t8[1][-1]
    print(
        panel,
        "37 matched words. UC, SC and CS exact through S10",
        *(matches[k] for k in ("UC", "SC", "CS")),
    )
    return {i: row[0] for i, row in results.items()}


def main():
    first, mixed = F["read"]("first_job", "C"), F["read"]("mixed_job", "mixed")
    panels = sorted({key[:3] for key in first})
    assert len(panels) == 6
    tables = [check(panel, first, mixed) for panel in panels]
    assert all(t == tables[0] for t in tables)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
