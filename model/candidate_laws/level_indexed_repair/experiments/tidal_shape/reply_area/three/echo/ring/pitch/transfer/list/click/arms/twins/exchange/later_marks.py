"""Read the old gap at 19 after 10's local rhythm has changed."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "last_issue.py"))
G, P, S, Q = L["G"], L["P"], L["S"], L["Q"]
FIRST = run_path(str(HERE / "phase_clock.py"))["first_influence"]
U = G["U"]
ARMS = {"A": (40, 23, 38, 21, 8, 19), "B": (40, 23, 10, 3, 8, 19)}
# Reports retained by 19, latest 40 issues, turns at 19, leading arm.
TABLE = {
    (0, 0): ((53, 54, 55), (103, 106, 107), (106, 108, 110), "BAB"),
    (0, 1): ((52, 54, 54), (103, 107, 107), (106, 109, 110), "AAA"),
    (1, 0): ((52, 54, 54), (102, 106, 106), (106, 108, 110), "AAA"),
    (1, 1): ((52, 53, 54), (103, 106, 107), (106, 108, 110), "ABA"),
}


def along(books, links, end, arm):
    """Last possible start on the specified arm leading to this receipt at 19."""
    event = end
    for u, v in reversed(list(zip(arm, arm[1:]))):
        here, _, issue = next(
            (j, k, i)
            for j, k, i in reversed(links[U.index(v)])
            if j <= event and U[k] == u
        )
        assert here == event if v == 19 else here < event
        event = issue
    assert books[U.index(40)][event] == 2
    return books[U.index(40)][: event + 1].count(2)


def read(row):
    priority, s, a, c, n, log, raw, (marks, _), _, _ = row
    books = tuple(map(bytes.fromhex, raw))
    links = P["G"]["ROUTES"](priority, books)
    assert P["reports"](priority, books, [40]) == [marks]
    t = S["turns"](books[0])
    j = Q["short"](t) + 1
    assert j == 21 + 2 * s
    # Read the three reports before consulting the source.
    start = j + 33
    rest = marks[start - 1 :]
    reports = tuple(rest[:3])
    rise = (reports[1] - reports[0], reports[2] - reports[1])
    assert all(
        (x - y, z - x) == rise for y, x, z in zip(rest[::2], rest[1::2], rest[2::2])
    )
    guess = {(1, 1): 1, (2, 0): 3}[rise]
    turns = tuple(t[start - 1 : start + 2])
    early, late = [
        S["sample"](books[5], 10, r + 3 * s, check_rates=True) for r in (54, 78)
    ]
    assert early == 1 + 2 * (a ^ c)
    assert late == (2 if n else early)
    cut = S["receipt"](books[5], 78 + 3 * s) - 1
    influence = FIRST(books, links, cut, 5)[0]
    assert influence == j + 32 + int(bool(n) and a == 1 and c == 0)
    assert sum(u == 8 for u, _, _ in log) == int(bool(n)) + (1 - c)
    issues = []
    arms = ""
    for k in range(start, start + 3):
        end = S["receipt"](books[0], k) - 1
        x, y = [along(books, links, end, arm) for arm in ARMS.values()]
        issue, seen = L["last"](books, links, k)
        assert issue == max(x, y) and seen == marks[k - 1]
        arms += "A" if x > y else "B" if y > x else "="
        issues.append(issue)
    if n:
        assert guess == early
        rr, ii, tt, aa = TABLE[a, c]
        assert reports == tuple(v + 2 * s for v in rr)
        assert tuple(issues) == tuple(v + 4 * s for v in ii)
        assert turns == tuple(v + 4 * s for v in tt)
        assert arms == aa
    else:
        assert guess == 3 and reports == (52 + 2 * s, 54 + 2 * s, 54 + 2 * s)
    return dict(
        early=early,
        late=late,
        guess=guess,
        j=j,
        influence=influence,
        returns=tuple(range(start, start + 3)),
        turns=turns,
        issues=tuple(issues),
        reports=reports,
        arms=arms,
        triples=(len(rest) - 1) // 2,
    )


def share(values):
    i, j, k = values
    return Fraction(j - i, k - i)


def check(rows):
    panel = {}
    seen = Counter()
    for row in rows:
        key = tuple(row[:5])
        assert key not in panel
        r = panel[key] = read(row)
        seen["active" if key[-1] else "controls"] += 1
        seen["triples"] += r["triples"]
    for (priority, s, a, c, n), r in panel.items():
        if n and a == c == 0:
            v = panel[priority, s, 1, 1, n]
            assert (r["arms"], v["arms"]) == ("BAB", "ABA")
            for info in (r, v):
                assert share(info["issues"]) - share(info["turns"]) == Fraction(1, 4)
            seen["pairs"] += 1
    assert seen["active"] == 4 * seen["pairs"]
    print(dict(seen))
    return panel


def records():
    return (
        G["records"]()
        + L["records"]()
        + run_path(str(HERE / "follow_up.py"))["records"]()
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(records())
