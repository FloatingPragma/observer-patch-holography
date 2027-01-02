"""How much could one observer reconstruct if every internal payment copied its past?"""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
A = run_path(str(HERE / "acquire.py"))
Q = A["Q"]
CUT = run_path(str(HERE.parent / "read.py"))["T"]["CHECK"]
SIGNS = ("ff", "fo", "of", "oo")


def histories(chart, tickets, opening, pages, identities):
    # Exact tuple equality. Intern common histories once across the four copies.
    def name(*record):
        return identities.setdefault(record, len(identities) + 1)

    launch = {v: name("observer", v) for v in chart}
    for ticket in tickets:
        x, y = ticket[:2]
        launch[x] = name("issue", launch[x], tuple(ticket))
        launch[y] = name("receipt", launch[y], tuple(ticket), launch[x])
    histories = {v: [name("start", launch[v], opening.get(v))] for v in chart}
    queue = deque(chart)
    transit = defaultdict(deque)
    prior = {}
    while queue:
        v = queue.popleft()
        h = histories[v]
        while len(h) <= len(pages[v]):
            op = pages[v][len(h) - 1]
            side = op % 8
            w = chart[v][int(side >= 3)][side % 3]
            copy = None
            if side >= 3 and w in chart:
                if not transit[w, v]:
                    break
                payload, copy = transit[w, v].popleft()
                assert payload == op // 8
            now = name("entry", h[-1], op, copy)
            prior[now] = (h[-1], copy)
            h.append(now)
            if side < 3 and w in chart:
                transit[v, w].append((op // 8, now))
                queue.append(w)
    assert not any(transit.values())
    assert all(len(histories[v]) == len(page) + 1 for v, page in pages.items())
    return histories, prior


def classify(values):
    a, b, c, d = values
    if a == b and c == d:
        return "none" if a == c else "left"
    if a == c and b == d:
        return "right"
    assert len({a, b, c, d}) >= 3
    return "both" if len({a, b, c, d}) == 4 else "partial"


def review(n, middle, chart, rings, cases):
    def values(v, k):
        return [h[v][len(cuts[k - 1][v])] for h, _, cuts, _ in cases]

    d = rings[0][2]
    assert Counter(classify(values(v, 1)) for v in chart) == dict(
        none=29, left=11, right=12
    )
    assert classify(values(d, 1)) == "left"
    for v in chart:
        full = [book[v] for _, _, _, book in cases]
        assert classify(zip(values(v, 1), full)) in {"none", "left", "right"}
    for k in range(2, len(cases[0][2]) + 1):
        labels = [classify(values(v, k)) for v in chart]
        expected = {
            2: {"-": 8, "f": 10, "o": 10, "b": 12}[middle],
            3: 35 + 2 * (middle in "ob"),
        }.get(k, 52)
        assert labels.count("both") == expected
        assert labels.count("partial") == 3 * (k == 3)
        assert classify(values(d, k)) == "both"

    # Find minimal meetings through P2. Neither predecessor of the first
    # distinguishing receipt may already distinguish all four choices.
    possible = defaultdict(set)
    for sign, (h, _, cuts, _) in zip(SIGNS, cases, strict=True):
        for v in chart:
            for state in h[v][: len(cuts[1][v]) + 1]:
                possible[state].add(sign)
    meetings = []
    for h, prior, cuts, _ in cases:
        first = []
        for v in chart:
            for i, state in enumerate(h[v][: len(cuts[1][v]) + 1]):
                options = possible[state]
                assert len(options) in (1, 2, 4)
                if len(options) > 1:
                    assert {a == b for a, b in options} == {True, False}
                    continue
                prev, source = prior[state]
                assert len(possible[prev]) > 1 and source is not None
                if len(possible[source]) > 1:
                    first.append((v, i))
                break
        meetings.append(sorted(first))
    assert all(t == meetings[0] for t in meetings)

    # Trace the right B ticket along six ordinary matched payments to D.
    chain = [rings[2][6], rings[2][5], *(rings[1][k] for k in (2, 1, 6, 5)), d]
    for sign, (h, _, cuts, _) in zip(SIGNS, cases, strict=True):
        i = 0
        for x, y, k in zip(chain[:-1], chain[1:], (1, 1, 1, 1, 2, 2), strict=True):

            def pos(v, slot):
                return [j for j, q in enumerate(cuts[1][v], 1) if q % 8 == slot][k - 1]

            assert pos(x, chart[x][0].index(y)) > i
            i = pos(y, 3 + chart[y][1].index(x))
        assert i == (9 if n == 202 else 8 if sign[0] == "f" else 7)
        assert len(cuts[0][d]) < i <= len(cuts[1][d])
        assert possible[h[d][i - 1]] == {sign[0] + "f", sign[0] + "o"}
        assert possible[h[d][i]] == {sign}
    return meetings[0]


def audit():
    raw = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    groups = defaultdict(dict)
    for n, scan, key, start, marks in A["openings"]():
        _, readers, rings, chart, _ = layouts[n]
        row = raw[f"{n}/{scan}"][key]
        books, _ = Q["validate_release"](chart, rings, key, row)
        for v, letter in ((rings[0][2], "o"), (rings[2][6], "f")):
            assert sum(t[0] == v for t in row[0]) == int(
                (key[0] if v == rings[0][2] else key[2]) == letter
            )
        cuts = [
            CUT(chart, books, lengths, readers[1], k)
            for k, (lengths, _) in enumerate(marks, 1)
        ]
        opening = dict(zip(sorted(chart), map(tuple, start), strict=True))
        for augmented in (False, True):
            groups[n, scan, key[1], augmented][key[::2]] = (
                row[0],
                opening if augmented else {},
                cuts,
                books,
            )
    assert len(groups) == 32
    checked = {}
    for (n, _, middle, _), records in groups.items():
        _, _, rings, chart, _ = layouts[n]
        identities = {}
        cases = []
        for sign in SIGNS:
            tickets, opening, cuts, books = records[sign]
            h, prior = histories(chart, tickets, opening, cuts[-1], identities)
            cases.append((h, prior, cuts, books))
        first = review(n, middle, chart, rings, cases)
        assert checked.setdefault((n, middle), first) == first
    for key, first in checked.items():
        print(key, "minimal meetings before or at P2", first)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
