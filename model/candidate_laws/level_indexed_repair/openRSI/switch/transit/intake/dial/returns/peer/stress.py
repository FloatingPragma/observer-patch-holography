"""Compare two-grant purchases after the choice of one live report."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PEER = run_path(str(HERE / "check.py"))
RAW, CHAIN = PEER["RAW"], PEER["CHAIN"]
SIX = run_path(str(HERE / "six" / "check.py"))

# Two books, end and start of the numerator, two required multiples of R,
# and number of different odd sources through the indicated credit.
TESTS = [
    ("B/14-29", "B/12-29", 9, 3, 30, 31, 27),
    ("C/12-46", "C/5-46", 9, 3, 32, 31, 17),
    ("C/12-71", "C/14-71", 9, 3, 32, 31, 14),
    ("B/25-31", "B/25-46", 9, 3, 31, 32, 11),
    ("B/12-50", "B/14-50", 9, 3, 31, 30, 11),
    ("B/0-31", "B/0-46", 13, 4, 58, 59, 9),
    ("C/29-31", "C/29-46", 7, 4, 18, 19, 4),
    ("C/12-29", "C/29-31", 7, 4, 19, 18, 4),
]


def proof(books):
    family = []
    for a, b, n, _, x, y, size in TESTS:
        assert a[0] == b[0] and n >= 5 and x != y
        sources = set()
        for left, right in zip(books[a][:n], books[b][:n], strict=True):
            sources.update(
                u for u in left.keys() | right.keys() if u % 2 and left[u] != right[u]
            )
        assert len(sources) == size
        family.append(sources)
    assert family[-1] == {27, 31, 75, 139}
    assert family[-2] == {69, 71, 75, 139}

    def sufficient(f, budget):
        if not f:
            return True
        if budget == 0:
            return False
        return any(
            sufficient([s for s in f if u not in s], budget - 1)
            for u in min(f, key=len)
        )

    assert not sufficient(family, 2)
    assert all({5, 27, 71} & s for s in family)


def forecast():
    def inputs(m):
        return m[9], (m[9], PEER["trits"](m[:10])[-1]), tuple(m[:10])

    training = {inputs(m)[1]: m[12] for _, m, _ in RAW["0"]["186-5"].values()}
    assert len(training) == 5
    groups = [defaultdict(Counter) for _ in range(3)]
    score = Counter()
    for _, m, _ in RAW["stress"].values():
        for g, v in zip(groups, inputs(m), strict=True):
            g[v][m[12]] += 1
        pred = training.get(inputs(m)[1])
        score["skip" if pred is None else "hit" if pred == m[12] else "miss"] += 1
    assert score == {"hit": 13, "miss": 18, "skip": 167}
    assert [(len(g), sum(max(f.values()) for f in g.values())) for g in groups] == [
        (10, 131),
        (28, 155),
        (107, 193),
    ]
    print("Frozen predictions", score, flush=True)


def echo(panel, reg, gap, check, dates):
    words, row = panel
    pred, _, rc, arrows = reg
    reverse = {e: b for b, e in rc.items()}
    pairs = [(reverse[x], reverse[y]) for x, y in arrows if {x[0], y[0]} == {131, 170}]

    def reply(u, i):
        (j,) = [b[1] for a, b in pairs if a == (u, i)]
        return j

    p, h, q, k = reply(131, 54), reply(170, 43), reply(131, 57), reply(170, 46)
    assert p in (42, 43) and h in (55, 56) and q in (44, 45, 46) and k in (58, 59)
    assert rc[170, 46] in PEER["TEST"]["R"]["reached"](pred, rc[131, k])
    for u, x, y in [(131, 54, h), (131, 57, k), (186, 4, 5), (186, 7, 8)]:
        d = dates[u, y] - dates[u, x]
        assert d % 2 == 0
        check(gap(x, y, u), d // 2)
    add = PEER["P"]["add"]
    check(add(gap(54, 57, 131), gap(p, q, 170), -1), 0)
    check(add(gap(h, k, 131), gap(43, 46, 170), -1), 0)
    e, t = (dates[131, h] - dates[131, 54]) // 2, (dates[131, k] - dates[131, 57]) // 2
    assert (
        2 * (t - e) == dates[170, 46] - dates[170, q] - dates[170, 43] + dates[170, p]
    )

    j = row["start"]["170"][0]
    payers = [u for inc, u in words[170] if inc][43 - j : 45 - j]
    assert payers in ([131, 135], [135, 131])
    direct = payers[0] == 135
    edges = set(arrows)
    later = k == 58 and (
        q == 46
        if direct
        else q == 45
        and (rc[170, 45], rc.get((215, 25))) in edges
        and (rc.get((215, 25)), rc[170, 46]) in edges
    )
    early = p == 43
    before = PEER["TEST"]["R"]["reached"](pred, rc[131, 54])
    calibrated = all(rc.get(x) in before for path in SIX["PATHS"] for x in path)
    if calibrated:
        from itertools import pairwise

        calibrated = all(
            (rc[b], rc[a]) in edges if (i, j) == (5, 0) else (rc[a], rc[b]) in edges
            for i, path in enumerate(SIX["PATHS"])
            for j, (a, b) in enumerate(pairwise(path))
        )
    if later and early and calibrated:
        SIX["paths"](rc, edges, direct, h)
    return (direct, later, later and early and calibrated), (e, t), k


def main():
    forecast()
    dates_seen, all_words, books, table = set(), set(), {}, {}
    menu, echoes, exception, late = Counter(), Counter(), set(), set()
    for i, (label, w, r, _) in enumerate(CHAIN["NEXT"]["records"]()):
        key = label.removeprefix("plain/")
        assert key not in books and key in RAW["stress"]
        panel = w, r
        word, marks = PEER["history"](
            panel, RAW["opening"][key[0]], False, {(186, 5): RAW["stress"][key]}
        )
        all_words.add(word)
        books[key] = marks
        reg = PEER["TEST"]["register"](panel)
        gap, check = PEER["equations"](panel, reg)
        for a, b, n, start, x, y, _size in TESTS:
            if key in (a, b):
                check(gap(4, 5), 5)
                check(gap(start, n), x if key == a else y)
        tape = CHAIN["count"](w, r["sink"])[0]
        dates = CHAIN["closes"](w, r, tape)[0]
        criterion, spans, k = echo(panel, reg, gap, check, dates)
        menu[criterion] += 1
        echoes[spans] += 1
        if k == 59:
            late.add(key)
        assert dates[186, 8] - dates[186, 7] == 2
        if dates[186, 5] - dates[186, 4] != 10:
            assert dates[186, 5] - dates[186, 4] == 8
            exception.add(key)
        out = []
        prefix = ()
        for n, m in enumerate(marks, 1):
            if n >= 3:
                prefix += tuple(m[u] for u in (5, 27, 71))
                d = dates[186, n] - dates[186, 3]
                assert table.setdefault(prefix, d) == d
                out.append(d)
        dates_seen.add(tuple(out))
        if i % 40 == 39:
            print(i + 1, "purchases", flush=True)
    assert len(books) == 198 and books.keys() == RAW["stress"].keys()
    assert len(all_words) == 1 and len(dates_seen) == 105
    assert exception == {"B/0-50"} and late == {"C/27-44", "A/27-44"}
    proof(books)
    print(menu, echoes)
    assert echoes == {(1, 1): 7, (1, 2): 117, (1, 3): 37, (2, 2): 13, (2, 3): 24}
    assert menu == {
        (True, True, True): 3,
        (True, True, False): 4,
        (True, False, False): 20,
        (False, True, True): 65,
        (False, True, False): 45,
        (False, False, False): 61,
    }
    print(
        "Three fixed histories necessary and sufficient for 186. Two local returns verified in 198 books."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
