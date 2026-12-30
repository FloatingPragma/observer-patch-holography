"""Read the two-way timestamping of a decaying signal from a single deposit."""

from bisect import bisect_right
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(str(HERE.parents[1] / "observer_clock/read.py"))
INTERIOR = {8, 10, 12, 15}
FILES = {
    "normal": "books.json.gz",
    "absorb": "absorbed.json.gz",
    "small": "small.json.gz",
    "remote": "remote.json.gz",
}


def whole(book, home):
    return book["prior"].get(home, "") + book["words"].get(home, "")


def commission(opening, book, prior):
    # Dates and byte values of the opening agree through the actual 22nd return.
    for q, words in opening["words"].items():
        assert opening["prior"][q] == prior["prior"][q]
        assert prior["words"][q].startswith(words)
    for q, initial in book["prior"].items():
        ref = whole(opening, q) if q in opening["words"] else prior["prior"].get(q)
        if ref is not None:
            assert initial == ref
    replay = {
        q: opening["words"].get(q, "") + book["words"].get(q, "")
        for q in opening["words"] | book["words"]
    }
    return replay == prior["words"]


def measure(chart, s, name, row, guide, occ, condition):
    absorbed = condition == "absorb"
    _, p, y, f, o = s["members"]
    k = s["clocks"][str(o)]
    pattern, load, kind = name.split("/")
    dose = int(load)
    leaf = condition == "remote" and dose == 72
    source = 8 if leaf else 15
    e, t, order = LAB["books"](row["prior"], row["words"], chart)

    def link(u, v):
        return sorted((i, j) for i, j in t.items() if i[0] == u and j[0] == v)

    def receipts(home):
        return sorted(i for i, b in e.items() if i[0] == home and b % 8 >= 3)

    def marks(a, home):
        return [j for _, j in link(a, home)]

    science = marks(p, y)
    number = dose // 9 if absorbed else dose // 6
    if leaf:
        number = 4
    assert len(science) == number
    assert all(e[v] // 8 == (15 if occ == "1" else 7) for v in science)
    engine = [(u, v) for u, v in t.items() if u[0] in INTERIOR]
    assert all(e[u] // 8 == e[v] // 8 for u, v in engine)
    response = {}
    for home in INTERIOR:
        events = {u: (v[0], e[u]) for u, v in engine if u[0] == home}
        assert all(
            chart[str(home)]["doors"][b % 8] == dest for dest, b in events.values()
        )
        arrivals = {v: (u[0], e[v]) for u, v in engine if v[0] == home}
        response[home] = [w for _, w in sorted((events | arrivals).items())]
        if not absorbed:
            # Clock pilots and Y's optional reports are withdrawn on receipt.
            assert len(events) == len(arrivals) + (dose if home == source else 0)
            assert len(events) % 3 == 0
            expected_issues = (9 if home == 15 else 3) * number
            assert len(events) == expected_issues + (dose if leaf and home == 8 else 0)
    if kind == "dark":
        assert len(engine) == len(t)
        return response, None
    om = marks(o, y)
    fm = marks(f, y)
    km = marks(k, o)
    F = [bisect_right(fm, v) for v in science]
    expected = list(range(3, 3 * (number + 1), 3))
    if not absorbed and expected:
        expected[-1] += 1
    if leaf:
        expected = [8, 15, 22, 29]
    assert F == expected
    digest = (
        F,
        [bisect_right(om, v) for v in science],
        [bisect_right(receipts(y), v) for v in science],
    )
    if not number or kind == "passive":
        assert len(link(y, o)) == 2
        return response, digest
    assert science[-1] < om[86 - 22 - 1]
    forwards = sorted((u, v) for u, v in t.items() if u[0] == y)
    assert len(forwards) == 3 * (number + 2)
    reports = []
    for i, v in enumerate(science):
        block = forwards[3 * i : 3 * i + 3]
        assert all(v < u and (i + 1 == number or u < science[i + 1]) for u, z in block)
        assert {z[0] for u, z in block} == {p, f, o}
        ((reply, rx),) = [pair for pair in block if pair[1][0] == o]
        assert reply in order[rx] and e[rx] // 8 == e[v] // 8
        reports.append(rx)
    assert [bisect_right(km, v) for v in reports] == expected
    if dose == 96 and not absorbed:
        assert digest[-1][-1] - digest[-1][0] == (
            102 if pattern == "233" else 91 + int(occ)
        )
        assert (
            bisect_right(receipts(o), reports[-1])
            - bisect_right(receipts(o), reports[0])
            == 61
        )
    if (dose == 96 and not absorbed) or condition == "remote":
        # Bound times of the actual Y detections on O's clock from its whole book.
        parents, pages = CLOCK["history"](row, chart)
        measured = []
        for payer in (None, k):
            ticks = [
                (o, i)
                for i, byte in enumerate(pages[o], 1)
                if byte % 8 >= 3
                and (payer is None or chart[str(o)]["incoming"][byte % 8 - 3] == payer)
            ]
            low, up = CLOCK["project"](parents, ticks)
            measured.append(
                (low[science[-1]] - up[science[0]], up[science[-1]] - low[science[0]])
            )
        if condition == "remote":
            lo, hi = measured[1]
            assert (18 <= lo < hi <= 24) if leaf else (7 <= lo < hi <= 13)
        else:
            exact = (
                [(59, 63), (44, 48)]
                if pattern == "233" or occ == "1"
                else [(58, 63), (43, 48)]
            )
            if (guide, occ, pattern) == ("bypass", "0", "233"):
                exact = [(59, 64), (44, 49)]
            assert measured == exact
    return response, digest


def verify():
    original = LAB["load"](HERE.parent / "books.json.gz")
    for condition, filename in FILES.items():
        panels = LAB["load"](HERE / filename)
        assert panels.keys() == original.keys() == {"14", "18"}
        for w, frame in panels.items():
            chart = frame["roster"]
            for guide, group in frame["trials"].items():
                for occ, s in group.items():
                    orig = original[w]["trials"][guide][occ]
                    assert all(
                        orig[k] == s[k] for k in ("members", "drivers", "clocks")
                    )
                    answers = {}
                    for name, r in s["runs"].items():
                        pattern, load, kind = name.split("/")
                        opening = s["opening"][pattern]
                        match = commission(opening, r, orig["runs"][pattern + "/full"])
                        assert match == (int(load) == 0)
                        answers[pattern, load, kind] = measure(
                            chart, s, name, r, guide, occ, condition
                        )
                    for (pattern, load, kind), (response, digest) in answers.items():
                        if int(load) > 0:
                            assert response == answers["233", load, "dark"][0]
                        if kind == "passive":
                            assert digest == answers[pattern, load, "report"][1]
        print(
            condition,
            "source bits, paid pulse paths, full clock cuts and controls agree on both widths.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
