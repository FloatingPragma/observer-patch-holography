"""Count external receipts in the payment past of six specified local stops."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "challenge.py"))
EXPECTED = {
    2: (198, 0),
    3: (660, 3),
    4: (1485, 27),
    5: (321, 30),
    6: (24, 6),
    7: (24, 6),
}
PAIR = (77, 106)


def frontiers(w):
    """Match each incoming ordinal to its unique earlier signed issue."""
    lists = {}

    def places(u, incoming, v):
        key = (u, incoming, v)
        if key not in lists:
            lists[key] = [j for j, event in enumerate(w[u]) if event == (incoming, v)]
        return lists[key]

    def read(u, v, stops):
        reached = {}
        for n in stops:
            todo = [(u, places(u, 1, v)[n - 1])]
            for x, last in todo:
                old = reached.get(x, -1)
                if old >= last:
                    continue
                reached[x] = last
                for j in range(last, old, -1):
                    inc, y = w[x][j]
                    if inc:
                        rank = places(x, 1, y).index(j)
                        i = places(y, 0, x)[rank]
                        if i > reached.get(y, -1):
                            todo.append((y, i))
            yield reached.copy()

    return tuple(read(170, 135, (2, 3, 8))), tuple(read(131, 170, (1, 2, 6)))


def screen(w, cuts, later):
    """Use all working contacts away from the two pulse observers."""
    totals = []
    for cut in cuts:
        count = Counter()
        for u, last in cut.items():
            if u in (131, 170):
                continue
            for inc, v in w[u][: last + 1]:
                if inc and v not in (131, 170):
                    count[min(u, v), max(u, v)] += 1
        totals.append(count)
    start, middle, end = totals
    return {
        k
        for k in middle
        if middle[k] > start[k]
        and 3 * (end[k] - middle[k]) == later * (middle[k] - start[k])
    }


def count(w, r, cut):
    # The prefix ends at the latest entry reaching the stop. A final issue
    # after the last receipt does not increase the delivered credit.
    x = w[77][: cut[77] + 1]
    y = w[106][: cut[106] + 1]
    a = x.count((1, 106))
    b = y.count((1, 77))
    m = r["start"]["106"][0] + sum(inc for inc, _ in y)
    assert m in (27, 31, 45, 46)
    assert a == y.count((0, 77)) == (m - 25 + 1) // 3
    assert b == {27: 2, 31: 4, 45: 11, 46: 12}[m]
    return (a, b), m, x.count((0, 106)) + y.count((0, 77))


def check(size):
    trials = C["trials"](size) if size >= 6 else C["T"]["trials"](size)
    results = Counter()
    selected = None
    for key, w, r, _ in trials:
        assert r["start"]["106"][0] == 25 and r["start"]["106"][2:] == [1, 0]
        assert r["roster"]["106"][0] == [139, 77, 143]
        b, a = frontiers(w)

        def reports(cuts):
            return tuple(
                r["start"]["77"][0] + sum(i for i, _ in w[77][: q[77] + 1])
                for q in cuts
            )

        odd = reports(b)
        assert odd == reports(a)
        assert odd[0] == 53 and odd[1] in (57, 59) and odd[2] in (78, 80)
        readings = []
        for cuts in (b, a):
            values, marks, issued = zip(
                *(count(w, r, cut) for cut in cuts), strict=True
            )
            assert values[:2] == ((1, 2), (2, 4))
            assert values[2] in ((7, 11), (7, 12))
            later = sum(values[2]) - sum(values[1])
            assert marks == (27, 31, 33 + later)
            assert issued[0] == 4 and issued[1] in (6, 7) and issued[2] == later + 6
            assert 3 * (issued[2] - issued[1]) != later * (issued[1] - issued[0])
            readings.append((values, marks, issued))
        assert readings[0] == readings[1]
        # Compare only after extracting the counts.
        short = {44, 50, 71} <= set(map(int, key.split("/")[1].split("-")))
        assert later == (12 if short else 13)
        assert (odd == (53, 59, 78)) == short
        results[later] += 1
        if size >= 6:
            candidates = screen(w, b, later)
            selected = candidates if selected is None else selected & candidates
    total, small = EXPECTED[size]
    assert results == Counter({12: small, 13: total - small})
    print(size, "buyers", total, "purchases", results[12], "with twelve", flush=True)
    return selected


def main():
    six, seven = check(6), check(7)
    assert six & seven == {PAIR}
    for n in (2, 3, 5, 4):
        check(n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
