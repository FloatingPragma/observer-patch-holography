"""Equal rates and fixed phase offsets using only the clocks' exterior stations."""
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "read.py"))
DESIGN = run_path(str(HERE / "design.py"))
LAB, CLOCK = DESIGN["LAB"], OLD["CLOCK"]


def shift(e, n):
    return (*e[:2], e[2]+n)


def routes(chart, books, circuits, loop, targets, n):
    # Find repeated signed paths on the blank, excluding all circuit stations.
    events = {}
    banned = set().union(*circuits)
    for u in sorted(books.keys() - banned):
        events.update(CLOCK["passages"](u, chart, books[u], n+1))

    graph = defaultdict(list)
    for (a, b), (term, history) in events.items():
        if a[0] in banned or a[0] not in books or b[1] not in books:
            continue
        if not (2 <= min(a[2], b[2]) and max(a[2], b[2]) <= 4):
            continue
        for j in range(1, n-2):
            other = events.get((shift(a, j), shift(b, j)))
            if other is None or other[0] != term or other[1][-2:] != history[-2:]:
                break
        else:
            graph[a].append(b)
            graph[b].append(a)
    root = (*loop[0], 3)
    queue, paths = [root], {root: (root,)}
    for u in queue:
        for v in sorted(graph[u]):
            if v not in paths:
                paths[v] = paths[u]+(v,)
                queue.append(v)
    return [tuple((*e, 3) for e in loop)+(shift(root, 1),),
            *(paths.get((u, v, 3), ()) for u, v in targets)]


def measure(paths, chart, books, circuits, n):
    outside = {u for path in paths for u, _, _ in path}
    assert outside.isdisjoint(set().union(*circuits))
    events = {}
    for u in outside:
        events.update(CLOCK["passages"](u, chart, books[u], n+1))

    histories, dates = [], {}
    for i, path in enumerate(paths):
        assert path and path[0] == paths[0][0]
        traces = []
        for j in range(n-3 if i == 0 else n-2):
            trace = CLOCK["walk"](events, path, j)
            if i == 0:
                assert all(sign == 1 for sign, *_ in trace)
            if traces:
                assert CLOCK["key"](trace, 2) == CLOCK["key"](traces[0], 2)
            traces.append(trace)
            # Assign a date to each receipt. Used only for consistency tests.
            offset = 48*(3+j)
            for k, event in enumerate(path):
                if k:
                    offset += 12*trace[k-1][0]
                u, v, _ = event
                date = offset + chart[v][1].index(u)
                assert dates.setdefault(shift(event, j), date) == date
        histories.append(traces)
    return histories, dates


def witness(chart, books, dates, readers, n):
    # A primary delivery is a terminal payment. Its contact-specific
    # date offset changes no other responder's recorded inputs.
    cases = []
    for delta in (0, 8):
        result = dates.copy()
        for u, _, p, s in readers:
            adjust = delta + chart[u][1].index(s)-chart[u][1].index(p)
            for e in result:
                if e[:2] == (p, u):
                    result[e] += adjust
            for j in range(3, n+1):
                assert result[s, u, j]-result[p, u, j] == 24-delta
        cases.append(result)
    OLD["DATES"]["compare_books"](chart, books, cases)


def connect(chart, circuits, loop, books, level):
    # Compare payments 3 and 4 of the original standard using the larger
    # exterior panel on the matching four-stripe blank.
    first, readers, *_ = LAB["layout"](level)
    original = first[0][0][:2]
    paths = routes(chart, books, circuits, loop, [original], 4)
    signatures, stamps = measure(paths, chart, books, circuits, 4)
    a, b = (*original, 3), (*original, 4)
    assert stamps[b]-stamps[a] == 48
    panel = {p: books[p] for route in first for p, _, _ in route}
    n = LAB["COUNT"][level]
    terms = CLOCK["compare"](first, circuits, chart, panel, n)
    previous = OLD["DATES"]["dates"](first, readers, chart, terms, n, (24, 24),
                                    {u: [1]*n for u, *_ in readers})
    difference = previous[a] - stamps[a]
    for e, value in stamps.items():
        assert previous.setdefault(e, value+difference) == value+difference
    OLD["DATES"]["compare_books"](chart, books, [previous])
    return CLOCK["key"](signatures[0][0], 2)


def load(name, digest):
    raw = gzip.decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    result = json.loads(raw)
    assert set(result) == {"202/0", "202/1", "5/0", "5/1"}
    return result


def survey(group, level, layout):
    # The seven blank controls and the first word that breaks
    # the six-entry period at each reader. These are selection data.
    loop, readers, circuits, chart, _ = layout
    spans = []
    for i in range(7):
        books, offers = OLD["validate_release"](chart, circuits, "---", group[str(i)])
        assert not offers
        spans.append([next(j for j, a in enumerate(books[u]) if books[u][j % 6] != a)
                      for u, *_ in readers])
    targets = [(q, u) for u, _, p, s in readers for q in (p, s)]
    # The second and third designs keep the original first four stripes
    # and have zero drift. Only the third connects all six clocks here.
    for i in (1, 2):
        books = {int(u): bytes.fromhex(w) for u, w in group[str(i)][1].items()}
        assert all(routes(chart, books, circuits, loop, targets, 4)) == (i == 2)
    print(level, "blank lengths", spans)


def test_panel(level, group, layout, reference, revised):
    loop, readers, circuits, chart, _ = layout
    n = (DESIGN["LONG"] if revised else DESIGN["LEVELS"])[level]
    # Report the shorter windows when the registered long forecast fails.
    stop = ({202: 9, 5: 5} if revised else {202: 5, 5: 4})[level]
    targets = [(q, u) for u, _, p, s in readers for q in (p, s)]
    blank = group["---"][1]
    free = {int(u): bytes.fromhex(w) for u, w in blank.items()}
    paths = routes(chart, free, circuits, loop, targets, stop)
    assert all(paths)
    assert not all(routes(chart, free, circuits, loop, targets, stop+1))
    baseline, _ = measure(paths, chart, free, circuits, stop)
    assert CLOCK["key"](baseline[0][0], 2) == reference

    tally, spans = Counter(), [Counter() for _ in readers]
    for setting in LAB["SETTINGS"]:
        early, changes, offers = group[setting]
        books, _ = OLD["validate_release"](chart, circuits, setting,
                                           [early, blank | changes, offers])
        # Include every previous turn in the comparison between launches,
        # even though repetition within one release uses only the last two.
        seen, dates = measure(paths, chart, books, circuits, stop)
        assert seen == baseline
        witness(chart, books, dates, readers, stop)
        buy = level == 202 and setting in ("fff", "ofo")
        assert set(offers) == ({str(u) for u, *_ in readers} if buy else set())
        for reader, mode, first in zip(readers, setting, spans, strict=True):
            purchases = offers.get(str(reader[0]), [])
            assert len(purchases) == (2*n if buy else 0)
            _, length = OLD["phases"](reader, chart, books, early, mode, n, purchases, tally, stop)
            first[length] += 1
    expected = {
        (False, 202): [{14: 64}, {12: 64}, {10: 64}],
        (False, 5): [{10: 64}, {10: 64}, {8: 64}],
        (True, 202): [{24: 16, 19: 32, 21: 16}, {24: 56, 23: 8}, {24: 64}],
        (True, 5): [{10: 32, 9: 32}, {10: 64}, {10: 64}],
    }
    assert spans == expected[revised, level]
    assert tally["marks"] == 2*n*3*64
    assert tally["purchases"] == (2*n*3*2 if level == 202 else 0)
    assert tally["later companion"] == (0 if level == 202 else 64*stop)
    print(level, "design", 3 if revised else 1, "through", stop, dict(tally), spans)


def check():
    DESIGN["check"]()
    four = OLD["load"]()
    six = load("six.json.gz", "269d4abdfd38f7ec0ed3c8d345826aa70edbee9e5cf0f39eb73a68513afb3bb9")
    new = load("transfer.json.gz", "c5279f4184a92c4bac3397010eb61f1c4e86ed213d2d2867d01efbea1432ed29")
    for level in DESIGN["LEVELS"]:
        layout = DESIGN["layout"](level)
        loop, _, circuits, chart, _ = layout
        for reverse in (0, 1):
            name = f"{level}/{reverse}"
            first, third = six[name], new[name]
            assert set(first) == {"four", *LAB["SETTINGS"]}
            assert set(third) == {*(str(i) for i in range(7)), *LAB["SETTINGS"]}
            assert first["---"] == third["0"] and third["---"] == third["2"]
            original = four[name]["---"][1]
            assert all(first["four"][1][u] == word for u, word in original.items())
            books, _ = OLD["validate_release"](chart, circuits, "---", first["four"])
            reference = connect(chart, circuits, loop, books, level)
            survey(third, level, layout)
            test_panel(level, first, layout, reference, False)
            test_panel(level, third, layout, reference, True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
