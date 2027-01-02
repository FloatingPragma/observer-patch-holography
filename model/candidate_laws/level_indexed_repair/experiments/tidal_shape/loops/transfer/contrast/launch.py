"""Which comparisons in one purchase determine two launch intervals?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "chains.py"))
P, A, SIX = LAB["P"], LAB["A"], LAB["SIX"]
add, reduce = A["add"], A["reduce"]
F = A["FORK"]


def panel(row, key, case, dose):
    w, start, roster = F["decode"](row, case, 0)
    grants = {int(u): n for u, n in row["collar"]["grants"].items()}
    grants[46] -= 1
    grants[14] += 1
    for u in key.split("/")[1].split("-"):
        grants[int(u)] += 1
    todo = {(233, 5): 2, dose[:2]: dose[2]}

    def react(v, i, _):
        return todo.pop((v, i), 0)

    credit, stock, hand = ({u: x[j] for u, x in start.items()} for j in (0, 2, 3))
    F["audit"](case, roster, stock, hand, row["sink"], 1, grants, react, credit)
    assert not todo
    pred, rc, arrows = F["matches"](w, start, row["sink"])
    return w, pred, rc, {(rc[x], rc[y]) for x, y in arrows}


def inputs(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def source(rows, key):
    arm = key.split("/")[0]
    return rows[A["LAB"]["LAB"]["SOURCE"]["A" if arm == "peer" else arm]]


def meetings(data, case, row):
    w, _, rc, edges = data
    assert P["LAB"]["outcome"](data) == (51, (54, 112))
    start = row["start"]["81"][0]
    for i, j, k in ((55, 22, 34), (79, 37, 51)):
        end = rc[81, k]
        assert case["front"]["81"][k-start-1] == j
        assert P["payers"](w, end) == (54, 112)
        assert P["payers"](w, rc[112, j]) == (149,)
        assert P["payers"](w, rc[54, i]) == (75,)
        assert (rc[54, i], end) in edges and (rc[112, j], end) in edges
    assert P["payers"](w, rc[54, 63]) == (75,)


def service(data, x, y):
    """Match the actual issue even when the first two receipts have one payer."""
    w, pred, _, _ = data
    pay = P["payers"](w, y)
    matches = []
    for later, u in enumerate(reversed(pay)):
        if u != x[0]:
            continue
        home, i = pred[y[0], y[1]-later][-1]
        assert home == u
        if 1 <= i-x[1] <= 3 and not any(r for r, _ in w[u][x[1]+1:i]):
            matches.append((i-x[1], pay[len(pay)-later:]))
    result, = matches
    return result


def nuisance(data, mode, fresh=()):
    def terms(x, y):
        if x in fresh:
            yield (0, *x)
        if mode in ("full", "list"):
            return
        rank, after = service(data, x, y)
        if "later" in mode and after:
            yield (1, y[0], len(after))
        if "rank" in mode and rank > 1:
            yield (2, x[0], rank)
    return terms


def comparison(data, n, dose, mode="full", omit=()):
    """Test 8 T = n E and L = T without using the later 112 to 81 equation."""
    w, _, rc, edges = data
    held = (rc[112, 37], rc[81, 51])
    assert held in edges
    links = sorted(edges-{held}-set(omit))
    types = None
    extra = None
    assert mode in ("short", "tail", "rank", "later", "ranklater", "full", "list", "direct", "width")
    if mode in ("short", "tail"):
        # A separate delay per contact, ordinal and ordered trailing list.
        # The short rule frees every payment followed by two further payers.
        types = {}
        for x, y in links:
            rank, after = service(data, x, y)
            types[x, y] = ((-1, *x, *y) if mode == "short" and len(after) > 1
                           else (x[0], y[0], rank, *after))
        extra = nuisance(data, "full", (rc[233, 5], rc[dose[:2]]))
    elif mode not in ("direct", "width"):
        types = {(x, y): (x[0], *P["payers"](w, x)) for x, y in links}
        fresh = () if mode == "list" else (rc[233, 5], rc[dose[:2]])
        extra = nuisance(data, mode, fresh)
    path, root, basis = A["HAND"]["forest"](
        w, links, handling=mode == "width", types=types, extra=extra)

    def span(h, i, j):
        x, y = rc[h, i], rc[h, j]
        if x not in root or root.get(y) != root[x]:
            return None
        return add(path[y], path[x], -1)

    early = span(54, 55, 63)
    left = span(54, 55, 79)
    right = span(112, 22, 37)
    return (left is not None and early is not None and not reduce(add(left, early, -n, 8), basis),
            left is not None and right is not None and not reduce(add(right, left, -1), basis))


def earlier_correction():
    """Recheck the earlier three-buyer ambiguity with queue position visible."""
    for arm, tag, data, _, _ in LAB["LAB"]["archive"]():
        if arm == "B":
            continue
        w, pred, rc, _ = data
        n = 36 if tag == "25-50" else 35
        order, _ = LAB["LAB"]["ancestry"](pred)
        h = LAB["height"](pred, order, set())
        assert [h[rc[54, i]]-h[rc[54, 55]] for i in (63, 68, 71, 74, 77, 78, 79)] == [
            16, 28, 36, 44, 58, 2*n-2, 2*n]
        links = sorted((x, y) for x, y in A["past"](data, (54, 79))
                       if {81, 112}.isdisjoint((x[0], y[0])))
        types = {(x, y): (x[0], *P["payers"](w, x)) for x, y in links}
        for mode in ("later", "rank"):
            path, root, basis = A["HAND"]["forest"](
                w, links, handling=False, types=types, extra=nuisance(data, mode))

            def gap(i, j):
                x, y = rc[54, i], rc[54, j]
                assert root[x] == root[y]
                return add(path[y], path[x], -1)

            correction = add(gap(71, 74), gap(68, 71), -1)
            residual = add(gap(55, 79), gap(55, 63), -n, 8)
            assert reduce(add(residual, correction, -8), basis)
            assert bool(reduce(residual, basis)) == (mode == "rank" or tag != "25-50")


def simple():
    rows, *_ = A["archive"]()
    records = inputs("launch.json.gz",
                     "1c64f192fc1dd703ff4ee9602303141a6a55bfb510cc5a2362aa1d8c35d59212")
    assert records.keys() == SIX.keys()
    for key, n in SIX.items():
        row = source(rows, key)
        for amount in (2, 1):
            dose = (112, 37, amount)
            case = records[key][str(dose)]
            data = panel(row, key, case, dose)
            meetings(data, case, row)
            A["possible"](data)
            w, _, rc, edges = data
            t = rc[112, 37]
            side, = [(x, y) for x, y in edges if x == t and y[0] == 141]
            meet = P["payers"](w, side[1]) == (104, 112)
            assert meet == (key not in {"A/12-25", "A/25-27"})
            assert comparison(data, n, dose, "direct") == (True, meet)
            assert comparison(data, n, dose, "direct", [side]) == (True, False)
            assert comparison(data, n, dose, "width") == (True, meet and key != "B/27-31-50")
            assert comparison(data, n, dose, "list") == (True, False)
            assert sorted(y[0] for x, y in edges if x == t) == [81, 141, 149][:amount+1]


def upstream():
    return inputs("upstream.json.gz",
                  "67e862ddb40bc99f57cdc119aa7f0f4a85301469e80190901c0163426cdbce62")


def branches(data, dose):
    """The first funded exit begins a path to 112[37] with no side exits."""
    _, _, rc, edges = data
    start = rc[dose[:2]]
    path = [rc[149, 20], rc[112, 37]]
    if dose[0] == 149:
        path.pop(0)
    line = list(zip([start, *path[:-1]], path))
    assert {e for e in edges if e[1] in path} == set(line)
    assert {e for e in edges if e[0] in path} == set(line[1:]) | {(path[-1], rc[81, 51])}
    exits = sorted((service(data, x, y), (x, y)) for x, y in edges if x == start)
    assert exits[0][1] == line[0]
    assert [info for info, e in exits] == [(1, ()), (2, ()), (3, ())]
    assert [y[0] for _, (x, y) in exits] == (
        [112, 190, 186] if dose[0] == 149 else [149, 233, 145])
    # Translate every close after the first exit up to the withheld delivery.
    # Among the retained equations only the first exit's delay changes.
    shifted = set(path)
    held = (rc[112, 37], rc[81, 51])
    assert shifted.isdisjoint({rc[112, 22], rc[54, 55], rc[54, 63], rc[54, 79]})
    assert {(x, y): int(y in shifted)-int(x in shifted)
            for x, y in edges-{held} if (x in shifted) != (y in shifted)} == {line[0]: 1}
    return exits[1][1], exits[2][1]


# First intake closes with both answers, in order 81, 54, 112.
STOPS = {
    "A/12-25": ((73, 94, 71), (70, 92, 57)),
    "A/25-27": ((71, 92, 66), (70, 92, 57)),
    "A/31-31": ((68, 92, 65), (68, 92, 60)),
    "A/46-71": ((68, 92, 66), (73, 95, 64)),
    "B/27-31-50": ((68, 90, 65), (70, 92, 57)),
    "B/31-46-50": ((67, 90, 60), (70, 92, 59)),
}


def delay(data, key, n, dose):
    """Both answers are monotone in the available equations. Check the boundary."""
    _, pred, rc, edges = data
    needed = {rc[54, 55], rc[54, 63], rc[54, 79], rc[112, 22], rc[112, 37]}

    def at(u, i):
        cone = LAB["cone"](pred, rc[u, i])
        if not needed <= cone:
            return False, False
        return comparison(data, n, dose, omit=[(x, y) for x, y in edges if y not in cone])

    assert at(81, 51) == (True, False)
    first = STOPS[key][int(dose[0] == 186)]
    for u, i in zip((81, 54, 112), first):
        previous = max(j for v, j in rc if v == u and j < i)
        assert not all(at(u, previous))
        assert all(at(u, i))


def purchase(row, key, case, dose):
    data = panel(row, key, case, dose)
    meetings(data, case, row)
    A["possible"](data)
    return data


def without_receiver(data, n, dose):
    omit = [(x, y) for x, y in data[3] if 81 in (x[0], y[0])]
    return comparison(data, n, dose, omit=omit)


def one_other(data, n, dose):
    second, third = branches(data, dose)
    # Keep the second issue. Also drop all timing from the first grant.
    original = data[2][233, 5]
    omit = [(x, y) for x, y in data[3] if x == original]
    assert len(omit) == 3
    return (comparison(data, n, dose, omit=omit+[third])[1],
            comparison(data, n, dose, omit=[second])[1])


def view(data, row, case):
    """Signed prefixes and reports at the stops, then their mutual order."""
    w, pred, rc, _ = data
    readings = []
    order = []
    _, past = LAB["LAB"]["ancestry"](pred)
    homes = LAB["LAB"]["HOMES"]+(112,)
    stops = [rc[81, 51], rc[112, 37], rc[54, 79]]
    for u, j in stops:
        first = row["start"][str(u)][0]
        record = tuple(w[u][:j+1])
        size = sum(r for r, _ in record)
        mark = tuple(case["front"].get(str(u), [])[:size])
        readings.append((first, record, mark))
        for i in range(j+1):
            order.append(tuple(min(end+1, past[u, i][homes.index(v)]) for v, end in stops))
    return (*readings, tuple(order))


def identify(views):
    for columns, expected in (
        ((0,), (9, 63, 2)), ((1,), (8, 62, 1)), ((2,), (7, 81, 1)),
        ((0, 1), (14, 75, 1)), ((0, 1, 2), (19, 89, 1)),
        ((0, 1, 2, 3), (22, 89, 1)),
    ):
        groups = {}
        for reading, n in views:
            key = tuple(reading[j] for j in columns)
            groups.setdefault(key, Counter())[n] += 1
        score = sum(max(counts.values()) for counts in groups.values())
        spread = max(max(counts)-min(counts) for counts in groups.values())
        assert (len(groups), score, spread) == expected


def study(key, n, row, cases):
    totals = {}
    views = []
    for home, receipt in ((149, 20), (186, 14)):
        if key == "A/46-71":
            control = (home, receipt, 20)
            data = purchase(row, key, cases[str(control)], control)
            assert comparison(data, n, control) == (True, False)
        dose = (home, receipt, 32)
        data = purchase(row, key, cases[str(dose)], dose)
        fixed, equal = comparison(data, n, dose)
        assert equal and fixed == (home == 149 or key != "A/5-31")
        if fixed:
            views.append((view(data, row, cases[str(dose)]), n))
        if key in SIX:
            assert SIX[key] == n
            delay(data, key, n, dose)
        third = home == 186 and key in {"A/12-44", "A/27-27", "A/44-44"}
        assert one_other(data, n, dose) == (True, third)
        for mode in ("later", "rank", "ranklater", "short", "tail"):
            totals[home, mode] = comparison(data, n, dose, mode)
        hide = [(x, y) for x, y in data[3] if x[0] == 112 and y[0] == 81]
        totals[home, "forward"] = comparison(data, n, dose, omit=hide)
        totals[home, "outside"] = without_receiver(data, n, dose)
    return totals, views


def run():
    earlier_correction()
    simple()
    rows, *_ = A["archive"]()
    books = upstream()
    targets = {key: n for key, _, n, _ in LAB["matched"]()}
    assert len(targets) == 48 and books.keys() == targets.keys()
    assert STOPS.keys() == SIX.keys()
    scores = Counter()
    views = []
    for key, n in targets.items():
        results, group = study(key, n, source(rows, key), books[key])
        views.extend(group)
        scores.update(results.items())
        print(key, n, flush=True)
    # Both identities, ratio only, equality only, neither.
    expected = {
        "later": ((48, 0, 0, 0), (47, 0, 1, 0)),
        "rank": ((48, 0, 0, 0), (43, 0, 5, 0)),
        "ranklater": ((45, 0, 2, 1), (8, 9, 1, 30)),
        "short": ((20, 2, 2, 24), (10, 0, 0, 38)),
        "tail": ((45, 0, 2, 1), (11, 0, 2, 35)),
        "forward": ((48, 0, 0, 0), (24, 21, 1, 2)),
        "outside": ((21, 3, 0, 24), (1, 22, 0, 25)),
    }
    outcomes = ((True, True), (True, False), (False, True), (False, False))
    for mode, counts in expected.items():
        for home, totals in zip((149, 186), counts):
            assert tuple(scores[(home, mode), result] for result in outcomes) == totals
    assert len(views) == 95
    identify(views)
    print("Both meetings 96/96. Sender agreement 96/96. Ratio 95/96.")
    print("Second exit sufficient on 96, third on 3. Pooled prefixes identify at most 89/95.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
