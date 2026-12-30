"""Read pilot ordinals, signed flights, source assays and work purchases without the simulator."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
P = R["P"]
signed, positions, load = P["signed"], P["positions"], R["load"]


def difference(after, before):
    assert all(after[h].startswith(s) for h, s in before.items())
    return {
        h: s[len(before.get(h, "")) :]
        for h, s in after.items()
        if s != before.get(h, "")
    }


def strip(raw, motors):
    """Remove only verified whole pilot turns and their paired receipts."""
    log, parent = signed(raw, False)
    assert all(t == 0 for page in log.values() for _, _, t in page)
    cut = set()
    for h, n in motors.items():
        issues = [(i, v) for i, (s, v, _) in enumerate(log[h]) if s == "out"][: 3 * n]
        assert len(issues) == 3 * n
        for j in range(0, 3 * n, 3):
            assert sorted(v for i, v in issues[j : j + 3]) == sorted(P["peers"](h))
        cut.update((h, i) for i, _ in issues)
    paired = {r for r, w in parent.items() if w in cut}
    assert len(paired) == len(cut)
    cut.update(paired)
    residual = {}
    for h, s in raw.items():
        b = bytes(x for i, x in enumerate(bytes.fromhex(s)) if (int(h), i) not in cut)
        if b:
            residual[h] = b.hex()
    return residual


def flight(raw):
    """Follow one paid unit through clearance by matching both sides of every issue."""
    logs, parents = signed(raw, False)
    used = Counter()
    path = [1947]
    while used[path[-1]] < len(logs[path[-1]]):
        u = path[-1]
        i = used[u]
        side, v, t = logs[u][i]
        assert side == "out" and not t
        used[u] += 1
        j = used[v]
        assert logs[v][j] == ("in", u, 0) and parents[v, j] == (u, i)
        used[v] += 1
        path.append(v)
    assert sum(used.values()) == sum(map(len, logs.values()))
    assert path[1] == 1940 and path.index(160) < path.index(1603)
    return path


def read(raw, k, span, expected, marked):
    log, _ = signed(raw, False)
    first = next(
        (i for i, (s, _, _) in enumerate(log[167]) if s == "in"), len(log[167])
    )
    assert first % 3 == 0 and 0 < first <= 3 * span
    if first < 3 * span:
        assert log[167][first] == ("in", 160, 0)
    turns = first // 3
    motors = {1930: 8, 167: turns}
    flag = None
    if marked:
        motors[1935] = 1
        witness = positions(log[1930], "in", 1935)
        assert len(witness) == 1 and witness[0] in (0, 3)
        flag = int(witness[0] < positions(log[1930], "out", 1947)[0])
    assert strip(raw, motors) == expected
    a, b = log[1947], log[160]
    launches = positions(a, "out", 1940)
    marks = positions(a, "in", 1930)
    arrivals = [(j, v) for j, (s, v, _) in enumerate(b) if s == "in" and v != 167]
    assert len(marks) == 8
    if k == 0:
        assert not launches and not arrivals and not expected
        return
    assert sum(i < launches[0] for i in marks) == k
    i, bearing = arrivals[0]
    # A later science payment by 167 cannot complete a short pilot.
    ticks = positions(b, "in", 167)[:turns]
    assert len(ticks) == turns
    d = next((j for j, m in enumerate(ticks, 1) if m >= i), None)
    if span == 6:
        assert d is None
        return
    assert d is not None
    return bearing, d, flag


def survey_counts(raw):
    # At a drain the native priority array keeps an empty leading slot.
    # The outer survey reaches 272, where the 279 slot is unavailable.
    balance, counts = Counter(), Counter()
    for h, tape in raw.items():
        u = int(h)
        outgoing = P["peers"](u)
        incoming = P["inputs"](u, False)
        slots = [None] * (3 - len(incoming)) + list(incoming)
        for w in bytes.fromhex(tape):
            assert w < 6
            if w < 3:
                balance[u, outgoing[w]] += 1
                counts[u] += 1
            else:
                v = slots[w - 3]
                assert v is not None
                balance[v, u] -= 1
    assert not any(balance.values())
    return counts


def lengths(archive, path, dose):
    assert set(archive) == {f"{u}/{q}" for u in path for q in (48, 96)}
    rows = {}
    for u in path:
        rows[u] = survey_counts(archive[f"{u}/{dose}"])

    def square(u, v):
        return Fraction(rows[u][u] + rows[v][v] - rows[u][v] - rows[v][u], 3 * dose)

    return (
        sum(sqrt(square(x, y)) for x, y in pairwise(path)),
        sqrt(square(path[0], path[-1])),
    )


def predict(table):
    # Each length calibration sees exactly two preparations at launch 2.
    a, b = "2/1/vacant", "4/1/vacant"
    for i, name in enumerate(
        ("48 path", "48 endpoints", "96 path", "96 endpoints", "contacts")
    ):
        lo, hi = table[a][0][i], table[b][0][i]
        base, top = table[a][1], table[b][1]
        print(name, "anchors", lo, hi, "dates", base, top)
        if lo == hi:
            assert base != top and name == "96 endpoints"
            print("Equal readings at different dates")
            continue
        for phase in (False, True):
            errors = {}
            for key, (vals, date, f) in table.items():
                if key in (a, b):
                    continue
                pred = base + (top - base) * (vals[i] - lo) / (hi - lo)
                errors[key] = pred - date + int(phase) * f
            hits = sum(abs(v) < 0.5 for v in errors.values())
            worst = max(map(abs, errors.values()))
            assert hits == ((1 if phase else 5) if i == 1 else (14 if phase else 6))
            if phase:
                assert worst <= (0.023804, 5.34, 0.014428, 0, 0)[i]
            print(
                "corrected" if phase else "original",
                hits,
                "of",
                len(errors),
                "max absolute error",
                worst,
            )
    return table


def surveyed_path(bid, sector, sense):
    # A separate grant at 1940 selects which pre-enrolled arm to price.
    next_doors = []
    for trial in bid["bid"]:
        pages, _ = signed(trial, False)
        next_doors.append([v for s, v, t in pages.get(1940, []) if s == "out"])
    assert next_doors[0] == [] and next_doors[1] == next_doors[2]
    (v,) = next_doors[1]
    arms = [R["lab"]["BASE"], R["lab"]["targets"][f"s{sector}.{sense}"]]
    (route,) = [a for a in arms if a[1] == v]
    return [1947] + route


def main():
    books = load(HERE / "books.json.gz")
    phases = load(HERE / "phase.json.gz")
    free = load(HERE.parent / "flight.json.gz")
    optics = load(HERE.parent / "off_path.json.gz")
    assert len(books) == 16 and len(phases) == 48
    bids = load(HERE.parent / "guide.json.gz")
    offsets, corrected, results, groups = Counter(), Counter(), {}, {}
    for key, row in books.items():
        start = row["formation"]
        bid = bids[key + "/2/0"]
        assert bid["formation"] == start
        path = surveyed_path(bid, *key.split("/")[:2])
        readings = lengths(row["ruler"], path, 48) + lengths(row["ruler"], path, 96)
        old = free[key + "/2/0"]
        assert start == old["formation"] == old["0"]
        unclocked = difference(old["1"], start)
        route = flight(unclocked)
        assert path == route[: route.index(160) + 1]
        assert set(row["trials"]) == {"0/24", "2/24", "5/24", "5/6"}
        for tag in ("0/24", "5/6"):
            k, n = map(int, tag.split("/"))
            read(
                difference(row["trials"][tag], start),
                k,
                n,
                unclocked if k else {},
                False,
            )
        for k in (2, 5):
            name = f"{key}/{k}/0"
            assert optics[name]["formation"] == start
            (door, T), price, _ = R["decode"](optics[name], name, False)
            plain = difference(row["trials"][f"{k}/24"], start)
            port, d, _ = read(plain, k, 24, unclocked, False)
            assert port == door == path[-2]
            offsets[d - k - T] += 1
            if k == 2:
                first = d
            else:
                assert d == first + 3
            for pre in (0, 167, 1930):
                case = phases[f"{key}/{pre}"]
                added = difference(case["start"], start)
                if pre:
                    assert not strip(added, {pre: 1})
                else:
                    assert not added
                raw = difference(case["trials"][str(k)], case["start"])
                port, when, f = read(raw, k, 24, unclocked, True)
                if pre:
                    assert f == int(pre == 1930)
                else:
                    assert strip(raw, {1935: 1}) == plain
                    assert d == when
                    original = f
                assert port == door and when == k + T - 15 + f
                corrected[pre, f] += 1
            assert d - k - original == (len(path) - 2) // 2 and len(path) % 2 == 0
            if key == "2/1/vacant" and k == 2:
                assert d - k - T == -15
            assert T == 15 + (len(path) - 2) // 2
            group = groups.setdefault((key.rsplit("/", 1)[0], k), {})
            occupied = int(price == 1)
            contact = route.index(1603)
            responds = int(contact + 1 < len(route))
            assert occupied == responds and price in (1, 2)
            group[bool(start), occupied] = ((port, d), responds, route)
        results[key] = (readings + (len(path) - 1,), d - k, original)
    assert offsets == {-15: 16, -14: 16}
    assert corrected == {(0, 0): 16, (0, 1): 16, (167, 0): 32, (1930, 1): 32}
    assert len(groups) == 8
    for group in groups.values():
        assert len(group) == 4
        assert len({entry for entry, _, _ in group.values()}) == 2
        assert len({(entry, response) for entry, response, _ in group.values()}) == 4
        for history in (False, True):
            a, _, short = group[history, 0]
            b, _, long = group[history, 1]
            assert a == b and short == long[: len(short)] and short[-1] == 1603
    print(
        "Original offsets",
        offsets,
        "verified follow-ups by prelude and marker",
        corrected,
    )
    print(
        "At fixed guide setting and launch, 1 bit at entry and 2 with the contact response"
    )
    return predict(results)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
