"""Independent contact replay at 1279, plus finite controls on the reduced table."""

import json
from pathlib import Path
import sys

import numpy as np

from . import order, surveys
from ...chime import sphere


def record():
    return json.loads((order.HERE / "order.json").read_bytes())


def meetings(info, lab):
    # Walk first ready contacts, updating one pair at a time in address order.
    # The other reader instead peels latest contacts in parallel.
    n = len(lab[0])
    codes = sphere._codes(info).reshape(n, -1, 3).astype(int)
    out = {}
    for t in range(79, 121):
        row = []
        cursor = [0] * n
        while len(row) < 1920:
            size = len(row)
            for a, k in enumerate(cursor):
                if k == 3:
                    continue
                b = int(lab[t, a, k])
                j = cursor[b]
                if b < a or j == 3 or lab[t, b, j] != a:
                    continue
                low = int(codes[a, t, k])
                high = int(codes[b, t, j])
                f = low // 3 % 3 - low // 27
                assert f == high // 27 - high // 3 % 3
                row.append((a, b, f != 0))
                cursor[a] += 1
                cursor[b] += 1
            assert len(row) > size
        assert cursor == [3] * n
        out[t] = row
    return out


def compare(info, visits, anchors, rule):
    # Use sets of named sources. Neighbour and ring routes use frozen
    # one-write inputs in either direction, even after a propagating contact.
    n = len(info["faces"])
    groups = {}
    for i, face in enumerate(info["faces"]):
        for j in face:
            groups.setdefault(j, set()).add(i)
    ring = [set.union(*(groups[j] for j in face)) for face in info["faces"]]
    table = {}
    for step in (-1, 1):
        source = {a: j for j, a in enumerate(anchors)}
        reach = [{source[i]} if i in source else set() for i in range(n)]
        for j in range(1, 22):
            clock = 100 + j * step
            meetings_here = visits[clock - int(step > 0)]
            old = reach.copy()
            if rule == "consent":
                reach = [set(range(6))] * n
            if rule == "versions":
                reach = [
                    o.union(*(old[k] for k in info["neighbors"][i]))
                    for i, o in enumerate(old)
                ]
            if rule in ("contacts", "rings", "transfers"):
                for a, b, move in meetings_here[::step]:
                    if move or rule != "transfers":
                        reach[a] = reach[b] = reach[a] | reach[b]
            if rule == "rings":
                reach = [
                    o.union(*(old[k] for k in ring[i])) for i, o in enumerate(reach)
                ]
            for home, seen in enumerate(reach):
                code = sum(2**i for i in seen)
                table.setdefault(code, []).append((clock, home))
    return table


def verify(info, tape, digest, report):
    assert report["digest"] == digest
    visits = meetings(info, tape["lab"])

    def match(anchors, rule, claim):
        table = compare(info, visits, anchors, rule)
        omitted = sorted(set(range(1, 63)) - table.keys())
        if claim is not None:
            assert omitted == claim["missing"]
            assert len(omitted) + claim["present"] == 62
            return
        assert not omitted
        for row in report["rows"]:
            probes = table[row["mask"]]
            past = sum(i < 100 for i, _ in probes)
            assert row["past"] == past and row["future"] == len(probes) - past
            assert tuple(row["probe"]) == min(
                probes, key=lambda p: (abs(p[0] - 100), *p)
            )

    verify_patch(info, visits, report["patch"])
    match(report["anchors"], "contacts", None)
    for rule, result in report["controls"].items():
        verify_patch(info, visits, report["patch"])
    match(report["anchors"], rule, result)
    for name, result in report["other_anchors"].items():
        match(order.PANELS[name], "contacts", result)


def test_all_masks():
    data = record()
    for key in ("short", "held"):
        r = data[key]
        assert (
            r["digest"]
            == json.loads(
                (order.HERE.parent / "propagation" / "home.json").read_bytes()
            )[key + "_digest"]
        )
        assert r["anchors"] == order.PANELS[key] and len(set(r["anchors"])) == 6
        assert r["probes"] == 2 * r["radius"] * 1280 == 53760
        assert r["label"] == order.LABEL == 100
        rows = r["rows"]
        assert [row["mask"] for row in rows] == list(range(1, 63))
        for row in rows:
            t, i = row["probe"]
            assert 0 <= i < 1280 and 0 < abs(t - 100) <= 21
            assert row["past" if t < 100 else "future"] > 0
        assert rows[6]["future"] == rows[55]["past"] == 0
        assert sum(1 for v in rows if v["past"] + v["future"] == 1) == (
            2 if key == "short" else 1
        )
        assert [
            r["controls"][k]["present"]
            for k in ("rings", "versions", "transfers", "consent")
        ] == ([49, 36, 6, 0] if key == "short" else [55, 31, 6, 0])


def test_minimum_for_reduced_table():
    # Positive controls, not record data. Three sites per regular triangle.
    tri = np.array([[1, 0], [-0.5, np.sqrt(3) / 2], [-0.5, -np.sqrt(3) / 2]])
    x = np.kron(np.eye(2), tri)
    times = np.repeat([1 / 32, -1 / 32], 3)
    for r in record().values():
        for row in r["rows"]:
            side = np.sign(row["probe"][0] - 100)
            selected = (row["mask"] & (1 << np.arange(6))) > 0
            counts = selected.reshape(2, 3).sum(1)
            theta = (int(0 in counts) - int(3 in counts)) / 8
            q = x[selected].sum(0) / 4
            tau = side * np.sqrt(1 + q @ q - 1 / 1024 - theta)
            gap = np.sum((x - q) ** 2, axis=1) - (tau - times) ** 2
            assert np.all(np.abs(gap) > 0.05)
            np.testing.assert_array_equal(gap < 0, selected)
            assert np.all((tau - times) * side > 0)
            # Simultaneous sites in the affine 5-plane sum(x)=1.
            simplex = np.eye(6)
            q = simplex[selected].mean(axis=0)
            np.testing.assert_array_equal(
                np.sum((simplex - q) ** 2, axis=1) < 1, selected
            )


def verify_patch(info, visits, claim):
    chosen = {}
    for row in claim["rows"]:
        t, i = row["probe"]
        chosen[t, i] = row["mask"]
    reaches = compare(info, visits, claim["anchors"], "rings")
    for row in claim["rows"]:
        cases = reaches[row["mask"]]
        assert tuple(row["probe"]) in cases
        assert row["past"] == sum(t == 93 for t, _ in cases)
        assert row["future"] == sum(t == 107 for t, _ in cases)

    # Forward one pass at a time without going through any anchor.
    seen = [set() for _ in info["faces"]]
    past = {i for t, i in chosen if t == 93}
    future = {i for t, i in chosen if t == 107}
    for i in past:
        seen[i] = {i}
    for t in range(93, 107):
        groups = {}
        for i, face in enumerate(info["faces"]):
            for j in face:
                groups.setdefault(j, set()).update(seen[i])
        for a, b, _ in visits[t]:
            seen[a] = seen[b] = seen[a] | seen[b]
        for i, face in enumerate(info["faces"]):
            seen[i] = seen[i].union(*(groups[j] for j in face))
    assert all(seen[i] == past for i in future)
    assert claim["cross"] == len(past) * len(future)


def chart(rows):
    # Integer coordinates (x,y,z) mean (x,y,sqrt(3)z)/32.
    # Signed s encodes t=sign(s)*sqrt(abs(s))/32.
    points = [(32, 0, 0), (-32, 0, 0), (0, 32, 0), (0, -16, 16), (0, -16, -16)]
    result = list(zip(points, [1, 1, -1, -1, -1], strict=True))
    for row in rows:
        m = row["mask"]
        subset = [p for j, p in enumerate(points) if m & (1 << j)]
        a, b = m & 3, m & 28
        u = int(a == 0 or b == 0) - int(a == 3 or b == 28)
        position = tuple(sum(col) * (4 + u) // 8 for col in zip(*subset, strict=True))
        square = 1023 + squared(position) - 128 * u
        result.append((position, square if row["probe"][0] == 107 else -square))
    return result


def squared(r):
    x, y, z = r
    return x * x + y * y + 3 * z * z


def relation(a, b):
    # Exact comparison of squared time minus squared space using integers.
    x, t = a
    y, u = b
    free = abs(t) + abs(u) - squared(tuple(p - q for p, q in zip(x, y, strict=True)))
    square = 4 * abs(t * u)
    if t * u > 0:
        if free <= 0:
            return False
        assert free**2 != square
        return free**2 > square
    if free >= 0:
        return True
    assert free**2 != square
    return free**2 < square


def test_complete_35_event_chart():
    from itertools import combinations

    for name, r in record().items():
        panel = r["patch"]
        assert panel["anchors"] == order.PATCH[name]
        rows = panel["rows"]
        assert [row["mask"] for row in rows] == list(range(1, 31))
        assert rows[2]["probe"][0] == 93 and rows[27]["probe"][0] == 107
        assert len(set(panel["anchors"] + [row["probe"][1] for row in rows])) == 35
        times = [100] * 5 + [r["probe"][0] for r in rows]
        assert set(times) == {93, 100, 107}
        events = chart(rows)
        assert all(abs(t) > 1 for _, t in events[5:])
        count = 0
        for i, j in combinations(range(35), 2):
            if times[i] == times[j]:
                expected = False
            elif i < 5:
                expected = bool((j - 4) & (1 << i))
            else:
                expected = True
            assert relation(events[i], events[j]) == expected, (
                i,
                j,
                events[i],
                events[j],
            )
            count += 1
        assert count == 595


if __name__ == "__main__":
    data = record()
    for name, path in zip(("short", "held"), sys.argv[1:], strict=True):
        verify(*surveys.open_survey(Path(path), 1279), data[name])
        print(
            name,
            "matched all 62 masks, both counts, choices and controls at 1279",
            flush=True,
        )
