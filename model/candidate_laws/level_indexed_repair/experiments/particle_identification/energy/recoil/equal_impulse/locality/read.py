"""Find the sharp radius for a history-dependent guide reaction on the native contact chart."""

from collections import Counter, defaultdict, deque
from functools import cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
RECOIL = HERE.parents[1]
sys.path.insert(0, str(RECOIL))
import sphere  # noqa: E402 - import the chart beside the original experiment


@cache
def doors(u):
    return tuple(v for v in sphere.chart(u) if not sphere.drain(v // 2))


def shortest(sources, destinations):
    """All working doors participate, including doors that the science flight never used."""
    parents = dict.fromkeys(sorted(sources))
    queue = deque(parents)
    while queue:
        u = queue.popleft()
        if u in destinations:
            path = [u]
            while parents[u] is not None:
                u = parents[u]
                path.append(u)
            return path[::-1]
        for v in doors(u):
            if v not in parents:
                parents[v] = u
                queue.append(v)
    raise AssertionError("unconnected")


def records(row):
    donors = Counter(row["donors"])
    sites = set(donors) | {int(u) for u in row["pages"]}
    return {u: (donors[u], row["pages"].get(str(u), "")) for u in sites}


def funded_components(row, near, priority):
    adjacent = defaultdict(set)
    sends, receipts = Counter(), Counter()
    for label, page in row["pages"].items():
        u = int(label)
        for word in bytes.fromhex(page):
            assert 0 <= word < 6
            if word < 3:
                v = near[u][word]
                assert v in doors(u) and u in doors(v)
                adjacent[u].add(v)
                adjacent[v].add(u)
                sends[u, v] += 1
            else:
                receipts[priority[u][word - 3], u] += 1
    assert sends == receipts
    remaining = set(adjacent)
    components = []
    all_records = records(row)
    while remaining:
        component = {min(remaining)}
        stack = list(component)
        while stack:
            reached = adjacent[stack.pop()] - component
            stack.extend(reached)
            component.update(reached)
        remaining -= component
        components.append(tuple((u, all_records[u]) for u in sorted(component)))
    return Counter(components)


def check(group, near, priority):
    # Double hit, double blank, single hit, single blank.
    signatures = [records(arm) for arm in group]
    combined = {u for sig in signatures for u in sig}
    columns = {u: tuple(sig.get(u, (0, "")) for sig in signatures) for u in combined}
    # At each individual station a row signature depends on at most one switch.
    affected_hit, affected_companion = set(), set()
    for u, (both, companion, hit, blank) in columns.items():
        if hit != blank:
            assert (both, companion) == (hit, blank)
            affected_hit.add(u)
        elif companion != blank:
            assert both == companion
            affected_companion.add(u)
        else:
            assert both == blank
    path = shortest(affected_hit, affected_companion)
    distance = len(path) - 1
    assert distance > 1 and all(b in doors(a) for a, b in zip(path, path[1:]))
    # At the first accessible radius, one table entry realizes the mixed contrast.
    a, b = path[0], path[-1]
    values = [
        (x, y) == (columns[a][0], columns[b][0])
        for x, y in zip(columns[a], columns[b], strict=True)
    ]
    assert values == [True, False, False, False]
    components = [funded_components(arm, near, priority) for arm in group]
    assert components[0] + components[3] == components[1] + components[2]
    assert [sum(c.values()) for c in components] == [2, 2, 1, 1]
    return distance, (a, b), path[distance // 2]


def serial_row(science):
    """Join passes by each station's receipt clock. Keep each local donor admission."""
    donors, pages = [], {}
    for phase in science:
        assert all(not pages.get(str(u)) for u in phase["donors"])
        donors.extend(phase["donors"])
        for u, (credit, debit, counts, page) in phase["pages"].items():
            previous = bytes.fromhex(pages.get(u, ""))
            assert credit == sum(w >= 3 for w in previous)
            assert debit == sum(w < 3 for w in previous)
            assert counts == [previous.count(w) for w in range(3)]
            pages[u] = previous.hex() + page
    return dict(donors=donors, pages=pages)


def main():
    with gzip.open(HERE.parent / "books.json.gz", "rt") as archive:
        data = json.load(archive)
    with gzip.open(HERE.parent / "support" / "books.json.gz", "rt") as archive:
        serial = json.load(archive)["records"]
    near = {int(k): v for k, v in data["near"].items()}
    priority = {int(k): v for k, v in data["priority"].items()}
    for u, peers in near.items():
        assert list(sphere.chart(u)) == peers
    expected = {2: (76, 76, 79, 79), 4: (81, 77, 81, 79)}
    for inlet, fork in ((2, 1896), (4, 1960)):
        echo = shortest({fork}, {fork ^ 1})
        assert len(echo) - 1 == {2: 81, 4: 85}[inlet]
        print(f"Inlet {inlet}, fork to opposite register: {len(echo) - 1} contacts")
        comparisons = {}
        for source, suffix in (("trials", "/0"), ("pilots", "")):
            cases = data[source]
            group = [
                cases[f"{mask}/{driver}{suffix}"]
                for mask, driver in ((3, inlet), (3, 0), (1, inlet), (1, 0))
            ]
            comparisons[source] = check(group, near, priority)
        for schedule in ("target-first", "driver-first"):
            group = [
                serial_row(serial[f"{inlet}/{size}"][order]["science"])
                for size in (2, 1) for order in ("hit", schedule)
            ]
            for i, mask in ((0, 3), (2, 1)):
                assert records(group[i]) == records(data["trials"][f"{mask}/{inlet}/0"])
            comparisons[schedule] = check(group, near, priority)
        assert tuple(d for d, _, _ in comparisons.values()) == expected[inlet]
        for name, (distance, pair, midpoint) in comparisons.items():
            print(f"  {name}: {distance} contacts between {pair}, first common "
                  f"radius {(distance + 1) // 2}, witness center {midpoint}")


if __name__ == "__main__":
    assert __debug__
    main()
