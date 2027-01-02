"""Local balance certificates on signed 1477 books. See FOURTH_PRICE.md."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOAD = run_path(str(HERE / "load.py"))
DIGEST = "0e9988a6cd44bc18fcf1fa1675ac405873df559dfcf22a56659b2a2a75409b58"


def read(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def match_exits(links, start, launches, measured):
    """Deduce the other ordering from the measured doors, one surplus at a time."""
    neighbours = defaultdict(set)
    for u, first in zip(reversed(launches), measured, strict=True):
        while True:
            k = start[u]
            start[u] = (k + 1) % 3
            v = links[u][k]
            if v not in links:
                second = (u, k)
                neighbours[first].add(second)
                neighbours[second].add(first)
                break
            u = v
    reached = {measured[0]}
    queue = list(reached)
    for first in queue:
        for second in neighbours[first] - reached:
            reached.add(second)
            queue.append(second)
    all_exits = {
        (u, k) for u, row in links.items() for k, v in enumerate(row) if v not in links
    }
    assert reached == set(measured) == all_exits and len(reached) == 430


def isolated(links, slots, doors, vacancies, launches, rows, census=False):
    """Read one launch at a time, consuming both ends of every actual payment."""
    streams = {u: deque(bytes.fromhex(h)) for u, h in rows}
    assert len(streams) == len(rows) and streams.keys() <= links.keys()
    start = doors.copy()
    exits = []
    empty = set(vacancies)
    phases = defaultdict(set)
    paid = Counter()
    lost = 0
    for u in launches:
        # At each clearance the only nonempty stock is one. This buys 1 -> 2.
        assert u in links and u not in empty
        while True:
            mark, k = divmod(streams[u].popleft(), 8)
            assert k == doors[u]
            doors[u] = (k + 1) % 3
            paid[u] += 1
            v = links[u][k]
            if v not in links:
                exits.append((u, k))
                lost += 1
                break
            assert streams[v].popleft() == 8 * mark + 3 + slots[v].index(u)
            if v in empty:
                empty.remove(v)
                break
            if census:
                phases[u, v].add(doors[v])
            u = v
    assert not any(streams.values())
    if census:
        assert not vacancies and all(paid[u] >= 3 for u in links)
        witness = Counter()
        for v, row in links.items():
            seen = [phases[u, v] for u in row if len(phases[u, v]) >= 2]
            # On three phases, two distinct pairs must intersect.
            assert set().union(*seen) == {0, 1, 2}
            witness[max(map(len, seen))] += 1
        assert witness == {3: 6268, 2: 158}
        match_exits(links, start, launches, exits)
    return paid, lost, vacancies - empty


def variable_collector(sink, links):
    """Enclose the harmonic extension of two different collection prices."""
    scale = 10**8
    edges = [
        (u, *(sink + 1 if v == sink and u >= 1500 else v for v in row))
        for u, row in links.items()
    ]
    low = [scale] * (sink + 1) + [2 * scale]
    high = [2 * scale] * sink + [scale, 2 * scale]
    for _ in range(780):
        for u, x, y, z in edges:
            low[u] = (low[x] + low[y] + low[z]) // 3
            high[u] = (high[x] + high[y] + high[z] + 2) // 3
    assert 100 * high[1350] < 175 * scale < 100 * low[1852]


def check():
    sink, links, hand, inner, arrays, menu = LOAD["PLAN"]["setup"]()
    assert len(links) == 6426
    reached = {sink}
    queue = [sink]
    for u in queue:
        neighbours = (
            [v for v, row in links.items() if sink in row] if u == sink else links[u]
        )
        for v in neighbours:
            assert u in links[v] if v != sink else u in links and sink in links[u]
            if v not in reached:
                reached.add(v)
                queue.append(v)
    assert reached == links.keys() | {sink}
    variable_collector(sink, links)
    old = read("load.json.gz", LOAD["DIGEST"])
    new = read("fourth_price.json.gz", DIGEST)
    assert [row[0] for row in new] == [False, True]
    for (priority, trials), (rev, launches, records, tests, assay, filled) in zip(
        old, new, strict=True
    ):
        assert priority == rev
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        starts = {}
        for r, name, rows, _ in trials:
            if name == "blank":
                continue
            before = {u: bytes.fromhex(h)[:n] for u, n, h in rows}
            after = {u: bytes.fromhex(h)[n:] for u, n, h in rows}
            paid, loss = LOAD["contacts"](before, links, slots, hand, Counter())
            drained, spent = LOAD["contacts"](after, links, slots, hand, paid)
            jobs = {u for u in arrays[r] if len(before.get(u, ())) % 2}
            assert spent == len(jobs)
            assert all(
                2 * paid[u] - len(before.get(u, ())) + int(u in jobs)
                == menu[name].get(u, 0)
                for u in links
            )
            assert all(
                2 * drained[u] - len(after.get(u, ())) == int(u in jobs) for u in links
            )
            starts[r, name] = paid, loss, jobs
            if (r, name) == (9, "low"):
                assert (loss, spent) == (0, 186)
                doors = {u: (hand[u] + paid[u] + drained[u]) % 3 for u in links}
        counts, lost, _ = isolated(links, slots, doors, set(), launches, records, True)
        assert lost == len(launches) == 1771 and counts.total() == 556291
        counts, lost, jobs = isolated(
            links, slots, hand.copy(), arrays[9], assay, filled
        )
        assert len(assay) == 266 and counts.total() == 872
        assert lost == 1 and jobs == arrays[9]
        assert {1350, 1852, 1854, 2136, 1354, 720} <= jobs
        # Test positions and prices separately. Serial and batched journals
        # need only give the same counts of issues and terminal holdings.
        all_jobs = set()
        for r, name, rows in tests:
            assert set(menu[name]) <= inner and inner.isdisjoint(arrays[r])
            grants = sorted(Counter(menu[name]).elements())
            result = isolated(links, slots, hand.copy(), arrays[r], grants, rows)
            assert result == starts.pop((r, name))
            all_jobs.update(result[2])
        assert not starts and len(all_jobs) == 190
        print("Reversed", rev, "6426 phase comparisons, 265 fills, 5 serial controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
