"""First captures from an exterior grant on the physical Level 202 six-station ring."""

from collections import Counter, deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[2]
ARCHIVE = HERE / "physical.json.gz"
DOSE = 81
PATH = (32670726, 32670723, 33358340, 33358343, 33358336)


def original():
    with gzip.open(STATIC / "books.json.gz", "rt") as stream:
        mounted = json.load(stream)
    return (
        mounted["sites"][:6],
        dict(zip(mounted["sites"][:12], mounted["initial"], strict=True)),
    )


def planned(sphere, ring, first_doors, hold):
    """Size the physical cover and schedule the sole mobile surplus."""
    hand = dict(first_doors)
    paths = []
    for _ in range(DOSE):
        u = PATH[0]
        path = [u]
        while True:
            side = hand.get(u, 0)
            hand[u] = (side + 1) % 3
            u = sphere.chart(u)[side]
            path.append(u)
            if u in ring or u == hold or sphere.drain(u // 2):
                break
        paths.append(path)
    return paths


def acquire(width, sphere, service, plans, ring, initial):
    sites = set(ring) | {u for paths in plans.values() for p in paths for u in p}
    cover = set(sites)
    for _ in range(width):
        cover.update(v for u in tuple(cover) for v in sphere.chart(u))
    mesh = sphere.native_map(cover)
    ids = {2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)}
    hands = mesh.hand.copy()
    for u, side in initial.items():
        hands[ids[u]] = side
    mesh = replace(mesh, hand=hands)
    cold = sphere.Settlement(mesh).advance()
    assert cold.settled and not (cold.credit + cold.debit).any()
    working = sorted(u for u in sites if not sphere.drain(u // 2))
    chart = {}
    for u in working:
        neighbours = list(sphere.chart(u))
        for k, v in enumerate(neighbours):
            target = mesh.sink if sphere.drain(v // 2) else ids[v]
            assert mesh.near[ids[u], k] == target
        payers = [2 * mesh.names[v // 2] + v % 2 for v in mesh.priority[ids[u]] if v >= 0]
        assert list(sphere.priorities(u)) == payers
        chart[str(u)] = neighbours
    drains = sorted({v for near in chart.values() for v in near if sphere.drain(v // 2)})
    records = {}
    for key, paths in plans.items():
        bank = sphere.reserve(cold, {ids[PATH[0]]: DOSE})
        windows = []
        for path in paths:
            before = service["counts"](bank)
            source = ids[PATH[0]]
            sphere.advance_reserved(bank, [source], limit=0)
            assert bank.funding_log[source, int(before[source])] == (1,)
            assert service["mounted"](bank, [ids[u] for u in path[:-1]]) == 0
            windows.append(service["delta"](bank, before))
        assert not bank.remaining
        paid_drains = sum(p[-1] in drains for p in paths)
        assert int(bank.stock[mesh.sink]) == paid_drains
        records[key] = windows
    return dict(chart=chart, drains=drains, records=records)


def read(data):
    ring, initial = original()
    chart = {int(u): vs for u, vs in data["chart"].items()}
    drains = set(data["drains"])
    assert all(v // 2 % 257 == 139 for v in drains)
    assert all(v in chart[u] for u, v in zip(PATH, PATH[1:]))
    assert set(chart[PATH[-1]]) - set(ring) == {PATH[-2]}
    assert PATH[0] in chart[ring[0]] and PATH[-1] == ring[1]
    outcomes = {}
    for key, held in (("open", set()), ("shutter", {PATH[-2]})):
        hands = dict(initial)
        totals, contacts, credits, issues = Counter(), Counter(), Counter(), Counter()
        earliest = None
        windows = data["records"][key]
        assert len(windows) == DOSE
        for shot, books in enumerate(windows, 1):
            pages = {int(u): deque(bytes.fromhex(tape)) for u, tape in books.items()}
            u = PATH[0]
            path = [u]
            source_date = (credits[u], credits[u] + issues[u])
            while True:
                issue = pages[u].popleft()
                k = issue & 7
                assert k == hands.get(u, 0)
                hands[u] = (k + 1) % 3
                v = chart[u][k]
                contacts[u, v] += 1
                issues[u] += 1
                path.append(v)
                if v in drains:
                    break
                senders = sorted((w for w in chart[v] if w not in drains), reverse=True)
                assert len(senders) == len(set(senders))
                assert pages[v].popleft() == ((issue & ~7) | (3 + senders.index(u)))
                credits[v] += 1
                if v in ring or v in held:
                    break
                u = v
            assert not any(pages.values())
            totals[v] += 1
            if v == PATH[-1] and earliest is None:
                earliest = (shot, source_date, credits[v], path)
        assert sum(totals.values()) == DOSE
        if not held:
            # Each actual issue along the tested path is available to the next site.
            incoming = DOSE
            for u, v in zip(PATH, PATH[1:]):
                assert contacts[u, v] >= incoming // 3
                incoming = contacts[u, v]
            assert totals[PATH[-1]] >= DOSE // 3 ** (len(PATH) - 1)
        else:
            assert not totals[PATH[-1]] and totals[PATH[-2]] > 0
        outcomes[key] = {
            "ring": [totals[u] for u in ring],
            "drains": sum(totals[u] for u in drains),
            "shutter": sum(totals[u] for u in held),
            "earliest": earliest,
            "payments": sum(contacts.values()),
        }
    return outcomes


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"], ["--record"]):
        raise SystemExit("Enable assertions. --acquire verifies both collars; --record creates a missing archive.")
    if sys.argv[1:]:
        base = runpy.run_path(str(HERE.parent / "acquire.py"))
        sphere, service = base["S"], base["SERVICE"]
        ring, initial = original()
        plans = {key: planned(sphere, ring, initial, hold)
                 for key, hold in (("open", None), ("shutter", PATH[-2]))}
        first = acquire(1, sphere, service, plans, ring, initial)
        assert acquire(3, sphere, service, plans, ring, initial) == first
        raw = json.dumps(first, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"] and not ARCHIVE.exists():
            with ARCHIVE.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    results = read(json.loads(gzip.decompress(ARCHIVE.read_bytes())))
    for key, row in results.items():
        print(key, row)


if __name__ == "__main__":
    main()
