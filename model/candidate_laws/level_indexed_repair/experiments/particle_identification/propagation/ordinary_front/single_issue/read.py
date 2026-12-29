"""Read each local gate and match both working ends of the six early-contact arms."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
SOURCE = 158
DEPTH = 12
VISITS = DEPTH + 1


def load(path):
    with gzip.open(path, "rt") as book:
        return json.load(book)


class Entry(NamedTuple):
    service: int
    incoming: bool
    peer: int | None
    mask: int


def physical_ball(peers, origin, radius):
    depth = {origin: 0}
    wave = {origin}
    for distance in range(1, radius + 1):
        wave = {v for u in wave for v in peers(u)} - depth.keys()
        depth.update(dict.fromkeys(wave, distance))
    return depth


def decode(archive, chart, depth, source_mark):
    sites = {int(u) for u in archive}
    assert sites == {u for u, d in depth.items() if d <= DEPTH + 2}
    bilateral = defaultdict(lambda: [[], []])
    records = {}
    for u in sites:
        words, cuts = map(bytes.fromhex, archive[str(u)])
        assert len(cuts) == VISITS and sum(cuts) == len(words)
        heard = u == SOURCE and source_mark
        entries = []
        offset = 0
        for service, count in enumerate(cuts, 1):
            visit = []
            for w in words[offset : offset + count]:
                op = w & 7
                assert op < 6
                incoming = op >= 3
                peer = chart[u][int(incoming)][op - 3 if incoming else op]
                mark = w >> 3
                if incoming:
                    assert peer is not None
                    if mark & 1:
                        assert service >= depth[u]
                        heard = True
                else:
                    assert bool(mark & 1) == heard
                if peer in sites:
                    edge = (peer, u) if incoming else (u, peer)
                    bilateral[edge][int(incoming)].append((service, mark))
                else:
                    # Non-working sink doors have an issue only. At the outer
                    # archive boundary, the opposite book was not retained.
                    assert peer is None or depth[u] == DEPTH + 2
                visit.append(Entry(service, incoming, peer, mark))
            # Forwarding a receipt requires a later service at that station.
            assert len({e.incoming for e in visit}) <= 1
            entries.extend(visit)
            offset += count
        records[u] = entries
    assert all(issues == receipts for issues, receipts in bilateral.values())
    return records


class Reading(NamedTuple):
    credit: int | None
    pilot_before: int | None
    payer: int | None
    issues: int
    working_payees: int


def local_gate(records, pilot):
    # Find the gate in the receiver's own book before reading service cuts.
    pilot_indices = [i for i, e in enumerate(records) if e.incoming and e.peer == pilot]
    assert len(pilot_indices) == 6
    gate = next(
        i for i in range(pilot_indices[5] + 1, len(records)) if not records[i].incoming
    )
    arrivals = [e for e in records[:gate] if e.incoming]
    paid = records[gate:]
    assert [records[i].service for i in pilot_indices] == list(range(2, 13, 2))
    assert all(e.service == VISITS and not e.incoming for e in paid)
    working = sum(e.peer is not None for e in paid)
    for i, e in enumerate(arrivals):
        if e.mask & 1:
            assert e.service == DEPTH
            assert all(s.mask & 1 for s in paid)
            return Reading(
                i + 1,
                sum(s.peer == pilot for s in arrivals[:i]),
                e.peer,
                len(paid),
                working,
            )
    assert all(not s.mask & 1 for s in paid)
    return Reading(None, None, None, len(paid), working)


def check_branch(records, measured, peers):
    relay = records[155]
    opening = [e for e in relay if e.service == 1]
    assert [(e.peer, e.mask & 1) for e in opening if e.incoming] == [
        (148, 0),
        (138, 0),
        (SOURCE, 1),
    ]
    assert [
        e.peer for e in relay if e.service == 2 and not e.incoming and e.mask & 1
    ] == [138, 148, SOURCE]
    # Each destination requires a different second hop. They are exactly
    # 11+11 apart, so their earliest paid paths cannot rejoin after relay 155.
    for u, branch, payer, credit in [(390, 148, 387, 18), (1640, 138, 1647, 16)]:
        dist = physical_ball(peers, u, 22)
        assert dist[155] == 11 and dist[SOURCE] == DEPTH
        assert {v for v in peers(155) if dist[v] == 10} == {branch}
        assert dist[1640 if u == 390 else 390] == 22
        assert (measured[u].payer, measured[u].credit) == (payer, credit)


def verify():
    base = load(HERE.parent / "books.json.gz")
    arms = load(HERE / "books.json.gz")
    turned = load(HERE / "turns.json.gz")
    assert set(arms) == {"one", "erased", "held", "three"}
    assert set(turned) == {"side1", "side2"}
    arms.update(turned)
    charts = {int(u): row for u, row in base["charts"].items()}
    assert base["source"] == SOURCE and base["sources"][0] == SOURCE
    depth, working_directions = run_path(str(HERE.parent / "read.py"))[
        "chart_distances"
    ](charts, SOURCE, base["radius"])
    peers = run_path(str(HERE.parents[2] / "photon/path_parity/read.py"))["peers"]
    physical = physical_ball(peers, SOURCE, DEPTH)
    assert physical == {u: d for u, d in depth.items() if d <= DEPTH}
    shell = {u for u, d in physical.items() if d == DEPTH}
    assert len(shell) == 36
    doors = charts[SOURCE][0]
    assert doors == peers(SOURCE) == [155, 157, 153]
    cones = []
    for side, v in enumerate(doors):
        cone = shell.intersection(physical_ball(peers, v, DEPTH - 1))
        assert cone == {u for u in shell if side in working_directions[u]}
        assert len(cone) == 17
        cones.append(cone)
    pilots = {
        u: min(v for v in charts[u][0] if depth.get(v) == DEPTH + 1) for u in shell
    }

    # Check that the full-stock arm is the corresponding prefix of the
    # original registered stock-four opening at every retained station.
    for u, (words, sizes) in arms["three"].items():
        count = bytes.fromhex(base["increments"][u])[:VISITS]
        assert bytes.fromhex(sizes) == count
        assert bytes.fromhex(words) == bytes.fromhex(base["marked"][u])[: sum(count)]
    for u, (words, sizes) in arms["one"].items():
        dark_words, dark_sizes = arms["erased"][u]
        assert sizes == dark_sizes
        assert bytes.fromhex(dark_words) == bytes(w & ~8 for w in bytes.fromhex(words))

    settings = {
        "one": ([0], True),
        "side1": ([1], True),
        "side2": ([2], True),
        "three": ([0, 1, 2], True),
        "held": ([], True),
        "erased": ([0], False),
    }
    bilateral_spending = {
        "one": 51,
        "side1": 50,
        "side2": 48,
        "three": 105,
        "held": 0,
        "erased": 0,
    }
    for arm, (sides, source_mark) in settings.items():
        archive = arms[arm]
        bank = decode(archive, charts, depth, source_mark)
        source_first = [e for e in bank[SOURCE] if e.service == 1]
        assert source_first == [
            Entry(1, False, doors[i], int(source_mark)) for i in sides
        ]
        for u in shell:
            # Same door/slot, other source bits, entry order and service cuts.
            w, cuts = archive[str(u)]
            ref, ref_cuts = arms["one"][str(u)]
            assert cuts == ref_cuts
            assert bytes(b & ~8 for b in bytes.fromhex(w)) == bytes(
                b & ~8 for b in bytes.fromhex(ref)
            )
        measured = {u: local_gate(bank[u], pilots[u]) for u in shell}
        hit = {u for u, r in measured.items() if r.credit is not None}
        predicted = set().union(*(cones[i] for i in sides)) if source_mark else set()
        assert hit == predicted
        # At depth 12, any later source emission requires a service after 12
        # to reach these observers. Two distinct first receipts on service 12
        # cannot be chained, since a receipt cannot be forwarded on that visit.
        assert {u for u, r in measured.items() if r.issues == 2} == {776, 870}
        assert all(r.issues == 3 for u, r in measured.items() if u not in (776, 870))
        assert {u for u, r in measured.items() if r.working_payees != r.issues} == {870}
        assert measured[870].working_payees == 1
        total = sum(r.working_payees for r in measured.values())
        assert total == 105
        spent = sum(measured[u].working_payees for u in hit)
        assert spent == bilateral_spending[arm]
        credits = Counter(measured[u].credit for u in hit)
        before = Counter(measured[u].pilot_before for u in hit)
        assert set(before) <= {5, 6}
        if arm == "one":
            assert credits == {16: 9, 17: 2, 18: 6} and before == {5: 9, 6: 8}
            check_branch(bank, measured, peers)
        print(
            f"{arm}: {len(hit)}/36 marked; marked stations funded {spent} of {total} subsequent working receipts; "
            f"first local credits {dict(sorted(credits.items()))}; "
            f"prior pilot receipts {dict(sorted(before.items()))}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
