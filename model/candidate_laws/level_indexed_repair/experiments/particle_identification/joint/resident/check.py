"""Read funding paths and the possible destinations of one hypothetical resident label."""

from collections import Counter
import gzip
from itertools import combinations, product
import json
from pathlib import Path

ARCHIVE = Path(__file__).resolve().parents[2] / "energy/recoil/books.json.gz"


def decode(arm, near, priority, traps):
    sent, received, pages = {}, {}, {}
    pending, next_paid = [], {}
    final = {}
    for name, raw in arm["pages"].items():
        u = int(name)
        out, inc = Counter(), Counter()
        holding = int(u not in traps) + arm["donors"].count(u)
        available = [u] * arm["donors"].count(u)
        page = []
        for mark in bytes.fromhex(raw):
            assert 0 <= mark < 6
            index = len(page)
            if mark < 3:
                assert holding >= 2
                holding -= 1
                v = near[u][mark]
                out[v] += 1
                ticket = (u, v, out[v])
                assert ticket not in sent
                sent[ticket] = (u, index)
                if len(available) != 1:
                    pending.append((u, index + 1, sum(inc.values()), len(available)))
                # Only certify single-funder paths when EVERY issue has one choice.
                assert available
                previous = available.pop()
                assert previous not in next_paid
                next_paid[previous] = ticket
                page.append(("pay", ticket, sum(inc.values())))
            else:
                holding += 1
                v = priority[u][mark - 3]
                assert u in near[v] and v in near[u]
                inc[v] += 1
                ticket = (v, u, inc[v])
                assert ticket not in received
                received[ticket] = (u, index)
                available.append(ticket)
                page.append(("receive", ticket, sum(inc.values())))
        pages[u] = page
        final[u] = holding
    assert sent.keys() == received.keys()
    assert all(n == 1 for u, n in final.items() if u not in traps)
    captured = {int(u): n for u, n in arm["occupiedTraps"].items()}
    assert {u: final[u] for u in final if u in traps and final[u]} == captured
    assert all(n == 1 for n in captured.values()) and len(captured) == len(arm["donors"])
    paths = {}
    if not pending:
        covered = set()
        for donor in arm["donors"]:
            key = donor
            path = []
            while key in next_paid:
                key = next_paid[key]
                assert key not in covered
                covered.add(key)
                path.append(key)
            assert path and path[-1][1] in captured
            paths[donor] = path
        assert covered == sent.keys()
    return pages, received, paths, pending


def resident_sites(gate, pages, received):
    # A tag can always stay when the site pays: the service retained at least
    # one resident. It can also take that payment and then follow its recipient.
    reached = set()
    todo = [(gate, 0)]
    while todo:
        u, cursor = todo.pop()
        if (u, cursor) in reached:
            continue
        reached.add((u, cursor))
        if cursor == len(pages.get(u, ())):
            continue
        todo.append((u, cursor + 1))
        kind, ticket, _ = pages[u][cursor]
        if kind == "pay":
            v, arrival = received[ticket]
            todo.append((v, arrival + 1))
    return {u for u, _ in reached}


def gate_exits(gate, pages, paths):
    page = pages[gate]
    assert [(kind, c) for kind, _, c in page] == [
        ("receive", 1), ("pay", 1), ("receive", 2), ("pay", 2)
    ]
    exits = []
    for receipt, payment in ((page[0], page[1]), (page[2], page[3])):
        (path,) = [p for p in paths.values() if payment[1] in p]
        index = path.index(payment[1])
        assert index > 0 and path[index - 1] == receipt[1]
        exits.append(path[-1][1])
    return exits


def main():
    raw = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    near = {int(u): row for u, row in raw["physicalNeighbours"].items()}
    priority = {int(u): row for u, row in raw["priority"].items()}
    ports = {
        (g, i): port for g, atlas in raw["atlas"].items() for i, port in atlas["ports"].items()
    }
    traps = {p["trap"] for p in ports.values()}
    origin = {d: key for key, p in ports.items() for d in p["donors"]}
    normal_pairs, counts = set(), Counter()
    for name, arm in raw["arms"].items():
        donors = arm["donors"]
        if name == "long/0,2":
            _, _, paths, pending = decode(arm, near, priority, traps)
            assert not paths and pending == [(1896, 3, 2, 2)]
            continue
        if len(donors) > 2 or any(d not in origin for d in donors):
            continue
        pages, received, paths, pending = decode(arm, near, priority, traps)
        assert not pending
        inlets = [origin[d] for d in donors]
        together = len(inlets) == 2 and inlets[0][0] == inlets[1][0]
        if together:
            normal_pairs.add(frozenset(donors))
        for key in inlets:
            gate, join = ports[key]["gate"], ports[key]["join"]
            assert gate not in donors and gate not in traps
            exits = gate_exits(gate, pages, paths)
            possible = resident_sites(gate, pages, received)
            assert gate in possible and possible & traps == set(exits)
            # Choose either enrolled gate before assigning any target role.
            if together:
                assert len(set(exits)) == 2
                counts["two exits"] += 1
                counts[len(possible)] += 1
            else:
                assert exits == [ports[key]["trap"]] * 2
                counts["separate" if len(inlets) == 2 else "solo"] += 1
            # The join can leave once; later branching at its gate still matters.
            assert [(k, c) for k, _, c in pages[join]] == [("receive", 1), ("pay", 1)]
            assert resident_sites(join, pages, received) & traps == set(exits)
        if not donors:
            assert not pages
            assert all(resident_sites(p["gate"], pages, received) == {p["gate"]} for p in ports.values())
        if set(donors) == {2027, 1835} and together:
            assert arm["pages"]["2007"] == "03020500"
            assert gate_exits(2007, pages, paths) == [1898, 2002]
            assert resident_sites(2007, pages, received) == {1833, 1896, 1898, 1903, 2000, 2002, 2007}
            print("2007 on credits 1 and 2: 03 02 05 00; stay at 2007 or arrive at 1898 or 2002.")
    predicted = {
        frozenset(ds) for first, second in combinations(raw["atlas"]["A"]["ports"].values(), 2)
        for ds in product(first["donors"], second["donors"])
    }
    assert normal_pairs == predicted and len(normal_pairs) == 12
    assert counts == {"two exits": 24, "separate": 16, "solo": 12, 7: 12, 9: 12}
    print("24/24 paired gate checks permit both occupied apertures and staying.")
    print("Including forwarding stations: 12 gate–encounter comparisons allow 7 final sites, 12 allow 9.")
    print("12 solo and 16 separated-gate checks permit only their own aperture and staying.")
    print("Six blank gates stay. Extended 0,2 has two eligible funders; unique paths withheld.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
