"""Native journal witnesses at the sender, two listeners, and the colour hand."""

import json
from pathlib import Path

import networkx as nx
import numpy as np

from .. import read as recurrence
from ....... import horizon_readout
from .......light_area.collective import pilot
from ......... import engine

HERE = Path(__file__).resolve().parent
FILE = HERE / "native.json"
ROOT = 1597151118
HAND = 1597151113
SOURCE = 1597173417
OTHER = 1597173422
NEAR = 1597173411
FAR = 1597173328
LEFT = 1597173410
TAGS = (SOURCE, OTHER, NEAR, FAR)
EVENTS = {SOURCE: (LEFT, NEAR), NEAR: (OTHER,), FAR: (NEAR,)}
digest = recurrence.ray.marker.digest


def geometry():
    facts = json.loads((recurrence.HERE / "record.json").read_bytes())
    rows = pilot.mv.r.PORTS
    ports = dict(json.loads(rows.read_bytes()))
    graph = nx.Graph(
        (i, v) for i, n in ports.items() for v, _, s in n if v in ports and s != 3
    )
    path = [HAND]
    for end in TAGS:
        dist = nx.single_source_shortest_path_length(graph, end)
        while path[-1] != end:
            path.append(
                min(a for a in graph[path[-1]] if dist[a] == dist[path[-1]] - 1)
            )
    assert len(set(path)) == 50 and path[-7:] == [
        SOURCE,
        OTHER,
        LEFT,
        NEAR,
        1597173408,
        1597173456,
        FAR,
    ]
    # Native versions through three require just the enrolled balls of radius three.
    local = nx.multi_source_dijkstra_path_length(graph, TAGS, cutoff=3)
    assert all(
        v in local for i, r in local.items() if r < 3 for v, _, s in ports[i] if s != 3
    )
    return facts, ports, path, sorted(local)


def acquisition(base):
    facts, ports, path, local = geometry()
    root = base / facts["run"]
    meta = root / "manifest.json"
    assert digest(meta) == facts["manifest_sha256"]
    files = json.loads(meta.read_bytes())["files"]
    centre = root / "level202-central.json"
    assert digest(centre) == files[f"{facts['run']}/{centre.name}"]["sha256"]
    info, keys, versions, codes = horizon_readout.slice_journal(centre)
    book = []
    for x in sorted(set(local) | set(path) | {ROOT}):
        i = int(keys.searchsorted(x))
        assert keys[i] == x
        book.append([x, int(versions[i]), int(codes[i])])

    def raw(name, w, dtype="u1"):
        src = root / "material" / name
        assert src.stat().st_size == files[f"{facts['run']}/material/{name}"]["bytes"]
        return np.memmap(src, dtype=dtype, mode="r").reshape(-1, w)

    addrs = raw("keys.u64", 1, "<u8").ravel()
    neighbors = raw("neighbors.u32", 3, "<u4")
    reverse = raw("reverse.u8", 3)
    ledger = raw("rows.u8", 48)
    # Check the first mutual reading and every used enrolment at both endpoints.
    for x, _, code in book:
        i = int(addrs.searchsorted(x))
        assert addrs[i] == x and (code & 3) == ledger[i, 0]
        ranks = ledger[i, 8:14].view("<u2")
        for slot, (peer, u, decision) in enumerate(ports[x]):
            j = int(neighbors[i, slot])
            assert addrs[j] == peer and reverse[i, slot] == u and neighbors[j, u] == i
            assert reverse[j, u] == slot
            a, b = int(ledger[i, 4 + slot]), int(ledger[j, 4 + u])
            mutual = (int(ledger[i, 7]) >> slot) & (int(ledger[j, 7]) >> u) & 1
            assert a >> 4 == b >> 4 == decision
            assert bool(mutual) == (decision != 3) == bool(ranks[slot])
            assert ranks[slot] == ledger[j, 8:14].view("<u2")[u]
            if mutual:
                assert a & 3 == (b >> 2) & 3 and b & 3 == (a >> 2) & 3
        first = min((int(v), s) for s, v in enumerate(ranks) if v)[1]
        assert ledger[i, 4 + first] & 3 == code & 3
    return dict(
        release=facts["release"],
        run=facts["run"],
        manifest_sha256=facts["manifest_sha256"],
        journal_sha256=info["journal_file_sha256"],
        ports_sha256=digest(pilot.mv.r.PORTS),
        entries=book,
    )


def native(witness):
    facts, ports, path, local = geometry()
    assert witness["manifest_sha256"] == facts["manifest_sha256"]
    assert witness["ports_sha256"] == digest(pilot.mv.r.PORTS)
    central = {x: (v, code // 4, code % 4) for x, v, code in witness["entries"]}
    assert central[ROOT] == (0, 3, 2)
    assert central[HAND][:2] == (1, 2)
    # Every prefix is shortest on the complete enrollment. A shortcut would
    # shorten its archived date at ROOT. Alternative inlets give equal dates.
    chain = [ROOT] + path
    for i, (a, b) in enumerate(zip(chain, chain[1:])):
        assert central[b][0] == i + 1
        assert any(peer == b and s != 3 for peer, _, s in ports[a])
    assert [central[x][:2] for x in TAGS] == [(v, 0) for v in (44, 45, 47, 50)]
    index = {x: i for i, x in enumerate(local)}
    graph = [
        [
            (slot, index[u])
            for slot, (u, _, s) in enumerate(ports[x])
            if u in index and s != 3
        ]
        for x in local
    ]
    loads = [central[x][2] for x in local]
    # Run the unmodified finite repair on the induced graph. The first three
    # versions at these roots cannot depend on any omitted link.
    histories = []
    for mode in ("ascending", "descending"):
        h, _, dispatch = engine.reference.run(graph, loads, mode)
        histories.append((h, dispatch))
    assert histories[0][1] != histories[1][1]
    ledgers = {}
    for x in EVENTS:
        owner = index[x]
        direct = engine.observer_journal(graph, loads, owner)
        snapshots = []
        for r, line in enumerate(direct["versions"][:3], 1):
            assert r == line["version"]
            additions = []
            for item in line["deliveries"]:
                assert item["supplier_version"] == r - 1
                for origin, value in item["readings"]:
                    additions.append(
                        [
                            local[origin],
                            value,
                            item["port_slot"],
                            local[item["supplier"]],
                        ]
                    )
            for h, _ in histories:
                version = h[owner][r]
                explicit = [
                    [local[i], engine.reference.read(version, i), s, local[supplier]]
                    for s, supplier, v, bits in version.deliveries
                    for i in engine.reference.indices(bits)
                ]
                assert explicit == additions and additions
            snapshots.append(additions)
        ledgers[str(x)] = dict(home=direct["initial_load"], commits=snapshots)
    return dict(path=path, central=[list(central[t]) for t in TAGS], journals=ledgers)


if __name__ == "__main__":
    import sys

    print(json.dumps(acquisition(Path(sys.argv[1])), indent=2))
