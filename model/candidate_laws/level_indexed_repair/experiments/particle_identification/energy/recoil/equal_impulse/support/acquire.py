"""Read two movable support probes after a joint hit or equal-funded serial passage."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from acquire import fixture, whole  # noqa: E402


def dump(path, data, record):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())


def run():
    guide, sites, hands = fixture(2000)
    forks = {2: 1896, 4: 1960}
    guide_sites = sites | {u ^ 1 for u in sites}
    # Make a finite collecting shell five working edges outside all science sites.
    core = set(guide_sites)
    for _ in range(4):
        core |= {v for u in core for v in whole.chart(u) if not whole.drain(v // 2)}
    shell = {v for u in core for v in whole.chart(u) if not whole.drain(v // 2)} - core
    area = core | shell
    for _ in range(2):
        area |= {v for u in area for v in whole.chart(u) if not whole.drain(v // 2)}
    mesh = whole.native_map(area)
    names = {home: i for i, home in enumerate(mesh.names)}
    loc = {u: 2 * names[u // 2] + u % 2 for u in area}
    phys = {v: u for u, v in loc.items()}
    hand = mesh.hand.copy()
    stock = mesh.stock.copy()
    for u, k in hands.items():
        for flip in (0, 1):
            hand[loc[u ^ flip]] = k
    traps = {port["trap"] ^ flip for port in guide["ports"].values() for flip in (0, 1)}
    for u in traps | shell:
        stock[loc[u]] = 0
    root = whole.Settlement(replace(mesh, hand=hand, stock=stock)).advance()
    for u, i in loc.items():
        expected = whole.priorities(u)
        actual = tuple(
            2 * mesh.names[int(j) // 2] + int(j) % 2 for j in mesh.priority[i] if j >= 0
        )
        assert actual == expected

    def book(bank, cut):
        entries = whole.books(bank, cut)
        out = {}
        for j, b in entries.items():
            u = phys[int(j)]
            out[u] = [b["credit"], b["debit"], b["sent"], b["words"]]
        assert bank.stock[mesh.sink] == 0
        return out

    def admit(bank, fund, limit=-1):
        cut = whole.snapshot(bank)
        whole.advance_reserved(bank, [loc[u] for u in fund], limit=limit)
        return book(bank, cut)

    def probe_exposures(science, fork):
        exposures = {}
        for mode, donors in [
            ("left", [fork]),
            ("right", [fork ^ 1]),
            ("both", [fork, fork ^ 1]),
            ("earlier-pulse", [fork, fork ^ 1]),
        ]:
            early = donors if mode == "earlier-pulse" else []
            bank = whole.reserve(science, [loc[u] for u in early + donors])
            control = {}
            if early:
                control = admit(bank, early)
                assert bank.settled
            captured = admit(bank, donors)
            assert bank.settled
            exposures[mode] = dict(early=control, read=captured)
        return exposures

    def mechanics(bank):
        return [
            bank.stock,
            bank.hand,
            bank.mask,
            bank.sent,
            bank.credit,
            bank.debit,
            bank.known,
            bank.page,
            bank.first,
            bank.direct,
            bank.offer,
            bank.ack,
            bank.front,
        ]

    records = {}
    for port, fork in forks.items():
        driver = guide["ports"][port]["donors"][0]
        for target in ([2027], [2027, 2026]):
            key = f"{port}/{len(target)}"
            records[key] = {}
            first = None
            for schedule, phases in [
                ("hit", [target + [driver]]),
                ("target-first", [target, [driver]]),
                ("driver-first", [[driver], target]),
            ]:
                bank = whole.reserve(root, [loc[u] for u in target + [driver]])
                rows = []
                for group in phases:
                    rows.append(dict(donors=group, pages=admit(bank, group)))
                    assert bank.settled
                if first is None:
                    first = mechanics(bank)
                else:
                    assert all(
                        np.array_equal(a, b)
                        for a, b in zip(first, mechanics(bank), strict=True)
                    )
                records[key][schedule] = {
                    "science": rows,
                    "nextLane": int(bank.progress[0] % 2),
                    "probe": probe_exposures(bank, fork),
                }
    used = set()
    for group in records.values():
        for result in group.values():
            for row in result["science"]:
                used.update(row["pages"])
            for probe in result["probe"].values():
                used.update(probe["early"])
                used.update(probe["read"])
    return dict(
        level=202,
        forks=forks,
        traps=sorted(traps),
        shell=sorted(shell),
        records=records,
        near={u: whole.chart(u) for u in used},
        priority={u: whole.priorities(u) for u in used},
        openingHand={u: int(hand[loc[u]]) for u in used},
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    dump(HERE / "books.json.gz", run(), bool(sys.argv[1:]))
    print("Replayed 12 equal-funded preparations and 48 native support exposures.")
