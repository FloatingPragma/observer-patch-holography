"""Bid for every outlet on either side of each reconstructed immediate reflection."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parent / "acquire.py"))
BASE, C = FLIGHT["BASE"], FLIGHT["C"]


def acquire():
    source = FLIGHT["load"](HERE.parent / "books.json.gz")
    old = FLIGHT["load"](FLIGHT["RETURN"] / "books.json.gz")
    opening = BASE["prepare"](202, seed=1480)
    ids = {BASE["name"](opening, i): i for i in range(opening.sink)}

    def compact(ticket):
        u, v, *rest = ticket
        return [ids[u], ids.get(v), *rest]

    parent = FLIGHT["solitary"](opening)
    prefix = FLIGHT["load"](FLIGHT["BENCH"]["LAB"]["ENSEMBLE"])["1480"]["lastWalk"]
    for e in prefix[:325]:
        assert FLIGHT["issue"](parent, ids[e[0]]) == compact(e)

    results, ports = {}, {}
    for name, archived in old["arms"].items():
        pilot = archived["pilot"]
        extra = [pilot[0][0]] if pilot else []
        bank = C["reserve"](parent, extra)
        C["admit"](bank, extra, limit=0)
        for e in pilot:
            assert compact(BASE["pay"](bank, e[0])) == e
        walk = source["arms"][name]["interval"]
        chain = archived["science"]
        onset = chain.index(walk[0])
        assert chain[onset:onset+len(walk)] == walk
        for e in chain[:onset]:
            assert FLIGHT["issue"](bank, e[0]) == e
        turns = [i for i, (e, f) in enumerate(zip(walk, walk[1:]))
                 if e[:2] == f[:2][::-1]]
        # Boundary j is after j observed transfers. Shared cuts on adjacent
        # turns are each probed on independent, fully restored copies.
        appointments = defaultdict(list)
        for i in turns:
            for stage in range(3):
                appointments[i + stage].append((i, stage))
        bids = {i: [] for i in turns}
        for j in range(len(walk) + 1):
            for i, stage in appointments[j]:
                h = walk[i][1]
                assert len(bids[i]) == stage
                books = FLIGHT["bids"](bank, h, compact)
                bids[i].append(books)
                for book in books:
                    for u, v, *_ in book:
                        for site in (u, v):
                            ports[str(site)] = [
                                [int(n) for n in opening.near[site]],
                                [int(n) for n in opening.priority[site] if n >= 0],
                            ]
            if j < len(walk):
                assert FLIGHT["issue"](bank, walk[j][0]) == walk[j]
        results[name] = bids
    return dict(arms=results, ports=ports)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        tmp = archive.with_suffix(".tmp")
        tmp.write_bytes(gzip.compress(raw, mtime=0))
        tmp.replace(archive)
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All three clock intervals and before, during and after bids on each reversal match.")
