"""Measure the two-unit preparation at fixed probe and follow its second admission."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
lab = runpy.run_path(str(BASE / "acquire.py"))
prior = runpy.run_path(str(BASE / "check.py"))
sphere, counts, delta, mounted, inventory = (
    lab[k] for k in ("sphere", "counts", "delta", "mounted", "inventory")
)
probe = lab["GUIDES"][0][0][0]
source = lab["SOURCES"][0]
meter = lab["DETECTOR"]


def issue(bank, ids, u):
    """Attempt one task; return its paid bilateral words or its empty refusal."""
    old = counts(bank)
    status = int(mounted(bank, [ids[u]]))
    assert status in (0, 8)
    return dict(status=status, books=delta(bank, old))


def measure_stock(bank, ids, nodes):
    # Two grants make stock zero distinguishable from stock one, even at a cold site.
    results = {}
    for u in nodes:
        grant = {ids[u]: 2}
        copy = sphere.reserve(bank, grant)
        sphere.advance_reserved(copy, grant, limit=0)
        attempts = []
        while True:
            record = issue(copy, ids, u)
            attempts.append(record)
            if record["status"]:
                break
        results[str(u)] = attempts
    return results


def prep_assay(ready, ids, reporters, support, funding):
    grant = Counter(ids[u] for u in funding)
    sample = sphere.reserve(ready, grant)
    sphere.advance_reserved(sample, grant, limit=0)
    return dict(
        reporters=inventory(sample, ids, reporters),
        weightedStocks=measure_stock(sample, ids, support),
    )


def work(bank, ids, receiver=meter):
    grant = {ids[receiver]: 4}
    copy = sphere.reserve(bank, grant)
    out = []
    paid = 0
    while paid < 3:
        rec = issue(copy, ids, receiver)
        out.append(rec)
        if rec["status"] == 0:
            paid += 1
        else:
            sphere.advance_reserved(copy, [ids[receiver]], limit=0)
    return out


def run(width):
    old = json.loads(gzip.decompress((BASE / "books.json.gz").read_bytes()))
    panels = []
    for ref in old["panels"]:
        g, p = ref["guide"], ref["priority"]
        guide = lab["GUIDES"][g]
        ready, ids, roster = lab["open_bank"](guide, old["reporters"], width, p)
        assert roster == ref["roster"]
        destinations = list(sphere.chart(probe))
        q, _ = prior["meter"](roster, old["support"], old["reporters"])
        targets = {"blank": [], "source": [source]} | {
            str(extra): [probe, extra] for extra in (probe, *destinations)
        }
        assays = {
            name: prep_assay(ready, ids, old["reporters"], q, funding)
            for name, funding in targets.items()
        }
        runs = []
        catchers = (33360900, 32676979)
        witness = {}
        for c in catchers:
            for u in (c, *sphere.chart(c)):
                if str(u) in roster or sphere.drain(u // 2):
                    continue
                inputs = [
                    2 * ready.a.names[k // 2] + int(k % 2)
                    for k in ready.a.priority[ids[u]]
                    if k >= 0
                ]
                witness[str(u)] = [list(sphere.chart(u)), inputs]
        for extra in (probe, *destinations):
            for first in (True, False):
                grant = Counter(ids[u] for u in (source, probe, extra))
                sample = sphere.reserve(ready, grant)
                sphere.advance_reserved(sample, grant, limit=0)
                paths = [[source], guide[0]]
                if not first:
                    paths.reverse()
                legs = []
                for path in paths:
                    before = counts(sample)
                    assert mounted(sample, [ids[u] for u in path]) == 0
                    legs.append(delta(sample, before))
                at_cut = work(sample, ids)
                catchers_at_cut = {str(u): work(sample, ids, u) for u in catchers}
                free = sphere.reserve(sample, [])
                before = counts(free)
                sphere.advance_reserved(free)
                assert free.settled
                free_books = delta(free, before)
                u = extra
                trajectory = []
                while u != meter and len(trajectory) < 256:
                    rec = issue(sample, ids, u)
                    trajectory.append(rec)
                    if rec["status"]:
                        break
                    (neighbor,) = [v for v in rec["books"] if v != str(u)]
                    u = int(neighbor)
                assert u == meter or trajectory[-1]["status"] == 8
                runs.append(
                    dict(
                        extra=extra,
                        sourceFirst=first,
                        legs=legs,
                        atCut=at_cut,
                        trajectory=trajectory,
                        end=u,
                        afterFlight=work(sample, ids),
                        catcherBefore=catchers_at_cut,
                        catcherAfter={str(z): work(sample, ids, z) for z in catchers},
                        finalAssay=dict(
                            reporters=inventory(sample, ids, old["reporters"]),
                            weightedStocks=measure_stock(sample, ids, q),
                        ),
                        freeFromCut=free_books,
                        afterClearance=work(free, ids),
                    )
                )
        panels.append(
            dict(guide=g, priority=p, witnessRoster=witness, assays=assays, runs=runs)
        )
    return dict(
        probe=probe, source=source, meter=meter, neighbours=destinations, panels=panels
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    records = run(5)
    assert run(9) == records
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars reproduce all paid stocks, flights, tasks and freely cleared banks."
    )
