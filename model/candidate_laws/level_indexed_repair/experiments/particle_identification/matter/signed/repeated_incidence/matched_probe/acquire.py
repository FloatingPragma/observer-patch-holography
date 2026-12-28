"""Native paid flights from six assayed donors to one work meter."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
upstream = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere = upstream["sphere"]
counts, delta, inventory, mounted = (
    upstream[k] for k in ("counts", "delta", "inventory", "mounted")
)
DETECTOR = 32676891
SOURCES = (32676884, 32676894, 32676874)
GUIDES = json.loads((HERE / "guides.json").read_text())
PAYEE = sphere.chart(DETECTOR)[0]


def open_bank(guide, reporters, width, priority):
    chart = sphere.chart
    all_guides = {u for g in GUIDES for path in g for u in path}
    aims = {u: DETECTOR for u in SOURCES} | {DETECTOR: PAYEE}
    for path in guide:
        for u, v in zip(path, path[1:]):
            assert aims.setdefault(u, v) == v
    catches = {chart(s)[(chart(s).index(DETECTOR) + 1) % 3] for s in SOURCES}
    active = set(reporters) | all_guides | catches | {DETECTOR}
    sites = active.copy()
    for _ in range(width):
        sites.update(v for u in tuple(sites) for v in chart(u))
    mesh = sphere.native_map(sites)
    ids = {
        2 * h + lane: 2 * i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)
    }
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in active - catches - {DETECTOR}]] = 1
    hand = mesh.hand.copy()
    for u, v in aims.items():
        hand[ids[u]] = chart(u).index(v)
    priorities = mesh.priority.copy()
    if priority == 0:
        priorities = np.sort(mesh.near, axis=1)
        priorities[priorities == mesh.sink] = -1
    mesh = replace(mesh, stock=stock, hand=hand, priority=priorities)
    roster = {}
    witness = active | {v for u in active for v in chart(u) if not sphere.drain(v // 2)}
    for u in witness:
        slots = [
            2 * mesh.names[k // 2] + int(k % 2) for k in priorities[ids[u]] if k >= 0
        ]
        assert set(slots) == {v for v in chart(u) if not sphere.drain(v // 2)}
        roster[str(u)] = [list(chart(u)), slots]
    ready = sphere.Settlement(mesh).advance()
    assert ready.settled and not counts(ready).any()
    return ready, ids, roster


def take_leg(bank, ids, payer, branch):
    before = counts(bank)
    previous = int(bank.debit[ids[branch]])
    sphere.advance_reserved(bank, [ids[payer]], limit=0)
    # Advance ordinary service only. Date the end by the branch's own next issue.
    while bank.debit[ids[branch]] == previous:
        assert not bank.settled
        sphere.advance_reserved(bank, limit=1)
    assert bank.debit[ids[branch]] == previous + 1
    return delta(bank, before)


def task(bank, ids):
    u = ids[DETECTOR]
    clone = sphere.reserve(bank, {u: 2})
    attempts = []
    for price in range(3):
        before = counts(clone)
        if price:
            sphere.advance_reserved(clone, [u], limit=0)
        status = mounted(clone, [u])
        attempts.append(dict(status=int(status), books=delta(clone, before)))
        if status == 0:
            return attempts
        assert status == 8
    raise AssertionError("detector could not pay")


def run(width):
    original = json.load(gzip.open(HERE.parent / "books.json.gz"))
    reporters = original["reporters"]
    panels = []
    for pi in (0, 1):
        for g, guide in enumerate(GUIDES):
            ready, ids, roster = open_bank(guide, reporters, width, pi)
            singles = {}
            settings = {("source", i): (s, s) for i, s in enumerate(SOURCES)}
            settings.update(
                {("probe", i): (path[0], path[-1]) for i, path in enumerate(guide)}
            )
            for (role, i), (payer, branch) in settings.items():
                sample = sphere.reserve(ready, [ids[payer]])
                leg = take_leg(sample, ids, payer, branch)
                singles[f"{role}{i}"] = dict(
                    leg=leg,
                    inventory=inventory(sample, ids, reporters),
                    task=task(sample, ids),
                )
            double_sources = []
            for source in SOURCES:
                calibration = sphere.reserve(ready, [ids[source], ids[source]])
                double_sources.append(
                    [take_leg(calibration, ids, source, source) for _ in (0, 1)]
                )
            runs = []
            for i, source in enumerate(SOURCES):
                for j, path in enumerate(guide):
                    stages = ((source, source), (path[0], path[-1]))
                    for turns in (stages, stages[::-1]):
                        sample = sphere.reserve(ready, [ids[x] for x, _ in turns])
                        legs = []
                        for payer, branch in turns:
                            legs.append(take_leg(sample, ids, payer, branch))
                        runs.append(
                            dict(
                                source=i,
                                probe=j,
                                sourceFirst=turns == stages,
                                legs=legs,
                                task=task(sample, ids),
                                inventory=inventory(sample, ids, reporters),
                            )
                        )
            panels.append(
                dict(
                    priority=pi,
                    guide=g,
                    roster=roster,
                    openingInventory=inventory(ready, ids, reporters),
                    blank=task(ready, ids),
                    singles=singles,
                    doubleSources=double_sources,
                    runs=runs,
                )
            )
    return dict(
        detector=DETECTOR,
        payee=PAYEE,
        sources=SOURCES,
        reporters=reporters,
        support=original["support"],
        panels=panels,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    one = run(5)
    assert one == run(9)
    raw = json.dumps(one, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "All 72 joint exposures, 24 single releases and four blanks match on both collars."
    )
