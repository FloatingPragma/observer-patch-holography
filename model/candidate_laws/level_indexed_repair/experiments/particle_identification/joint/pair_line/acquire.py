"""Track two independently prepared signed work defects on the complete Level 202 chart."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "recurring_charge"
lab = runpy.run_path(str(OLD / "acquire.py"))
sphere, counts, delta, mounted, inventory = (
    lab[k] for k in ("sphere", "counts", "delta", "mounted", "inventory")
)
ARCS = (
    (
        (32674326, 32674323, 32674332),
        (32674326, 32674325, 32674330, 32674335, 32674332),
    ),
    (
        (32670726, 32670721, 32676864),
        (32670726, 32670725, 32676866, 32676871, 32676864),
    ),
)


def prices(bank, ids, sites):
    result = {}
    for u in sites:
        i = ids[u]
        probe = sphere.reserve(bank, [i, i])
        before = counts(probe)
        free = 0
        while (status := int(mounted(probe, [i]))) == 0:
            free += 1
        assert status == 8
        cost = 0
        while status == 8:
            cost += 1
            assert cost <= 2
            sphere.advance_reserved(probe, [i], limit=0)
            status = int(mounted(probe, [i]))
        assert status == 0
        result[str(u)] = dict(free=free, cost=cost, words=delta(probe, before))
    return result


def apparatus(bare, ids, arc, sites, onward, vacancy):
    stock, hand = np.zeros_like(bare.a.stock), bare.a.hand.copy()
    for u in sites - {onward}:
        stock[ids[u]] = 1
    if vacancy:
        stock[ids[arc[-1]]] = 0
    for u, v in zip(arc, (*arc[1:], onward), strict=True):
        k = sphere.chart(u).index(v)
        assert bare.near[ids[u], k] == ids[v]
        hand[ids[u]] = k
    # Every issue made by a local price probe can be witnessed at the payee.
    for u in sites:
        assert all(not sphere.drain(v // 2) for v in sphere.chart(u))
    cold = sphere.Settlement(replace(bare.a, stock=stock, hand=hand)).advance()
    assert cold.settled and not counts(cold).any()
    return cold


def acquisition(cold, ids, seed, reporters, sites):
    g = [] if seed is None else [ids[seed]]
    bank = sphere.reserve(cold, g)
    sphere.advance_reserved(bank, g, limit=0)
    frames, reads = [], []

    def checkpoint():
        reads.append(
            dict(
                prices=prices(bank, ids, sorted(sites)),
                assay=inventory(bank, ids, reporters),
            )
        )

    checkpoint()
    while not bank.settled:
        before = counts(bank)
        bank.advance(limit=1)
        if frame := delta(bank, before):
            frames.append(frame)
            checkpoint()
        assert len(frames) <= 5
    return dict(grants=[] if seed is None else [seed], frames=frames, reads=reads)


def run(width):
    with gzip.open(OLD / "books.json.gz") as stream:
        old = json.load(stream)
    reporters, support = old["reporters"], old["support"]
    rosters, panels = [], []
    for priority in (0, 1):
        bare, ids, roster = lab["apparatus"](width, priority, False, reporters)
        names = {i: u for u, i in ids.items()}
        for short, long in ARCS:
            target = short[-1]
            (onward,) = set(sphere.chart(target)) - {short[-2], long[-2]}
            sites = {*short, *long, onward}
            for u in sites | {v for i in sites for v in sphere.chart(i)}:
                doors = list(sphere.chart(u))
                incoming = [names[int(i)] for i in bare.priority[ids[u]] if i >= 0]
                assert set(incoming) == {v for v in doors if not sphere.drain(v // 2)}
                assert roster.setdefault(str(u), [doors, incoming]) == [doors, incoming]
            for arc in (short, long):
                arms = []
                for vacancy in (False, True):
                    cold = apparatus(bare, ids, arc, sites, onward, vacancy)
                    for source in (False, True):
                        record = acquisition(
                            cold, ids, arc[0] if source else None, reporters, sites
                        )
                        arms.append(dict(source=source, vacancy=vacancy, **record))
                panels.append(
                    dict(
                        priority=priority,
                        arc=arc,
                        onward=onward,
                        sites=sorted(sites),
                        arms=arms,
                    )
                )
        rosters.append(roster)
    return dict(support=support, reporters=reporters, rosters=rosters, panels=panels)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(5)
    assert data == run(9)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "32 preparations, all cuts and 85-reporter assays agree on collars five and nine."
    )
