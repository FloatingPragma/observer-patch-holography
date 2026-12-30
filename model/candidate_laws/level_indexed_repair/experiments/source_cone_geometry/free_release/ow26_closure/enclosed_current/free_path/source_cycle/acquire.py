"""Settle the registered four-observer source cycle and independently release each probe."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))


def exposure(seed, reverse):
    mesh = LAB["prepare"](2, seed=seed, reverse_priority=reverse)
    inside = [0, *sorted(map(int, mesh.near[0]))]
    assert len(set(inside)) == 4 and mesh.sink not in inside and mesh.bea in inside
    active = np.zeros_like(mesh.active)
    active[inside] = True
    near = mesh.near.copy()
    near[~active[near]] = mesh.sink
    near[~active] = mesh.sink
    priority = np.full_like(mesh.priority, -1)
    for u in inside:
        senders = [v for v in mesh.priority[u] if v >= 0 and active[v]]
        priority[u, : len(senders)] = senders
    mount = replace(
        mesh,
        near=near,
        priority=priority,
        active=active,
        stock=active.astype(np.int32),
        mask=np.zeros_like(mesh.mask),
    )
    initial = LAB["Settlement"](mount).advance()

    def capture(bank, payer, units):
        assert bank.settled
        after = LAB["reserve"](bank, {payer: units})
        LAB["advance_reserved"](after, {payer: units})
        assert after.settled and not after.remaining
        words = {
            str(v): after.words(v)[int(bank.credit[v] + bank.debit[v]) :]
            .tobytes()
            .hex()
            for v in inside
        }
        credits = [int(bank.credit[v]) for v in inside]
        debits = [int(bank.debit[v]) for v in inside]
        record = dict(
            payer=payer,
            units=units,
            words=words,
            credit=credits,
            debit=debits,
            loss=int(after.stock[mesh.sink] - bank.stock[mesh.sink]),
        )
        return after, record

    def configuration(bank):
        assert bank.settled and not bank.mask.any()
        return tuple((int(bank.stock[v]), int(bank.hand[v])) for v in inside)

    def probes(bank):
        return {str(v): capture(bank, v, 1)[1] for v in inside}

    seen = {}
    prepared = []
    advances = []
    bank = initial
    while configuration(bank) not in seen:
        seen[configuration(bank)] = len(prepared)
        prepared.append(bank)
        bank, book = capture(bank, 0, 1)
        advances.append(book)
        assert len(prepared) <= 81
    start = seen[configuration(bank)]
    period = len(prepared) - start
    cases = []
    for bank in prepared[start:]:
        stages = {}
        for name, grants in (
            ("blank", []),
            ("one", [1]),
            ("two", [2]),
            ("period", [period]),
            ("revive", [1] * period),
        ):
            child = bank
            source = []
            for grant in grants:
                child, book = capture(child, 0, grant)
                source.append(book)
            stages[name] = dict(source=source, probes=probes(child))
        cases.append(stages)
    vacant = mount.stock.copy()
    vacant[0] = 0
    hole = LAB["Settlement"](replace(mount, stock=vacant)).advance()
    filled, fill = capture(hole, 0, 1)
    assert configuration(filled) == configuration(initial)
    return dict(
        sites=inside,
        hands=[int(mount.hand[v]) for v in inside],
        sink=int(mesh.sink),
        doors={str(v): near[v].tolist() for v in inside},
        physical={str(v): mesh.near[v].tolist() for v in inside},
        incoming={str(v): priority[v].tolist() for v in inside},
        sequence=advances,
        start=start,
        period=period,
        cases=cases,
        vacancy=dict(
            unfilled=probes(hole),
            refill=fill,
            restored=probes(filled),
            original=probes(initial),
        ),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing acquisition.")
    result = {
        f"{seed}/{int(rev)}": exposure(seed, rev)
        for seed in (1477, 2026)
        for rev in (False, True)
    }
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All native source, free releases, revival and vacancy exposures verified.")
