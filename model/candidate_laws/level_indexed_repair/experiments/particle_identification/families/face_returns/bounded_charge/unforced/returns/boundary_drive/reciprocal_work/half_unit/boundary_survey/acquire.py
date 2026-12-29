"""Buy full boundary turns and price the working recipients' jobs on the same bank."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent / "acquire.py"))
CORE, WORK = PREVIOUS["CORE"], PREVIOUS["WORK"]


def acquire():
    native = WORK["prepare"](202, seed=1480)
    mesh = replace(native, stock=native.active.astype(native.stock.dtype))
    parent = WORK["Settlement"](mesh).advance()
    assert parent.settled and not np.any(parent.credit + parent.debit)
    physical = {
        str(2 * h + k): 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)
    }
    physical[None] = mesh.sink
    sites = list(map(int, np.flatnonzero(mesh.active)))
    boundary = [u for u in sites if mesh.sink in mesh.near[u]]
    assert len(boundary) == 326

    def arm(u, lit, vacant=False):
        neighbours = [int(v) for v in mesh.near[u] if v != mesh.sink]
        assert len(set(neighbours)) == len(neighbours)
        assert all(v not in mesh.near[w] for v in neighbours for w in neighbours)
        bank = CORE.reserve(parent, {v: 5 for v in [u, *neighbours]})
        if vacant:
            bank.stock[u] -= 1
            bank.stock[mesh.sink] += 1
        start_collector = int(bank.stock[mesh.sink])

        def offer(v):
            t = WORK["pay"](bank, v)
            if t is None:
                CORE.advance_reserved(bank, [v], limit=0)
                return None
            return [physical[t[0]], physical[t[1]], *t[2:]]

        turn = []
        if lit:
            while len([t for t in turn if t is not None]) < 3:
                turn.append(offer(u))
        turn_debits = int(bank.stock[mesh.sink]) - start_collector

        returns = {}
        for v in neighbours:
            jobs = []
            while True:
                t = offer(v)
                jobs.append(t)
                if t is not None and t[1] == u:
                    break
            returns[str(v)] = jobs
        funding = sorted(
            [int(j), int(version), sum(values)]
            for (j, version), values in bank.funding_log.items()
        )
        return dict(
            turn=turn,
            returns=returns,
            funding=funding,
            turn_debits=turn_debits,
            total_debits=int(bank.stock[mesh.sink]) - start_collector,
        )

    records = {str(u): dict(dark=arm(u, False), lit=arm(u, True)) for u in boundary}
    one = next(u for u in boundary if list(mesh.near[u]).count(mesh.sink) == 1)
    for u in [one, 6259]:
        records[str(u)]["vacant"] = arm(u, True, True)
    return dict(
        level=202,
        seed=1480,
        sink=mesh.sink,
        opening={str(u): int(mesh.hand[u]) for u in sites if int(mesh.hand[u])},
        rows=records,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print(
        "All 326 paired boundary turns and both changed-resident controls reproduced."
    )
