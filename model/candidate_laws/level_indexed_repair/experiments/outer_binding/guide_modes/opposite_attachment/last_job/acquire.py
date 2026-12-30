"""Capture one payable job, open the buyer, and price both ends on the original repair."""

import gzip
import json
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
G = F["G"]
PAY = run_path(str(HERE.parents[2] / "local_work/acquire.py"))


def prepared(level, dose):
    mesh, source, buyer = F["opening"](level)
    script, stock, hand, _ = F["loading"](mesh, source, buyer, dose)
    opening = mesh.stock.copy()
    opening[source] += dose
    bank = G["Settlement"](replace(mesh, stock=opening))
    assert PAY["mounted"](bank, script) == 0
    assert np.array_equal(bank.stock, stock) and np.array_equal(bank.hand, hand)
    return bank, source, buyer


def buy(bank, u, size):
    probe = G["reserve"](bank, {u: size + 1})
    prior = probe.credit + probe.debit
    charges = []
    for _ in range(size):
        fresh = 0
        status = PAY["mounted"](probe, [u])
        while status == 8:
            G["advance_reserved"](probe, [u], limit=0)
            fresh += 1
            assert fresh <= 2
            status = PAY["mounted"](probe, [u])
        assert status == 0
        charges.append(fresh)
    return {"fresh": charges, "books": PAY["words"](probe, prior)}


def capture(level):
    mesh, source, buyer = F["opening"](level)
    cases, roster = {}, set()
    for dose in F["CASES"][level]:
        bank, _, _ = prepared(level, dose)
        path = F["prediction"](mesh, buyer, bank.stock, bank.hand)
        end = path[-1]
        assert end != mesh.sink
        before = bank.credit + bank.debit
        setup = PAY["words"](bank)
        prices = [buy(bank, buyer, 2), buy(bank, end, 1)]
        bank.advance()
        release = PAY["words"](bank, before)
        prices.extend([buy(bank, buyer, 1), buy(bank, end, 1)])
        # Reopen the other enumeration of ordinary service from the original cut.
        reverse, _, _ = prepared(level, dose)
        reverse.advance(reverse=True)
        assert PAY["words"](reverse, before) == release
        cases[str(dose)] = dict(preparation=setup, release=release, prices=prices)
        for books in (setup, release, *(p["books"] for p in prices)):
            roster.update(map(int, books))
    return dict(
        source=source,
        buyer=buyer,
        sink=mesh.sink,
        cases=cases,
        residents=np.flatnonzero(mesh.stock).tolist(),
        chart={
            int(u): [
                mesh.near[u].tolist(),
                mesh.priority[u].tolist(),
                int(mesh.hand[u]),
            ]
            for u in sorted(roster | set(np.flatnonzero(mesh.stock)))
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions; use --record for a new archive.")
    for level in F["CASES"]:
        path = HERE / f"level{level}.json.gz"
        raw = json.dumps(capture(level), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print("Reproduced closed-buyer preparations, original releases and bids", level)
