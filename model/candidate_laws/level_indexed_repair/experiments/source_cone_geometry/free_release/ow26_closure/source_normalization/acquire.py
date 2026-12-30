"""Redeem jointly at the exterior cashiers on direct and donor-assembled sources."""

import gzip
import json
import sys
from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
SHELL = run_path(str(HERE.parent / "retained_source/shell_balance/acquire.py"))


def capture(width):
    rig = SHELL["prepare"](width)
    mesh, loc = rig["mesh"], rig["loc"]
    fund = rig["fund"]
    homes = rig["homes"]
    outer = rig["groups"][-1]

    def name(i):
        return int(2 * mesh.names[i // 2] + i % 2)

    cashiers = [124] + [
        next(v for v in outer if str(v).endswith(suffix))
        for suffix in ("788146", "364114")
    ]
    roster = {}

    def book(start, end):
        old = start.credit + start.debit
        new = end.credit + end.debit
        assert end.stock[mesh.sink] == start.stock[mesh.sink]
        assert new[mesh.sink] == old[mesh.sink]
        entries = {}
        for i in np.flatnonzero(new > old):
            h = name(int(i))
            roster[str(h)] = SHELL["RIG"]["roster"](mesh, h)
            entries[str(h)] = end.words(i)[int(old[i]) : int(new[i])].tobytes().hex()
        return entries

    def charge(bank):
        result = fund(bank, [2] * 3)
        return result, book(bank, result)

    def bid(bank, home):
        parent = bank
        frames = []
        while bank.debit[loc(home)] == parent.debit[loc(home)]:
            assert len(frames) < 2
            after = fund(bank, [home])
            frames.append(book(bank, after))
            bank = after
        return bank, [home, frames]

    def cash(bank, adaptive):
        station, first = bid(bank, cashiers[1])
        authorized = (2, 0) if adaptive and len(first[1]) == 2 else (0, 2)
        receipt = [first]
        for index in authorized:
            station, row = bid(station, cashiers[index])
            receipt.append(row)
        return receipt

    standard, blank_pulse = charge(rig["source_bank"]([])[0])
    candidates = dict(rig["sources"])
    for k in (1, 2):
        formed = rig["source_bank"]([2] * k)[0]
        vacant = [h for h in homes if len(bid(formed, h)[1][1]) == 2]
        assert len(vacant) == 3 - k
        for n in range(len(vacant) + 1):
            for extra in combinations(vacant, n):
                key = ",".join(str(homes.index(h)) for h in extra)
                candidates[f"donor {k} plus {key}"] = [2] * k + list(extra)

    cases = {}
    for key, admission in candidates.items():
        source, formation = rig["source_bank"](admission)
        charged, pulse = charge(source)
        initial_bids = [bid(source, h)[1] for h in homes]
        after_bids = [bid(charged, h)[1] for h in homes + cashiers]
        # Restore the blank's exterior capacities and ask actual jobs to read
        # the difference of the guides. No hidden cursor decoding by the reader.
        occupied = [row[0] for row in after_bids[3:] if len(row[1]) == 1]
        topped = fund(standard, occupied)
        assert np.array_equal(charged.stock, topped.stock)
        paid = book(standard, topped)
        possible = {int(h) for h in pulse} | {int(h) for h in blank_pulse}
        comparison = {}
        for h in sorted(possible):

            def first(bank):
                row = bid(bank, h)[1]
                return row[1]

            comparison[str(h)] = [first(topped), first(charged)]
        cases[key] = dict(
            formation=formation,
            pulse=pulse,
            source=initial_bids,
            after=after_bids,
            top_up=paid,
            offers=comparison,
            adaptive=cash(charged, True),
            fixed=cash(charged, False),
        )
    return dict(homes=homes, cashiers=cashiers, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing receipt.")
    low, high = capture(10), capture(14)
    assert low == high
    raw = json.dumps(low, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 15 source preparations have identical acquisitions on both collars.")
