"""Recover source fingerprints in the first 82 receipts of one unmarked inquiry."""

import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
SCORE = runpy.run_path(str(HERE.parent / "read.py"))
RECEIVER = 160
GRANT = 38
LAST_CREDIT = 82


def acquire(width, reverse):
    prior = SCORE["load"](HERE.parent / "books.json.gz")
    paid = SCORE["book"](prior["cases"]["flight/5"]["capture"], prior["rosters"])
    route = SCORE["follow"](paid, 1940)
    rosters, records = {}, {}
    for origin in (*route, 1947):
        mesh, loc = LAB["opening"](width, origin)
        start = LAB["LAB"]["Settlement"](mesh).advance(reverse=reverse)
        captured = LAB["LAB"]["BENCH"]["words"](start)
        receiver = loc(RECEIVER)
        funds = {receiver: GRANT}
        bank = LAB["LAB"]["reserve"](start, funds)
        LAB["LAB"]["advance_reserved"](bank, funds, limit=0)
        while bank.credit[receiver] < LAST_CREDIT:
            assert not bank.settled
            previous_credit = int(bank.credit[receiver])
            bank.advance(limit=1, reverse=reverse)
        assert previous_credit < LAST_CREDIT
        through = LAB["LAB"]["BENCH"]["words"](bank)
        records[str(origin)] = {"capture": captured, "inquiry": through}
        for k in np.flatnonzero(bank.credit + bank.debit):
            station = 2 * mesh.names[k // 2] + int(k % 2)
            doors = list(LAB["SPHERE"].peers(station))
            assert rosters.setdefault(str(station), doors) == doors
            priorities = [
                2 * mesh.names[j // 2] + int(j % 2) for j in bank.priority[k] if j >= 0
            ]
            assert priorities == sorted(v for v in doors if v // 2 % 257 != 139)
            for side, neighbour in enumerate(doors):
                if bank.sent[k, side] and bank.near[k, side] == mesh.sink:
                    assert neighbour // 2 % 257 == 139, (
                        width,
                        origin,
                        station,
                        neighbour,
                    )
    distance = LAB["SPHERE"].distances(width)
    touched = {int(station) // 2 for station in rosters}
    neighbours = {peer // 2 for doors in rosters.values() for peer in doors}
    assert max(distance[h] for h in touched) == 44
    assert max(distance[h] for h in neighbours) == 45
    return {"rosters": rosters, "cases": records}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    result = acquire(61, False)
    assert result == acquire(79, True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("18 ordinary exposures matched on both physical collars.")
