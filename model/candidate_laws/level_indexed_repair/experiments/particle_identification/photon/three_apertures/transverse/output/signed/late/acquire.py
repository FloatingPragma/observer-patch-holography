"""Two unmarked native capture histories followed by the same 120-grant inquiry."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1]
APP = runpy.run_path(str(PARENT / "acquire.py"))
EXT, LAB, GUIDE, SPHERE = (APP[k] for k in ("EXT", "LAB", "G", "SPHERE"))
RECEIVER, GRANTS, LAST = 160, 120, 250


def take(width, reverse):
    mesh, loc = EXT["opening"](width, "replacement")
    with gzip.open(PARENT / "books.json.gz", "rt") as stream:
        reference = json.load(stream)["capture"]
    roster, arms = {}, {}
    for label, source in (("flight", 1940), ("substitute", 417)):
        stock, hand = mesh.active.astype(np.int32), np.zeros_like(mesh.hand)
        stock[loc(RECEIVER)] = 0

        def point(u, v):
            hand[loc(u)] = SPHERE.peers(u).index(v)

        for u, v in GUIDE["collector"]()[3].items():
            point(u, v)
        ring = GUIDE["RING"]
        for k, (u, a, shutter) in enumerate(
            zip(ring, GUIDE["ARMS"], GUIDE["SHUTTERS"], strict=True)
        ):
            point(u, a if k == 2 else ring[(k + 1) % 6])
            point(a, shutter)
        point(1940, 2035)
        point(167, 160)
        stock[loc(source)] += 1
        bank = LAB["Settlement"](replace(mesh, stock=stock, hand=hand)).advance(
            reverse=reverse
        )
        capture = APP["BENCH"]["words"](bank)
        expected = reference[f"2/1/{int(source == 1940)}"]
        assert bank.settled and capture == expected and capture["160"] == "04"
        funds = {loc(RECEIVER): GRANTS}
        bank = LAB["reserve"](bank, funds)
        LAB["advance_reserved"](bank, funds, limit=0)
        while bank.credit[loc(RECEIVER)] < LAST:
            assert not bank.settled
            bank.advance(limit=1, reverse=reverse)
        assert bank.credit[loc(RECEIVER)] == LAST
        arms[label] = dict(capture=capture, query=APP["BENCH"]["words"](bank))
        for i in np.flatnonzero(bank.credit + bank.debit):
            i = int(i)
            u = 2 * mesh.names[i // 2] + i % 2
            doors = list(SPHERE.peers(u))
            assert roster.setdefault(str(u), doors) == doors
            actual = [
                2 * mesh.names[int(z) // 2] + int(z) % 2
                for z in bank.priority[i]
                if z >= 0
            ]
            assert actual == sorted(v for v in doors if v // 2 % 257 != 139)
            for k, v in enumerate(doors):
                if bank.sent[i, k] and bank.near[i, k] == mesh.sink:
                    assert v // 2 % 257 == 139
    EXT["opening"].cache_clear()
    return dict(rosters=roster, arms=arms)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    records = take(89, False)
    assert records == take(101, True)
    raw = json.dumps(records, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "Both physical collars and opposite traversal orders reproduce both complete arms."
    )


if __name__ == "__main__":
    main()
