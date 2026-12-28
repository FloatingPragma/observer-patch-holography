"""Acquire receiver-only queries after each genuine flight and its local substitute."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[2]
EXT = runpy.run_path(str(PHOTON / "resonance/inquiry/acquire.py"))
LAB = EXT["LAB"]
BENCH = LAB["BENCH"]
SPHERE = EXT["SPHERE"]
G = runpy.run_path(str(PHOTON / "angular_aperture/acquire.py"))
BUDGET = 24
LAST = 51


def take(width, reverse):
    mesh, loc = EXT["opening"](width, "replacement")
    captured, through = {}, {}
    rosters = {}
    for j in range(6):
        for sense in (-1, 1):
            for flight in (True, False):
                stock = mesh.active.astype(np.int32)
                hand = np.zeros_like(mesh.hand)
                stock[loc(160)] = 0
                for u, v in G["collector"]()[3].items():
                    hand[loc(u)] = SPHERE.peers(u).index(v)
                for k, (r, a, s) in enumerate(zip(G["RING"], G["ARMS"], G["SHUTTERS"])):
                    hand[loc(r)] = SPHERE.peers(r).index(
                        a if k == j else G["RING"][(k + sense) % 6]
                    )
                    hand[loc(a)] = SPHERE.peers(a).index(s)
                for u, v in ((1940, 2035), (167, 160)):
                    hand[loc(u)] = SPHERE.peers(u).index(v)
                stock[loc(1940 if flight else 417)] += 1
                bank = LAB["Settlement"](replace(mesh, stock=stock, hand=hand)).advance(
                    reverse=reverse
                )
                assert bank.settled and bank.words(loc(160)).tolist() == [4]
                key = f"{j}/{sense}/{int(flight)}"
                captured[key] = BENCH["words"](bank)
                funds = {loc(160): BUDGET}
                bank = LAB["reserve"](bank, funds)
                LAB["advance_reserved"](bank, funds, limit=0)
                while bank.credit[loc(160)] < LAST:
                    assert not bank.settled
                    bank.advance(limit=1, reverse=reverse)
                through[key] = BENCH["words"](bank)
                for p in np.flatnonzero(bank.credit + bank.debit):
                    u = 2 * mesh.names[p // 2] + int(p % 2)
                    sides = list(SPHERE.peers(u))
                    assert rosters.setdefault(str(u), sides) == sides
                    actual = [
                        2 * mesh.names[v // 2] + int(v % 2)
                        for v in bank.priority[p]
                        if v >= 0
                    ]
                    assert actual == sorted(v for v in sides if v // 2 % 257 != 139)
                    for k, v in enumerate(sides):
                        if bank.sent[p, k] and bank.near[p, k] == mesh.sink:
                            assert v // 2 % 257 == 139
    EXT["opening"].cache_clear()
    return dict(capture=captured, query=through, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions. --record creates missing archive.")
    data = take(49, False)
    assert data == take(61, True)
    target = HERE / "books.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        f"24 matched histories through receiver credit {LAST} after {BUDGET} local grants."
    )
