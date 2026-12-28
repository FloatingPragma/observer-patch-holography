"""Listen at 160 after issuing an unmarked, single-site inquiry."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
SPHERE = sys.modules["sphere202"]
D = 160


@cache
def opening(radius, source):
    """Extend the same prepared science opening by the parked physical exterior."""
    original, oldloc = LAB["prepare"](
        15, "replacement" if isinstance(source, int) else source
    )
    names = sorted(set(original.a.names) | set(SPHERE.distances(radius)))
    ids = {h: j for j, h in enumerate(names)}
    sink = 2 * len(names)
    active = np.r_[np.repeat([h % 257 != 139 for h in names], 2), False]
    stock = active.astype(np.int32)
    hands = np.zeros(sink + 1, np.int32)

    def loc(u):
        return 2 * ids[u // 2] + u % 2

    near = np.full((sink + 1, 3), sink, np.int32)
    for i, h in enumerate(names):
        for k, other in enumerate(SPHERE.neighbours(h)):
            if other in ids and active[2 * ids[other]]:
                near[2 * i, k] = loc(2 * other + 1)
                near[2 * i + 1, k] = loc(2 * other)
    priority = np.sort(near, axis=1)
    priority[~active] = -1
    priority[priority == sink] = -1
    for h in original.a.names:
        for u in (2 * h, 2 * h + 1):
            stock[loc(u)] = original.a.stock[oldloc(u)]
            hands[loc(u)] = original.a.hand[oldloc(u)]
    if isinstance(source, int):
        stock[loc(417)] -= 1
        stock[loc(source)] += 1
    old_bea = int(original.a.bea)
    bea = loc(2 * original.a.names[old_bea // 2] + old_bea % 2)
    mesh = replace(
        original.a,
        names=names,
        stock=stock,
        hand=hands,
        near=near,
        sink=sink,
        priority=priority,
        active=active,
        bea=bea,
        mask=np.zeros(sink + 1, np.uint8),
    )
    return mesh, loc


def acquire(width, reverse):
    rosters, cases = {}, {}
    for source in ("flight", "replacement", 320, 1984):
        mesh, loc = opening(width, source)
        start = LAB["Settlement"](mesh).advance(reverse=reverse)
        capture = LAB["BENCH"]["words"](start)
        for n in range(6) if isinstance(source, str) else (5,):
            g = {loc(D): n}
            b = LAB["reserve"](start, g)
            LAB["advance_reserved"](b, g, limit=0)
            record = {"capture": capture}
            if n == 5:
                b.advance(limit=2, reverse=reverse)
                record["firstTwo"] = LAB["BENCH"]["words"](b)
                b.advance(limit=1, reverse=reverse)
                record["firstThree"] = LAB["BENCH"]["words"](b)
                while b.credit[loc(D)] < 3:
                    assert not b.settled
                    b.advance(limit=1, reverse=reverse)
                record["thirdReceipt"] = LAB["BENCH"]["words"](b)
            b.advance(reverse=reverse)
            assert b.settled
            record["end"] = LAB["BENCH"]["words"](b)
            cases[f"{source}/{n}"] = record
            for k in np.flatnonzero(b.credit + b.debit):
                u = 2 * mesh.names[k // 2] + int(k % 2)
                peers = list(SPHERE.peers(u))
                actual = [
                    2 * mesh.names[p // 2] + int(p % 2) for p in b.priority[k] if p >= 0
                ]
                allowed = sorted(p for p in peers if p // 2 % 257 != 139)
                assert actual == allowed
                for side in range(3):
                    if b.sent[k, side] and b.near[k, side] == mesh.sink:
                        assert peers[side] // 2 % 257 == 139
                assert rosters.setdefault(str(u), peers) == peers
    return dict(cases=cases, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Use assertions; --record creates the archive.")
    result = acquire(37, False)
    for width, rev in ((37, True), (49, False), (49, True)):
        assert result == acquire(width, rev)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    output = HERE / "books.json.gz"
    if "--record" in sys.argv and not output.exists():
        with output.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(output.read_bytes()) == raw
    print(
        "Fourteen ordinary inquiry histories matched both collars and both traversal orders."
    )
