"""Measure source direction and a second bit on both sides of a common output."""

from dataclasses import replace
import gzip
import json
import sys
import numpy as np
from run import (
    HERE,
    SOURCE,
    front_opening,
    distances,
    peers,
    Settlement,
    reserve,
    advance_reserved,
    dump,
)

RAILS = ((2035, 2044, 2021, 1930), (2035, 1940, 1947, 1930))
B = 1930
D = 1935


def measured(radius, rail, fill, tag, analyzer):
    mesh, loc = front_opening(radius)
    dist = distances(radius)
    stock = np.where(mesh.active, 4 - (np.arange(mesh.sink + 1) % 2) * 3, 0).astype(
        np.int32
    )
    hand = np.zeros_like(mesh.hand)
    starter = next(u for u in peers(SOURCE) if u not in [r[1] for r in RAILS])
    stock[loc(starter)] = 3
    hand[loc(starter)] = (peers(starter).index(SOURCE) + 1) % 3
    for path in RAILS:
        for u, v in zip(path[1:], path[2:]):
            hand[loc(u)] = (peers(u).index(v) + 1) % 3
    hand[loc(SOURCE)] = (peers(SOURCE).index(RAILS[rail][1]) + 1) % 3
    hand[loc(B)] = (peers(B).index(D) + 1) % 3
    b = Settlement(replace(mesh, stock=stock, hand=hand)).advance(limit=1)
    assert int(b.credit[loc(SOURCE)]) == 2 and int(b.debit[loc(SOURCE)]) == 0
    b = reserve(b, {loc(SOURCE): 1})
    if tag:
        b.mask[loc(SOURCE)] |= 1
    advance_reserved(b, {loc(SOURCE): 1} if fill else {}, limit=3)
    event = b.words(loc(B))
    intake = [int(word) for word in event if (int(word) & 7) >= 3]
    assert len(intake) >= 5
    payer = sorted(peers(B))[(intake[4] & 7) - 3]
    selected = {
        "none": False,
        "always": True,
        "read": payer == 2021,
        "reverse": payer != 2021,
    }[analyzer]
    if selected:
        b.mask[loc(B)] |= 2
    activation = dict(
        bEntry=len(event), bCredit=int(b.credit[loc(B)]), payerAtFive=payer
    )
    advance_reserved(b, limit=5)
    return dict(activation=activation, words=dump(b, loc, dist, 6))


def acquire_aperture():
    cases = {}
    for rail in (0, 1):
        for fill in (0, 1):
            for tag in (0, 1):
                for mode in ("none", "always", "read", "reverse"):
                    arm = measured(16, rail, fill, tag, mode)
                    assert arm == measured(17, rail, fill, tag, mode)
                    cases[f"{rail}-{fill}-{tag}-{mode}"] = arm
    return dict(
        rails=RAILS,
        D=D,
        cases=cases,
        rosters={u: peers(int(u)) for u in next(iter(cases.values()))["words"]},
    )


if __name__ == "__main__":
    data = json.dumps(
        acquire_aperture(), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "aperture-books.json.gz"
    if sys.argv[1:] == ["--write"]:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == data
    print("Verified the two-rail and analyzer readings on two collars.")
