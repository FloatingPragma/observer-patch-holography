"""Repeat the two-unit path comparison at an ordinary six-sector vertex."""

from dataclasses import replace
from itertools import combinations_with_replacement
import gzip
import json
import numpy as np
from flights import HERE, chart, compare_archive, record, roster
from sphere202 import front_opening


def acquire():
    with gzip.open(HERE.parents[1] / "energy/recoil/books.json.gz", "rt") as stream:
        ring = [u // 2 for u in json.load(stream)["atlas"]["A"]["ring"]]
    assert len(set(ring)) == 6
    cases = {}
    rosters = {}
    for radius in (12, 13):
        opening, loc = front_opening(radius)
        for sign in (-1, 1):
            hand, stock = opening.hand.copy(), np.zeros_like(opening.stock)
            for j, h in enumerate(ring):
                for lane in range(2):
                    u = 2 * h + lane
                    v = 2 * ring[(j + sign) % 6] + 1 - lane
                    hand[loc(u)] = chart(u).index(v)
                    stock[loc(u)] = 1
            mesh = replace(opening, hand=hand, stock=stock)
            for places in [(i,) for i in range(6)] + list(
                combinations_with_replacement(range(6), 2)
            ):
                key = "/".join(map(str, (sign, *places)))
                trial = record(mesh, loc, [2 * ring[j] for j in places])
                if radius == 13:
                    assert trial == cases[key]
                else:
                    cases[key] = trial
                    for frame in trial:
                        for u in frame.keys() - rosters.keys():
                            rosters[u] = roster(mesh, int(u))
    return dict(ring=ring, rosters=rosters, trials=cases)


if __name__ == "__main__":
    compare_archive(acquire(), "hexagon.json.gz")
    print(
        "Verified 42 paired and 12 single releases on two collars of the six-sector control."
    )
