"""One more two-port clock tests constant curvature on the same field step."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import port_clocks as s

OUT = Path(__file__).with_suffix(".json")
SIX = (*s.STATIONS, (1549354384, (1, 3, 10)))


def registration(mounted=False):
    known = (
        json.loads(s.f.OUT.read_bytes())["ports"]
        | json.loads(s.a.OUT.read_bytes())["extra_ports"]
        | json.loads(s.OUT.read_bytes())["extra_ports"]
    )
    source = (
        s.f.mounted()
        if mounted
        else s.f.cached(known | json.loads(OUT.read_bytes())["extra_ports"])
    )
    extra = {}

    def read(x):
        deck = source(x)
        keys = s.f.PORTS[:3] if 3 in deck else s.f.PORTS[3:]
        row = [keys[0]] + [deck[p][0] * (1 if deck[p][1] else -1) for p in keys]
        if str(x) in known:
            assert row == known[str(x)]
        else:
            extra[str(x)] = row
        return deck

    def reverse(edge):
        x, p = edge
        return read(x)[p][0], s.f.OTHER[p]

    def cell(edge):
        return frozenset(s.f.cells(read, edge))

    darts = [(x, p) for x, pp in SIX for p in pp]
    direct = [cell(e) for e in darts]
    assert len(set(direct)) == 18 and all(read(i)[p][1] for i, p in darts)
    regions = set(direct) | {cell(reverse(e)) for r in direct for e in r}
    owner = {edge: i for i, r in enumerate(regions) for edge in r}
    assert len(owner) == sum(map(len, regions))
    basis = np.eye(len(regions), dtype=int)
    lap = np.zeros_like(basis)
    for edge, i in owner.items():
        j = owner.get(reverse(edge))
        if j != i:
            lap[i, i] += 1
            if j is not None:
                lap[i, j] -= 1
    assert np.array_equal(lap, lap.T)
    bank = np.array([basis[owner[e]] - basis[owner[reverse(e)]] for e in darts])
    d = np.array([Q(2, len(r)) for r in regions])
    return dict(sorted(extra.items())), (bank, d, lap)


def report(mounted=False):
    extra, graph = registration(mounted)
    taps = s.fronts(*graph)
    assert np.array_equal(taps, taps.transpose(0, 2, 1))
    links = []
    for i in range(5):
        block = taps[:, 15:, 3 * i : 3 * i + 3]
        t = next(k for k, b in enumerate(block, 1) if b.any())

        def bound(a, b):
            return taps[t - 1, 15 + a, 3 * i + b] ** 2 * min(
                taps[0, 15 + a, 15 + a], taps[0, 3 * i + b, 3 * i + b]
            )

        floor = min(
            max(bound(a, b) for a, b in product(u, v))
            for u, v in product(combinations(range(3), 2), repeat=2)
        )
        links.append(
            {
                "to": i,
                "odd_even_writes": [2 * t, 2 * t + 1],
                "first_block": block[t - 1].tolist(),
                "any_port_pair_floor": floor,
            }
        )
    return {
        "manifest_sha256": s.f.MANIFEST,
        "station_5": SIX[-1],
        "links": links,
        "extra_ports": extra,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(report(parser.parse_args().mounted), default=str, indent=2))
