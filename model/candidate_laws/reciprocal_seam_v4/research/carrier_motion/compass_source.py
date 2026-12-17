"""Level 202 field comparisons around the two routes P to T."""

import argparse
import json
from hashlib import sha256

import numpy as np

from . import beacon_source as src
from . import slice
from .registration import HERE

FILE = HERE / "compass_source.json"
M = "PKVWXHYZT"
EXTRA = {"X": 1549365832, "Y": 1549365860, "Z": 1549354395, "T": 1549365880}
NAMES = {l: (EXTRA | src.NAMES)[l] for l in M}
GUARD = [1549354374, 1549365833, 1549354380]


def geometry(mounted=False):
    lookup = src.chart()
    read = src.fork.mounted() if mounted else lookup

    def other(d):
        a, p = d
        b, on = read(a)[p]
        q = src.fork.OTHER[p]
        assert read(b)[q] == (a, on)
        return b, q

    idx = {}
    weights = []
    ports = {}
    seen = set()
    for l, o in NAMES.items():
        ports[l] = {}
        for p in sorted(read(o)):
            assert read(o)[p][1]
            d = o, p
            for u in (d, other(d)):
                if u not in idx:
                    c = src.fork.cells(read, u)
                    assert len(c) % 6 == 0 and not idx.keys() & c
                    idx.update(dict.fromkeys(c, len(weights)))
                    weights.append(len(c) // 6)
            ports[l][str(p)] = [idx[d], idx[other(d)]]
    assert len(weights) == 9
    for d in idx:
        seen.add(d[0])
        seen.add(other(d)[0])
    # All these rows enter the terminal impulse calculation.
    for a in seen:
        assert lookup(a) == read(a)
    raw = json.dumps({a: sorted(read(a).items()) for a in sorted(seen)}).encode()
    return {
        "weights": weights,
        "bank": ports,
        "owners": len(seen),
        "port_sha256": sha256(raw).hexdigest(),
    }


def check(data):
    src_data = src.read()
    assert data["names"] == NAMES and data["guard"] == GUARD
    for k in (
        "release",
        "run",
        "seed",
        "files_sha256",
        "manifest_sha256",
        "source_pins",
    ):
        assert data[k] == src_data[k]
    assert data["field"] == geometry()
    lookup = src.chart()
    seen = set()
    for i, j, p, q, t, u in data["arms"]:
        a, b = NAMES[i], NAMES[j]
        assert t == u > 0 and lookup(a)[p] == (b, True) and lookup(b)[q] == (a, True)
        assert frozenset([i, j]) not in seen
        seen.add(frozenset([i, j]))
    assert seen == {
        frozenset(e) for e in ("PK", "PV", "PW", "VX", "VH", "WY", "WZ", "XT", "YT")
    }
    return data


def read():
    return check(json.loads(FILE.read_bytes()))


def extract():
    original = src.read()
    run, keys, _, _, _, _, adj, back, ports, votes, rows = slice.read_inputs(slice.BASE)
    assert run["files_sha256"] == original["files_sha256"]

    def number(i, j):
        return int(rows[i, 8 + 2 * j]) + 256 * int(rows[i, 9 + 2 * j])

    def edges(a):
        i = int(np.searchsorted(keys, a))
        assert keys[i] == a
        z = []
        for j, b in enumerate(adj[i]):
            k = int(back[i, j])
            assert adj[b, k] == i
            if (int(votes[i]) >> j) & (int(votes[b]) >> k) & 1:
                z.append(
                    [
                        int(keys[b]),
                        int(ports[i, j]),
                        int(ports[b, k]),
                        number(i, j),
                        number(b, k),
                    ]
                )
        return z

    arms = []
    labels = {a: i for i, a in NAMES.items()}
    for i, a in NAMES.items():
        for b, *details in edges(a):
            if b in labels and M.index(i) < M.index(labels[b]):
                arms.append([i, labels[b], *details])
    arms.sort(key=lambda r: r[4])
    collar = edges(GUARD[0])
    assert {r[0] for r in collar} == {NAMES["H"], *GUARD[1:]}
    return check(
        {
            **run,
            "source_pins": original["source_pins"],
            "field": geometry(True),
            "arms": arms,
            "names": NAMES,
            "guard": GUARD,
            "collar": collar,
        }
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    if cli.parse_args().verify:
        assert extract() == read()
    else:
        print(json.dumps(extract(), indent=1))
