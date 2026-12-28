"""Reacquire the guide with passive markers at its three physical inlet gates."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from measure import fixture, whole


def opening(guide, labels):
    geometry, support, hands = fixture(2000)
    receiver = guide["receiver"]
    for key, path in guide["leads"].items():
        assert path[0] == geometry["ports"][int(key)]["trap"] and path[-1] == receiver
        support.update(path)
        for u, v in zip(path, path[1:]):
            hands[u] = whole.chart(u).index(v)
    mesh = whole.native_map(support)
    local = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in support}
    stock, ready, mask = mesh.stock.copy(), mesh.hand.copy(), mesh.mask.copy()
    stock[local[receiver]] = 0
    for u, door in hands.items():
        ready[local[u]] = door
    for i, mark in zip((0, 2, 4), labels):
        gate = geometry["ports"][i]["gate"]
        assert gate == guide["ports"][str(i)]["gate"] and mask[local[gate]] == 0
        mask[local[gate]] = mark
    return (
        whole.Settlement(replace(mesh, stock=stock, hand=ready, mask=mask)).advance(),
        local,
    )


def capture(bank, ids, receiver, grants):
    local_grants = [[ids[u] for u in batch] for batch in grants]
    live = whole.reserve(bank, [u for batch in local_grants for u in batch])
    site = ids[receiver]
    expected = 0
    for batch in local_grants:
        assert all(live.credit[u] + live.debit[u] == 0 for u in batch)
        expected += len(batch)
        whole.advance_reserved(live, batch, limit=0)
        while live.credit[site] < expected:
            assert not live.settled
            whole.advance_reserved(live, limit=1)
        assert live.credit[site] == expected and live.debit[site] == 0
    assert live.stock[site] == expected and live.stock[live.a.sink] == 0
    physical = {value: key for key, value in ids.items()}
    return {
        str(physical[int(u)]): live.words(u).tobytes().hex()
        for u in np.flatnonzero(live.credit + live.debit)
    }


def acquire():
    with gzip.open(HERE.parent / "books.json.gz") as stream:
        guides = json.load(stream)
    labels = {"blank": (0, 0, 0), "gates": (1, 2, 4), "rotated": (2, 4, 1)}
    books = {}
    for name, guide in guides.items():
        books[name] = {}
        for kind, marked in labels.items():
            bank, ids = opening(guide, marked)
            books[name][kind] = {
                k: capture(bank, ids, guide["receiver"], row["funding"])
                for k, row in guide["cases"].items()
            }
    return dict(gateBits=labels, cases=books)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = acquire()
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "relay-books.json.gz"
    if args.record and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Three marker placements on all 86 guide exposures.")
