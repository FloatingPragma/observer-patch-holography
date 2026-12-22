"""Check withheld reports after all payment and clock predictions are fixed."""

import gzip
from hashlib import sha256
import json

import numpy as np

from ..duet_watch.balance.check import outside, redeemed
from . import reader, run

SHA = "64ac2707b221cb5ef5e57c3a01d221f37d25e816df3dd301c06efec62188ff90"


def records():
    data = gzip.decompress(run.ARCHIVE.read_bytes())
    if sha256(data).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(data)


def compare(books, p, adj):
    masks = [
        {
            int(key): int.from_bytes(bytes.fromhex(value), "big")
            for key, value in b["faces"].items()
        }
        for b in books
    ]
    if any(len(m) != 3 for m in masks):
        raise ValueError("Missing comparisons")
    ready = [sum(bits.bit_count() for bits in m.values()) for m in masks]
    if outside(p, ready, 1536).any():
        raise ValueError("Local rate")
    joint = []
    expected = []
    for i, contacts in enumerate(adj):
        for j in contacts:
            if i >= j:
                continue
            face = min(masks[i].keys() & masks[j].keys())
            joint.append((masks[i][face] & masks[j][face]).bit_count())
            expected.append(p[i] * p[j])
    if outside(np.array(expected), joint, 512).any():
        raise ValueError("Joint rate")


def verify(rows):
    adj = run.layout()[0]
    guesses = []
    returns = []
    for row in rows:
        counts = np.array([b["early"] for b in row["books"]])
        guesses.append(reader.predict(counts, adj, run.PARTNER, run.SHOTS, run.LATE))
        k = counts[0, 1, adj[0].index(1)]
        returns.append(reader.bands(k, run.SHOTS))
    misses = []
    bills = []
    for row, (p, w, late) in zip(rows, guesses, strict=True):
        books = row["books"]
        compare(books, p, adj)
        if redeemed(books) != w:
            raise ValueError("Withdrawal")
        bills.append(w)
        actual = np.array([b["late"] for b in books]).sum(axis=2).T
        if not (actual.sum(axis=1) == run.REMOTE).all():
            raise ValueError("Missing collections")
        misses.append(outside(late, actual, run.REMOTE))
    return dict(
        bills=bills,
        returns=np.array(returns).tolist(),
        misses=np.sum(misses, axis=(0, 2, 3)).tolist(),
        by_stop=np.sum(misses, axis=(0, 3)).tolist(),
    )


if __name__ == "__main__":
    print(verify(records()))
