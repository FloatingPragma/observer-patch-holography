"""Acquire full collections for each single, meeting, and delayed pair on native service."""

import argparse
from dataclasses import replace
import gzip
import json

from pilot import (
    HERE,
    J,
    SOURCES,
    DETECTORS,
    WORDS,
    DRAIN,
    hands_for,
    neighbours,
    collar,
)
from engine import Settlement
from continuation import reserve, advance_reserved

LABELS = {"blank": (0, 0), "same": (1, 1), "different": (1, 2), "swap": (2, 1)}


def take(radius, word, mode, tags, held=False):
    mesh, ix, _ = collar(DRAIN, radius)
    physical = {2 * h + s: 2 * ix[h] + s for h in ix for s in (0, 1) if h % 257 != 139}
    near = {u: tuple(2 * v + 1 - u % 2 for v in neighbours(u // 2)) for u in physical}
    hand = mesh.hand.copy()
    mask = mesh.mask.copy()
    for u, k in hands_for(near, word).items():
        hand[physical[u]] = k
    if held:
        site = physical[1285]
        hand[site] = (hand[site] + 1) % 3
    for u, m in zip(SOURCES, LABELS[tags]):
        mask[physical[u]] = m
    a, b = (physical[u] for u in SOURCES)
    bank = reserve(
        Settlement(replace(mesh, hand=hand, mask=mask)),
        [a, b] if mode not in ("A", "B") else [a if mode == "A" else b],
    )
    delayed = None
    if mode in ("A", "B", "same"):
        grants = {"A": [a], "B": [b], "same": [a, b]}[mode]
        advance_reserved(bank, grants)
    else:
        if mode == "apart":
            advance_reserved(bank, [b], limit=0)
            while not bank.credit[physical[J]]:
                advance_reserved(bank, limit=1)
            assert (
                bank.credit[a] == 0
                and bank.debit[a] == 0
                and bank.debit[physical[J]] == 0
            )
        else:
            advance_reserved(bank, [b])
            assert bank.stock[mesh.sink] == 1
        delayed = dict(
            atJCredit=int(bank.credit[physical[J]]),
            atJDebit=int(bank.debit[physical[J]]),
            secondSourceEntry=int(bank.credit[a] + bank.debit[a]),
            priorCollections=int(bank.stock[mesh.sink]),
        )
        advance_reserved(bank, [a])
    assert bank.settled
    assert int(bank.stock[mesh.sink]) == (1 if mode in ("A", "B") else 2)
    words = {
        u: bank.words(i).tobytes().hex()
        for u, i in physical.items()
        if bank.credit[i] or bank.debit[i]
    }
    for u in words:
        for w in bytes.fromhex(words[u]):
            if (w & 7) >= 3:
                continue
            v = near[u][w & 7]
            assert v in physical or (v // 2 == DRAIN and u in DETECTORS)
    return dict(books=words, delay=delayed), {u: near[u] for u in words}


def acquire():
    shots = {}
    rosters = {}
    for word in WORDS:
        for mode in ("A", "B", "same", "apart", "clear"):
            for label in (
                ("blank", "different") if mode in ("A", "B") else tuple(LABELS)
            ):
                data, near = take(12, word, mode, label)
                assert (data, near) == take(13, word, mode, label)
                shots[f"{word}/{mode}/{label}"] = data
                rosters.update(near)
    return dict(
        sources=SOURCES,
        junction=J,
        detectors=DETECTORS,
        drain=DRAIN,
        doors={u: rosters[u] for u in sorted(rosters)},
        shots=shots,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    write = ap.parse_args().record
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if write:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Verified 64 native exposures through genuine absorption at both physical collars."
    )
