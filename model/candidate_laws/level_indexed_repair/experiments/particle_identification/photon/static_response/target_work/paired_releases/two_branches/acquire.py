"""Paid tests on the two physical source branches, on copies of the same opening."""

from dataclasses import replace
import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "acquire.py"))
PANEL = PRIOR["LAB"]
LAB = PANEL["LAB"]
S = PRIOR["S"]
PROBE = LAB["RING_LAB"]["ring_lab"]["lab"]
RING, RIM = PRIOR["RING"], PRIOR["RIM"]
OPENINGS = list(product(range(3), repeat=6))


def acquire(width):
    mesh, ids, _ = LAB["apparatus"](width)
    outer = [v for u, n in zip(RING, RIM, strict=True) for v in S.chart(n) if v != u]
    sites = [*RING, *RIM, *outer]
    s, n = RING[0], RIM[0]
    b = S.chart(s)[(S.chart(s).index(n) + 1) % 3]
    near_id = {u: ids[u] for u in sites}

    def words(bank):
        return {
            str(u): bank.words(j).tobytes().hex()
            for u, j in near_id.items()
            if int(bank.credit[j] + bank.debit[j])
        }

    def fund(bank, grants):
        local = [ids[u] for u in grants]
        child = S.reserve(bank, local)
        S.advance_reserved(child, local, limit=0)
        return child

    def attempt(bank, u):
        old = PROBE["counts"](bank)
        status = int(PROBE["mounted"](bank, [ids[u]]))
        return [u, status, PROBE["delta"](bank, old)]

    def run(opening, label):
        hands, stock = np.zeros_like(mesh.hand), np.zeros_like(mesh.stock)
        hands[[ids[u] for u in RING]] = OPENINGS[opening]
        for i, v in enumerate(RIM):
            hands[ids[v]] = S.chart(v).index(outer[2 * i])
            for end in outer[2 * i : 2 * i + 2]:
                hands[ids[end]] = S.chart(end).index(v)
        stock[[ids[u] for u in RING]] = 1
        if label == "preloadedSingle":
            stock[ids[n]] = 1
        cold = S.Settlement(replace(mesh, stock=stock, hand=hands)).advance()
        grants = {
            "blank": [],
            "single": [s],
            "preloadedSingle": [s],
            "together": [s, s],
            "delayed": [s],
            "nearOnly": [n],
            "ringOnly": [b],
            "substitute": [n, b],
        }[label]
        cut = fund(cold, grants)
        first = attempt(cut, s)
        capacity = attempt(cut, n)
        source = [first, attempt(cut, s)]
        ready = {}
        for key, order in (("nearFirst", (n, b)), ("ringFirst", (b, n))):
            fork = fund(cut, [n])
            ready[key] = [attempt(fork, u) for u in order]
        later = [s] if label == "delayed" else []
        continued = fund(cut, later)
        continued.advance()
        assert continued.settled
        terminal = words(continued)
        assert sum(len(w) // 2 for w in terminal.values()) == len(continued.tape)
        return dict(
            grants=grants,
            later=later,
            source=source,
            capacity=capacity,
            probes=ready,
            science=terminal,
        )

    return {
        str(k): {
            label: run(k, label)
            for label in (
                "blank",
                "single",
                "preloadedSingle",
                "together",
                "delayed",
                "nearOnly",
                "ringOnly",
                "substitute",
            )
        }
        for k in (365, 438)
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both collars reproduced every paid opportunity, probe and terminal book.")
