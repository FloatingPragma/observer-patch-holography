"""Acquire the two Level 2 witnesses and the tests of neighbouring readers."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from engine import Settlement, prepare  # noqa: E402
from reference import run  # noqa: E402

CHAINS = {1477: [0, 33, 65, 96, 70], 3003: [0, 33, 65, 38]}
PROFILES = [(3001, 2, True), (3002, 4, False), (3003, 5, True)]
LEVELS = (0, 1, 2, 3, 4, 202)


def station(bank, h):
    a = bank.a
    return dict(
        name=a.address(h),
        near=a.near[h].tolist(),
        priority=a.priority[h].tolist(),
        words=bank.words(h).tobytes().hex(),
    )


def chain(a):
    bank = Settlement(a).advance(reverse=True)
    assert bank.settled
    # The scalar traversal must give the same tapes and marks, including
    # the stations outside the certificate.
    for field, value in run(a).items():
        assert np.array_equal(value, getattr(bank, field)), field
    return dict(
        fingerprint=bank.fingerprint(),
        books={str(i): station(bank, i) for i in CHAINS[a.seed]},
    )


def pairs(a):
    common = None
    arms = {}
    books = {}
    for v in a.near[0].tolist():
        assert v != a.sink
        bank = Settlement(replace(a, bea=v)).advance()
        assert bank.settled
        digest = sha256(bank.tape).hexdigest()
        if arms:
            assert digest == common
        else:
            common = digest
            books["0"] = station(bank, 0)
        books[str(v)] = station(bank, v)
        marks = []
        for j, h in enumerate((0, v)):
            strip = [
                t["latestForeignCredit"]
                for t in bank.journal(h)
                if "latestForeignCredit" in t
            ]
            assert strip == bank.front[j, : int(bank.credit[h])].tolist()
            marks.append(strip)
        arms[str(v)] = dict(fingerprint=bank.fingerprint(), marks=marks)
    return dict(tape=common, books=books, arms=arms)


def acquire():
    chains = {
        1477: chain(prepare(2)),
        3003: chain(prepare(2, seed=3003, stock=5, reverse_priority=True)),
    }
    stars = {}
    for seed, stock, reverse in PROFILES:
        for level in LEVELS:
            opening = prepare(level, seed=seed, stock=stock, reverse_priority=reverse)
            stars[f"{level}/{seed}"] = pairs(opening)
    return dict(chains=chains, stars=stars)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(raw), sha256(raw).hexdigest())
