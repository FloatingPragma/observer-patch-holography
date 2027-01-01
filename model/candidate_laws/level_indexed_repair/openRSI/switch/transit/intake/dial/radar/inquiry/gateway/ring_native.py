"""Collect all six-hand, six-priority preparations on the native 1486 apparatus."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "acquire.py"))
RING = (8, 21, 38, 23, 10, 3)
SITES = RING + (19, 40)
OUT = HERE / "ring.json.gz"


def prepare(a, hands, slots):
    h, p = a.hand.copy(), a.priority.copy()
    for i, u in enumerate(RING):
        left, right = RING[i - 1], RING[(i + 1) % 6]
        h[u] = list(a.near[u]).index(right if hands >> i & 1 else left)
        if slots >> i & 1:
            left, right = right, left
        # Leave the sponsor, if any, in its original slot.
        j, k = sorted(list(p[u]).index(v) for v in (left, right))
        p[u, j], p[u, k] = left, right
    return replace(a, hand=h, priority=p)


def take(a, reverse):
    b = G["N"]["Settlement"](a)
    b.advance(limit=2, reverse=reverse)
    sizes = [len(b.words(u)) for u in SITES]
    assert sizes == [5] * 6 + [1, 1]
    b.advance(reverse=reverse)
    assert b.settled
    if not reverse:
        # Check the registered identities against the expanded books as
        # well as the compact slot representation used in the archive.
        issued, received = {}, {}
        for u in SITES:
            tick = 0
            for entry in b.journal(u):
                if entry["kind"] == "opening":
                    continue
                sender, side, n = entry["contact"]
                key = tuple(sender), side, n
                if entry["kind"] == "credit":
                    tick += 1
                    assert key not in received and entry["peer"] == sender
                    received[key] = entry["owner"]
                elif entry["peer"] is not None:
                    assert key not in issued and entry["owner"] == sender
                    issued[key] = entry["peer"]
                assert entry["clock"]["credit"] == tick
        assert received == issued
    return [b.words(u).tobytes().hex() for u in SITES]


def collect():
    a = G["A"]["R"]["A"]["apparatus"](False)
    assert a.seed == 1486 and a.level == 202 and not a.mask.any()
    stock = a.stock.copy()
    stock[:] = 0
    stock[list(RING)] = 4
    assert (a.hand[19], a.hand[40]) == (0, 1)
    a = replace(a, stock=stock)
    books = []
    for hands in range(64):
        for slots in range(64):
            trial = prepare(a, hands, slots)
            row = take(trial, False)
            assert take(trial, True) == row
            books.append(row)
    return dict(
        sites=SITES,
        addresses=[a.address(u) for u in SITES],
        near=a.near[list(SITES)].tolist(),
        priority=a.priority[list(SITES)].tolist(),
        books=books,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    raw = json.dumps(collect(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
