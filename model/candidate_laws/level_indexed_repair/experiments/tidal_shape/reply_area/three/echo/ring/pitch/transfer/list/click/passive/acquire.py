"""One funded 19 on the seven workers. The only active registers are 10 and 21."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
ROOT = next(d for d in HERE.parents if d.name == "level_indexed_repair")
OLD = run_path(str(HERE.parents[1] / "run.py"))
N = OLD["N"]
SWAP = run_path(str(ROOT / "experiments/collective_current/two_remaining/nearby.py"))[
    "swap"
]
OUT = HERE / "books.json.gz"
LENGTH = 360


def trials(priority):
    row, a = OLD["reps"](priority)
    ids = row["sites"]
    _, offsets = OLD["READ"]["normalize"](row)
    stock = a.stock.copy()
    stock[ids] = 1
    stock[19] += 1200
    a = replace(a, stock=stock, sources=[19])
    registered, idx = SWAP(a, 10, 21)
    assert registered.bea == idx[21] and idx[10] == 0
    run_ids = idx[ids].tolist()
    assert all(registered.address(idx[u]) == a.address(u) for u in ids)

    def take(hand, extra, reverse):
        h = registered.hand.copy()
        h[run_ids] = hand
        b = N["Settlement"](replace(registered, hand=h))
        limit = 2 * LENGTH + 1
        if extra:
            u = int(idx[23])
            b = N["reserve"](b, {u: 1})
            b.advance(limit=2 * extra + 1, reverse=reverse)
            N["advance_reserved"](
                b, {u: 1}, limit=2 * (LENGTH - extra), reverse=reverse
            )
            assert not b.remaining
        else:
            b.advance(limit=limit, reverse=reverse)
        assert b.progress[0] == limit and not b.settled
        words = [b.words(v).tobytes().hex() for v in run_ids]
        reports = [
            b.front[j, : int(b.credit[idx[u]])].tolist() for j, u in enumerate((10, 21))
        ]
        return words, reports

    def enroll(hand, extra=0):
        result = take(hand, extra, False)
        assert result == take(hand, extra, True)
        if extra == 0:
            h = a.hand.copy()
            h[ids] = hand
            b = N["Settlement"](replace(a, hand=h)).advance(limit=2 * LENGTH + 1)
            assert [b.words(u).tobytes().hex() for u in ids] == result[0]
        return [priority, hand, extra, *result]

    for opening in product(range(3), repeat=6):
        hand = [row["first"][0]] + [
            (k + j) % 3 for k, j in zip(opening, offsets[1:], strict=True)
        ]
        yield enroll(hand)
    if not priority:
        for hand in OLD["PANEL"]["openings"](row, OLD["READ"]):
            for last in range(100, 140):
                yield enroll(hand, last)


def main(write):
    data = []
    for priority in (False, True):
        data.extend(trials(priority))
        print(priority, len(data), flush=True)
    raw = json.dumps(data, separators=(",", ":")).encode()
    if write:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main("--record" in sys.argv)
