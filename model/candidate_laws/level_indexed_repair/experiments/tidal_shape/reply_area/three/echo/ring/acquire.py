"""Calibrate the two terminals, then run the two paths together."""

from dataclasses import replace
from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parents[1] / "acquire.py"))
LEFT = {2: [49, 8, 161, 166, 165, 10, 15, 188], 202: [19, 8, 21, 38, 23, 10, 3, 40]}


def take(a, ids, reverse):
    def words(bank):
        assert bank.settled and all(bank.stock[v] == 1 for v in ids)
        return [bank.words(v).tobytes().hex() for v in ids]

    p = ids[1]
    empty = N["Settlement"](a).advance(reverse=reverse)
    bank = N["reserve"](empty, {p: 128})
    previous = [""] * len(ids)
    pulses = []
    for _ in range(128):
        N["advance_reserved"](bank, {p: 1}, reverse=reverse)
        w = words(bank)
        assert all(y.startswith(x) for x, y in zip(previous, w, strict=True))
        pulses.append([y[len(x) :] for x, y in zip(previous, w, strict=True)])
        previous = w
    data = {"pulses": pulses}
    for kind, i, size in (("buyP", 1, 65537), ("buyT", 4, 65537), ("free", 0, 3000)):
        stock = a.stock.copy()
        stock[ids[i]] += size
        trial = replace(a, stock=stock, sources=[ids[i]])
        data[kind] = words(N["Settlement"](trial).advance(reverse=reverse))
    return data


def trial(n, seed, priority, leaf):
    ids = LEFT[n][: 7 + int(leaf)]
    N["SITES"][n] = ids[:-1]
    a, v = N["setup"](n, priority, "long", [ids[-1]], seed)
    assert ids == v
    a.stock[ids] = 1
    a = replace(a, sources=[ids[1]])
    data = take(a, ids, False)
    assert data == take(a, ids, True)
    return dict(
        level=n,
        seed=seed,
        priority=priority,
        sites=ids,
        sink=a.sink,
        doors=a.near[ids].tolist(),
        incoming=a.priority[ids].tolist(),
        first=a.hand[ids].tolist(),
        **data,
    )


def check(record):
    data = [
        trial(*case)
        for case in product((2, 202), range(1477, 1485), (False, True), (False, True))
    ]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("64 setups agree under both traversals")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    check(bool(sys.argv[1:]))
