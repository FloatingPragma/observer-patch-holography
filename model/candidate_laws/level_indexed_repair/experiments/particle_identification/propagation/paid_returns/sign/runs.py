"""Preserve original Level 4 payments around the selected junction."""

import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE.parent / "read.py"))
runs = reader["runs"]
ARCHIVE = HERE / "sign.json.gz"
G, H, X, Y, J, W, F, T, R = 4968, 4910, 4975, 4907, 4972, 4985, 4962, 4917, 4918
LINE = (J, W, F, T, R)
SETTINGS = tuple(product((0, 1), repeat=2))


def designs():
    for seed, reverse, sw, st in product((108141, 108142), (False, True), (1, 4), (1, 4)):
        for left, right in SETTINGS:
            yield seed, reverse, sw, st, left, right


def opening(design):
    seed, reverse, sw, st, left, right = design
    a = runs["prepare"](4, seed=seed, reverse_priority=reverse)
    a.hand[[G, H, X, Y, J, W, F, T]] = 1 + left, right, 2, 0, 1, 0, 0, 2
    a.stock[[W, T]] = sw, st
    assert a.near[G, 2] == a.near[H, 2] == a.sink
    assert list(a.near[J]) == [Y, X, W]
    for u, v in zip(LINE[1:], LINE[2:]):
        assert a.near[u, (int(a.hand[u]) - 1) % 3] == v
    return a


def sites(a):
    keep = {X, Y, *LINE}
    for _ in range(4):
        keep |= set(int(u) for u in a.near[sorted(keep)].flat if u != a.sink)
    return sorted(keep)


def capture(a, reverse):
    bank = runs["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    return (bank.fingerprint(), len(bank.tape),
            {str(u): bank.words(u)[:144].tobytes().hex() for u in sites(a)})


def early_designs():
    return product((108151, 108152), (False, True), ("neither", "both", "early", "reserve"))


def early_opening(trial):
    seed, reverse, name = trial
    bit = int(name == "both")
    a = opening((seed, reverse, 1, 1, bit, bit))
    if name in ("early", "reserve"):
        a.stock[X] = 3
    if name == "reserve":
        a.stock[Y] = 5
    return a


def exit_designs():
    return product((108161, 108162), range(3), ("neither", "both", "early", "reserve"))


def exit_opening(trial):
    seed, first, name = trial
    a = early_opening((seed, False, name))
    a.hand[R] = first
    return a


def acquire(trials=designs, prepare=opening):
    assert runs["VERSION"] == "level_indexed_repair/0.1"
    for design in trials():
        a = prepare(design)
        live = capture(a, False)
        assert capture(a, True) == live
        yield design, live


def unpack(raw, trials=designs, prepare=opening):
    for (design, (digest, size, payload)), trial in zip(json.loads(raw), trials(), strict=True):
        assert tuple(design) == trial and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        a = prepare(trial)
        books = {int(k): bytes.fromhex(b) for k, b in payload.items()}
        assert sorted(books) == sites(a)
        assert all(len(b) == 144 for b in books.values())
        yield trial, a, books


if __name__ == "__main__":
    mode = sys.argv[1:]
    options = ()
    if mode and mode[0] == "--early":
        mode = mode[1:]
        ARCHIVE = HERE / "early.json.gz"
        options = early_designs, early_opening
    elif mode and mode[0] == "--exit":
        mode = mode[1:]
        ARCHIVE = HERE / "exit.json.gz"
        options = exit_designs, exit_opening
    if not __debug__ or mode not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire(*options)), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), len(list(unpack(raw, *options))))
