"""Fresh optical collars, empty books, and ordinary alternating service only."""

from dataclasses import replace
from functools import cache
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REG = run_path(str(HERE.parent / "acquire.py"))
OPT = REG["RIG"]["FORK"]["OPTICAL"]["TRAP"]["OPT"]
Settlement = OPT["LAB"]["SP"]["Settlement"]
CREW = REG["T"]["LAB"]["CREW"]
N, W, P, Z = CREW
BASE = (2, 0, 2, 2)
LOAD = (2, 18, 3, 3)
SWITCH = (18, 2, 3, 3)
MOUNTS = ((5, 1), (6, -1))


@cache
def mesh(width, sense):
    """Keep the original physical doors and priorities. Register N and W."""
    raw, names, _ = OPT["DRIVE"]["mount"](width, sense, "flight", "V-first")
    a, ids = REG["register"](raw, names)
    assert ids[N] == 0 and ids[W] == a.bea
    assert a.priority[a.bea, 2] == 0 and a.near[0, 2] == a.bea
    assert not a.mask.any()
    return a, ids


def opening(width, sense, offsets, exterior=0, load=LOAD):
    a, ids = mesh(width, sense)
    hands = np.full_like(a.hand, exterior)
    stock = np.zeros_like(a.stock)
    for u, k, origin, n in zip(CREW, offsets, BASE, load, strict=True):
        hands[ids[u]] = (origin + k) % 3
        stock[ids[u]] = n
    return replace(a, hand=hands, stock=stock, sources=[])


def run(width, sense, offsets, exterior=0, load=LOAD):
    bank = Settlement(opening(width, sense, offsets, exterior, load))
    assert not (
        bank.credit.any() or bank.debit.any() or bank.page.any() or bank.known.any()
    )
    bank.advance(reverse=sense < 0)
    assert bank.settled and not bank.mask.any()
    return bank


def capture(bank, chart):
    a = bank.a

    def physical(i):
        return 2 * a.names[i // 2] + i % 2 if 0 <= i < a.sink else -1

    words = {}
    for i in np.flatnonzero(bank.credit + bank.debit).tolist():
        u = str(physical(i))
        contacts = [
            [physical(int(v)) for v in side] for side in (a.near[i], a.priority[i])
        ]
        assert chart.setdefault(u, contacts) == contacts
        words[u] = bank.words(i).tobytes().hex()
    marks = bank.front[1, : bank.credit[a.bea]].tolist()
    return [words, marks, int(bank.stock[a.sink])]


def acquire(width, sense):
    chart = {}
    result = {}
    for name, exterior, load in [(str(k), k, LOAD) for k in range(3)] + [
        ("switch", 0, SWITCH)
    ]:
        result[name] = {}
        for start in product(range(3), repeat=4):
            bank = run(width, sense, start, exterior, load)
            result[name]["".join(map(str, start))] = capture(bank, chart)
        print(width, sense, name, len(result[name]), flush=True)
    return dict(chart=chart, runs=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes only a missing archive.")
    left, right = (acquire(*mount) for mount in MOUNTS)
    assert left == right
    raw = json.dumps(left, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
