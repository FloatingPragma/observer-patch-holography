"""Interventions at the reflecting and bypass stations on the same opening."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
runs = run_path(str(HERE / "acquire.py"))
ARCHIVE = HERE / "routes.json.gz"
CASES = {
    "original": (2, 4, 0),
    "turn": (0, 4, 0),
    "other": (1, 4, 0),
    "spare": (0, 2, 2),
    "through": (0, 1, 2),
    "away": (0, 1, 0),
    "return": (2, 1, 2),
}
PATH, CREDITS, _ = runs["ROUTES"][7133]


def designs():
    for case in CASES:
        for skip in (7108, 7122, 7134):
            for reverse in (False, True):
                yield case, skip, reverse


def opening(case, skip, reverse):
    a = runs["opening"](7133, skip, reverse, False)
    hand, stock = a.hand.copy(), a.stock.copy()
    hand[7134], stock[7129], hand[7106] = CASES[case]
    return replace(a, hand=hand, stock=stock)


def sites(a):
    return runs["recipients"](a, PATH + [7133, 7134, 7129, 7131, 7106, 6725])


def capture(design, reverse_work):
    a = opening(*design)
    bank = runs["Settlement"](a).advance(reverse=reverse_work)
    assert bank.settled and a.sink not in sites(a)
    return bank.fingerprint(), {str(u): bank.words(u)[:900].tobytes().hex() for u in sites(a)}


def acquire():
    assert runs["VERSION"] == "level_indexed_repair/0.1"
    for design in designs():
        sample = capture(design, False)
        assert capture(design, True) == sample
        yield design, sample


def unpack(raw):
    for (design, (digest, words)), expected in zip(json.loads(raw), designs(), strict=True):
        assert tuple(design) == expected and len(bytes.fromhex(digest)) == 32
        a = opening(*design)
        books = {int(k): bytes.fromhex(v) for k, v in words.items()}
        assert sorted(books) == sites(a)
        assert all(len(b) == 900 for b in books.values())
        yield expected, a, books


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions and --record once, no arguments to replay.")
    raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(len(list(unpack(raw))), sha256(raw).hexdigest())
