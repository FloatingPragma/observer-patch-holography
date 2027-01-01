"""Matched copies for the calibration at 18 and the later comparison at 8."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "acquire.py"))


def run(ids, a, payer, reverse):
    bank = B["N"]["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and bank.stock[a.sink] == 300
    journal = [list(bank.journal(u)) for u in B["WATCH"]]
    rates = {(0,): (1, 3), (1,): (1, 3), (1, 2): (3, 8), (1, 2, 1): (8, 21)}
    initial = tuple(int(a.hand[u]) for u in ids[14:])
    if initial in rates:
        rate = B["P"]["F"](*rates[initial])
        dose, expected = B["P"]["predict"](rate)
        # Use the previous survey size and predictions unchanged on both hands.
        measured = []
        for u in B["WATCH"]:
            survey = B["tails"](bank, ids, u, dose, reverse)
            words = [bytes.fromhex(w) for w in survey]
            assert all(w.count(0) == w.count(1) == w.count(2) for w in words)
            measured.append([words[ids.index(v)].count(0) for v in B["WATCH"]])
        assert measured == expected
    return dict(
        words=[bank.words(u).tobytes().hex() for u in ids],
        journal=sha256(json.dumps(journal, sort_keys=True).encode()).hexdigest(),
        probe=B["tails"](bank, ids, 18, 27, reverse, True),
        signal=B["tails"](bank, ids, payer, 3000, reverse),
    )


def collect():
    rows = []
    for payer, priority, depth in product((19, 21), (False, True), range(4)):
        ids, a = B["opening"](payer, priority, depth)
        for initial in product(range(3), repeat=depth):
            a.hand[ids[14:]] = initial
            row = run(ids, a, payer, False)
            assert row == run(ids, a, payer, True)
            rows.append(row)
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("160 releases, both traversals.", sha256(raw).hexdigest())
