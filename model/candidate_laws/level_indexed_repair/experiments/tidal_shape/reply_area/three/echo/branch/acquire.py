"""Replay each free opening and eight purchases on its settled copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parents[1] / "acquire.py"))
N["SITES"][202] = [0, 3, 5, 7, 12, 14, 16, 33, 18, 9, 20, 2]
WATCH = (8, 3, 0, 7)


def opening(payer, priority, extra, with_branch, reverse):
    places = [8, payer] + ([35] if with_branch else [])
    a, ids = N["setup"](202, priority, "long", places, seed=1477)
    # The helper normally funds the last site. Only the original payer has extra.
    a.stock[ids] = 1
    a.stock[payer] += extra
    a = replace(a, sources=[payer])
    bank = N["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and bank.stock[a.sink] == extra
    assert all(bank.stock[u] == 1 for u in ids)
    return a, ids, bank


def run(payer, priority, extra, with_branch, reverse):
    a, ids, bank = opening(payer, priority, extra, with_branch, reverse)
    prefix = [bank.words(u).tobytes() for u in ids]
    row = dict(
        sites=ids,
        addresses=[a.address(u) for u in ids],
        first=a.hand[ids].tolist(),
        stock=a.stock[ids].tolist(),
        priority=priority,
        sink=a.sink,
        doors=a.near[ids].tolist(),
        incoming=a.priority[ids].tolist(),
        words=[v.hex() for v in prefix],
        purchases={},
    )
    if extra == 300:
        row["journals"] = [list(bank.journal(u)) for u in WATCH]

    dose = 29778 if with_branch else 5894
    for buyer in WATCH:
        for m in (dose, dose - 1):
            grant = {buyer: m}
            child = N["reserve"](bank, grant)
            N["advance_reserved"](child, grant, reverse=reverse)
            assert child.settled and not child.remaining
            assert child.stock[a.sink] == extra + m
            tails = []
            for u, old in zip(ids, prefix, strict=True):
                raw = child.words(u).tobytes()
                assert raw.startswith(old) and child.stock[u] == 1
                tails.append(raw[len(old) :].hex())
            row["purchases"][f"{buyer}-{m}"] = tails
    return row


def collect():
    rows = []
    for extra in (300, 24000):
        for payer in (19, 21):
            for priority in (False, True):
                plain, changed = [], []
                for branch in (False, True):
                    row = run(payer, priority, extra, branch, False)
                    assert row == run(payer, priority, extra, branch, True)
                    rows.append(row)
                    if extra == 300:
                        (changed if branch else plain).extend(row["journals"])
                if extra == 300:
                    assert plain == changed
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    data = collect()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(data, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == data
    print(
        "16 openings, 128 purchases. Both traversals agree.", sha256(data).hexdigest()
    )
