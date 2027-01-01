"""Reproduce the post-intervention Level 202 releases and restoring purchases."""

from dataclasses import replace
from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE.parents[1] / "acquire.py"))
# Same bounded echo chart, without the branch rooted at 5.
NATIVE["SITES"][202] = [0, 3, 7, 16, 33, 18, 9, 20, 2]


def trial(payer, priority, leaf, reverse):
    extension = [8, payer] + ([35] if leaf else [])
    a, ids = NATIVE["setup"](202, priority, "long", extension, seed=1477)
    a.stock[ids] = 1
    a.stock[payer] += 300
    a = replace(a, sources=[payer])
    bank = NATIVE["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and bank.stock[a.sink] == 300
    assert all(bank.stock[u] == 1 for u in ids)
    prefix = [bank.words(u).tobytes() for u in ids]
    purchases = {}
    dose = 37149 if leaf else 7343
    for buyer, m in product((3, 7), (dose, dose - 1)):
        grant = {buyer: m}
        child = NATIVE["reserve"](bank, grant)
        NATIVE["advance_reserved"](child, grant, reverse=reverse)
        assert child.settled and not child.remaining and child.stock[a.sink] == 300 + m
        tails = []
        for v, before in zip(ids, prefix, strict=True):
            word = child.words(v).tobytes()
            assert child.stock[v] == 1 and word.startswith(before)
            tails.append(word[len(before) :].hex())
        purchases[f"{buyer}-{m}"] = tails
    return dict(
        sites=ids,
        priority=priority,
        first=a.hand[ids].tolist(),
        stock=a.stock[ids].tolist(),
        sink=a.sink,
        doors=a.near[ids].tolist(),
        incoming=a.priority[ids].tolist(),
        words=[w.hex() for w in prefix],
        purchases=purchases,
    )


def collect():
    records = []
    for payer, priority, leaf in product((19, 21), (False, True), (False, True)):
        row = trial(payer, priority, leaf, False)
        assert row == trial(payer, priority, leaf, True)
        records.append(row)
    return json.dumps(records, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("8 openings and 32 purchases agree on both traversals.")
