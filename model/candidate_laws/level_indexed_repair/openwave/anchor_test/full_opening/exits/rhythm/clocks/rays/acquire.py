"""Acquire all worker books through 960 direct payments from observer 0."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
LAB = A["LIB"]
X = run_path(str(HERE.parents[2] / "read.py"))
SITES = (3, 5, 11)
N = 960


def trial(lab, slots, pair, k, m, reverse, *, dose=3000, stop=N):
    initial = dict.fromkeys((0, 2, 4, 10), dose)
    if not m:
        initial.update(dict.fromkeys(SITES, dose))
    budget = initial.copy()
    if k:
        budget.update(dict.fromkeys(SITES, stop * k // m))
    if pair:
        budget.update({34: 1, 37: 1})
    bank = LAB["reserve"](lab, budget)

    def pay(funds=(), limit=-1):
        LAB["advance_reserved"](bank, funds, limit=limit, reverse=reverse)

    setup = []
    if pair:
        for v in (34, 37):
            start = A["cut"](bank)
            pay([v])
            assert bank.settled and all(bank.stock[:38] == 1)
            setup.append(A["since"](bank, start))

    start = A["cut"](bank)
    last = start.copy()
    pay(initial, 0)
    for n in range(1, stop + 1):
        # Advance through the next half-service in which 0 pays.
        pay((), 1 + int(bank.progress[0] % 2))
        for v in SITES:
            pos = int(bank.credit[v] + bank.debit[v])
            tag = 251 + slots[v].index(0)
            assert bank.words(v)[last[v] : pos].tobytes().count(tag) == 1
            last[v] = pos
        if m:
            add = n * k // m - (n - 1) * k // m
            if add:
                pay(dict.fromkeys(SITES, add), 0)
    assert not bank.remaining and not bank.settled
    assert bank.stock.sum() == lab.stock.sum() + sum(budget.values())
    pages = A["since"](bank, start)
    assert len(pages) == 38
    return [setup, pages]


def acquire():
    rows = []
    for flip in (False, True):
        opening = LAB["prepare"](
            0, placement=1, seed=1744, stock=4, reverse_priority=flip
        )
        lab = LAB["Settlement"](opening).advance()
        assert lab.settled and all(lab.stock[:38] == 1)
        cold = A["since"](lab, [0] * 38)
        slots, _, _ = X["initial"](1744, flip, cold)
        group = []
        for pair, (k, m) in product(
            (False, True), [(0, 1), (1, 6), (3, 16), (2, 5), (0, 0)]
        ):
            item = trial(lab, slots, pair, k, m, False)
            assert trial(lab, slots, pair, k, m, True) == item
            group.append([pair, k, m, item])
            print(flip, pair, k, m, flush=True)
        rows.append([flip, cold, group])
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    raw = acquire()
    path = HERE / "records.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(raw), sha256(raw).hexdigest())
