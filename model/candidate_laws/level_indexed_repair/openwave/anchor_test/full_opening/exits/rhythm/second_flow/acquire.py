"""Retain signed prefixes through a fixed number of arrivals from payer 0."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from itertools import product
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
L = A["LIB"]
D = (3, 5, 11)
N = 2520


def trial(lab, slots, pair, k, m, reverse):
    grants = {1: 4000, 0: 4000}
    extra = 4000 if not m else k * (N // m)
    if extra:
        grants.update({v: extra for v in D})
    if pair:
        grants.update({34: 1, 37: 1})
    bank = L["reserve"](lab, grants)

    def advance(funds=(), n=-1):
        L["advance_reserved"](bank, funds, limit=n, reverse=reverse)

    setup = []
    if pair:
        for v in (34, 37):
            start = A["cut"](bank)
            advance([v])
            assert bank.settled
            setup.append(A["since"](bank, start))
    start = A["cut"](bank)
    old = int(bank.credit[0])
    advance({1: 4000}, 0)
    while bank.credit[0] < old + 2:
        advance((), 1)
    assert bank.debit[0] == start[0] - old + 1
    advance({0: 4000, **({v: 4000 for v in D} if not m else {})}, 0)
    last = {v: int(bank.credit[v] + bank.debit[v]) for v in D}
    for i in range(1, N + 1):
        advance((), 1 if i == 1 else 2)
        for v in D:
            pos = int(bank.credit[v] + bank.debit[v])
            assert (
                list(bank.words(v)[last[v] : pos]).count(251 + slots[v].index(0)) == 1
            )
            last[v] = pos
        if k and m and i % m == 0:
            advance({v: k for v in D}, 0)
    assert not bank.remaining
    return [setup, A["since"](bank, start)]


def acquire():
    assert (
        sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
        == "c363d77d9046845fb11dbf28525d0f0492facaf3d23a7841d8fd6cb547847e5f"
    )
    X = run_path(str(HERE.parents[1] / "read.py"))
    rows = []
    for flip in (False, True):
        lab = L["Settlement"](
            L["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cold = A["since"](lab, [0] * 38)
        slots, _, _ = X["initial"](1744, flip, cold)
        group = []
        for pair, (k, m) in product(
            (False, True), [(0, 7), (1, 7), (2, 7), (3, 7), (1, 2), (4, 7), (0, 0)]
        ):
            item = trial(lab, slots, pair, k, m, False)
            assert trial(lab, slots, pair, k, m, True) == item
            group.append([pair, k, m, item])
            print(flip, pair, k, m, flush=True)
        rows.append([flip, cold, group])
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent archive.")
    data = acquire()
    path = HERE / "records.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(path.read_bytes())
    print(len(data), sha256(data).hexdigest())
