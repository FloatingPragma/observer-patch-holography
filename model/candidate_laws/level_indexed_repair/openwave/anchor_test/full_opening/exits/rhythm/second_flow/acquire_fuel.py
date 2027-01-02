"""Continue the original trials and two advance-payment controls to clearance."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
A = run_path(str(HERE / "acquire.py"))
CLOCK, LAB = A["A"], A["L"]
N = R["N"]


def trial(lab, row, mode, reverse):
    p, k, m, (setup, prefix) = row
    amount = 4000 if not m else k * (N // m)
    extra = {v: amount for v in R["EXTRA"]} if amount else {}
    funds = {0: 4000, 1: 4000, **extra}
    bank = LAB["reserve"](lab, {**funds, **({34: 1, 37: 1} if p else {})})

    def advance(grants=(), limit=-1):
        LAB["advance_reserved"](bank, grants, limit=limit, reverse=reverse)

    for v, book in zip((34, 37) if p else (), setup, strict=True):
        before = CLOCK["cut"](bank)
        advance([v])
        assert bank.settled and CLOCK["since"](bank, before) == book
    start = CLOCK["cut"](bank)
    if mode == "launch":
        advance(funds)
    else:
        old = int(bank.credit[0])
        advance({1: 4000}, 0)
        while bank.credit[0] < old + 2:
            advance((), 1)
        if mode == "load":
            advance({0: 4000, **extra})
        else:
            advance({0: 4000, **(extra if not m else {})}, 0)
            stride = m if m and k else N
            for i in range(0, N, stride):
                advance((), 2 * stride - int(i == 0))
                if m and k:
                    advance({v: k for v in R["EXTRA"]}, 0)
            assert CLOCK["since"](bank, start) == prefix
            advance()
    assert not bank.remaining and bank.settled and all(bank.stock[:38] == 1)
    return CLOCK["since"](bank, start)


def acquire():
    assert (
        sha256((HERE / "FUEL_PLAN.md").read_bytes()).hexdigest()
        == "3d0220699e1e4d440b8d9d8bdc6f8c2d8065930a232575d2b631d47576601573"
    )
    data = []
    for flip, cold, group in R["archive"]():
        lab = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        assert cold == CLOCK["since"](lab, [0] * 38)
        rows = []
        for row in group:
            books = []
            for mode in ("paced", "load", "launch"):
                one = trial(lab, row, mode, False)
                assert trial(lab, row, mode, True) == one
                books.append(one)
            rows.append(books)
        data.append(rows)
        print(flip, len(rows), flush=True)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    data = acquire()
    path = HERE / "fuel.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as handle:
            handle.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data
    print(len(data), sha256(data).hexdigest())
