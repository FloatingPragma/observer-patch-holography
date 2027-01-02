"""Make the purchases during passage on the reference service."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "acquire.py"))
A, LAB = Q["A"], Q["LAB"]
PLAN = "ef48170d045b7a7e34fa3d659ce63693df4184141eb1036210a1dab0088ea04f"


def trial(base, zero, prep, bids, flip, reverse, *, total=675, finish=False):
    b = LAB["reserve"](
        base,
        list(prep)
        + [0] * zero
        + [1] * (total - zero)
        + [32, 32]
        + [11] * (1 if finish else len(bids)),
    )

    def pay(batch=(), limit=-1):
        LAB["advance_reserved"](b, batch, limit=limit, reverse=reverse)

    setup = []
    for u in prep:
        mark = A["cut"](b)
        pay([u])
        assert b.settled
        setup.append(A["since"](b, mark))

    mark = A["cut"](b)
    c0, d0 = b.credit.copy(), b.debit.copy()
    reports, cuts = [], []
    schedule = {0: (2, zero), 32: (54, 2)}
    pay({1: total - zero}, 0)
    while not b.settled and (finish or int(b.debit[18] - d0[18]) < 330):
        prev, at18 = int(b.credit[11]), int(b.credit[18])
        pay((), 1)
        if b.credit[18] != at18:
            lo = int(b.debit[18]) + at18
            if (253 if flip else 251) in b.words(18)[lo:]:
                reports.append(
                    [int(b.debit[18] - d0[18]), int(b.known[18, 1]) - int(c0[11])]
                )
        for v, (threshold, n) in list(schedule.items()):
            if int(b.credit[v] - c0[v]) >= threshold:
                del schedule[v]
                pay({v: n}, 0)
        if b.credit[11] != prev and int(b.debit[11] - d0[11]) in bids:
            cuts.append([int(b.debit[11] - d0[11]), int(b.credit[11] - c0[11])])
            pay([11], 0)
    assert finish or int(b.debit[18] - d0[18]) >= 330
    result = [setup, A["since"](b, mark), reports, cuts]
    if finish:
        assert not schedule and len(cuts) == len(bids) <= 1
        mark = A["cut"](b)
        if not bids:
            pay([11])
        assert b.settled and not b.remaining
        result.append(A["since"](b, mark))
    return result


def run():
    assert sha256((HERE / "PROMPT.md").read_bytes()).hexdigest() == PLAN
    panels = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cases = []
        for zero, prep in product((368, 374, 350), ((), (34,), (37,), (34, 37))):
            for bids in [()] + [
                tuple(x + d for x in gates)
                for d in (0, 45)
                for gates in ((302,), (308,), (310,), (302, 310))
            ]:
                records = trial(base, zero, prep, bids, flip, False)
                assert records == trial(base, zero, prep, bids, flip, True)
                cases.append([zero, prep, bids, records])
            print(f"Priority {int(flip)} at {zero}, {prep} complete", flush=True)
        panels.append([flip, A["since"](base, [0] * 38), cases])
    return json.dumps(panels, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use python3 -IB fund.py [--record]")
    data = run()
    path = HERE / "prompt.json.gz"
    print(sha256(data).hexdigest())
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(data, mtime=0))
    else:
        assert data == decompress(path.read_bytes())
