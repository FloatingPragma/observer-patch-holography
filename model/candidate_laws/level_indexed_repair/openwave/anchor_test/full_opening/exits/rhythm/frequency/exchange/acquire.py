"""Native purchases during a pulse, including both traversals and priorities."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "acquire.py"))
LAB, A = E["LAB"], E["A"]
M = run_path(str(HERE / "meter.py"))
PLAN = "7b9574ddbbb84fd92e755067e29287cae39c162bb79221708f24df4e0ae7da69"


def trial(base, p, load, j, bids, flip, reverse):
    workers = M["WORKERS"]
    gates = M["gates"](j)
    grants = [v for v, n in zip(workers, bids, strict=True) for _ in range(n)]
    bank = LAB["reserve"](base, list(p) + [1] * load + [0] * 264 + grants)

    def pay(batch=(), limit=-1):
        LAB["advance_reserved"](bank, batch, limit=limit, reverse=reverse)

    setup = []
    for u in p:
        cut = A["cut"](bank)
        pay([u])
        assert bank.settled
        setup.append(A["since"](bank, cut))
    cut = A["cut"](bank)
    c0, d0 = bank.credit.copy(), bank.debit.copy()
    reports = []
    loaded = 0
    cuts = [None] * 4
    pay({1: load}, 0)
    while int(bank.debit[18] - d0[18]) < 180 + 12 * j:
        assert not bank.settled
        last = int(bank.credit[18])
        pay((), 1)
        if bank.credit[18] != last:
            lo = int(bank.debit[18]) + last
            if (253 if flip else 251) in bank.words(18)[lo:]:
                reports.append(
                    [int(bank.debit[18] - d0[18]), int(bank.known[18, 1]) - int(c0[11])]
                )
        if not loaded and bank.credit[0] - c0[0] >= 2:
            loaded = int(bank.credit[0] - c0[0])
            pay({0: 264}, 0)
        for k, v in enumerate(workers):
            if cuts[k] is None and bank.credit[v] - c0[v] >= gates[k]:
                cuts[k] = [int(bank.credit[v] - c0[v]), int(bank.debit[v] - d0[v])]
                if bids[k]:
                    pay({v: bids[k]}, 0)
    assert all(cuts) and not bank.remaining
    return [setup, [loaded, cuts, A["since"](bank, cut), reports]]


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    panels = []
    for flip in (False, True):
        lab = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        records = []
        for p in M["STARTS"]:
            individual = M["expected"](p)
            choices = {
                M["NONE"],
                *M["SINGLES"],
                individual,
                individual[:2] + (0, 0),
                (0, 0) + individual[2:],
            }
            if p == (34,):
                choices.add((1, 2, 0, 0))
            for j in (0, 6):
                for load in (264, 426):
                    for bids in sorted(choices):
                        row = trial(lab, p, load, j, bids, flip, False)
                        assert row == trial(lab, p, load, j, bids, flip, True)
                        records.append([p, j, load, bids, row])
            print("Priority", flip, "through", p, len(records), flush=True)
        panels.append([flip, A["since"](lab, [0] * 38), records])
    return json.dumps(panels, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    raw = acquire()
    print(sha256(raw).hexdigest(), len(raw), flush=True)
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert raw == decompress(path.read_bytes())
