"""Acquire the pilot books and an independent work measurement. See PRICE.md."""

from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "pilot.py"))
Q = run_path(str(E["TR"] / "acquire.py"))
L, A = Q["LAB"], Q["A"]
PLAN = "a811df8075a17ae6de952d1437a371a1a74d3ef5402b8158fb175a8f8a105a45"


def sample(base, p, bids):
    tail = list(range(33, 38)) * 2
    b = L["reserve"](base, list(p) + [0, 1] * 300 + [32, 32] + tail + list(bids) + [26])

    def pay(batch=(), steps=-1):
        L["advance_reserved"](b, batch, limit=steps)
        if steps < 0:
            assert b.settled

    for u in p:
        pay([u])
    start = A["cut"](b)
    first = b.credit.copy()
    pay({1: 300}, 0)
    for v, n, fuel in ((0, 2, 300), (32, 54, 2)):
        while b.credit[v] - first[v] < n:
            assert not b.settled
            pay((), 1)
        pay({v: fuel}, 0)
    pay()
    close = int(b.credit[11] - first[11])
    pay(tail)
    assert b.a.bea == 11
    seen = [b.words(u)[start[u] :].tobytes().hex() for u in (11, 18)]
    reports = b.front[1, first[11] : b.credit[11]].tolist()
    held = [
        b.words(11)[int(base.debit[11] + base.credit[11]) : start[11]].tobytes().hex(),
        b.front[1, base.credit[11] : first[11]].tolist(),
    ]
    reference = A["cut"](b)
    for u in bids:
        pay([u])
    effort = A["since"](b, reference)
    before = A["cut"](b)
    pay([26])
    assert not b.remaining
    return [seen, reports, close, held, bids, effort, A["since"](b, before)]


def acquire(table):
    assert sha256((HERE / "PRICE_PLAN.md").read_bytes()).hexdigest() == PLAN
    blocks = []
    starts = [
        p for size in range(3) for p in combinations_with_replacement(range(38), size)
    ] + E["NEW"]
    for flip in (False, True):
        base = L["Settlement"](
            L["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=flip)
        ).advance()
        cold = A["since"](base, [0] * 38)
        panel = []
        for i, (p, bids) in enumerate(zip(starts, table, strict=True)):
            row = sample(base, p, bids)
            panel.append(row)
            if i % 200 == 0:
                print(flip, i, flush=True)
        blocks.append([flip, cold, panel])
    return json.dumps(blocks, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = decompress((HERE / "price.json.gz").read_bytes())
    check = run_path(str(HERE / "price.py"))
    assert sha256(data).hexdigest() == check["RAW"]
    assert acquire([z[4] for z in json.loads(data)[0][2]]) == data
    print("All pilot and work books match.")
