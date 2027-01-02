"""Reacquire the recognized preparations and a second opening on the reference service."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE.parent / "acquire.py"))
A, LAB = Q["A"], Q["LAB"]
PLAN = "0f5a435e957b9365d9febff373d7bdb3a246766005d2e378fac89d7efee7a763"
STARTS = [
    [],
    [34],
    [35],
    [37],
    [2, 18],
    [9, 28],
    [12, 16],
    [23, 35],
    [23, 37],
    [31, 36],
    [33, 35],
    [33, 37],
    [34, 37],
]


def trial(base, prep, flip, reverse, extra=(0, 0), bids=(), continuation=None):
    zero, one = extra
    tail = list(range(33, 38)) * 2
    extra_grants = (
        [] if continuation is None else [v for batch in continuation for v in batch]
    )
    b = LAB["reserve"](
        base,
        prep
        + [0, 1] * 300
        + [0] * zero
        + [1] * one
        + list(bids)
        + tail
        + [32, 32]
        + (extra_grants if continuation is not None else [26]),
    )

    def pay(batch=(), limit=-1):
        LAB["advance_reserved"](b, batch, limit=limit, reverse=reverse)
        if limit < 0:
            assert b.settled and all(b.stock[:38] == 1)

    def clear(batch):
        cut = A["cut"](b)
        pay(batch)
        return A["since"](b, cut)

    setup = [clear([v]) for v in prep]
    start = A["cut"](b)
    prev = {v: start[v] for v in (18, 32)}
    intakes = []
    reports = []
    grants = {0: 2, 32: 54}
    cuts = {}

    def receipts(u):
        return int(b.credit[u] - credits[u])

    credits = b.credit.copy()
    d18 = int(b.debit[18])
    pay({1: 300 + one}, 0)
    while not b.settled:
        pay((), 1)
        for v in (18, 32):
            end = int(b.credit[v] + b.debit[v])
            if prev[v] == end:
                continue
            words = b.words(v)[prev[v] : end].tolist()
            prev[v] = end
            if v == 18:
                if (253 if flip else 251) in words:
                    reports.append(
                        [
                            int(b.debit[v] - d18),
                            int(b.known[v, 1]) - int(credits[11]),
                        ]
                    )
            elif words[0] >= 251:
                intakes.append(
                    [
                        end - start[v],
                        len(words),
                        max(0, int(b.known[v, 1]) - int(credits[11])),
                    ]
                )
        for u, threshold in grants.items():
            if str(u) not in cuts and receipts(u) >= threshold:
                cuts[str(u)] = [receipts(u), int(b.credit[u] + b.debit[u]) - start[u]]
                units = {0: 300 + zero, 32: 2}.get(u, 1)
                if units:
                    pay({u: units}, 0)
        if (
            len(cuts) == len(grants)
            and int(b.debit[18] - d18) >= 360
            and receipts(32) >= 154
        ):
            prefix = (A["since"](b, start), intakes, reports, cuts)
            pay()
            break
    assert len(cuts) == len(grants) and reports and intakes
    pages = A["since"](b, start)

    restored = clear(tail)
    if continuation is not None:
        post = [clear(batch) for batch in continuation]
        assert not b.remaining
        return setup, prefix, pages, restored, post
    for u in bids:
        clear([u])
    probe = clear([26])
    assert not b.remaining

    return setup, prefix, (pages, restored, probe)


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    data = []
    for seed, preps in ((1744, STARTS), (519, [[], [33], [34], [33, 34]])):
        for flip in (False, True):
            base = LAB["Settlement"](
                LAB["prepare"](
                    0, placement=1, seed=seed, stock=4, reverse_priority=flip
                )
            ).advance()
            panel = []
            for prep in preps:
                result = trial(base, prep, flip, False)
                assert result == trial(base, prep, flip, True)
                panel.append((prep, result))
            data.append([seed, flip, A["since"](base, [0] * 38), panel])
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def balance():
    b = run_path(str(HERE / "balance.py"))
    data = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cold = A["since"](base, [0] * 38)
        _, h, _ = b["X"]["initial"](1744, flip, cold)
        for zero, one in b["BUDGETS"]:
            panel = []
            ready = b["prepare"](h, [0] * zero + [1] * one)
            for p in b["PREPS"]:
                hand = b["prepare"](ready, p)
                bids = b["bid"](hand, 4)
                assert bids is not None

                def take(reverse, bids=()):
                    return trial(base, list(p), flip, reverse, (zero, one), bids)

                result = take(False)
                assert result == take(True)
                won = take(False, bids) if bids else result
                assert not bids or won == take(True, bids)
                assert result[:2] == won[:2] and result[2][:2] == won[2][:2]
                panel.append((p, result, bids, won[2][2]))
            data.append([zero, one, flip, cold, panel])
            print(zero, one, flip, [len(r[2]) for r in panel], flush=True)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def delayed():
    calc = run_path(str(HERE / "balance.py"))
    data = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cold = A["since"](base, [0] * 38)
        _, h, _ = calc["X"]["initial"](1744, flip, cold)
        for m in (68, 70, 73, 74):
            funds = ([0] * 73 + [1]) if m >= 73 else ([0] * m + [1] * (74 - m))
            last = [0 if m == 74 else 1]
            position = calc["prepare"](h, [34, 37] + funds + last)
            first = list(calc["bid"](position, 4))
            position = calc["prepare"](position, first + [26])
            second = list(calc["bid"](position, 3))
            jobs = [funds, last] + [[v] for v in first + [26] + second + [26]]
            result = trial(base, [34, 37], flip, False, continuation=jobs)
            assert result == trial(base, [34, 37], flip, True, continuation=jobs)
            data.append((flip, m, funds, last, first, second, result))
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--balance"],
        ["--balance", "--record"],
        ["--late"],
        ["--late", "--record"],
    ):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    extra = "--balance" in sys.argv
    late = "--late" in sys.argv
    raw = delayed() if late else balance() if extra else acquire()
    p = HERE / (
        "late.json.gz" if late else "balance.json.gz" if extra else "books.json.gz"
    )
    if "--record" in sys.argv:
        with p.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(p.read_bytes())
    print(sha256(raw).hexdigest())
