"""Use an actual local transfer to reverse the source, then buy the same jobs."""

import gzip
import itertools
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "acquire.py"))
LAB = PREP["LAB"]
R, X, L, P = (PREP[k] for k in ("R", "X", "L", "P"))
W, K, D = 32670739, 32676879, 32676894
NODES = sorted({R, X, L, W, K, D, P} | {v for u in (L, W, K) for v in LAB["peers"](u)})


def trial(start, ids, arm, sign, order):
    bank = LAB["reserve"](start, {ids[u]: 12 for u in (R, X, W, L, K)})
    steps = []

    def fund(u):
        i = ids[u]
        mark = int(bank.credit[i] + bank.debit[i])
        old = bank.funding_log.get((i, mark), ())
        LAB["admit"](bank, [i], limit=0)
        assert bank.funding_log[i, mark] == old + (1,)
        steps.append(["grant", u, mark])

    def offer(u):
        i = ids[u]
        mark = int(bank.credit[i] + bank.debit[i])
        v = LAB["peers"](u)[int(bank.hand[i])]
        j = ids[v]
        assert int(bank.a.near[i, int(bank.hand[i])]) == j
        assert not LAB["SP"]["drain"](v // 2)
        before = int(bank.credit[j] + bank.debit[j])
        ticket = LAB["paid"](bank, ids, u)
        if ticket is None:
            assert mark == int(bank.credit[i] + bank.debit[i])
            assert before == int(bank.credit[j] + bank.debit[j])
            steps.append(["refused", u, mark])
            return None
        assert mark + 1 == int(bank.credit[i] + bank.debit[i])
        assert before + 1 == int(bank.credit[j] + bank.debit[j])
        steps.append(["paid", u, v, *ticket, mark + 1, before + 1])
        return v

    def buy(u):
        v = offer(u)
        if v is None:
            fund(u)
            v = offer(u)
        assert v is not None
        return v

    stages = {}
    if arm == "substitute":
        fund(X)
    stages["origin_control"] = len(steps)
    fund(L)
    for v in (32670748, 32670742):
        assert buy(W) == v
    stages["prepare"] = len(steps)
    u, v = (L, W) if sign == "+" else (W, L)
    assert buy(u) == v
    stages["sign"] = len(steps)
    assert buy(R) == X
    if arm != "held":
        assert offer(X) == (L if arm in ("caught", "substitute") else None)
    assert buy(R) == P
    stages["buyer"] = len(steps)
    for u in ((L, W) if order == "LW" else (W, L)):
        offer(u)
    stages["response"] = len(steps)
    for u in (L, W):
        assert {buy(u) for _ in range(3)} == set(LAB["peers"](u))
    stages["donors"] = len(steps)
    assert {buy(K) for _ in range(3)} == set(LAB["peers"](K))
    stages["exterior"] = len(steps)
    opening = {str(u): start.words(ids[u]).tobytes().hex() for u in NODES}
    return dict(opening=opening, steps=steps, stages=stages,
                books=PREP["BASE"]["archive_delta"](start, bank, ids),
                opticalIssues=int(start.debit.sum()), opticalReceipts=int(start.credit.sum()))


def acquire(width):
    out = {}
    for sense in (-1, 1):
        ids, blank, caught = PREP["arms"](width, sense, L)
        for arm, sign, order in itertools.product(
            ("blank", "caught", "held", "substitute"), ("+", "-"), ("LW", "WL")
        ):
            start = caught if arm in ("caught", "held") else blank
            out[f"{sense}/{arm}/{sign}/{order}"] = trial(start, ids, arm, sign, order)
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = acquire(3)
    assert raw == acquire(4)
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("32 trial books agree on both collars.")
