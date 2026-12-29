"""Buy identical jobs at the marked coincidence, restore the apparatus and redeem its exits."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BEAM = run_path(str(HERE.parent / "acquire.py"))
S = BEAM["S"]
reserve, funding, mark, words = (
    BEAM[k] for k in ("reserve", "funding", "mark", "words")
)
Meter = S["Meter"]
C, R, W = 389, 390, 387
TURNS = {
    138: 2,
    143: 1,
    155: 1,
    387: 2,
    389: 3,
    390: 3,
    403: 1,
    406: 1,
    410: 1,
    412: 2,
    415: 1,
}
ARMS = ("none", "near", "far", "double", "original")
DOSES = {
    "none": (),
    "near": (C,),
    "far": (R,),
    "double": (C, R),
    "original": (C, R),
    "at_arrival": (C, R),
    "after_first_job": (C, R),
}


def purchase(bank, sites, repetitions):
    m = Meter(bank)
    for u in sites:
        for _ in range(3 * repetitions):
            m.buy(u)
    return m.report()


def gate(bank, arm):
    cut = mark(bank)
    first_credit, first_debit = int(bank.credit[R]), int(bank.debit[R])
    fee = []
    while 5 not in bank.words(C)[cut[C] :]:
        assert not bank.settled
        bank.advance(limit=1)
        if not fee and (
            arm == "at_arrival"
            and bank.credit[R] > first_credit
            or arm == "after_first_job"
            and bank.debit[R] > first_debit
        ):
            fee.append(funding(bank, R))
    raw = words(bank, cut)
    c = bytes.fromhex(raw[str(C)])
    assert 3 in c and c.index(3) < c.index(5)
    assert len(fee) == int(arm in ("at_arrival", "after_first_job"))
    return raw, fee


def run(base, joined, arm, common, holding_out=False):
    if arm == "original":
        tracked = reserve(joined, [412])
        admissions = []
    else:
        tracked, admissions = BEAM["lab_control"](base, (C, R), arm)
    b = reserve(tracked, {u: 12 for u in TURNS})
    ref = funding(b, 412)
    initial = b.debit.copy()
    prefix, delayed = gate(b, arm)
    # Paid while all other homes hold, on this very bank. First two buyers
    # are non-neighbours. Their respective jobs each deliver once to R.
    buyers = [purchase(b, [u], 1) for u in (C, W, R)]
    advance = Counter(a[1] for row in buyers for a in row["actions"] if a[0] == "grant")
    ext = sorted({int(v) for u in TURNS for v in b.a.near[u] if v not in TURNS})
    quantities = Counter(DOSES[arm])
    m = Meter(b)
    for u, t in TURNS.items():
        required = (
            3 * t - sum(TURNS.get(int(v), 0) for v in b.a.near[u]) - quantities[u]
        )
        still = required - advance[u] - int(holding_out and u == 138)
        assert still >= 0
        for _ in range(still):
            m.fund(u)
    while True:
        progress = False
        for u, t in TURNS.items():
            if b.debit[u] - initial[u] < 3 * t and m.offer(u) is not None:
                progress = True
        if not progress:
            break
    close = m.report()
    assert all(b.debit[u] - initial[u] == 3 * t for u, t in TURNS.items())
    assert np.array_equal(b.hand, common.hand)
    assert all(
        b.stock[u] == common.stock[u] - int(holding_out and u == 138) for u in TURNS
    )
    r = {
        "admissions": admissions,
        "clock": ref,
        "delayed": delayed,
        "prefix": prefix,
        "buyers": buyers,
        "close": close,
    }
    if holding_out:
        r["short_price"] = purchase(reserve(b, {138: 3}), [138], 1)
        r["refill"] = funding(b, 138)
        r["repaired_price"] = purchase(reserve(b, {138: 3}), [138], 1)
    # Give every exterior owner capacity for six real admissions as needed
    # and compare the collectively purchased exterior basket to the blank.
    terminal = reserve(b, {u: 6 for u in ext})
    r["redeem"] = purchase(terminal, ext, 2)
    return r


def acquire():
    banks, _ = S["PREP"]["openings"]()
    old = json.loads(gzip.decompress((BEAM["SOURCE"] / "books.json.gz").read_bytes()))
    panels = {}
    for setting, base in banks.items():
        joined = BEAM["paid_pair"](base, (C, R), old[f"{setting}/1/pair"])
        common, _ = BEAM["lab_control"](base, (C, R), "none")
        common = reserve(common, [412])
        funding(common, 412)
        ext = sorted(
            {int(v) for u in TURNS for v in common.a.near[u] if v not in TURNS}
        )
        panel = {"reference": purchase(reserve(common, {u: 6 for u in ext}), ext, 2)}
        cases = list(ARMS)
        if setting == "bypass":
            cases += ["at_arrival", "after_first_job"]
        for arm in cases:
            panel[arm] = run(base, joined, arm, common)
        if setting == "bypass":
            panel["one_short"] = run(base, joined, "original", common, holding_out=True)
        panels[setting] = panel
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(p.read_bytes()) == data
    print(
        "Coincidence jobs, complete restoration, exterior bids and short bid reproduced."
    )
