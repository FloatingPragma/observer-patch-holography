"""Purchase three payments on four isolated copies in each new release."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "cadence.py"))
V = G["V"]
P = V["P"]
M = run_path(str(HERE / "acquire.py"))
N = M["A"]["N"]
SWAP = run_path(str(HERE.parent.parent / "register.py"))["SWAP"]
sale = run_path(str(HERE.parent.parent / "twins/exchange/visits/meter.py"))["sale"]


def buy(app, plan, grants, words, front, start, reverse):
    stock = app.stock.copy()
    for v in plan:
        stock[v] += 1
    reg, idx = SWAP(replace(app, stock=stock), 40, 19)
    bank = N["reserve"](
        N["Settlement"](reg), Counter(int(idx[v]) for g in V["PULSES"] for v in g)
    )
    schedule = dict(grants)
    cuts = {2 * t - 1: t for t in range(start, start + 4)}
    assert not set(cuts) & set(schedule)
    bills = []
    relay = int(idx[23])
    slot = 3 + list(bank.a.priority[relay]).index(idx[40])
    end = 2 * P["TURNS"]
    for t in sorted({end, *schedule, *cuts}):
        bank.advance(limit=t - int(bank.progress[0]), reverse=reverse)
        assert bank.progress[0] == t
        if t in cuts:
            w = bank.words(relay).tolist()
            assert w.count(slot) == cuts[t] and w[-1] >= 3
            bills.append(sale(bank, idx, 23))
        if t in schedule:
            N["advance_reserved"](
                bank, [int(idx[v]) for v in schedule[t]], limit=0, reverse=reverse
            )
    assert not bank.settled and not bank.remaining
    assert tuple(bank.words(int(idx[v])).tobytes() for v in P["IDS"]) == words
    assert front == [
        bank.front[i, : int(bank.credit[idx[v]])].tolist()
        for i, v in enumerate((40, 19))
    ]
    return bills


def panel(m):
    size = V["tune"](m)
    M["A"]["P"].update(TURNS=size, BUDGET=3 * size + 3)
    apps = {pr: M["A"]["apparatus"](pr) for pr in (False, True)}
    raw = decompress((HERE / f"shift{m}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == G["DIGEST"][m]
    rows = []
    for pr, plan, log, r, front in json.loads(raw):
        words = tuple(map(bytes.fromhex, r))
        predicted, grants = P["simulate"](plan, V["PULSES"], pr)
        assert words == predicted and P["triggers"](words, pr, V["PULSES"]) == log
        bits, reports, _ = G["decode"](pr, words, front)
        (_, _, n, _, b), _ = G["compare"](bits, reports)
        start = b + 27 * n
        args = apps[pr], plan, grants, words, front, start
        bills = buy(*args, False)
        assert bills == buy(*args, True)
        rows.append([pr, plan, start, bills])
        if len(rows) == 1:
            print(rows[0], flush=True)
        if len(rows) % 20 == 0:
            print(m, len(rows), flush=True)
    data = json.dumps(rows, separators=(",", ":")).encode()
    p = HERE / f"bills{m}.json.gz"
    if "--record" in sys.argv:
        with p.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(p.read_bytes()) == data
    print(m, sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for m in (59, 83):
        if "--one" not in sys.argv or f"--{m}" in sys.argv:
            panel(m)
