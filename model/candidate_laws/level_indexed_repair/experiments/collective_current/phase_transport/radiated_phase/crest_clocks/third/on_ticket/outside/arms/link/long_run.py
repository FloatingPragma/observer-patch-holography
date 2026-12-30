"""An installed clock transfer over many returns. Only two reports go down the line."""

from collections import Counter
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
GUIDE, TURN, chart = LAB["GUIDE"], LAB["TURN"], LAB["chart"]
F, P, R, B = (LAB[k] for k in ("F", "P", "R", "B"))
MIRRORS = {62741: R, 62739: R, 62839: B, 62793: B, 63119: P}
AUX = {m: chart(m)[(chart(m).index(h) + 1) % 3] for m, h in MIRRORS.items()}


def acquire(n, width, target, control="plain", *, residents=(), survey=None):
    reverse = width in (3, 13)
    settings = LAB["source"]("direct")
    for m, h in MIRRORS.items():
        settings[m] = (1, AUX[m]) if m in (62741, 63119) else (2, h)
        settings[AUX[m]] = 1, m
    line, = LAB["lines"](False)
    relays = {63201, *line}
    assert relays.isdisjoint(settings) and len(set(AUX.values())) == 5
    # Include the auxiliary stations before growing the collar. With only
    # the old source set, 62731 can lack a lower-numbered incoming door.
    assert all(n >= 1 for n, _ in settings.values())
    filled = relays | set(settings) | set(residents)
    base, loc = LAB["prepare"](width, target, settings, filled, 4, False)
    advance = GUIDE["advance"]
    periods = {1945: 216 + 2*n, 1930: 36, 422: 36}
    grants = {loc[h]: 1 + 3*k - int(base.stock[loc[h]]) for h, k in periods.items()}
    grants[loc[1950]] = 1
    pending = {loc[h]: count-1 for h, (count, _) in settings.items() if count > 1}
    budget = Counter(grants) + Counter(pending)
    for m, aux in AUX.items():
        budget[loc[m]] += n
        budget[loc[aux]] += 2*n
    budget[loc[63201]] = 2*(n+1)
    budget.update(dict.fromkeys((loc[h] for h in line), 4))
    budget[loc[1950]] += 1
    bank = GUIDE["reserve"](base, budget)

    def retire(h):
        i = loc[h]
        assert bank.stock[i] > 0, h
        bank.stock[i] -= 1
        bank.stock[bank.a.sink] += 1

    # Process receipts at supplied instruments. Unused deliveries still
    # appear in both books. Each handler only needs local contact ordinals.
    inputs = {}
    for m, h in MIRRORS.items():
        inputs[m] = {h, AUX[m]}
        inputs[AUX[m]] = {m}
    inputs[63201] = {P}
    for previous, h in zip((63201, *line), line):
        inputs[h] = {previous}
    watch = {loc[h]: h for h in inputs}
    names = {i: h for h, i in loc.items()}
    count = Counter()
    gate = line[len(line)//2]
    parked_report = 0
    funded = sum(grants.values())

    advance(bank, grants, limit=0)
    if target == 189:
        advance(bank, limit=1, reverse=reverse)
        assert bank.debit[loc[1945]] == 3
        for v in chart(1945):
            retire(v)

    origin = loc[1950]
    while not bank.settled:
        hold = bank.debit[loc[1945]] < 6
        parked = max(0, int(bank.stock[origin])-1) if hold else 0
        bank.stock[origin] -= parked
        bank.stock[bank.a.sink] += parked
        debit, credit = bank.debit.copy(), bank.credit.copy()
        funded += sum(pending.values())
        advance(bank, pending, limit=1, reverse=reverse)
        pending = {}
        bank.stock[origin] += parked
        bank.stock[bank.a.sink] -= parked

        # Strip the same pilot spill as the short guide.
        for h in periods:
            if bank.debit[loc[h]] != debit[loc[h]]:
                assert bank.debit[loc[h]] == debit[loc[h]] + 3
                for v in chart(h):
                    retire(v)
        if bank.debit[origin] and bank.stock[origin] == 2:
            retire(1950)
        if parked_report:
            parked_report -= 1
            if not parked_report:
                bank.stock[bank.a.sink] -= 1
                bank.stock[loc[gate]] += 1
                pending[loc[gate]] = 2

        for i in np.flatnonzero(bank.credit != credit):
            h = names[i]
            word = bank.words(i)[int(debit[i]+credit[i]):]
            for t in word:
                assert 3 <= int(t) <= 5
                v = names[int(bank.priority[i, int(t) - 3])]
                if v in periods:
                    continue
                count[v, h] += 1
                k = count[v, h]
                if i not in watch:
                    if v in inputs and not (v in MIRRORS and h == MIRRORS[v]):
                        if not (v == 63201 and h == P and k <= n):
                            retire(h)
                    continue
                if v not in inputs[h]:
                    retire(h)
                elif h in MIRRORS:
                    if v == AUX[h]:
                        pending[i] = 1
                    elif k > n:
                        retire(h)
                elif h == line[0] and k not in (1, n+1):
                    retire(h)
                elif h == 63201 and k > n+1:
                    retire(h)
                elif h == gate and control == "cut" and k == 2:
                    retire(h)
                elif h == gate and k in LAB["DELAY"][control]:
                    retire(h)
                    parked_report = 2
                else:
                    pending[i] = 2
    assert not pending and not parked_report
    assert bank.stock.sum() == base.stock.sum() + funded
    assert max(bank.stock[:-1]) <= 1
    for h, ticks in periods.items():
        assert bank.debit[loc[h]] == 3*ticks
    readings = TURN["increments"](GUIDE["pages"](base, loc), GUIDE["pages"](bank, loc))
    if survey is not None:
        return readings, survey(base, bank, loc, reverse)
    return readings


def check(record):
    rows = {}
    for n in (8, 256, 512):
        for target in (1603, 189):
            for control in ("plain", "first", "late", "cut"):
                raw = acquire(n, 2, target, control)
                assert acquire(n, 3, target, control) == raw
                rows[f"{n}/{target}/{control}"] = raw
        print(n, "both settings and collars", flush=True)
    file = HERE / "long.json.xz"
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with file.open("xb") as dst:
            dst.write(lzma.compress(data))
    assert lzma.decompress(file.read_bytes()) == data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create a missing archive.")
    check("--record" in sys.argv)
