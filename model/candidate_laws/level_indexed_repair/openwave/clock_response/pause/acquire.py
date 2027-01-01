"""Intervene on copies of the last slow return, at both frontier orders."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

READ = run_path(str(Path(__file__).with_name("read.py")))
TURN = READ["TURN"]
SRC = run_path(str(TURN / "acquire.py"))
F, C, APP, LAB = [SRC[k] for k in ("F", "C", "APP", "LAB")]


def opening(a, ids, sites, key, run, reverse, t, words, balance):
    p, h, d, s, x, f, y = sites
    stock = np.zeros_like(a.stock)
    for u in sites:
        stock[ids[u]] = 321 if u in (p, h, d) else 1
    a = replace(
        a,
        stock=stock,
        hand=np.zeros_like(a.hand),
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    pair = {"F": (2, 0), "V": (1, 2), "W": (0, 1), "Y": (0, 2)}[key[0]]
    grants = {
        8: {ids[u]: n for u, n in zip((f, y), pair, strict=True) if n},
        16: {ids[s if key[1] == "S" else x]: 1},
    }
    b = C["reserve"](F["Settlement"](a), grants[8] | grants[16])
    lab = LAB(b, ids)
    last = 0
    pulses = SRC["PULSES"] if key[-1] == "1" else ()
    for j in (8, 16, *pulses, t):
        b.advance(limit=2 * (j - last), reverse=reverse)
        if j in grants:
            C["advance_reserved"](b, grants[j], limit=0)
        if j in pulses:
            lab.command([ids[p]] * 3)
        last = j
    h_word = b.words(ids[h]).tobytes()
    assert sum(op < 3 for op in h_word) == 3 * t
    assert b.credit[ids[h]] >= t + len(pulses)
    for u, w in words.items():
        assert b.words(ids[u]).tobytes() == w
    for u in sites:
        assert bytes.fromhex(run["record"]["words"][str(u)]).startswith(
            b.words(ids[u]).tobytes()
        )
    for side, u in enumerate((x, h)):
        n = b.credit[ids[u]]
        assert b.front[side, :n].tolist() == run["marks"]["X"][side][:n]
    assert b.stock[ids[p]] == balance and b.stock[ids[s]] == b.stock[ids[x]] == 1
    return b


def trials(b, ids, sites, roster, cases, test):
    cp = APP["DEVICE"]["clone"](b, ids, space=500, roster=roster)
    cp.front = np.pad(cp.front, ((0, 0), (0, 500)))
    lab = LAB(cp, ids)
    rows = np.array([ids[u] for u in roster] + [cp.a.sink])

    def save():
        # Only this roster and the collector can be touched. Tape and front
        # append after the saved ordinals and are overwritten on a new copy.
        station = [
            getattr(cp, k)
            for k in "stock hand sent credit debit mask page known".split()
        ]
        common = [getattr(cp, k) for k in "offer ack direct progress first".split()]
        snap = [(v, v[rows]) for v in station]
        shared = [(v, v.copy()) for v in common]

        def restore():
            for v, old in snap:
                v[rows] = old
            for v, old in shared:
                v[:] = old

        return restore

    reset = save()
    for params in cases:
        reset()
        yield test(lab, ids, sites, save, *params)


def trial(lab, ids, sites, save, da, db, length):
    p, h, _, s, x, _, _ = sites
    cp = lab.b
    origin = cp.credit + cp.debit

    def pair():
        for i in (ids[x], ids[s]):
            lab.command([i] * min(3, int(cp.stock[i]) - 1))

    lab.funds(s, da)
    lab.funds(x, db)
    for _ in range(4):
        pair()
    for _ in range(length):
        lab.command([ids[h]] * 3)
        pair()
    before = lab.pages(origin)
    assert cp.stock[ids[x]] == cp.stock[ids[s]] == 1
    # Buy on a disposable copy. Advance funding of the exact shortfall
    # is equivalent here because no one pays the buyer during the purchase.
    reset = save()
    buy = cp
    shop = lab
    at = cp.credit + cp.debit
    bill = 361 - int(buy.stock[ids[p]])
    assert 0 <= bill <= 360
    shop.funds(p, bill)
    shop.command([ids[p]] * 360)
    assert buy.stock[ids[p]] == 1 and buy.hand[ids[p]] == 0
    purchase = shop.pages(at)
    reset()
    for _ in range(8):
        lab.command([ids[h]] * 3)
        lab.funds(s, 1)
        pair()
    lab.command([ids[h]] * 3)
    return [before, bill, purchase, lab.pages(at)]


def acquire(cases=READ["TRIALS"], test=trial):
    panels = READ["load"](TURN / "books.json.gz", READ["ORIGINAL"])
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    for panel in panels:
        sites = panel["sites"]
        a, lookup = F["REG"]["register"](base, ids, readers=(sites[4], sites[1]))
        roster = set(sites)
        for u in (sites[0], sites[1]):
            roster.update(panel["chart"][str(u)][0])
        for key, run in panel["runs"].items():
            match = READ["cut"](panel, key, run)

            def arm(reverse):
                at = opening(a, lookup, sites, key, run, reverse, *match)
                return list(trials(at, lookup, sites, sorted(roster), cases, test))

            data = arm(False)
            assert data == arm(True)
            print(sites[0], key, match[0], flush=True)
            yield [sites[0], key, data]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(list(acquire()), sort_keys=True, separators=(",", ":")).encode()
    path = READ["DATA"]
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
