"""Pay for the same echo under three source preparations and buy independent work bids."""

import gzip
import json
import sys
from dataclasses import replace
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
RADAR = OLD["RADAR"]
ORIGINAL = OLD["CARRIER"]


def mount(width, *, continuation=None, pending_at_20=True):
    rig = OLD["LAB"]["RIG"]["prepare"](width)
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc = rig["mesh"], rig["loc"]
    a, b, c = rig["homes"]
    base, _ = rig["source_bank"]([a])
    hand = base.hand.copy()
    for h, n in ((b, 1), (c, 1), (30, 2)):
        hand[loc(h)] = (int(hand[loc(h)]) + n) % 3
    base = Settlement(
        replace(base.a, stock=base.stock.copy(), hand=hand, mask=base.mask.copy())
    ).advance()
    roster = {}

    def register(h):
        if str(h) not in roster:
            if continuation is None:
                roster[str(h)] = RADAR["ROSTER"](mesh, h)
            else:
                # Long continuations can reach an absorbing collar boundary.
                def address(k):
                    return 2 * mesh.names[k // 2] + int(k) % 2

                k = loc(h)
                roster[str(h)] = {
                    "doors": [
                        address(j) if j < mesh.sink else None for j in mesh.near[k]
                    ],
                    "incoming": [
                        address(j) if j >= 0 else None for j in mesh.priority[k]
                    ],
                }
        return roster[str(h)]

    def words(start, stop):
        fresh = RADAR["PRIORITY"]["FRESH"](start, stop, mesh)
        for h in fresh:
            register(int(h))
        return {str(h): w.hex() for h, w in fresh.items()}

    def clock(bank, h):
        return [int(bank.credit[loc(h)]), int(bank.debit[loc(h)])]

    def price(bank, h):
        offers = []
        for n in range(3):
            funds = [loc(h)] * n
            trial = reserve(bank, funds)
            advance_reserved(trial, funds, limit=0)
            paid = OLD["WORK"](trial, loc(h))
            offers.append(words(bank, trial))
            if paid is not None:
                return offers
            assert not offers[-1]
        raise AssertionError("No funded offer succeeded")

    def bids(bank):
        return [price(bank, h) for h in (b, c)]

    def receive(cut, caller, target, n, amount):
        ia, it = loc(caller), loc(target)
        fund, turn = [ia] * n, [it] * amount
        bank = reserve(cut, fund + turn)
        assert not np.any(bank.mask & 24)
        bank.mask[ia] |= 8
        advance_reserved(bank, fund, limit=0)
        heard = None
        armed = None
        while True:
            if heard is None and bank.mask[it] & 8:
                armed = clock(bank, target)
                heard = armed[0]
                bank.mask[it] |= 16
                advance_reserved(bank, turn, limit=0)
            if bank.mask[ia] & 16 or bank.settled:
                break
            bank.advance(limit=1)
        return {
            "coupon": None,
            "opening": {str(h): clock(cut, h) for h in (caller, target, b, c)},
            "last": {str(h): clock(bank, h)[0] for h in (caller, target, b, c)},
            "words": words(cut, bank),
            "armed": armed,
            "heard": heard,
            "returned": bool(bank.mask[ia] & 16),
            "bids": bids(bank),
        }

    formation = ORIGINAL["rows"]["C3"]["modes"]["route"]["formation"]
    original = set(map(int, formation["cut"])) | set(map(int, formation["rest"]))
    endpoint = original | {
        v for h in original for v in register(h)["doors"] if v is not None
    }
    endpoint -= {b, c}
    pairs = sorted(
        (h, v) for h in endpoint for v in register(h)["doors"] if v in endpoint
    )
    trials = {}
    for arm in ("C3", "blank", "direct"):
        label = arm if arm == "C3" else "blank"
        donor = ORIGINAL["rows"][label]["donor"]
        budget = [loc(donor)] * (3 if arm == "C3" else 0)
        bank = reserve(base, budget)
        bank.mask[loc(donor)] = 1
        for h in (b, c):
            bank.mask[loc(h)] = 2
        for h in ORIGINAL["guards"]:
            bank.mask[loc(h)] |= 4
        advance_reserved(bank, budget)
        initial = words(base, bank)
        recorded = ORIGINAL["rows"][label]["modes"]["route"]["formation"]
        assert initial == {
            h: recorded["cut"].get(h, "") + recorded["rest"].get(h, "")
            for h in recorded["cut"].keys() | recorded["rest"].keys()
        }
        deposit = []
        if arm == "direct":
            child = reserve(bank, [loc(c)])
            advance_reserved(child, [loc(c)])
            deposit = words(bank, child)
            assert not deposit
            bank = child
        if pending_at_20:
            cut = reserve(bank, [loc(20)])
            advance_reserved(cut, [loc(20)], limit=0)
        else:
            assert bank.settled
            cut = bank
        starts = bids(cut)
        assert [len(x) - 1 for x in starts] == [2, 2 if arm == "blank" else 1]
        row = {"formation": initial, "opening_bids": starts}
        if continuation is None:
            row["shots"] = [
                [receive(cut, h, v, n, m) for n in (3, 6, 12) for m in (0, 2)]
                for h, v in pairs
            ]
            print(f"Collar {width}, {arm}, {len(pairs) * 6} programmes", flush=True)
        else:
            row["continuation"] = continuation(
                cut, pairs, loc, register, words, clock, bids
            )
        trials[arm] = row
    return {"sources": [b, c], "pairs": pairs, "trials": trials, "roster": roster}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    small = mount(14)
    large = mount(18)
    raw = json.dumps(
        {"14": small, "18": large}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Replayed both complete bounded campaigns.")
