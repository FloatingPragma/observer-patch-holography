"""Range five homes with common net funding on each separately timed pulse."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "acquire.py"))
LEGS = BASE["LEGS"]
GET = BASE["M"]["load"]
TURNS = 10


def campaign(width):
    original = GET(LEGS / "books.json.gz")[str(width)]
    ref = original["trials"]["C3"]
    name, case = next((h, c) for h, c in ref["continuation"].items() if int(h) != 12)
    x, y, z = case["stations"]
    motors = case["motors"]
    alt = original["trials"]["blank"]["continuation"][name]["stations"][2]
    members = [original["sources"][1], x, y, alt, z]
    arms = iter(("C3", "blank", "direct"))

    def lab(opening, pairs, loc, register, words, clock, bids):
        from continuation import reserve, advance_reserved

        if next(arms) != "C3":
            return {}
        taps = [register(m)["doors"] for m in motors]
        watch = sorted(set(members).union(*(register(u)["doors"] for u in members)))

        def advance(bank, turns, ledger):
            before = [int(bank.debit[loc(m)]) for m in motors]
            bank.advance(limit=1)
            for j, (m, peers) in enumerate(zip(motors, taps, strict=True)):
                issued = int(bank.debit[loc(m)]) - before[j]
                if issued and turns[j] < TURNS:
                    assert issued == 3
                    turns[j] += 1
                    for v in peers:
                        k = loc(v)
                        assert bank.stock[k] > 0
                        ledger.append([m, v, *clock(bank, v)])
                        bank.stock[k] -= 1
                        bank.stock[bank.a.sink] += 1

        def price(cut, turns, net):
            pad = [6 - n for n in net]
            assert min(pad) >= 0
            out = {
                "prefix": words(opening, cut),
                "bids": bids(cut),
                "motor_turns": turns.copy(),
                "pad": pad,
                "watched": watch,
            }
            columns = {}
            sites = set(watch)
            for buyer in [None, *members]:
                funding = {loc(s): g for s, g in zip((x, y, z), pad, strict=True) if g}
                if buyer is not None:
                    funding[loc(buyer)] = funding.get(loc(buyer), 0) + 96
                fork = reserve(cut, funding)
                advance_reserved(fork, funding, limit=0)
                spins = turns.copy()
                paid = []
                while min(spins) < TURNS:
                    assert not fork.settled
                    advance(fork, spins, paid)
                fork.advance()
                assert fork.settled and fork.remaining == cut.remaining
                ledger = words(cut, fork)
                sites.update(map(int, ledger))
                columns["zero" if buyer is None else str(buyer)] = {
                    "retired": paid,
                    "book": ledger,
                }
            out.update(
                arms=columns,
                local={str(v): [int(cut.hand[loc(v)]), *clock(cut, v)] for v in sites},
            )
            return out

        experiments = {}
        for prog in ("flight", "one", "six", "XY", "YX", "YZ", "ZY"):
            relay = prog in ("one", "six")
            ordinary = prog not in ("flight", "one", "six")
            a, b = ((x, y, z)["XYZ".index(j)] for j in prog) if ordinary else (y, z)
            starter = a if ordinary else x
            amount = 6 if ordinary else 1
            coords = (x, y, z)
            indices = {s: i for i, s in enumerate(coords)}
            replacement = {"one": 1, "six": 6}.get(prog)
            budget = {
                loc(m): 3 * TURNS + 1 - int(opening.stock[loc(m)]) for m in motors
            }
            provision = {**budget, loc(starter): amount + 1}
            if relay:
                provision[loc(y)] = replacement
            bank = reserve(opening, provision)
            advance_reserved(bank, budget, limit=0)
            prior = {s: sum(clock(opening, s)) for s in coords}
            turns = [0, 0, 0]
            net = [0, 0, 0]
            started = False
            swapped = False
            marks = {}
            while len(marks) < 2:
                assert not bank.settled
                advance(bank, turns, [])
                for s in coords:
                    tape = bank.words(loc(s))
                    fresh = tape[prior[s] :]
                    prior[s] = len(tape)
                    if not started:
                        continue
                    for w in fresh:
                        op = int(w) % 8
                        if op < 3:
                            continue
                        sender = register(s)["incoming"][op - 3]
                        if relay and not swapped and (sender, s) == (x, y):
                            assert (
                                all(int(w) % 8 >= 3 for w in fresh)
                                and bank.stock[loc(y)] >= 1
                            )
                            bank.stock[loc(y)] -= 1
                            bank.stock[bank.a.sink] += 1
                            advance_reserved(bank, {loc(y): replacement}, limit=0)
                            net[1] += replacement - 1
                            swapped = True
                        if prog == "flight":
                            flag = (
                                "first"
                                if (sender, s) == (x, y)
                                else "second"
                                if (sender, s) == (y, z) and "first" in marks
                                else None
                            )
                        else:
                            flag = (
                                "outward"
                                if (sender, s) == (a, b)
                                else "return"
                                if (sender, s) == (b, a) and "outward" in marks
                                else None
                            )
                        if flag and flag not in marks:
                            marks[flag] = price(bank, turns, net)
                if not started and turns[indices[starter]] >= 3:
                    advance_reserved(bank, {loc(starter): amount}, limit=0)
                    net[indices[starter]] = amount
                    started = True
            experiments[prog] = marks
        return experiments

    panel = BASE["LAB"]["mount"](width, continuation=lab, pending_at_20=False)
    formed = panel["trials"]["C3"]
    assert (
        formed["formation"] == ref["formation"]
        and formed["opening_bids"] == ref["opening_bids"]
    )
    return {
        "members": members,
        "roster": panel["roster"],
        "prices": formed["continuation"],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): campaign(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All fourteen priced receipts reproduced on both collars.")
