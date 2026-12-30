"""Price each original pulse on disposable copies of its own native arrival."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COMMON = run_path(str(HERE.parent / "acquire.py"))
M = COMMON["M"]
LEGS = COMMON["LEGS"]
LAB = COMMON["LAB"]["LAB"]
TURNS = 10


def series(width):
    original = M["load"](LEGS / "books.json.gz")[str(width)]
    formed = original["trials"]["C3"]
    h, case = next(
        (name, v) for name, v in formed["continuation"].items() if int(name) != 12
    )
    x, y, z = case["stations"]
    motors = case["motors"]
    arms = iter(("C3", "blank", "direct"))

    def measure(opening, pairs, loc, register, words, clock, bids):
        from continuation import reserve, advance_reserved

        if next(arms) != "C3":
            return {}
        taps = [register(m)["doors"] for m in motors]

        def advance(bank, turns, ledger):
            before = [int(bank.debit[loc(m)]) for m in motors]
            bank.advance(limit=1)
            for j, (m, targets) in enumerate(zip(motors, taps, strict=True)):
                issued = int(bank.debit[loc(m)]) - before[j]
                if issued and turns[j] < TURNS:
                    assert issued == 3
                    turns[j] += 1
                    for v in targets:
                        k = loc(v)
                        assert bank.stock[k] > 0
                        ledger.append([m, v, *clock(bank, v)])
                        bank.stock[k] -= 1
                        bank.stock[bank.a.sink] += 1

        def price(cut, turns, members):
            watched = sorted(
                set(members).union(*(register(s)["doors"] for s in members))
            )
            result = {
                "prefix": words(opening, cut),
                "bids": bids(cut),
                "motor_turns": turns.copy(),
                "watched": watched,
            }
            trials = {}
            for buyer in (None, *members):
                funding = {} if buyer is None else {loc(buyer): 96}
                fork = reserve(cut, funding)
                advance_reserved(fork, funding, limit=0)
                counts = turns.copy()
                ledger = []
                while min(counts) < TURNS:
                    assert not fork.settled
                    advance(fork, counts, ledger)
                fork.advance()
                assert fork.settled and fork.remaining == cut.remaining
                trials["zero" if buyer is None else str(buyer)] = {
                    "book": words(cut, fork),
                    "retired": ledger,
                }
            result["arms"] = trials
            addresses = set(watched).union(
                *(map(int, row["book"]) for row in trials.values())
            )
            result["local"] = {
                str(v): [int(cut.hand[loc(v)]), *clock(cut, v)] for v in addresses
            }
            return result

        results = {}
        for experiment, starter, amount, replace in (
            ("flight", x, 1, None),
            ("one", x, 1, 1),
            ("six", x, 1, 6),
            ("XY", x, 6, None),
            ("YZ", y, 6, None),
        ):
            funds = {loc(m): 3 * TURNS + 1 - int(opening.stock[loc(m)]) for m in motors}
            budget = {**funds, loc(starter): amount + 1}
            if replace is not None:
                budget[loc(y)] = replace
            bank = reserve(opening, budget)
            advance_reserved(bank, funds, limit=0)
            counts = [0, 0, 0]
            ledger = []
            marks = {}
            launched = False
            last = {s: sum(clock(opening, s)) for s in (y, z)}
            while "YZ" not in marks and not (experiment == "XY" and "XY" in marks):
                assert not bank.settled
                advance(bank, counts, ledger)
                for s, payer, name in ((y, x, "XY"), (z, y, "YZ")):
                    section = bank.words(loc(s))
                    fresh = section[last[s] :]
                    last[s] = len(section)
                    if not launched or name in marks or (experiment == "YZ" and s == y):
                        continue
                    incoming = 3 + register(s)["incoming"].index(payer)
                    if not any(int(w) % 8 == incoming for w in fresh):
                        continue
                    marks[name] = price(bank, counts, (payer, s))
                    if name == "XY" and replace is not None:
                        assert (
                            all(int(w) % 8 >= 3 for w in fresh)
                            and bank.stock[loc(y)] > 0
                        )
                        bank.stock[loc(y)] -= 1
                        bank.stock[bank.a.sink] += 1
                        advance_reserved(bank, {loc(y): replace}, limit=0)
                if not launched and counts[case["stations"].index(starter)] >= 3:
                    advance_reserved(bank, {loc(starter): amount}, limit=0)
                    launched = True
            results[experiment] = marks
        return results

    panel = LAB["mount"](width, continuation=measure, pending_at_20=False)
    run = panel["trials"]["C3"]
    assert (
        formed["formation"] == run["formation"]
        and formed["opening_bids"] == run["opening_bids"]
    )
    return {"roster": panel["roster"], "experiments": run["continuation"]}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): series(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("All actual radar and replacement prices reproduced on both widths.")
