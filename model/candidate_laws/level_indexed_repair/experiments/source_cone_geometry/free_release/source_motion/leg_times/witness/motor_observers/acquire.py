"""Acquire earlier and later radar launches with full journals from all three motor payers."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEGS = HERE.parents[1]
OLD = run_path(str(LEGS / "acquire.py"))
GET = OLD["M"]["load"]


def campaign(width):
    old = GET(LEGS / "books.json.gz")[str(width)]
    formed = old["trials"]["C3"]
    h, case = next((h, c) for h, c in formed["continuation"].items() if int(h) != 12)
    stations = case["stations"]
    motors = case["motors"]
    arms = iter(("C3", "blank", "direct"))

    def lab(opening, pairs, loc, register, words, clock, bids):
        from continuation import reserve, advance_reserved

        if next(arms) != "C3":
            return {}
        taps = [register(m)["doors"] for m in motors]
        out = {}
        for trigger in (2, 3, 4):
            branches = {}
            for label in ("XY", "YX", "YZ", "ZY", "flight", "idle"):
                if label == "idle" and trigger != 3:
                    continue
                echo = label not in ("idle", "flight")
                a, b = (
                    tuple(stations["XYZ".index(c)] for c in label)
                    if echo
                    else (stations[0], None)
                )
                target = stations[2] if label == "flight" else b
                amount = 6 if echo else int(label == "flight")
                funds = {loc(m): 31 - int(opening.stock[loc(m)]) for m in motors}
                bank = reserve(opening, {**funds, loc(a): amount + 1})
                advance_reserved(bank, funds, limit=0)
                turns = [0, 0, 0]
                ledger = []
                launched = False
                heard = False
                done = False
                stop = None
                cut = None
                at = sum(clock(opening, target)) if target else 0
                while not bank.settled:
                    before = [int(bank.debit[loc(m)]) for m in motors]
                    bank.advance(limit=1)
                    for j, (m, dest) in enumerate(zip(motors, taps, strict=True)):
                        issued = int(bank.debit[loc(m)]) - before[j]
                        if issued and turns[j] < 10:
                            assert issued == 3
                            turns[j] += 1
                            for v in dest:
                                assert bank.stock[loc(v)] > 0
                                ledger.append([m, v, *clock(bank, v)])
                                bank.stock[loc(v)] -= 1
                                bank.stock[bank.a.sink] += 1
                    if target is not None:
                        tape = bank.words(loc(target))
                        new = tape[at:]
                        at = len(tape)
                        if launched:
                            for w in new:
                                op = int(w) % 8
                                if op >= 3:
                                    if register(target)["incoming"][op - 3] == (
                                        a if echo else stations[1]
                                    ):
                                        heard = True
                                elif (
                                    echo
                                    and heard
                                    and register(target)["doors"][op] == a
                                ):
                                    done = True
                                if not echo and heard:
                                    done = True
                    if done and stop is None:
                        stop = turns.copy()
                        cut = {
                            "words": words(opening, bank),
                            "turns": turns.copy(),
                            "bids": bids(bank),
                        }
                    if stop is not None and all(
                        i > j for i, j in zip(turns, stop, strict=True)
                    ):
                        break
                    if not launched and turns[stations.index(a)] >= trigger:
                        if amount:
                            advance_reserved(bank, {loc(a): amount}, limit=0)
                        launched = True
                shot = {
                    "words": words(opening, bank),
                    "turns": turns,
                    "done": done,
                    "ledger": ledger,
                    "bids": bids(bank),
                }
                if trigger == 3:
                    assert shot == case["shots"][label]
                branches[label] = {"shot": shot, "cut": cut}
            out[str(trigger)] = branches
        return out

    panel = OLD["LAB"]["mount"](width, continuation=lab, pending_at_20=False)
    trial = panel["trials"]["C3"]
    assert (
        trial["formation"] == formed["formation"]
        and trial["opening_bids"] == formed["opening_bids"]
    )
    return {"roster": panel["roster"], "triggers": trial["continuation"]}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): campaign(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Original and held motor dates reproduced on both collars.")
