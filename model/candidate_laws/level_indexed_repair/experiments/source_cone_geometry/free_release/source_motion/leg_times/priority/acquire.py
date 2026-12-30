"""Repeat the three-motor experiment with Z's two outer intake priorities interchanged."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[1] / "read.py"))
LAB = run_path(str(M["SOURCE"] / "acquire.py"))
TURNS = 10


def campaign(width):
    prior = M["load"](HERE.parent / "books.json.gz")[str(width)]
    arms = iter(("C3", "blank", "direct"))
    cuts = {}

    def lab(original, pairs, loc, old_register, words, clock, bids):
        from continuation import reserve, advance_reserved

        arm = next(arms)
        h, case = next(
            (int(k), v)
            for k, v in prior["trials"][arm]["continuation"].items()
            if int(k) != 12
        )
        stations = case["stations"]
        motors = case["motors"]
        z = stations[2]
        register_z = old_register(z)
        assert register_z["incoming"][:2] == [motors[2], stations[1]]
        opening = reserve(original, [])
        opening.priority = opening.priority.copy()
        opening.priority[loc(z)] = opening.priority[loc(z)][::-1].copy()
        opening.a = replace(opening.a, priority=opening.priority)

        def register(u):
            return (
                {**register_z, "incoming": register_z["incoming"][::-1]}
                if u == z
                else old_register(u)
            )

        arm_cuts = cuts.setdefault(arm, {})
        programs = {"flight": (h, 1, None), "idle": (h, 0, None)}
        for label, u, v in (
            ("XY", stations[0], stations[1]),
            ("YX", stations[1], stations[0]),
            ("YZ", stations[1], stations[2]),
            ("ZY", stations[2], stations[1]),
        ):
            programs[label] = (u, 6, v)
        data = {}
        home_cuts = arm_cuts.setdefault(str(h), {})
        for label, (caller, amount, target) in programs.items():
            funds = {loc(m): 3 * TURNS + 1 - int(opening.stock[loc(m)]) for m in motors}
            reserve_funds = dict(funds)
            reserve_funds[loc(caller)] = 1 + amount
            bank = reserve(opening, reserve_funds)
            advance_reserved(bank, funds, limit=0)
            turns = dict.fromkeys(motors, 0)
            ledger = []
            launched = False
            done = False
            close = None
            taps = [register(m)["doors"] for m in motors]
            cursor = {s: sum(clock(opening, s)) for s in stations}
            caller_motor = motors[stations.index(caller)]
            heard = False
            while not bank.settled:
                before = {m: int(bank.debit[loc(m)]) for m in motors}
                bank.advance(limit=1)
                for m, paid in zip(motors, taps, strict=True):
                    issued = int(bank.debit[loc(m)]) - before[m]
                    if issued and turns[m] < TURNS:
                        assert issued == 3
                        turns[m] += 1
                        for v in paid:
                            k = loc(v)
                            assert bank.stock[k] > 0
                            ledger.append([m, v, *clock(bank, v)])
                            bank.stock[k] -= 1
                            bank.stock[bank.a.sink] += 1
                for s in stations:
                    stream = bank.words(loc(s))
                    for w in stream[cursor[s] :]:
                        op = int(w) % 8
                        if not launched:
                            continue
                        if target is not None and s == target:
                            if op >= 3 and register(s)["incoming"][op - 3] == caller:
                                heard = True
                            if heard and op < 3 and register(s)["doors"][op] == caller:
                                done = True
                        if (
                            label == "flight"
                            and s == stations[2]
                            and op >= 3
                            and register(s)["incoming"][op - 3] == stations[1]
                        ):
                            done = True
                    cursor[s] = len(stream)
                if done and close is None:
                    close = turns.copy()
                    home_cuts[label] = {
                        "words": words(opening, bank),
                        "bids": bids(bank),
                        "turns": [turns[m] for m in motors],
                    }
                if close is not None and all(turns[m] > close[m] for m in motors):
                    break
                if not launched and turns[caller_motor] >= 3:
                    if amount:
                        advance_reserved(bank, {loc(caller): amount}, limit=0)
                    launched = True
            data[label] = {
                "words": words(opening, bank),
                "done": done,
                "turns": [turns[m] for m in motors],
                "ledger": ledger,
                "bids": bids(bank),
            }
        return {str(h): {"stations": stations, "motors": motors, "shots": data}}

    panel = LAB["mount"](width, continuation=lab, pending_at_20=False)
    return {"panel": panel, "cuts": cuts}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    batch = {str(w): campaign(w) for w in (14, 18)}
    raw = json.dumps(batch, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both outer-priority mounts, source controls and radar books reproduced.")
