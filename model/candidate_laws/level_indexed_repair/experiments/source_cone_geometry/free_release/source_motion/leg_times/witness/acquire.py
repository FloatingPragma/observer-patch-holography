"""Replace Y's received science deposit using its own reserved funds on an unchanged mount."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parents[1] / "read.py"))
LAB = run_path(str(M["SOURCE"] / "acquire.py"))
TURNS = 10


def campaign(width):
    old = M["load"](HERE.parent / "books.json.gz")[str(width)]
    arms = iter(("C3", "blank", "direct"))

    def lab(opening, pairs, loc, register, words, clock, bids):
        from continuation import advance_reserved, reserve

        arm = next(arms)
        h, case = next(
            (k, v)
            for k, v in old["trials"][arm]["continuation"].items()
            if int(k) != 12
        )
        stations = case["stations"]
        x, y, z = stations
        motors = case["motors"]
        data = {}
        for labname, grant in (
            ("flight", None),
            ("withhold", 0),
            ("one", 1),
            ("six", 6),
        ):
            money = {loc(m): 3 * TURNS + 1 - int(opening.stock[loc(m)]) for m in motors}
            budget = dict(money)
            budget[loc(x)] = 2
            budget[loc(y)] = grant or 0
            bank = reserve(opening, budget)
            advance_reserved(bank, money, limit=0)
            turns = dict.fromkeys(motors, 0)
            ledger = []
            cuts = {}
            last = {s: sum(clock(opening, s)) for s in stations}
            launched = False
            received = False
            admission = None
            stop = None

            def record():
                return {
                    "words": words(opening, bank),
                    "bids": bids(bank),
                    "turns": [turns[m] for m in motors],
                }

            while not bank.settled:
                before = {m: int(bank.debit[loc(m)]) for m in motors}
                bank.advance(limit=1)
                for m in motors:
                    issued = int(bank.debit[loc(m)]) - before[m]
                    if issued and turns[m] < TURNS:
                        assert issued == 3
                        turns[m] += 1
                        for v in register(m)["doors"]:
                            k = loc(v)
                            assert bank.stock[k] > 0
                            ledger.append([m, v, *clock(bank, v)])
                            bank.stock[k] -= 1
                            bank.stock[bank.a.sink] += 1
                for s in stations:
                    section = bank.words(loc(s))
                    fresh = section[last[s] :]
                    last[s] = len(section)
                    for byte in fresh:
                        if not launched:
                            continue
                        op = int(byte) % 8
                        source = register(s)["incoming"][op - 3] if op >= 3 else None
                        if s == y and source == x and not received:
                            assert not any(int(q) % 8 < 3 for q in fresh), (
                                "Y already issued during the funding cut"
                            )
                            received = True
                            cuts["receipt"] = record()
                            stock_before = int(bank.stock[loc(y)])
                            if grant is not None:
                                assert bank.stock[loc(y)] >= 1
                                bank.stock[loc(y)] -= 1
                                bank.stock[bank.a.sink] += 1
                                advance_reserved(bank, {loc(y): grant}, limit=0)
                            admission = {
                                "home": y,
                                "clock": clock(bank, y),
                                "retired": int(grant is not None),
                                "admitted": grant or 0,
                                "stock_before": stock_before,
                                "stock_after": int(bank.stock[loc(y)]),
                            }
                        if s == z and source == y and "outward" not in cuts:
                            cuts["outward"] = record()
                            if grant is None:
                                stop = turns.copy()
                        if (
                            s == y
                            and source == z
                            and "outward" in cuts
                            and "return" not in cuts
                        ):
                            cuts["return"] = record()
                            if stop is None:
                                stop = turns.copy()
                if stop is not None and all(turns[m] > stop[m] for m in motors):
                    break
                if not launched and turns[motors[0]] >= 3:
                    advance_reserved(bank, {loc(x): 1}, limit=0)
                    launched = True
            assert received and admission is not None
            data[labname] = {
                "admission": admission,
                "cuts": cuts,
                "shot": {**record(), "ledger": ledger},
            }
        return {h: {"stations": stations, "motors": motors, "observations": data}}

    return LAB["mount"](width, continuation=lab, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = {str(w): campaign(w) for w in (14, 18)}
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All four original-mount acquisitions reproduce on both collars.")
