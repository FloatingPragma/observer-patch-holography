"""Run two independent complete-turn motors, retaining native issues and receipts."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PULSES = run_path(str(HERE.parent / "acquire.py"))["PULSES"]
SCIENCE = 5
TURNS = 11


def experiment(opening, pairs, loc, register, words, clock, bids, *, advance_turns):
    from continuation import advance_reserved, reserve

    h = next(u for u, _ in pairs if u % 1_000_000 == 788046)
    t, x, mh = register(h)["doors"]
    assert [u % 1_000_000 for u in (t, x, mh)] == [788043, 788045, 788041]

    def shot(r, mr, mode):
        motors = ([] if mode in ("bare", "remote") else [mh]) + (
            [] if mode in ("bare", "caller") else [mr]
        )
        taps = {m: register(m)["doors"] for m in motors}
        assert all(None not in vs and len(set(vs)) == 3 for vs in taps.values())
        assert all(not (set(motors) & set(vs)) for vs in taps.values())
        assert not (set(taps.get(mh, ())) & set(taps.get(mr, ())))
        power = {m: 3 * TURNS + 1 - int(opening.stock[loc(m)]) for m in motors}
        prior_remote = advance_turns if mode == "advance" else 0
        phase_grant = (
            3 * prior_remote + 1 - int(opening.stock[loc(mr)]) if prior_remote else 0
        )
        budget = {loc(m): v + (phase_grant if m == mr else 0) for m, v in power.items()}
        live = mode != "clock"
        # Keep the grant account open when the collectors retire motor deposits.
        # The unused reservation is never delivered and has no observer entry.
        budget[loc(h)] = (SCIENCE if live else 0) + 1
        bank = reserve(opening, budget)
        turns = dict.fromkeys(motors, 0)
        ledger = []

        def retire(m):
            turns[m] += 1
            for payee in taps[m]:
                i = loc(payee)
                stock = int(bank.stock[i])
                assert stock >= 1
                ledger.append(
                    (m, payee, *clock(bank, payee), stock, int(bank.stock[bank.a.sink]))
                )
                bank.stock[i] -= 1
                bank.stock[bank.a.sink] += 1

        if phase_grant:
            advance_reserved(bank, {loc(mr): phase_grant}, limit=0)
            while turns[mr] < prior_remote:
                before = bank.sent[loc(mr)].copy()
                bank.advance(limit=1)
                issued = (bank.sent[loc(mr)] - before).tolist()
                if any(issued):
                    assert issued == [1, 1, 1]
                    retire(mr)
            resident = int(opening.stock[loc(mr)])
            refund = int(bank.stock[loc(mr)]) - resident
            assert refund in (0, 1)
            bank.stock[loc(mr)] -= refund
            bank.stock[bank.a.sink] += refund
            bank.advance()
            assert bank.settled
        grant = {loc(m): power[m] for m in motors}
        if not motors and live:
            grant[loc(h)] = SCIENCE
        advance_reserved(bank, grant, limit=0)
        launched = not motors and live
        first_echo = None
        received = returned = False
        in_door = 3 + register(r)["incoming"].index(h)
        out_door = register(r)["doors"].index(h)
        while not bank.settled:
            before = {m: bank.sent[loc(m)].copy() for m in motors}
            cursor = sum(clock(bank, r))
            bank.advance(limit=1)
            for m in motors:
                issued = (bank.sent[loc(m)] - before[m]).tolist()
                prior_turns = prior_remote if m == mr else 0
                if any(issued) and turns[m] < TURNS + prior_turns:
                    assert issued == [1, 1, 1]
                    retire(m)
            if not launched and live and turns[motors[0]]:
                advance_reserved(bank, {loc(h): SCIENCE}, limit=0)
                launched = True
            for word in bank.words(loc(r))[cursor:]:
                op = int(word) % 8
                if op == in_door:
                    received = True
                if received and op == out_door:
                    returned = True
                    break
            if returned:
                if mode != "bracket":
                    break
                if first_echo is None:
                    first_echo = {
                        "words": words(opening, bank),
                        "ledger": list(ledger),
                        "bids": bids(bank),
                    }
                    at_reply = turns.copy()
                elif all(turns[m] > at_reply[m] for m in motors):
                    break
        result = {
            "motors": motors,
            "ledger": ledger,
            "words": words(opening, bank),
            "bids": bids(bank),
            "returned": returned,
            "opening": {
                str(u): clock(opening, u)
                for u in set([h, r, *motors] + [u for v in taps.values() for u in v])
            },
        }

        if mode == "bracket":
            assert first_echo is not None and all(
                turns[m] > at_reply[m] for m in motors
            )
            result["first_echo"] = first_echo
        return result

    series = {}
    for label, r in (("T", t), ("X", x)):
        off_axis = [u for u in register(r)["doors"] if u != h]
        for seat, mr in enumerate(off_axis):
            modes = (
                ("advance",)
                if advance_turns
                else ("bare", "caller", "remote", "both", "clock")
            )
            if advance_turns == -1:
                modes = ("bracket",)
            series[label + str(seat)] = {
                "r": r,
                "mr": mr,
                "shots": {m: shot(r, mr, m) for m in modes},
            }
    return {"h": h, "mh": mh, "series": series}


def acquire(width, advance_turns):
    def run(*args):
        return experiment(*args, advance_turns=advance_turns)

    return PULSES["SOURCE"]["mount"](width, continuation=run, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or not set(sys.argv[1:]) <= {
        "--record",
        "--phase",
        "--two",
        "--bracket",
    }:
        raise SystemExit(
            "Enable assertions. --phase checks the paid phase advance. --record creates a missing archive."
        )
    held = 2 if "--two" in sys.argv else int("--phase" in sys.argv)
    if "--bracket" in sys.argv:
        held = -1
    data = {str(w): acquire(w, held) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = (
        HERE
        / ("books.json.gz", "advance.json.gz", "two.json.gz", "bracket.json.gz")[held]
    )
    if "--record" in sys.argv:
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Native books reproduced.")
