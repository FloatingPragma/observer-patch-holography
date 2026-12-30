"""Run a prepaid complete-turn motor on the third port of the gravity caller."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GRAVITY = run_path(str(HERE.parent / "read.py"))["GRAVITY"]
PULSES = run_path(str(GRAVITY / "acquire.py"))


def experiment(opening, pairs, loc, register, words, clock, bids):
    from continuation import advance_reserved, reserve

    h = next(u for u, v in pairs if u % 1_000_000 == 788046)
    t, x, m = register(h)["doors"]
    assert [u % 1_000_000 for u in (t, x, m)] == [788043, 788045, 788041]
    taps = register(m)["doors"]
    assert h in taps and not ({t, x} & set(taps))
    hi, mi = loc(h), loc(m)
    assert opening.stock[mi] == 0

    def shot(receiver, amount, power, live, retire=True):
        ri = loc(receiver)
        grants = {hi: 2 * amount, mi: power + 2}
        bank = reserve(opening, grants)
        # M starts vacant. Thirty-four grants buy eleven full turns on clock-only.
        if power:
            advance_reserved(bank, {mi: power + 1}, limit=0)
        else:
            advance_reserved(bank, {hi: amount}, limit=0)
        admitted = int(not power)
        if retire and live:
            assert amount
        ticks = 0
        ledger = []
        cuts = []
        previous = {}
        heard = False
        inc = 3 + register(receiver)["incoming"].index(h)
        out = register(receiver)["doors"].index(h)

        def record(why):
            nonlocal previous
            now = words(opening, bank)
            diff = {
                u: page[len(previous.get(u, "")) :]
                for u, page in now.items()
                if len(page) > len(previous.get(u, ""))
            }
            cuts.append({"why": why, "words": diff, "bids": bids(bank)})
            previous = now

        while not bank.settled:
            prev = bank.sent[mi].copy()
            cursor = sum(clock(bank, receiver))
            bank.advance(limit=1)
            added = (bank.sent[mi] - prev).tolist()
            if any(added) and ticks < power // 3:
                assert added == [1, 1, 1]
                ticks += 1
                for u in taps:
                    i = loc(u)
                    ledger.append(
                        [
                            u,
                            *clock(bank, u),
                            int(bank.stock[i]),
                            int(bank.stock[bank.a.sink]),
                        ]
                    )
                    if retire:
                        assert bank.stock[i] >= 1
                        bank.stock[i] -= 1
                        bank.stock[bank.a.sink] += 1
                if ticks == 1 and live:
                    record("trigger")
                    advance_reserved(bank, {hi: amount}, limit=0)
                    admitted = 1
            reply = False
            for raw in bank.words(ri)[cursor:]:
                op = int(raw) % 8
                if op == inc:
                    heard = True
                elif heard and op == out:
                    reply = True
                    break
            if live and admitted and reply:
                record("reply")
                if admitted == 2:
                    break
                advance_reserved(bank, {hi: amount}, limit=0)
                admitted = 2
                heard = False
        else:
            record("clear")
        return {"ledger": ledger, "cuts": cuts}

    trials = {}
    for name, u, n in (
        ("T3", t, 3),
        ("T4", t, 4),
        ("T5", t, 5),
        ("T6", t, 6),
        ("X3", x, 3),
        ("X4", x, 4),
        ("X5", x, 5),
        ("X6", x, 6),
        ("X8", x, 8),
    ):
        for tag, power, live, retire in (
            ("bare", 0, True, True),
            ("clock", 33, False, True),
            ("mixed", 33, True, True),
            ("exposed", 33, True, False),
            ("short", 9, True, True),
        ):
            if n < 6 and tag not in ("bare", "mixed"):
                continue
            trials[name + "/" + tag] = shot(u, n, power, live, retire)
    return {"h": h, "t": t, "x": x, "m": m, "taps": taps, "trials": trials}


def acquire():
    return {
        str(w): PULSES["SOURCE"]["mount"](
            w, continuation=experiment, pending_at_20=False
        )
        for w in (14, 18)
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Reproduced both gravity collars.")
