"""Reverse the science direction on the two prepaid motor mounts."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FORWARD = run_path(str(HERE.parent / "acquire.py"))


def experiment(opening, pairs, loc, register, words, clock, bids):
    from continuation import reserve, advance_reserved

    h = next(u for u, _ in pairs if u % 1_000_000 == 788046)
    t, x, mh = register(h)["doors"]
    assert [v % 1_000_000 for v in (t, x, mh)] == [788043, 788045, 788041]

    def trial(r, mr, mode):
        motors = [] if mode == "bare" else [mh, mr]
        grant = {loc(m): 34 - int(opening.stock[loc(m)]) for m in motors}
        budget = dict(grant)
        live = mode != "clock"
        budget[loc(r)] = 1 + (
            5 if live else 0
        )  # one undelivered reserve keeps the external account open
        bank = reserve(opening, budget)
        if not motors:
            grant[loc(r)] = 5
        advance_reserved(bank, grant, limit=0)
        seen = sent = triggered = False
        in_h = 3 + register(h)["incoming"].index(r)
        out_h = register(h)["doors"].index(r)
        turns = dict.fromkeys(motors, 0)
        ledger = []
        first = None

        def snapshot():
            return {
                "motors": motors,
                "ledger": list(ledger),
                "words": words(opening, bank),
                "opening": {
                    str(u): clock(opening, u)
                    for u in {
                        h,
                        r,
                        *motors,
                        *(u for m in motors for u in register(m)["doors"]),
                    }
                },
                "returned": sent,
                "bids": bids(bank),
            }

        while not bank.settled:
            prev = {m: bank.sent[loc(m)].copy() for m in motors}
            i = sum(clock(bank, h))
            bank.advance(limit=1)
            for m in motors:
                served = (bank.sent[loc(m)] - prev[m]).tolist()
                if any(served) and turns[m] < 11:
                    assert served == [1, 1, 1]
                    turns[m] += 1
                    for u in register(m)["doors"]:
                        k = loc(u)
                        units = int(bank.stock[k])
                        assert units >= 1
                        ledger.append(
                            (m, u, *clock(bank, u), units, int(bank.stock[bank.a.sink]))
                        )
                        bank.stock[k] -= 1
                        bank.stock[bank.a.sink] += 1
            if live and motors and not triggered and turns[mr]:
                advance_reserved(bank, {loc(r): 5}, limit=0)
                triggered = True
            for w in bank.words(loc(h))[i:]:
                d = int(w) % 8
                if d == in_h:
                    seen = True
                if seen and d == out_h:
                    sent = True
            if sent:
                if first is None:
                    first = snapshot()
                    at_reply = turns.copy()
                    if not motors:
                        break
                elif all(turns[m] > at_reply[m] for m in motors):
                    break
        return {"first": first, "end": snapshot()}

    out = {}
    for name, r in (("T", t), ("X", x)):
        for seat, mr in enumerate(u for u in register(r)["doors"] if u != h):
            out[name + str(seat)] = {
                "r": r,
                "mr": mr,
                "shots": {tag: trial(r, mr, tag) for tag in ("bare", "both", "clock")},
            }
    return {"h": h, "mh": mh, "series": out}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = {
        str(w): FORWARD["PULSES"]["SOURCE"]["mount"](
            w, continuation=experiment, pending_at_20=False
        )
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as fh:
            fh.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both native reverse acquisitions verified.")
