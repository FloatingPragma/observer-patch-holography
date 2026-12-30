"""Buy a work ruler on copies of the ordinary clocked free-flight receipts."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEGS = HERE.parents[1] / "leg_times"
LAB = run_path(str(LEGS / "acquire.py"))
M = LAB["M"]


def series(width):
    old = M["load"](LEGS / "books.json.gz")[str(width)]
    expected_cuts = M["load"](LEGS / "cuts.json.gz")[str(width)]
    straight = M["load"](HERE.parent / "books.json.gz")[str(width)]
    prices = {}

    def instrument(
        arm, h, stations, motors, opening, loc, register, words, clock, bids
    ):
        from continuation import advance_reserved, reserve

        unclocked = straight["trials"][arm]["continuation"][str(h)]
        members = unclocked["stations"]
        endpoints = [register(m)["doors"] for m in motors]
        assert all(None not in p for p in endpoints)
        watched = set(members)
        for s in members:
            watched.update(v for v in register(s)["doors"] if v is not None)
        prices.setdefault(arm, {})[str(h)] = {}

        def sample(s, cut, live_turns):
            self_turns = [live_turns[m] for m in motors]
            stage = str(1 + stations[1:].index(s))
            measured = {
                "prefix": words(opening, cut),
                "bids": bids(cut),
                "motor_turns": self_turns,
            }
            arms = {}
            for buyer in [None, *members]:
                grant = {} if buyer is None else {loc(buyer): 96}
                copy = reserve(cut, grant)
                advance_reserved(copy, grant, limit=0)
                turns = self_turns.copy()
                retired = []
                while min(turns) < LAB["TURNS"]:
                    assert not copy.settled
                    before = [int(copy.debit[loc(m)]) for m in motors]
                    copy.advance(limit=1)
                    for j, (m, dest) in enumerate(zip(motors, endpoints, strict=True)):
                        if (
                            int(copy.debit[loc(m)]) == before[j]
                            or turns[j] == LAB["TURNS"]
                        ):
                            continue
                        assert int(copy.debit[loc(m)]) - before[j] == 3
                        turns[j] += 1
                        for payee in dest:
                            v = loc(payee)
                            assert copy.stock[v] >= 1
                            retired.append([m, payee, *clock(copy, payee)])
                            copy.stock[v] -= 1
                            copy.stock[copy.a.sink] += 1
                copy.advance()
                assert copy.settled and copy.remaining == cut.remaining
                arms["zero" if buyer is None else str(buyer)] = {
                    "book": words(cut, copy),
                    "retired": retired,
                }
            measured["arms"] = arms
            addresses = watched.union(*(map(int, row["book"]) for row in arms.values()))
            measured["local"] = {
                str(v): [int(cut.hand[loc(v)]), *clock(cut, v)] for v in addresses
            }
            measured["watched"] = sorted(watched)
            prices[arm][str(h)][stage] = measured

        return sample

    cuts = {}
    updated = LAB["series"](width, cuts, flight_instrument=instrument)
    updated = json.loads(json.dumps(updated))
    assert cuts == expected_cuts
    # Buying on disposable copies adds the encountered addresses to the static
    # roster, while every old trial and calibration still reproduces exactly.
    assert {k: v for k, v in updated.items() if k != "roster"} == {
        k: v for k, v in old.items() if k != "roster"
    }
    assert all(updated["roster"][s] == r for s, r in old["roster"].items())
    return {"roster": updated["roster"], "prices": prices}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): series(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Every original mounted book and every disposable purchase reproduced on both widths."
    )
