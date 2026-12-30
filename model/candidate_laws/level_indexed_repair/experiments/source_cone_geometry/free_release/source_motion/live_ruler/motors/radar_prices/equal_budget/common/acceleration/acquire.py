"""Continue the original three-motor flight to clearance without admitting another grant."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
MOTION = next(p for p in HERE.parents if p.name == "source_motion")
LEGS = MOTION / "leg_times"
LAB = run_path(str(LEGS / "acquire.py"))
load = LAB["M"]["load"]


def campaign(width):
    original = load(LEGS / "books.json.gz")[str(width)]
    first_cuts = load(LEGS / "cuts.json.gz")[str(width)]
    previous = load(MOTION / "live_ruler/motors/books.json.gz")[str(width)]
    flights = {}

    def instrument(
        arm, h, stations, motors, opening, loc, register, words, clock, bids
    ):
        from continuation import reserve, advance_reserved

        taps = [register(m)["doors"] for m in motors]
        x, _, z = stations

        def hear(where, cut, live_turns):
            if where != z:
                return
            original_shot = original["trials"][arm]["continuation"][str(h)]["shots"][
                "flight"
            ]
            initial_turns = [int(live_turns[m]) for m in motors]
            start_ledger = original_shot["ledger"][: 3 * sum(initial_turns)]
            assert [sum(item[0] == m for item in start_ledger) for m in motors] == [
                3 * n for n in initial_turns
            ]
            y = stations[1]
            shot = {
                "cut": words(opening, cut),
                "cut_bids": bids(cut),
                "cut_turns": initial_turns,
                "stations": stations,
                "motors": motors,
                "origin": clock(opening, x),
                "opening_bids": bids(opening),
            }
            for mode in ("original", "report", "extended"):
                funds = (
                    {loc(z): 3, loc(y): 3}
                    if mode == "report"
                    else {loc(motors[0]): 42}
                    if mode == "extended"
                    else {}
                )
                fork = reserve(cut, funds)
                rows, actions = [], []

                def action(site, funds, reason):
                    actions.append([site, funds, reason, *clock(fork, site)])
                    advance_reserved(fork, {loc(site): funds}, limit=0)

                if mode == "report":
                    assert not (fork.mask & 24).any()
                    fork.mask[loc(z)] |= 8
                    action(z, 3, "arrival at Z")
                turns = initial_turns.copy()
                limits = [24 if mode == "extended" and i == 0 else 10 for i in range(3)]
                ledger = start_ledger.copy()
                while not fork.settled:
                    before = [int(fork.debit[loc(m)]) for m in motors]
                    prev_x = clock(fork, x)[0]
                    y_start = sum(clock(fork, y))
                    fork.advance(limit=1)
                    for j, (m, peers) in enumerate(zip(motors, taps, strict=True)):
                        paid = int(fork.debit[loc(m)]) - before[j]
                        if not paid or turns[j] == limits[j]:
                            continue
                        assert paid == 3
                        turns[j] += 1
                        for peer in peers:
                            v = loc(peer)
                            assert fork.stock[v] >= 1
                            ledger.append([m, peer, *clock(fork, peer)])
                            fork.stock[v] -= 1
                            fork.stock[fork.a.sink] += 1
                        if mode == "extended" and j == 0 and turns[j] == 10:
                            action(m, 42, "tenth motor turn")
                    if mode == "report" and len(actions) == 1:
                        inlet = 3 + register(y)["incoming"].index(z)
                        if any(
                            int(w) % 8 == inlet and (int(w) // 8) & 8
                            for w in fork.words(loc(y))[y_start:]
                        ):
                            fork.mask[loc(y)] |= 16
                            action(y, 3, "direct marked receipt at Y")
                    if clock(fork, x)[0] > prev_x:
                        rows.append(
                            {
                                "previous_receipt": prev_x,
                                "last_clock": clock(fork, x),
                                "bids": bids(fork),
                                "source_clocks": [
                                    clock(fork, src) for src in original["sources"]
                                ],
                            }
                        )
                assert turns == limits and len(ledger) == 3 * sum(limits)
                assert fork.remaining == cut.remaining
                shot[mode] = {
                    "words": words(opening, fork),
                    "ledger": ledger,
                    "closing_bids": bids(fork),
                    "x_marks": rows,
                    "actions": actions,
                }
                if mode == "original":
                    zero = previous["prices"][arm][str(h)]["2"]
                    assert (
                        zero["prefix"] == shot["cut"]
                        and zero["bids"] == shot["cut_bids"]
                    )
                    assert zero["arms"]["zero"] == {
                        "book": words(cut, fork),
                        "retired": ledger[len(start_ledger) :],
                    }
            shot["opening_sources"] = [
                clock(opening, src) for src in original["sources"]
            ]
            flights.setdefault(arm, {})[str(h)] = shot

        return hear

    cuts = {}
    data = LAB["series"](width, cuts, flight_instrument=instrument)
    assert cuts == first_cuts
    assert json.loads(json.dumps(data["trials"])) == original["trials"]
    return {"roster": data["roster"], "sources": data["sources"], "flights": flights}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = {str(w): campaign(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "All six continuations and complete original archived programmes replayed on both widths."
    )
