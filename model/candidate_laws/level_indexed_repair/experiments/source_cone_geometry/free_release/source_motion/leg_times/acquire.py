"""Buy three separate neighbour clocks and independent two-way probes on the flight mount."""

from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
LAB = run_path(str(M["SOURCE"] / "acquire.py"))
TURNS = 10


def series(width, cuts, *, flight_instrument=None):
    panel = M["load"](HERE.parent / "books.json.gz")[str(width)]
    arms = iter(("C3", "blank", "direct"))

    def lab(opening, pairs, loc, register, words, clock, bids):
        from continuation import advance_reserved, reserve

        arm = next(arms)
        src = panel["sources"]
        launchers = [
            int(x)
            for x in panel["arms"][arm]["shots"]
            if int(x) % 1_000_000 in (12, 788043)
        ]
        series = {}
        arm_cuts = cuts.setdefault(arm, {})
        for h in launchers:
            original = panel["arms"][arm]["shots"][str(h)]
            path = M["flight"](h, original["words"], panel["roster"])
            stations = path[:3]
            options = []
            for motors in product(*(register(u)["doors"] for u in stations)):
                if (
                    None in motors
                    or len(set(motors)) != 3
                    or set(motors) & set(stations + src)
                ):
                    continue
                taps = [register(m)["doors"] for m in motors]
                all_taps = set().union(*map(set, taps))
                if None in all_taps or all_taps.intersection(motors):
                    continue
                options.append(
                    (
                        len(all_taps.intersection(src)),
                        len(set(motors).intersection(path[3:])),
                        motors,
                    )
                )
            _, _, motors = min(options)
            programs = {"flight": (h, 1, None), "idle": (h, 0, None)}
            for label, u, v in (
                ("XY", stations[0], stations[1]),
                ("YX", stations[1], stations[0]),
                ("YZ", stations[1], stations[2]),
                ("ZY", stations[2], stations[1]),
            ):
                programs[label] = (u, 6, v)
            observer = None
            if flight_instrument is not None:
                observer = flight_instrument(
                    arm, h, stations, motors, opening, loc, register, words, clock, bids
                )
            sampled = set()
            data = {}
            home_cuts = arm_cuts.setdefault(str(h), {})
            for label, (caller, amount, target) in programs.items():
                funds = {
                    loc(m): 3 * TURNS + 1 - int(opening.stock[loc(m)]) for m in motors
                }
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
                            if (
                                observer
                                and label == "flight"
                                and s in stations[1:]
                                and s not in sampled
                            ):
                                previous = stations[stations.index(s) - 1]
                                if (
                                    op >= 3
                                    and register(s)["incoming"][op - 3] == previous
                                ):
                                    sampled.add(s)
                                    observer(s, bank, turns)
                            if target is not None and s == target:
                                if (
                                    op >= 3
                                    and register(s)["incoming"][op - 3] == caller
                                ):
                                    heard = True
                                if (
                                    heard
                                    and op < 3
                                    and register(s)["doors"][op] == caller
                                ):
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
            series[str(h)] = {"stations": stations, "motors": motors, "shots": data}
        return series

    return LAB["mount"](width, continuation=lab, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    cuts = {str(w): {} for w in (14, 18)}
    data = {str(w): series(w, cuts[str(w)]) for w in (14, 18)}
    for name, panel in (("books", data), ("cuts", cuts)):
        raw = json.dumps(panel, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
    print("Both bracketed and first-contact books reproduced.")
