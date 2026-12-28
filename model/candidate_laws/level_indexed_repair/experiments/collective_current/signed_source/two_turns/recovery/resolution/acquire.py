"""Read one three-catcher experiment through a paid delimiter at the common meter."""

import argparse
from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import recover as apparatus

turns = apparatus.turns
M = apparatus.METER
CLOSE = apparatus.PAYEE
LEFT, RIGHT, DIVERT = apparatus.CATCH
ORDER = (LEFT, DIVERT, RIGHT)
read_books = runpy.run_path(str(HERE.parents[1] / "read.py"))["read_books"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def assay(bank, ids, roster, mode):
    control = None
    if mode in ("echo", "lateEcho"):
        pulses = (
            [apparatus.CATCH]
            if mode == "echo"
            else [(u,) for u in (LEFT, RIGHT, DIVERT)]
        )
        if mode == "echo":
            _, control = turns.stage(bank, ids, apparatus.CATCH, roster)
        bank, empty = turns.stage(bank, ids, [], roster)
        assert not empty and not (bank.mask[ids[M]] & 2)
        bank.mask[ids[M]] |= 2
    elif mode == "ordered":
        pulses = [(u,) for u in ORDER]
    elif mode == "otherOrder":
        pulses = [(u,) for u in (LEFT, RIGHT, DIVERT)]
    else:
        assert mode == "simultaneous"
        pulses = [apparatus.CATCH, *((M,) for _ in range(4))]
    records = []
    for pulse in pulses:
        bank, steps = turns.stage(bank, ids, pulse, roster)
        records.append(steps)
    # The meter never needs a laboratory stage counter. This paid and tagged
    # contact closes its reading regardless of the route of the earlier inputs.
    assert not (bank.mask[ids[CLOSE]] & 1)
    bank.mask[ids[CLOSE]] |= 1
    _, close = turns.stage(bank, ids, [CLOSE] * 3, roster)
    result = dict(challenges=records, close=close)
    if control is not None:
        result["silent"] = control
    return result


def occupations(source, roster):
    balance = Counter(
        u for step in apparatus.grants(source["mode"], source["source"]) for u in step
    )
    for words in source["science"]:
        _, sums = read_books(words, roster)
        for (u, v, tag), n in sums.items():
            assert tag == 0
            balance[u] -= n
            balance[v] += n
    assert all(n == 0 or (n == 1 and u in apparatus.CATCH) for u, n in balance.items())
    return {u for u, n in balance.items() if n}


def acquire(width, group):
    original = load(HERE.parents[1] / "side_contact/books.json.gz")
    openings, settings = {}, {}
    rows = []
    rosters = [{}, {}]
    for i, row in enumerate(original["exposures"]):
        p, c, r = row["priority"], row["contact"], row["right"]
        x, y = row["bystanders"]
        standard = row["mode"] == "blank" and (c, r, x, y) == (0, 0, 0, 0)
        if group == "calibration" and not (standard and p == 0):
            continue
        if group == "late" and not standard:
            continue
        if (p, c) not in openings:
            openings[p, c] = apparatus.opening(width, p, c, original["reporters"])
        base, ids = openings[p, c]
        roster = rosters[p]
        if (p, c, r, x, y) not in settings:
            funding = (
                turns.ARMS[0][1],
                turns.FORKS[1] if r else turns.TASKS[0],
                turns.PAYERS[0][x],
                turns.PAYERS[1][y],
            )
            ready, setup = turns.stage(base, ids, funding, roster)
            assert setup == row["setup"]
            settings[p, c, r, x, y] = ready
        ready = settings[p, c, r, x, y]
        if standard and (group in ("calibration", "echo", "late") or p == 1):
            for n in range(4):
                for subset in combinations(apparatus.CATCH, n):
                    prepared, words = turns.stage(ready, ids, subset, roster)
                    assert not words
                    instruments = {"echo": ("echo",), "late": ("lateEcho",)}.get(
                        group, ("ordered", "otherOrder", "simultaneous")
                    )
                    for instrument in instruments:
                        rows.append(
                            dict(
                                priority=p,
                                standard=list(subset),
                                instrument=instrument,
                                **assay(prepared, ids, roster, instrument),
                            )
                        )
        if group in ("calibration", "late"):
            continue
        bank = ready
        for funding, prior in zip(
            apparatus.grants(row["mode"], row["source"]), row["science"], strict=True
        ):
            bank, paid = turns.stage(bank, ids, funding, roster)
            assert paid == prior
        instrument = "echo" if group == "echo" else "ordered"
        rows.append(
            dict(priority=p, trial=i, extra=[], **assay(bank, ids, roster, instrument))
        )
        # Register both a physical third flight and its matched no-extra case.
        if row["mode"] == "joint":
            occupied = occupations(row, original["rosters"][p])
            (missing,) = set(apparatus.CATCH) - occupied
            # Existing left and right closing stations each pay their enrolled
            # catcher. Use a direct standard at the diversion, which is vacant
            # when the two inputs were captured on the open guide.
            donor = {LEFT: turns.CLOSERS[0], RIGHT: turns.CLOSERS[1], DIVERT: DIVERT}[
                missing
            ]
            prepared, extra = turns.stage(bank, ids, [donor], roster)
            rows.append(
                dict(
                    priority=p,
                    trial=i,
                    extra=[donor],
                    extraWords=extra,
                    **assay(prepared, ids, roster, instrument),
                )
            )
    return dict(rosters=rosters, rows=rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=("calibration", "held", "echo", "late"))
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    evidence = acquire(7, args.group)
    assert evidence == acquire(10, args.group)
    raw = json.dumps(evidence, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"{args.group}.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(args.group, len(evidence["rows"]), "acquisitions agree at both collars")
