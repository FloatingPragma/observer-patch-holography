"""Acquire the calibrated peer brackets on the reference service."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import gzip
import json
import argparse

import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))
Q = S["Q"]
TRIGGERS = {"early": (0, 7), "late": (5, 12)}


def wait_for(b, start, pair, reverse):
    payer, home = pair
    receipt = 3 + b.priority[home].tolist().index(payer)
    while receipt not in b.words(home)[start[home]:]:
        assert not b.settled
        b.advance(limit=1, reverse=reverse)
    return Q["words"](b, start)


def run(bank, reverse, mount, funds, trigger=None):
    # The unspent page at 12 keeps space for the parked deliveries.
    reserve = {u: 2 for u, _ in mount}
    reserve[12] = reserve.get(12, 0) + 1
    for u, n in funds:
        reserve[u] = reserve.get(u, 0) + n
    b = Q["reserve"](bank, reserve)
    paid, actions = S["turn"](b, mount)
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:b.a.sink])
    cut = b.credit + b.debit
    grants, prefix = [], {}
    for u, n in funds:
        if trigger is not None and u == 16:
            prefix = wait_for(b, cut, TRIGGERS[trigger], reverse)
        grants.append(Q["admit"](b, u, n))
    b.advance(reverse=reverse)
    assert b.settled and max(b.stock[:b.a.sink]) <= 1
    return dict(paid=paid, actions=actions, grants=grants, prefix=prefix, books=Q["words"](b, cut))


def loop_mount(i, m):
    return ((27, 44), (69, 44), (44, 67), (94, 67), (98, 133),
            (67, 94 if i else 44), (96, 69 if m == 2 else 131))


def settings(stage):
    if stage == "loop":
        for i in (0, 1):
            for m in (2, 3):
                yield f"{i}/{m}", loop_mount(i, m), ((27, 1), (69, m)), None
        return
    if stage == "repeat":
        mount = tuple(item for item in loop_mount(1, 2) if item[0] not in (67, 94))
        mount += ((67, 42), (94, 129), (42, 65), (129, 166))
        yield "44", mount, ((27, 1), (69, 2), (67, 1), (94, 1)), None
        for arm in (29, 31):
            for buyer in (29, 31):
                mount = ((27, 46), (71, 46), (46, 71), (100, 71), (12, 25), (44, 67),
                         (96, 131), (50, 77), (31, 14 if buyer == 31 else 46), (29, 14), (14, arm))
                yield f"{arm}/{buyer}", mount, ((27, 3), (71, 2), (buyer, 1)), None
        return

    def base(aim):
        return ((12, 27), (46, 27), (69, 44), (44, aim))

    def launches(label, mount, triggers):
        for when in triggers:
            funds = ((12, 1), (46, 1)) + (((16, 3),) if when != "off" else ())
            yield f"{label}/{when}", mount, funds, when if when in TRIGGERS else None

    if stage == "match":
        common = ((54, 33), (16, 33), (33, 52), (35, 52), (79, 52), (29, 16),
                  (7, 0), (0, 3), (3, 8))
        yield "short", common + ((52, 35),), ((54, 1), (16, 2)), None
        yield "long", common + ((52, 79),), ((54, 1), (16, 1), (7, 1)), None
    elif stage == "seven":
        common = base(67) + ((27, 12), (67, 44), (0, 3), (3, 8), (42, 65), (65, 92))
        yield "direct", common + ((5, 12), (25, 12)), ((12, 1), (46, 1)), None
        yield "later", common + ((5, 0), (25, 42)), ((12, 1), (46, 1), (5, 1), (25, 1)), None
        for i in (0, 1):
            mount = base(67) + ((67, 94 if i else 44), (94, 67), (52, 79), (35, 52), (79, 52))
            yield from launches(i, mount, TRIGGERS)
    elif stage == "span":
        for aim in (27, 69, 67):
            yield from launches(aim, base(aim), ("off", "opening", "early", "late"))
    elif stage == "listen":
        # Complete the two menus, then change the source on the full grid.
        old = choices("dial") | choices("transfer")
        recent = choices("source")
        for arm, prior in ((67, old), (69, recent), (27, {})):
            for n in range(5, 11):
                for ref in range(5, 10):
                    if f"{n}/{ref}/early" in prior:
                        continue
                    mount, _, _ = recent[f"{n}/8/early"]
                    other, _, _ = recent[f"9/{ref}/early"]
                    sides = {u: v for u, v in mount if u not in (50, 73, 102, 137, 139, 104)}
                    sides.update((u, v) for u, v in other if u in (50, 73, 102, 137, 139, 104))
                    sides[44] = arm
                    yield from launches(f"{arm}/{n}/{ref}", tuple(sides.items()), TRIGGERS)
    elif stage == "source":
        menu = choices("dial")
        menu.update(choices("transfer"))
        del menu["calibration"]
        for ref in (5, 6, 7):
            for when in TRIGGERS:
                mount, funds, trigger = menu[f"9/{ref}/{when}"]
                longer = {**dict(mount), 110: 147, 147: 110}
                menu[f"10/{ref}/{when}"] = tuple(longer.items()), funds, trigger
        for key, (mount, funds, trigger) in menu.items():
            sides = {**dict(mount), 44: 69}
            yield key, tuple(sides.items()), funds, trigger
    elif stage == "warm":
        mount, grants, _ = choices("route")["warm"]
        eight = {**dict(mount), 0: 5, 5: 12, 12: 25, 25: 10}
        nine = {**dict(mount), 0: 3, 5: 14, 14: 31, 110: 83, 83: 110}
        yield "eight", tuple(eight.items()), grants + ((0, 1),), None
        yield "nine", tuple(nine.items()), grants + ((0, 1), (5, 1)), None
    elif stage == "route":
        mount, grants, _ = choices("match")["long"]
        common = dict(mount)
        common.update({79: 110, 110: 79, 0: 7})
        yield "eight", tuple(common.items()), grants[:2], None
        warm = {**common, 7: 18, 18: 9, 9: 20}
        yield "warm", tuple(warm.items()), grants, None
        nine = {**common, 7: 18, 18: 7, 110: 83, 83: 110}
        yield "nine", tuple(nine.items()), grants[:2], None
    elif stage == "transfer":
        # Extend both branches of the separate comparison at 33.
        mount, grants, _ = choices("match")["long"]
        sides = dict(mount)
        sides.update({79: 110, 110: 79, 29: 48, 48: 29})
        yield "calibration", tuple(sides.items()), grants, None
        original = choices("dial")
        for n, refs in ((8, (9,)), (9, range(5, 10)), (10, (8, 9))):
            for ref in refs:
                mount, _, _ = original[f"8/{min(ref, 8)}/early"]
                sides = dict(mount)
                if ref == 9:
                    sides.update({102: 139, 139: 102})
                if n >= 9:
                    sides.update({110: 83, 83: 110})
                if n == 10:
                    sides.update({110: 147, 147: 110})
                yield from launches(f"{n}/{ref}", tuple(sides.items()), TRIGGERS)
    elif stage == "dial":
        for label, mount, grants, trigger in settings("race"):
            n, when = label.split("/")
            for ref in range(5, 9):
                turns = ((50, 31 if ref == 5 else 73 if ref == 6 else 77),
                         (73, 50 if ref == 6 else 102), (102, 137 if ref == 8 else 73))
                if ref == 8:
                    turns += ((137, 102), (104, 75))
                # Set each door once. Keep the original setup for the replay.
                sides = dict(mount)
                if ref != 7:
                    sides.update(turns)
                yield f"{n}/{ref}/{when}", tuple(sides.items()), grants, trigger
    elif stage == "race":
        for n, (a, b) in enumerate(((33, 52), (35, 52), (79, 52), (79, 110)), 5):
            mount = base(67) + ((67, 44), (102, 73), (35, 52), (110, 79), (52, a), (79, b))
            yield from launches(n, mount, TRIGGERS)
    else:
        assert stage in ("first", "change")
        for i in (0, 1):
            for j in (0, 1):
                mount = base(67) + ((67, 94 if i else 44), (94, 67), (52, 35 if j else 33), (35, 52))
                if stage == "change":
                    yield from launches(f"{i}/{j}", mount, TRIGGERS)
                elif i == j:
                    for u in (27, 44, 16, 33):
                        yield f"{i}/{u}", mount, ((u, 97),), None


def choices(stage):
    return {key: (mount, funds, when) for key, mount, funds, when in settings(stage)}


def acquire(stage):
    cases = {}
    for bank, reverse in S["openings"]():
        for name, mount, funds, trigger in settings(stage):
            case = run(bank, reverse, mount, funds, trigger)
            assert cases.setdefault(name, case) == case
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("span", "unit", "change", "extra", "race",
                                          "first", "loop", "repeat", "seven", "match", "dial",
                                          "transfer", "route", "reserve", "warm", "source", "listen"))
    parser.add_argument("--record", action="store_true", help="Create a missing comparison archive.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    buyers = {"unit": (7, 16, 18, 0, 29, 33, 52, 54), "extra": (44, 67, 94, 35, 25, 42),
              "reserve": (48, 79, 110, 83)}
    if args.stage in buyers:
        collect = run_path(str(HERE / "payer_pulses.py"))["collect"]
        data = collect(buyers[args.stage])
    else:
        data = acquire(args.stage)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"peer_{args.stage}.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
