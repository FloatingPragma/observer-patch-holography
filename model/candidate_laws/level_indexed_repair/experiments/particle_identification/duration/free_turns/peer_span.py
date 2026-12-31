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
ARM = (0, 3)
PERMIT = (16, 29)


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
    grants, prefix, permit = [], {}, None
    for u, n in funds:
        if grants and trigger in ("short", "long", "first"):
            mark = {"short": (79, 52), "long": (46, 31), "first": (33, 52)}[trigger]
            prefix = wait_for(b, cut, mark, reverse)
        if trigger is not None and u == 16:
            event = ARM if trigger == "arm" else TRIGGERS[trigger]
            prefix = wait_for(b, cut, event, reverse)
        if trigger == "arm" and u == 3:
            permit = wait_for(b, cut, PERMIT, reverse)
        grants.append(Q["admit"](b, u, n))
    b.advance(reverse=reverse)
    assert b.settled and max(b.stock[:b.a.sink]) <= 1
    result = dict(paid=paid, actions=actions, grants=grants, prefix=prefix, books=Q["words"](b, cut))
    if permit is not None:
        result["permit"] = permit
    return result


def loop_mount(i, m):
    return ((27, 44), (69, 44), (44, 67), (94, 67), (98, 133),
            (67, 94 if i else 44), (96, 69 if m == 2 else 131))


def series(arm, n, ref):
    """First archive that used this pair on this route."""
    if arm == 67:
        if n <= 8 and ref <= 8:
            return "dial"
        if n == 9 or (n == 8 and ref == 9) or (n == 10 and ref >= 8):
            return "transfer"
    if arm == 69 and (n >= 8 or ref <= 8):
        return "source"
    return "listen"


def turns(n, ref, fresh):
    """Keep the original order of paid settings, including the eight replays."""
    left = ((35, 52), (110, {9: 83, 10: 147}.get(n, 79)),
            (52, {5: 33, 6: 35}.get(n, 79)), (79, 110 if n >= 8 else 52))
    tip = ((102, {8: 137, 9: 139}.get(ref, 73)),)
    right = ()
    if ref != 7:
        right = ((50, {5: 31, 6: 73}.get(ref, 77)), (73, 50 if ref == 6 else 102))
    if ref >= 8:
        right += ((137, 102), (104, 75))
    if ref == 9:
        right += ((139, 102),)
    far = ((83, 110),) if n >= 9 else ()
    if n == 10:
        far += ((147, 110),)
    return left + far + tip + right if fresh else tip + left + right + far


def separate():
    """Local launches only. The omitted input changes the intake at 73."""
    left, right = ((33, 1),), ((48, 1), (14, 1))
    for n in range(7, 11):
        first = ((33, 52),) + tuple(turn for turn in turns(n, 7, True) if turn[0] != 102)
        yield f"{n}/left", first, left, None
        for ref in (8, 9):
            second = ((48, 73), (14, 31), (31, 50), (50, 73), (73, 102),
                      (102, 137 if ref == 8 else 139), (137, 102), (139, 102))
            if n == 7:
                yield f"{ref}/right", second, right, None
            yield f"{n}/{ref}/both", first + second, left + right, None
            yield f"{n}/{ref}/omit", first + second, left + right[:1], None


def limits():
    """Two carriers from a common intake, then two from conditional purchases."""
    common = ((33, 52), (52, 79), (35, 18), (18, 7), (7, 16), (16, 7),
              (46, 31), (14, 29), (29, 16), (50, 73), (73, 50))
    fork = ((137, 176), (221, 176), (176, 137), (104, 75), (75, 54), (54, 33),
            (178, 139), (139, 106), (106, 77), (77, 100), (100, 71), (71, 46))
    for label, door in (("short", 14), ("long", 50)):
        route = common + ((31, door),)
        loop = ((79, 52),) if label == "short" else ((79, 110), (110, 83), (83, 110))
        yield label + "/fork", route + loop + fork, ((137, 1), (221, 1)), None
        funds = ((33, 1), (46, 1)) if label == "short" else ((46, 1), (33, 1))
        yield label + "/ordered", route + ((79, 52),), funds, label
        yield label + "/both", route + ((79, 52),), funds, None


def settings(stage):
    if stage == "first_mark":
        for name, mount, _, _ in limits():
            if name.endswith("/both"):
                yield name.split("/")[0], mount, ((33, 1), (46, 1)), "first"
        return
    if stage == "limit":
        yield from limits()
        return
    if stage == "separate":
        yield from separate()
        return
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
    elif stage in ("sign", "hold"):
        for n, ref in ((9, 7), (7, 9)):
            mount = base(27) + ((67, 44),) + turns(n, ref, True) + ((3, 10), (10, 23))
            if stage == "hold":
                mount += ((65, 40),)
            grants = ((12, 1), (46, 1), (16, 3))
            yield f"{n}/{ref}/control", mount, grants, "arm"
            yield f"{n}/{ref}/permit", mount, grants + ((3, 1),), "arm"
    elif stage == "bridge":
        sides = dict(turns(9, 9, True))
        sides.update({79: 108, 108: 79, 110: 79})
        mount = base(67) + ((67, 44),) + tuple(sides.items())
        yield from launches("108", mount, TRIGGERS)
    elif stage == "step":
        for n in (7, 8):
            mount = base(67) + ((67, 44),) + turns(n, 5, False) + ((14, 31),)
            yield from launches(f"{n}/4", mount, TRIGGERS)
    elif stage in ("dial", "transfer", "source", "listen", "gate"):
        if stage == "transfer":
            mount, grants, _ = choices("match")["long"]
            sides = {**dict(mount), 79: 110, 110: 79, 29: 48, 48: 29}
            yield "calibration", tuple(sides.items()), grants, None
        for arm in ((27,) if stage == "gate" else (67, 69, 27)):
            for n in range(5, 11):
                for ref in range(5, 10):
                    if stage != "gate" and series(arm, n, ref) != stage:
                        continue
                    mount = base(arm) + ((67, 44),) + turns(n, ref, stage in ("listen", "gate"))
                    if stage == "gate":
                        mount += ((96, 131), (131, 170), (170, 131))
                    label = f"{arm}/{n}/{ref}" if stage == "listen" else f"{n}/{ref}"
                    yield from launches(label, mount, TRIGGERS)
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
                                          "transfer", "route", "reserve", "warm", "source",
                                          "listen", "gate", "step", "sign", "hold", "separate",
                                          "bridge", "limit", "first_mark"))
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
