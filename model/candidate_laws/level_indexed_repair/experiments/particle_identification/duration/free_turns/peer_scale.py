"""Calibrate longer returns by moving both arms of a fork. Keep the work flight separate."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "peer_weight.py"))
LAB = W["LAB"]
LEFT = (79, 110, 83, 56, 114, 147, 188, 151, 184, 231, 145, 186, 108)
RIGHT = (50, 73, 48, 102, 137, 104, 75, 77)
CHILDREN = {52: (79,), 79: (110,), 110: (147, 83), 147: (184, 188),
            184: (145, 231), 145: (108, 186), 188: (151,), 83: (114, 56),
            31: (50,), 50: (77, 73), 73: (102, 48), 102: (137,),
            137: (104,), 104: (75,)}


def visit(home, selected):
    for v in CHILDREN.get(home, ()):
        if v in selected:
            yield v
            yield from visit(v, selected)
            yield home


def first_exits(*paths):
    doors = {}
    for path in paths:
        for u, v in zip(path, path[1:]):
            doors.setdefault(u, v)
    return tuple(doors.items())


def mount(n, j, s, memory=False):
    left = [176, 221, 176, 223, 180, 141, 112, 81, 54, 33, 52]
    left += [*visit(52, LEFT[:n]), 35, 18, 7, 16, 7]
    right = [178, 221, 178, 139, 106, 143, 174]
    right += [219, 264, 215] if s >= 3 or (memory and s == 1) else [135]
    right += [170, 131]
    if s >= 2:
        right += [168, 133, 98, 69]
    right += [96, 71]
    if s == 4 or (not memory and s == 1):
        right += [100, 71]
    right += [46, 31, *visit(31, RIGHT[:j]), 14, 29, 16]
    return first_exits(left, right)


def journeys(stage):
    if stage == "carrier":
        yield "work", LEFT
    else:
        for n in range(2, 13):
            yield f"full/{n}", LEFT[:n]
        for n in range(7, 14):
            yield f"cut/{n}", set(LEFT[:n]) - {56, 114}


def memory(bank, reverse, fix=False):
    """Match the earlier paid turns as well as the release histories."""
    original = {key: turns for key, turns, _, _ in LAB["limits"]()}
    for arm in ("short", "long"):
        for mode in ("fork", "ordered", "first"):
            if fix and (arm != "long" or mode == "fork"):
                continue
            settings = dict(original[arm + "/fork"])
            if fix:
                del settings[110], settings[83]
            settings.update({18: 9, 9: 18, 31: 50, 50: 31 if arm == "short" else 73,
                             73: 48, 48: 73})
            if mode == "fork":
                funds, trigger = ((137, 1), (221, 1)), None
            else:
                settings[79] = 52
                funds, trigger = ((33, 1), (46, 1)), "first"
                if mode == "ordered":
                    trigger = arm
                    if arm == "long":
                        funds = funds[::-1]
            yield arm + "/" + mode, LAB["run"](bank, reverse, tuple(settings.items()), funds, trigger)
    if fix:
        return
    for s in range(5):
        for j in (range(9) if s < 2 else (int(s == 4), 8)):
            n = 1 + j + s
            settings = dict(mount(n, j, s, memory=True))
            settings[56] = 83
            yield f"{n}/{j}/{s}", LAB["run"](bank, reverse, tuple(settings.items()), ((176, 1), (178, 1)))
    turns = first_exits([81, 54], [7, 16, 33, 52, *visit(52, LEFT), 35, 52], [18, 7])
    yield "work", W["flight"](bank, turns, reverse)


def acquire(stage):
    cases = {}
    for bank, reverse in W["S"]["openings"]():
        if stage in ("memory", "unturned"):
            for key, row in memory(bank, reverse, fix=stage == "unturned"):
                assert cases.setdefault(key, row) == row
            continue
        if stage != "scale":
            for label, chosen in journeys(stage):
                turns = first_exits([7, 16, 33, 52, *visit(52, chosen), 35, 52], [18, 7])
                row = W["flight"](bank, turns, reverse)
                assert cases.setdefault(label, row) == row
            continue
        tests = [(1+j+s, j, s) for s in range(5) for j in (range(9) if s < 2 else (0, 8))]
        for n, j, s in tests + [(13, 8, 3), (12, 8, 4)]:
            row = LAB["run"](bank, reverse, mount(n, j, s), ((176, 1), (178, 1)))
            assert cases.setdefault(f"{n}/{j}/{s}", row) == row
    seen = {u for row in cases.values() for k in ("paid", "books") for u in row[k]}
    for row in cases.values():
        for cut in row.get("cuts", {}).values():
            for arm in cut["arms"].values():
                seen.update(arm["price"]["books"])
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=bank.a.sink)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("scale", "carrier", "mix", "memory", "unturned"))
    parser.add_argument("--record", action="store_true", help="Create a missing archive.")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(acquire(args.stage), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"peer_{args.stage}.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service orders agree.", sha256(path.read_bytes()).hexdigest())
