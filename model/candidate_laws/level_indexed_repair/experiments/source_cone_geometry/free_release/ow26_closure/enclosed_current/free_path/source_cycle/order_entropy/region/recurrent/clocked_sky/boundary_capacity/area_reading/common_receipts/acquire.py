"""Collect ordinary centre purchases on the enrolled Level 2 four-home aperture."""

from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
PLAN = run_path(str(HERE / "forecast.py"))
BANK = run_path(str(HERE.parents[2] / "continuous/acquire.py"))


def acquire():
    panel = PLAN["census"]()[0]
    mounting = BANK["BASE"]
    engine = mounting["LAB"]
    bare = mounting["make_opening"](2026, True, panel)
    sites = panel["sites"]
    warm = BANK["F"]["WARM"]
    data = {"settings": {}, "controls": {}, "drives": {}}
    for setting in product(range(3), repeat=4):
        hands = bare.a.hand.copy()
        hands[sites] = setting
        bank = engine["Settlement"](replace(bare.a, hand=hands)).advance()
        payments = []
        for _ in range(6):
            bank, paid = mounting["pay"](bank, 0, sites)
            payments.append(paid["words"])
        next_doors = []
        for home in sites:
            _, test = mounting["pay"](bank, home, sites)
            next_doors.append(bytes.fromhex(test["words"][str(home)])[0])
        data["settings"]["".join(map(str, setting))] = [payments, next_doors]
    for seq in PLAN["forecast"]()["control"][0]:
        data["controls"]["/".join(map(str, seq))] = BANK["acquire"]([*warm, *seq, *([0]*6)])
    drive_plans = json.loads((HERE.parent / "forecast.json").read_text())["runs"]
    for name, plan in drive_plans.items():
        program = list(warm)
        for donor in plan["payers"]:
            program.extend((donor, 0, 0, 0, 0, 0, 0))
        data["drives"][name] = BANK["acquire"](program)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes new books.")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced the 81 mountings, matched controls and both continuously audited drives.")
