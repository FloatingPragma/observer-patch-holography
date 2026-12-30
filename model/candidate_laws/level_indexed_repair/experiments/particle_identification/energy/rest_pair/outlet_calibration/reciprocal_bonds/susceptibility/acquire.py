"""Admit both 4,032-grant sources on the same ledger before any worker pays."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
PARENT = run_path(str(HERE.parent / "read.py"))
CREW, BONDS, DOSE = (PARENT[k] for k in ("CREW", "BONDS", "DOSE"))


def panel(width, priority, reverse):
    origin, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    bank, inbound = LAB["restored"](origin, ids, "flight", "")
    assert not inbound
    for u in CREW:
        if bank.b.stock[ids[u]] == 0:
            bank.funds(u, 1)
        bank.funds(u, 3)
    warm = LAB["settle"](bank, reverse)
    start = LAB["survey"](bank)
    meter = LAB["METER"]
    arms = {}
    for signs in product("+-", repeat=2):
        fork = meter["Lab"](
            meter["clone"](bank.b, ids, space=38000, roster=LAB["ACTIVE"]), ids
        )
        before = LAB["current"](fork)
        admissions = []
        for bond, sign in zip(BONDS, signs, strict=True):
            u = bond[int(sign == "-")]
            fork.funds(u, DOSE)
            admissions.append([u, int(before[ids[u]]), DOSE])
        assert not fork.pages(before)
        paid = LAB["settle"](fork, reverse)
        arms["".join(signs)] = dict(
            admissions=admissions, paid=paid, final=LAB["survey"](fork)
        )
    return dict(warm=warm, start=start, arms=arms)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    runs = {}
    for width, priority, reverse in product((3, 5), (False, True), (False, True)):
        key = f"{width}/{int(priority)}/{int(reverse)}"
        runs[key] = panel(width, priority, reverse)
    raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("32 joint-drive books reproduced.")


if __name__ == "__main__":
    main()
