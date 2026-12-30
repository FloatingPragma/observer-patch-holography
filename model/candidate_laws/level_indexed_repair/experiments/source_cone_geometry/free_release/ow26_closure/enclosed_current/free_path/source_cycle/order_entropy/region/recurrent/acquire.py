"""Enroll four independently bought local door readings after each native payment."""

from dataclasses import replace
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "acquire.py"))


def measure(key, panel, cycle):
    seed, reverse = map(int, key.split("/"))
    bare = BASE["make_opening"](seed, bool(reverse), panel)
    sites = panel["sites"]
    cases = {}
    for setting in product(range(3), repeat=4):
        hand = bare.a.hand.copy()
        hand[sites] = setting
        bank = BASE["LAB"]["Settlement"](replace(bare.a, hand=hand)).advance()
        assert bank.settled and not bank.credit.any() and not bank.debit.any()
        name = "".join(map(str, setting))
        if cycle:
            shots = []
            for donor in (7, 7, 33, 33, 65, 65):
                bank, shot = BASE["pay"](bank, donor, sites)
                shots.append(shot)
            cases[name] = {
                "sequence": shots,
                "after": [BASE["pay"](bank, u, sites)[1] for u in sites],
            }
            continue
        steps = []
        for donor in sites:
            child, shot = BASE["pay"](bank, donor, sites)
            # This first payment is also this donor's opening-signature probe.
            children = [BASE["pay"](child, home, sites)[1] for home in sites]
            assert all(child.stock[home] == 1 for home in sites)
            steps.append({"payment": shot, "after": children})
        cases[name] = steps
    return cases


def main():
    old = json.loads(gzip.decompress((HERE.parents[2] / "books.json.gz").read_bytes()))
    cycle = "--cycle" in sys.argv[1:]
    data = {key: measure(key, panel, cycle) for key, panel in old.items()}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("cycles.json.gz" if cycle else "books.json.gz")
    if "--record" in sys.argv[1:]:
        with path.open("xb") as archive:
            archive.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"Replayed {path.name} across both seeds and inlet orders.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--cycle"],
        ["--cycle", "--record"],
    ):
        raise SystemExit(
            "Enable assertions. Optional --cycle and then --record to create a new archive."
        )
    main()
