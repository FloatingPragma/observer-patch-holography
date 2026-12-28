"""Run consecutive blinded source programs on one live bank per preparation."""

import argparse
import gzip
import json
from pathlib import Path
from random import Random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from meter import PROBE, inventory, radius, reports, support  # noqa: E402

sys.path.insert(0, str(HERE.parents[6]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def books(bank, cut):
    return [bank.words(u)[int(cut[u]) :].tobytes().hex() for u in range(38)]


def funded(bank, grants):
    cut = bank.debit + bank.credit
    if grants:
        bank = reserve(bank, grants)
        advance_reserved(bank, grants)
    assert bank.settled and (bank.stock[:38] == 1).all()
    return bank, books(bank, cut)


def acquire(seed, reverse, all_sites):
    opening = prepare(0, seed=seed, placement=1, stock=4, reverse_priority=reverse)
    bank = Settlement(opening).advance()
    n = 38
    assert sum(opening.active) == n and all(opening.active[:n])
    assert bank.settled and (bank.stock[:n] == 1).all()
    doors = [[n if v == opening.sink else int(v) for v in row] for row in bank.near[:n]]
    _, _, offsets = inventory(doors)
    reporters = set(range(n)) if all_sites else support(offsets)
    distance = radius(doors, reporters)
    public = dict(doors=doors, priority=bank.priority[:n].tolist(), trials=[])
    sealed = dict(
        opening=books(bank, [0] * n), preparedHands=opening.hand[:n].tolist(), trials=[]
    )

    def fund(grants):
        nonlocal bank
        bank, tape = funded(bank, grants)
        return tape

    def scan():
        flights, seen = [], set()
        while seen != reporters:
            assert len(flights) < 3**distance
            tape = fund({PROBE: 1})
            flights.append(tape)
            seen.update(reports([tape], reporters, first=True))
        return flights

    menu = [
        {},
        {22: 1},
        {28: 1},
        {22: 1, 28: 1},
        {22: 2, 28: 1},
        {22: 1, 28: 2},
        {22: 3},
        {0: 2, 11: 3, 26: 1, 30: 2},
        {11: 1, 22: 2, 26: 3, 28: 4, 30: 5},
    ]
    if all_sites:
        menu.append({28: 2})
    Random(seed).shuffle(menu)
    for grants in menu:
        before = scan()
        hidden = fund(grants)
        after = scan()
        public["trials"].append(dict(before=before, after=after))
        sealed["trials"].append(dict(grants=grants, source=hidden))
    return public, sealed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    for prefix in ("support-", ""):
        meter_inputs, key = {}, {}
        for seed in (6200, 6251):
            for reverse in (False, True):
                trial = f"{seed}/{'reversed' if reverse else 'standard'}"
                meter_inputs[trial], key[trial] = acquire(seed, reverse, not prefix)
        for name, data in (("books.json.gz", meter_inputs), ("sealed.json.gz", key)):
            raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            path = HERE / (prefix + name)
            if args.record and not path.exists():
                with path.open("xb") as f:
                    f.write(gzip.compress(raw, mtime=0))
            assert gzip.decompress(path.read_bytes()) == raw
    print("36 support-only and 40 all-site native comparisons.")
