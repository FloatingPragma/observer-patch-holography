"""Measure three local task thresholds after zero, one, or two received pulses."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from cadence import prepare, peers, words, reserve, advance_reserved  # noqa: E402


def measure(collar, delay, dose, direct):
    bank, loc = prepare(
        collar, delay, False, dose == 2 and not direct, dose > 0 and not direct, True
    )
    bank.advance()
    if direct and dose:
        bank = reserve(bank, {loc(160): dose})
        advance_reserved(bank, {loc(160): dose})
    assert bank.settled
    before = words(bank)
    closed = []
    for challenge in (0, 1, 2):
        child = reserve(bank, {loc(160): challenge, loc(185): 1})
        advance_reserved(child, {loc(160): challenge}, limit=0)
        while not child.settled and not child.credit[loc(162)]:
            child.advance(limit=1)
        assert not child.debit[loc(185)]
        advance_reserved(child, {loc(185): 1}, limit=1)
        if not child.debit[loc(185)]:
            child.advance(limit=1)
        assert child.debit[loc(185)] == 1
        closed.append(words(child))
    return dict(before=before, closed=closed)


def acquire(collar):
    result = {}
    for delay in (8, 20):
        for mode in ("source", "standard"):
            for dose in range(3):
                result[f"{delay}/{mode}/{dose}"] = measure(
                    collar, delay, dose, mode == "standard"
                )
    sites = set()
    for case in result.values():
        for tape in [case["before"], *case["closed"]]:
            sites.update(tape)
    return dict(cases=result, rosters={u: peers(int(u)) for u in sorted(sites)})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    native = acquire(15)
    assert native == acquire(16)
    data = json.dumps(native, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if opts.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("36 challenges match on both Level 202 collars.")
