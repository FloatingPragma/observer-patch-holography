"""Compare single and tripled equal-budget packets on the native ongoing Level 5 bank."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=HERE.parents[1])
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    source = args.source.resolve()
    readings = run_path(str(source / "phase_subdivision/read.py"))
    q, neighbours = readings["chart"]()
    aq = readings["neighbours"](neighbours, q)
    load = {h: c + aq[h] // 3 for h, c in q.items()}
    sys.path.insert(0, str(source.parents[3]))
    from engine import Settlement
    from opening import prepare
    from continuation import reserve, advance_reserved

    bank = Settlement(prepare(5, placement=1, seed=87491, stock=4)).advance()
    assert bank.settled and int(bank.debit.sum()) == 83561081
    assert (
        np.array_equal(bank.stock[:-1], bank.a.active[:-1])
        and (bank.mask[bank.a.active] == 31).all()
    )
    arms = {}
    for multiple in (1, 3):
        for label, lane in (("E", 0), ("O", 1)):
            admissions = {2 * h + lane: multiple * g for h, g in load.items() if g}
            budget = admissions.copy()
            budget[2330] = budget.get(2330, 0) + 1
            child = reserve(bank, budget)
            advance_reserved(child, admissions)
            assert child.settled and np.array_equal(child.stock[:-1], bank.stock[:-1])
            assert (bank.mask == child.mask).all() and child.stock[-1] - bank.stock[
                -1
            ] == sum(admissions.values())
            sends = child.sent - bank.sent
            issues = child.debit - bank.debit
            assert np.array_equal(sends.sum(axis=1), issues)
            assert issues.max() < 65536
            # Independent directional counts are retained via each book's cyclic
            # direction sequence, its starting hand and its total issue count.
            for k in range(3):
                expected = issues // 3 + ((k - bank.hand) % 3 < issues % 3)
                assert np.array_equal(expected, sends[:, k])
            hold, outgoing, incoming = (
                child.hand.copy(),
                child.debit.copy(),
                child.credit.copy(),
            )
            advance_reserved(child, [2330])
            assert child.settled
            books = {}
            for u in np.flatnonzero(child.debit + child.credit != outgoing + incoming):
                n = int(u)
                books[str(n)] = [
                    int(hold[n]),
                    int(outgoing[n]),
                    int(incoming[n]),
                    child.words(n)[outgoing[n] + incoming[n] :].tobytes().hex(),
                ]
            arm = {
                "debits_u16_le": issues[:-1].astype("<u2").tobytes().hex(),
                "probe": {
                    "issues": int((child.debit - outgoing).sum()),
                    "books": books,
                },
            }
            arms[f"{multiple}{label}"] = arm
            print(
                multiple,
                label,
                int(issues.sum()),
                "probe",
                arm["probe"]["issues"],
                "2330",
                books["2330"],
                flush=True,
            )
            del child
    data = json.dumps(arms, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data


if __name__ == "__main__":
    assert __debug__
    main()
