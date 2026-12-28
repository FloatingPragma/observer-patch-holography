"""Acquire unrestricted grant-to-clearance books for the exchanged-source test."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def acquire(seed):
    cold = Settlement(prepare(0, seed=seed, placement=1, stock=4)).advance()
    n = 38
    assert cold.settled and sum(cold.a.active) == n and cold.a.active[:n].all()
    roster = [
        [n if int(v) == cold.a.sink else int(v) for v in row] for row in cold.near[:n]
    ]
    original = json.loads(
        gzip.decompress((HERE.parent / f"books-{seed}.json.gz").read_bytes())
    )
    assert (
        roster == original["neighbours"]
        and cold.priority[:n].tolist() == original["receivers"]
    )
    assert cold.hand[:n].tolist() == original["initialHands"]
    assert cold.credit[:n].tolist() == original["openingCredits"]
    assert cold.debit[:n].tolist() == original["openingDebits"]
    books = {}
    for source, dose in ((2, 6480), (3, 6480), (0, 1), (1, 1)):
        grant = {source: dose}
        bank = reserve(cold, grant)
        advance_reserved(bank, grant)
        assert bank.settled and not bank.remaining and (bank.stock[:n] == 1).all()
        books[f"{source}/{dose}"] = {
            "words": [
                bank.words(u)[cold.credit[u] + cold.debit[u] :].tobytes().hex()
                for u in range(n)
            ],
            "closingCredits": bank.credit[:n].tolist(),
            "closingDebits": bank.debit[:n].tolist(),
        }
    return books


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    for opening in (1879, 1901):
        raw = json.dumps(
            acquire(opening), sort_keys=True, separators=(",", ":")
        ).encode()
        path = HERE / f"books-{opening}.json.gz"
        if args.record:
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(f"Verified four fresh grant-to-clearance books on opening {opening}.")
