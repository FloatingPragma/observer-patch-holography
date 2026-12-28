"""Make the same funded source and probe comparisons on fresh unrestricted native copies."""

import argparse
import gzip
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def exposures():
    yield 0, 0, 0
    for p in (26, 30):
        yield 0, 0, p
    for s in (22, 28):
        yield s, 2160, 0
        for dose in (1, 2161):
            for p in (0, 26, 30):
                yield s, dose, p


def acquire(seed):
    cold = Settlement(prepare(0, seed=seed, placement=1, stock=4)).advance()
    n = 38
    original = json.loads(
        gzip.decompress((HERE.parents[1] / f"books-{seed}.json.gz").read_bytes())
    )
    assert cold.settled and sum(cold.a.active) == n and (cold.stock[:n] == 1).all()
    assert original["neighbours"] == [
        [n if v == cold.a.sink else int(v) for v in row] for row in cold.near[:n]
    ]
    assert original["receivers"] == cold.priority[:n].tolist()
    assert original["initialHands"] == cold.hand[:n].tolist()
    assert original["openingCredits"] == cold.credit[:n].tolist()
    assert original["openingDebits"] == cold.debit[:n].tolist()
    books = {}
    for source, dose, probe in exposures():
        grant = {source: dose} if dose else {}
        if probe:
            grant[probe] = 1
        bank = reserve(cold, grant)
        advance_reserved(bank, grant)
        assert bank.settled and not bank.remaining and (bank.stock[:n] == 1).all()
        books[f"{source}/{dose}/{probe}"] = {
            "words": [
                bank.words(u)[cold.credit[u] + cold.debit[u] :].tobytes().hex()
                for u in range(n)
            ],
            "closingCredits": bank.credit[:n].tolist(),
            "closingDebits": bank.debit[:n].tolist(),
        }
    return books


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    for seed in (1879, 1901):
        raw = json.dumps(acquire(seed), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"books-{seed}.json.gz"
        if args.record:
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(f"Verified 17 funded or blank clearances on opening {seed}.")
