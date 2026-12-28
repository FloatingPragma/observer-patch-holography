"""Acquire independent blank, source, probe and joint exposures using ordinary native service."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[5]))
from cycle import (  # noqa: E402
    HELD,
    HISTORICAL,
    SOURCE,
    PROBE,
    forecast,
    same_residue,
    settings,
    witness_doses,
)
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def words(bank, n, cut=None):
    return [
        bank.words(u)[int(cut[u]) if cut is not None else 0 :].tobytes().hex()
        for u in range(n)
    ]


def acquire(seed, reversed_priority):
    opening = prepare(
        0, seed=seed, stock=4, placement=1, reverse_priority=reversed_priority
    )
    cold = Settlement(opening).advance()
    n = 38
    assert cold.settled and list(opening.active[:n]) == [True] * n
    assert sum(opening.active) == n and (cold.stock[:n] == 1).all()
    doors = [[n if v == opening.sink else int(v) for v in row] for row in cold.near[:n]]
    initial = cold.hand[:n].tolist()
    series, _, _ = forecast(doors, initial)
    conditions = settings(
        seed, witness_doses(doors, series), same_residue(doors, series)
    )
    cut = cold.debit + cold.credit
    record = dict(
        doors=doors,
        priority=cold.priority[:n].tolist(),
        preparedHands=opening.hand[:n].tolist(),
        cold=words(cold, n),
        coldCredits=cold.credit[:n].tolist(),
        coldDebits=cold.debit[:n].tolist(),
        exposures={},
    )
    for source, probe in conditions:
        grants = {u: dose for u, dose in ((SOURCE, source), (PROBE, probe)) if dose}
        bank = reserve(cold, grants)
        advance_reserved(bank, grants)
        assert bank.settled and not bank.remaining and (bank.stock[:n] == 1).all()
        record["exposures"][f"{source}/{probe}"] = dict(
            words=words(bank, n, cut),
            credits=bank.credit[:n].tolist(),
            debits=bank.debit[:n].tolist(),
        )
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    records = {}
    for seed in HISTORICAL + HELD:
        for reverse in (False, True):
            records[f"{seed}/{'reversed' if reverse else 'standard'}"] = acquire(
                seed, reverse
            )
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        f"{len(records)} opening/priority preparations, "
        f"{sum(len(b['exposures']) for b in records.values())} native clearances."
    )
