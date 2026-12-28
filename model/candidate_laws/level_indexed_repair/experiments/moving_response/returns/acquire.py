"""Acquire the preselected one-unit continuations with ordinary service."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PROBE = LAW / "experiments/local_service/screening/neutral_field/probe/fixed_sites"
native = runpy.run_path(str(PROBE / "blind_meter/acquire.py"))
SEEDS = (6260, 6261, 6262, 6263)


def acquire(seed, reverse):
    opening = native["prepare"](
        0, seed=seed, placement=1, stock=4, reverse_priority=reverse
    )
    cold = native["Settlement"](opening).advance()
    assert cold.settled and sum(opening.active) == 38 and all(opening.active[:38])
    assert (cold.stock[:38] == 1).all()
    doors = [
        [38 if v == opening.sink else int(v) for v in row] for row in cold.near[:38]
    ]
    flights = []
    for donor in range(38):
        _, words = native["funded"](cold, {donor: 1})
        flights.append(words)
    return dict(
        doors=doors,
        intake=cold.priority[:38].tolist(),
        cold=native["books"](cold, [0] * 38),
        openingHands=opening.hand[:38].tolist(),
        flights=flights,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    banks = {
        f"{seed}/{'reversed' if reverse else 'standard'}": acquire(seed, reverse)
        for seed in SEEDS
        for reverse in (False, True)
    }
    data = json.dumps(banks, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Eight cold openings and priorities, 304 native releases.")
