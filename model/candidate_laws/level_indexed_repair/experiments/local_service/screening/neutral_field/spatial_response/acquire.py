"""Run unrestricted releases and read a subsequent, independently funded probe train."""

import argparse
import gzip
import json
import runpy
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from profiles import COLD_SEEDS, DOSES, profiles, grants  # noqa: E402

native = runpy.run_path(str(HERE.parent / "probe/fixed_sites/blind_meter/acquire.py"))
N = 38


def train(bank):
    seen = set()
    flights = []
    while len(seen) < N:
        assert len(flights) < 3**6
        bank, tape = native["funded"](bank, {26: 1})
        seen.update(
            u
            for u, words in enumerate(tape)
            if any(x % 8 < 3 for x in bytes.fromhex(words))
        )
        flights.append(tape)
    return flights


def acquire(seed, reverse):
    opening = native["prepare"](
        0, seed=seed, placement=1, stock=4, reverse_priority=reverse
    )
    cold = native["Settlement"](opening).advance()
    assert cold.settled and (cold.stock[:N] == 1).all() and sum(opening.active) == N
    doors = [[N if v == opening.sink else int(v) for v in row] for row in cold.near[:N]]
    record = dict(
        doors=doors,
        intake=cold.priority[:N].tolist(),
        startingHands=opening.hand[:N].tolist(),
        cold=native["books"](cold, [0] * N),
        blank=train(cold),
        exposures={},
    )
    for name, f in profiles().items():
        shots = {}
        for dose in DOSES:
            arms = []
            for sign in (1, -1):
                bank, tape = native["funded"](cold, grants(f, dose, sign))
                arms.append(dict(drive=tape, probes=train(bank)))
            shots[str(dose)] = arms
        record["exposures"][name] = shots
    return record


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    for seed in COLD_SEEDS:
        for rev in (False, True):
            raw = json.dumps(
                acquire(seed, rev), separators=(",", ":"), sort_keys=True
            ).encode()
            path = HERE / f"books-{seed}-{'reversed' if rev else 'standard'}.json.gz"
            if args.record:
                with path.open("xb") as out:
                    out.write(gzip.compress(raw, mtime=0))
            assert gzip.decompress(path.read_bytes()) == raw
            print(path.name, flush=True)
