"""Store the Level 0 contact books after checking two native orders and the scalar rule."""

import gzip
import json
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from engine import Settlement, VERSION, prepare
from reference import run


def capture(seed, stock, reverse):
    opening = prepare(level=0, seed=seed, stock=stock, placement=1, reverse_priority=reverse)
    bank = Settlement(opening).advance()
    assert VERSION == "level_indexed_repair/0.1" and bank.settled
    assert Settlement(opening).advance(reverse=True).fingerprint() == bank.fingerprint()
    for name, value in run(opening).items():
        assert np.array_equal(value, getattr(bank, name)), name
    # Keep every payment word on the whole sphere. No service counters.
    sites = {
        str(h): [opening.near[h].tolist(), opening.priority[h].tolist(), bank.words(h).tobytes().hex()]
        for h in range(opening.sink) if opening.active[h]
    }
    return [seed, stock, reverse, bank.fingerprint(), sites]


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    for name, settings in (
        ("calibration", ((10000 + i, 2 + i % 3, False) for i in range(160))),
        ("held", ((seed, n, p) for seed in range(31000, 31032)
                  for n in (2, 3, 4, 6) for p in (False, True))),
    ):
        data = [capture(*case) for case in settings]
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as file:
                file.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(name, len(data), path.stat().st_size, sha256(raw).hexdigest(), flush=True)


if __name__ == "__main__":
    main()
