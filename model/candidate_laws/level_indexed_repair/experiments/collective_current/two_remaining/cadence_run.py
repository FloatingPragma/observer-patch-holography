"""Run ordinary settlements for a fixed six-station appointment forecast."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "cadence.json.gz"
RING = (123594, 123599, 123596, 123609, 123614, 123611)
SEEDS = range(83501, 83507)
REPEAT = range(83507, 83513)
SECOND = HERE / "bypass.json.gz"
physical = run_path(str(HERE / "joint_sphere.py"))


def replay(seeds):
    common = physical["certificate"]()
    dist = physical["region"]["region"](123609 // 2, 114)
    assert all(common[h] < 144 for h in dist)
    assert 106 + max(dist[u // 2] for u in RING) < 110
    prepare = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
    data = {}
    for seed in seeds:
        fingerprints = []
        for radius, reverse in ((110, False), (114, True)):
            run, ix = prepare(seed, radius, dist)
            run.advance(limit=106, reverse=reverse)
            assert not run.settled
            words = {u: run.words(2 * ix[u // 2] + u % 2).tobytes().hex() for u in RING}
            if reverse:
                assert words == first
            else:
                first = words
            run.advance(reverse=reverse)
            assert run.settled
            fingerprints.append(run.fingerprint())
            del run
        data[seed] = [fingerprints, words]
        print(seed, flush=True)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options to verify both exteriors.")
    sys.path.insert(0, str(HERE.parents[2]))
    for seeds, path in ((SEEDS, FILE), (REPEAT, SECOND)):
        if sys.argv[1:] and path.exists():
            continue
        raw = replay(seeds)
        print(sha256(raw).hexdigest())
        if sys.argv[1:]:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
