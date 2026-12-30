"""Acquire ordinary full settlements twice. Keep only the named panel's books."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "gaps.jsonl.gz"


def cases(fresh=False):
    for level in (1, 2, 202):
        for seed in (range(83301, 83305) if fresh else range(83101, 83109)):
            yield level, seed


def centres(level):
    return [0, 3038, 3039] if level == 202 else [0]


def panel(near, level):
    keep = set(centres(level))
    for _ in range(8):
        keep |= {v for u in keep for v in near[u] if v in near}
    return sorted(keep)


def acquire(level, seed):
    from engine import Settlement, VERSION, prepare

    options = dict(level=level, seed=seed, stock=4, reverse_priority=False)
    a = prepare(**options)
    bank = Settlement(a).advance()
    assert bank.settled and VERSION == "level_indexed_repair/0.1"
    fingerprint = bank.fingerprint()
    replay = Settlement(a).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == fingerprint
    near = {u: a.near[u].tolist() for u in range(a.sink) if a.active[u]}
    sites = {str(u): [near[u], a.priority[u].tolist(), bank.words(u).tobytes().hex()]
             for u in panel(near, level)}
    record = dict(law=VERSION, settings=options, fingerprint=fingerprint, sites=sites)
    return json.dumps(record, sort_keys=True, separators=(",", ":")).encode() + b"\n"


def replay(save, fresh):
    digest = sha256()
    file = HERE / "joint.jsonl.gz" if fresh else FILE
    with gzip.open(file, "xb" if save else "rb") as f:
        for level, seed in cases(fresh):
            line = acquire(level, seed)
            if save:
                f.write(line)
            else:
                assert line == f.readline()
            digest.update(line)
            print(level, seed, len(line), flush=True)
        if not save:
            assert f.read(1) == b""
    print(digest.hexdigest())


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--joint"}:
        raise SystemExit("Enable assertions. Run without options to verify both traversals.")
    sys.path.insert(0, str(HERE.parents[2]))
    replay("--record" in sys.argv, "--joint" in sys.argv)
