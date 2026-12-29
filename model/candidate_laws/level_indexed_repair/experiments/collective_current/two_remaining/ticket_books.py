"""Collect the complete Level 1 books for contact calibration and blind matching."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "tickets.json.gz"
TRAIN = range(2966, 2983, 4)
HELD = range(2986, 3015, 4)
SEEDS = (2942, *TRAIN, *HELD)


def read():
    raw = gzip.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "7882564e238220fee60acdeac5388920163424e8d177343f3497dc1d1f01077e"
    return json.loads(raw)


def unpack(data, seed):
    return {int(h): (ns, sorted((v for v in ns if v >= 0), reverse=True),
                     data["books"][str(seed)][h]) for h, ns in data["near"].items()}


def check(sites):
    sent, arrived = defaultdict(bytearray), defaultdict(bytearray)
    for h, (near, priority, raw) in sites.items():
        last = None
        balance = 3
        for word in bytes.fromhex(raw):
            slot = word & 7
            if slot < 3:
                assert last is None or slot == (last + 1) % 3
                last = slot
                balance -= 1
                if near[slot] >= 0:
                    sent[h, near[slot]].append(word >> 3)
            else:
                balance += 1
                arrived[priority[slot - 3], h].append(word >> 3)
            assert balance >= 0
        assert balance == 0
    assert sent == arrived


def original(data):
    assert list(map(int, data["books"])) == list(SEEDS)
    group = json.loads(gzip.decompress((HERE / "live.json.gz").read_bytes()))["1"]
    assert data["near"] == group["near"]
    late = group["rows"]["2942"]
    first = json.loads(gzip.decompress((HERE / "intakes.json.gz").read_bytes()))["1/2942"]
    for h, (_, _, raw) in unpack(data, 2942).items():
        assert raw.startswith(first[str(h)]) and raw.endswith(late["flow"].get(str(h), ""))


def acquire():
    from engine import VERSION, Settlement, prepare
    from reference import run
    assert VERSION == "level_indexed_repair/0.1"
    import numpy as np

    data = {"books": {}}
    for seed in SEEDS:
        for reverse in (True, False):
            a = prepare(1, seed=seed, reverse_priority=True)
            bank = Settlement(a).advance(reverse=reverse)
            assert bank.settled
            near = {}
            books = {}
            for h in np.flatnonzero(a.active):
                near[str(h)] = [int(v) if v != a.sink else -1 for v in a.near[h]]
                assert [v for v in a.priority[h] if v >= 0] == sorted(
                    (v for v in near[str(h)] if v >= 0), reverse=True)
                books[str(h)] = bank.words(h).tobytes().hex()
            assert data.setdefault("near", near) == near
            assert data["books"].setdefault(str(seed), books) == books
        for name, value in run(a).items():
            assert np.array_equal(value, getattr(bank, name)), name
        check(unpack(data, seed))
    original(data)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options to verify both traversals.")
    sys.path.insert(0, str(HERE.parents[2]))
    data = acquire()
    raw = json.dumps(data, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    else:
        assert data == read()
