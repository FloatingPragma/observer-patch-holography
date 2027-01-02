"""Read the pinned reports from complete spheres of level-indexed repair v0.1."""
import gzip
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "e41f2957f6a4daba3c0f8b40ed33e96f08a604d7996d8f9b3589e5ac9950ce93"


def cases():
    for first, stocks in ((6501, (4,) * 6), (6601, (1, 2, 4, 7)), (6701, (1, 2, 4, 7))):
        for level in range(3):
            for seed, stock in enumerate(stocks, first):
                for reverse in (False, True):
                    yield level, seed, stock, reverse


def unpack(deltas):
    assert all(type(x) is int and x >= 0 for x in deltas)
    return list(accumulate(deltas))


def records():
    raw = gzip.decompress((HERE / "reports.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for rec, expected in zip(json.loads(raw), cases(), strict=True):
        assert tuple(rec[k] for k in ("level", "seed", "stock", "reverse_priority")) == expected
        assert rec["rank"] == ([2, 1, 0] if rec["reverse_priority"] else [0, 1, 2])
        assert rec["observers"][0] == 0 and len(set(rec["observers"])) == 4
        rec["pairs"] = [(unpack(a), unpack(b)) for a, b in rec["pairs"]]
        counts = [sum(x & 7 >= 3 for x in bytes.fromhex(word)) for word in rec["signed"]]
        for (a, b), n in zip(rec["pairs"], counts[1:], strict=True):
            assert (len(a), len(b)) == (counts[0], n)
        assert ("cross" in rec) == (rec["seed"] >= 6701)
        if "cross" in rec:
            rec["cross"] = [unpack(x) for x in rec["cross"]]
        yield rec


if not __debug__:
    raise RuntimeError("Run with assertions enabled")
