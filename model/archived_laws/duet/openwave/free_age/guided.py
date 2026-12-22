"""Read the variable delay after the third transfer independently of free timing."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.duet.receipts import same
from . import alternative, carrier, delay, frequency, meter

PIN = "308dbb18427354961147eaafecd9b730160fa3eb8b8d8d8b6c60295db0352063"
RECEIPT = Path(__file__).with_suffix(".json")


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    raw = gzip.decompress(delay.PATH.read_bytes())
    assert sha256(raw).hexdigest() == PIN
    books = json.loads(raw)
    assert len(books) == delay.N
    records = []
    varying = []
    counts, sharp, follow = Counter(), Counter(), Counter()
    for i, book in enumerate(books):
        sign, rows, _ = book
        assert sign == 1 - 2 * (i % 2)
        rng = np.random.default_rng([delay.SEED, i, 0])
        n = int(rng.integers(20, 101))
        assert rows[-1][2] == int(rng.integers(2))
        assert sum(1 for row in rows if row[0:3] == [1, 10, 0]) == n
        record = carrier.track(book, counts, sharp, follow)
        own, tag, _, moves = record
        assert moves == 6
        assert [t for *_, t in own if t] == [(5, -sign)] * 6 + [
            (1, 2 * rows[-1][2] - 1)
        ]
        assert sum(t is not None for h, _, _, t in own if h == 4) == 3
        records.append(record)
        varying.append(alternative.polynomial(own, tag, lambda *args: True))
    summary, ready, _ = meter.compare(records)
    gap = summary["pooled"]["joint"]["attempts"]
    wrong = frequency.invert(varying, gap)
    return dict(
        sha256=PIN,
        totals=dict(counts),
        comparisons=summary["pooled"],
        ready=frequency.invert(ready),
        questions=wrong,
    )


def verify():
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    result = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    print(result)
