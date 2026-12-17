"""Sum-of-delays histograms from the seven matched v5 journals."""

from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from ....receivers import assess, stream

HERE = Path(__file__).resolve().parent
NAME = HERE / "intervals.npz"
CAP = 10235
PAIRS = list(combinations_with_replacement(range(7), 2))


def record(path):
    _, d, h = stream.inputs()
    stops = [h[site]["productive_ticks"] for site in stream.PANEL]
    assert min(stops) >= CAP
    # Triangle inequality protects every origin in a counted interval.
    assert max(
        (CAP + int(d[i, j])) // 2 + min(int(d[i, k]), int(d[j, k]))
        for i, j in PAIRS
        for k in range(7)
    ) <= min(stops)
    totals = np.zeros((len(PAIRS), CAP + 1), np.int64)
    digest = sha256()
    count = 0
    with path.open("rb") as fp:
        while True:
            buf = fp.read(stream.ROW.itemsize * 524288)
            if not buf:
                break
            digest.update(buf)
            block = np.frombuffer(buf, dtype=stream.ROW)
            count += len(block)
            c, b = block["c"].astype(np.int32), block["b"].astype(np.int32)
            x, y, z, u, w = stream.decode(block)
            ranges = [c, c - x, c - y, c - z, b, b - u, b - w]
            for a, (i, j) in enumerate(PAIRS):
                sums = ranges[i] + ranges[j]
                totals[a] += np.bincount(sums, minlength=CAP + 1)[: CAP + 1]
    assert digest.hexdigest() == assess.HASH and count == 152773440
    for a, (i, j) in enumerate(PAIRS):
        assert np.nonzero(totals[a])[0][0] == d[i, j]
    np.savez_compressed(NAME, totals=totals)
    print(count, sha256(totals.astype("<i8").tobytes()).hexdigest())


if __name__ == "__main__":
    record(stream.DEFAULT.parents[2] / "receiver-analysis" / "v5-matched.bin")
