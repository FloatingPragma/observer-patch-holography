"""Sequential scores on clocks away from the work transfer."""

from hashlib import sha256
import gzip
import json
import numpy as np
from scipy.special import xlogy

from . import free, read

SHA = "a94e0f03f629756e6ea0fa18d736fea96007f99bde5a2bfa68104ad1ff64842c"
AMOUNTS = np.arange(-4, 5)


def records():
    data = gzip.decompress(free.ARCHIVE.read_bytes())
    if sha256(data).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(data)


def counts(blocks):
    total = np.zeros(20, int)
    ready = total.copy()
    for words in blocks:
        if len(words) != 20:
            raise ValueError("Missing address")
        for h, (n, word) in enumerate(words):
            bits = np.unpackbits(np.frombuffer(bytes.fromhex(word), np.uint8))
            if n < 0 or len(bits) != 8 * ((n + 7) // 8) or bits[n:].any():
                raise ValueError("Incomplete clock word")
            total[h] += n
            ready[h] += int(bits.sum())
    if total[0] or total[6] or not total.sum():
        raise ValueError("Bad exposure")
    return total, ready


def predict(blocks):
    total, ready = counts(blocks)
    profiles = AMOUNTS[:, None] * read.response()
    rates = read.BLANK * np.exp(-(profiles - profiles.min(axis=1, keepdims=True)) / 32)
    logs = np.log(rates) @ ready + np.log1p(-rates) @ (total - ready)
    common = ready.sum() / total.sum()
    best_common = xlogy(ready.sum(), common) + xlogy((total - ready).sum(), 1 - common)
    keep = AMOUNTS[np.max(logs) - logs <= np.log(3200)]
    return dict(
        choices=keep.tolist(),
        answers=int(total.sum()),
        hits=int(ready.sum()),
        gain=logs - best_common,
        gaps=logs.max() - logs,
    )


if __name__ == "__main__":
    data = records()
    for j in range(4):
        rows = data[j::4]
        result = predict([r[1] for r in rows])
        print(j, sum(r[0] for r in rows), result)
