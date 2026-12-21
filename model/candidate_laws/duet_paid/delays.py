"""Fresh bank cycles with prescribed local comparison lengths, moving band only."""

import gzip
from hashlib import sha256
import numpy as np
from . import meter, release

STOPS = (1, 2, 4, 8, 16, 32, 63, 64, 127, 128)
SEED = 2026122132


def campaign():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    for d in (0, 2, 16):
        sim, posts, prep = meter.opening(d)
        for split in (0, 4, 8):
            probs, _ = meter.signals(posts, split, 1)
            rows = []
            for n in STOPS:
                rng = np.random.default_rng([SEED, d, split, n])
                rows.append([n, [meter.cycle(sim, probs, rng, n) for _ in range(512)]])
            yield [d, split, prep, rows]
            print(d, split, flush=True)


def save():
    data = release.encoded(list(campaign()))
    path = release.BASE / "delays.json.gz"
    if path.exists():
        if gzip.decompress(path.read_bytes()) != data:
            raise ValueError("Different fixed-delay payments")
    else:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    save()
