"""Use personal approvals from the separate clock experiment as detector settings."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from . import run, read

ARCHIVE = Path(__file__).with_name("late.gz")
N = 2**26


def stops(books):
    # The survey asked each face in increasing order. Receive each home's
    # personal word only. A wait advances the flight but cannot be chosen.
    rows = []
    for book in books:
        data = b"".join(
            bytes.fromhex(value)
            for _, value in sorted(book["faces"].items(), key=lambda z: int(z[0]))
        )
        rows.append(np.unpackbits(np.frombuffer(data, np.uint8)))
    mask = np.array(rows, bool)
    if mask.shape != (20, 12288) or not mask.any(axis=1).all():
        raise ValueError("Incomplete word")
    return mask


def panel(index, held, books):
    site, _ = run.booking(index)
    rng = np.random.default_rng([20261222, 241, index])
    sim, bills, transfers = run.prepare(held, site, rng)
    mask = stops(books)
    v = sim.directions()
    x = run.launch()
    turns = run.run.twist(0)
    # Store every stop, even if none of these clocks would select it.
    probabilities = np.empty((mask.shape[1], 100))
    for row in probabilities:
        x = run.run.step(x, v, turns)
        row[:] = abs(x.ravel()) ** 2
    if np.max(abs(probabilities.sum(axis=1) - 1)) > 1e-10:
        raise ValueError("Unbalanced flight")
    probabilities /= probabilities.sum(axis=1, keepdims=True)
    pages = [dict(arrivals=[]) for _ in range(20)]
    for word in mask:
        sample = probabilities[word].mean(axis=0)
        counts = rng.multinomial(N, sample / sample.sum()).reshape(20, 5).sum(axis=1)
        for book, n in zip(pages, counts.tolist(), strict=True):
            book["arrivals"].append(n)
    owner = int(rng.integers(20))
    pick = int(rng.choice(np.flatnonzero(mask[owner])))
    pages[owner]["stop"] = pick + 1
    return dict(
        books=run.collect(sim, probabilities[pick], pages, rng),
        bills=bills,
        transfers=transfers,
        recipient=site,
    )


def save(path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    settings = np.random.default_rng(run.SEED).permutation(range(0, 21, 4)).tolist()
    panels = [
        panel(i, h, s["books"])
        for i, (h, s) in enumerate(zip(settings, read.surveys(), strict=True))
    ]
    data = json.dumps(panels, separators=(",", ":")).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != data:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    print(len(data), sha256(data).hexdigest())


if __name__ == "__main__":
    save(*map(Path, sys.argv[1:]))
