"""One source and one packet both funded by the same strict repairs."""

from copy import deepcopy
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from .. import run
from ..release import run as source

SEED = [20261222, 239]
SHOTS = 2**36
ARCHIVE = Path(__file__).with_name("front.gz")


def launch():
    x = np.zeros((20, 5), complex)
    x[5, 4] = 1
    for i, j, c, s in source.GATES:
        x[i, 4], x[j, 4] = c * x[i, 4], s * x[i, 4]
    return x


def observations(sim):
    v = sim.directions()
    x = launch()
    for _ in range(5):
        x = run.step(x, v, run.twist(0))
        prob = abs(x.ravel()) ** 2
        if abs(prob.sum() - 1) > 1e-12:
            raise ValueError("Missing signal")
        yield prob / prob.sum()


def prepare(held, site, rng):
    sim, amount, bills = source.collect(list(source.matching(rng)), rng)
    if amount != 20:
        raise ValueError("Different release")
    transfers = [run.transfer(sim, 5, site, rng).hex() for _ in range(held)]
    sim.debit(amount - held, 5)
    run.seal(sim)
    assert np.max(abs(sim.hands[:, :4])) < 1e-12
    assert np.array_equal(sim.reserve2 - 6, held * np.eye(20)[site])
    return sim, bills, transfers


def collect(sim, prob, books, rng):
    hit = int(rng.choice(100, p=prob))
    h = hit // 5
    before = run.empty(deepcopy(sim), h, rng)
    sim.deposit(h)
    run.seal(sim)
    books[h]["offers"] = [hit, before, run.empty(sim, h, rng)]
    copies = run.publish([json.dumps(b, separators=(",", ":")).encode() for b in books])
    return [json.loads(copies[h]) for h in range(20)]


def booking(index):
    rng = np.random.default_rng([*SEED, index])
    return int(rng.choice([h for h in range(20) if h != 5])), rng


def panel(index, held):
    site, rng = booking(index)
    sim, bills, transfers = prepare(held, site, rng)
    books = [dict(slots=[]) for _ in range(20)]
    for prob in observations(sim):
        counts = rng.multinomial(2**30, prob, size=64).sum(axis=0, dtype=np.int64)
        for book, row in zip(books, counts.reshape(20, 5).tolist(), strict=True):
            book["slots"].append(row)
    return dict(
        books=collect(sim, prob, books, rng),
        bills=bills,
        transfers=transfers,
        recipient=site,
    )


def save(path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    settings = np.random.default_rng(SEED).permutation(range(0, 21, 4)).tolist()
    data = json.dumps(
        [panel(i, w) for i, w in enumerate(settings)], separators=(",", ":")
    ).encode()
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
