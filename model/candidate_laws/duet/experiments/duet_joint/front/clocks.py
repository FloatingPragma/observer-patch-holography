"""New preparations, same source and work, separate personal answers."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

from . import run

ARCHIVE = Path(__file__).with_name("clocks.gz")
REPEATS = 4096


def release(job):
    index, held = job
    site, _ = run.booking(index)
    rng = np.random.default_rng([20261222, 240, index])
    sim, bills, transfers = run.prepare(held, site, rng)
    books = [dict(faces={}) for _ in range(20)]
    run.run.survey(sim, rng, books, REPEATS)
    prob = list(run.observations(sim))[-1]
    return dict(
        books=run.collect(sim, prob, books, rng),
        bills=bills,
        transfers=transfers,
        recipient=site,
    )


def save(workers, path=ARCHIVE):
    if not __debug__:
        raise RuntimeError("Enable accounting checks")
    settings = np.random.default_rng(run.SEED).permutation(range(0, 21, 4)).tolist()
    with ProcessPoolExecutor(workers) as pool:
        out = json.dumps(
            list(pool.map(release, enumerate(settings))), separators=(",", ":")
        ).encode()
    if path.exists():
        if gzip.decompress(path.read_bytes()) != out:
            raise ValueError("Different records")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(gzip.compress(out, mtime=0))
    print(len(out), sha256(out).hexdigest())


if __name__ == "__main__":
    save(int(sys.argv[1]), *map(Path, sys.argv[2:]))
