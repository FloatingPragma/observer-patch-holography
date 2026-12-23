"""Run every vote of independent pentagons and hexagons and keep the delivered books."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

from .. import law, run

SEEDS = {20: range(23140001, 23148193), 80: range(23150001, 23152049)}


@lru_cache(maxsize=2)
def setup(size):
    screens = run.screens()
    mesh, desk = law.issue(next(screens))
    fixed = {}
    for corner in sorted({k[0] for k in desk}):
        jobs = [k for k in desk if k[0] == corner]
        if len(jobs) != 5:
            raise ValueError("unexpected base screen")
        out = {desk[k][0]: k for k in jobs}
        h = 3 if corner == 6 else min(out)
        pair = next(k for k in jobs if desk[k][1] == h), out[h]
        k = out[desk[pair[1]][1]]
        target = out[desk[k][1]]
        fixed[corner] = (*pair, target)
    if size == 80:
        mesh, desk = law.issue(next(screens), desk)
    if len(mesh[1]) != size or len(fixed) != 12:
        raise ValueError("wrong screen")
    plans = {}
    for corner, (p, q, x) in fixed.items():
        h = desk[p][1]
        if desk[q][0] != h:
            raise ValueError("broken inherited pair")
        plans[corner] = (h, p, q, x)
    if plans[6] != (3 if size == 20 else 13, (6, 0), (6, 3), (6, 10)):
        raise ValueError("wrong reader")
    return mesh, desk, plans


def trial(size, seed):
    mesh, desk, _ = setup(size)
    result, trace = law.run(mesh, desk, seed)
    if (result, trace) != law.run(mesh, desk, seed, reverse=True):
        raise ValueError("different reverse replay")
    inputs, logs = result
    complete = law.read(logs[0])
    if (
        set(logs) != set(mesh[1])
        or set(inputs) != set(complete)
        or set(complete) != set(desk)
    ):
        raise ValueError("missing records")
    if any(law.read(page) != complete for page in logs.values()):
        raise ValueError("different final books")
    for addr, (authors, slots) in inputs.items():
        aligned = tuple(
            law.rechart(x, mesh[2][h, addr[0]], law.ports)
            for x, h in zip(slots, authors, strict=True)
        )
        if (
            aligned != complete[addr]
            or aligned[0] != aligned[1]
            or aligned[0] == law.blank
        ):
            raise ValueError("different author reports")
    return run.archive(result)


def save(args):
    directory, size, seed = args
    raw = (
        json.dumps(trial(size, seed), sort_keys=True, separators=(",", ":")) + "\n"
    ).encode()
    with (directory / f"{seed}.json.gz").open("xb") as f:
        f.write(gzip.compress(raw, compresslevel=2, mtime=0))
    return seed, sha256(raw).hexdigest()


def generate(root, workers):
    if not __debug__ or workers < 1:
        raise ValueError("enable assertions and a worker")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for size, seeds in SEEDS.items():
            dest = root / str(size)
            dest.mkdir(parents=True, exist_ok=False)
            reports = dict(
                pool.map(save, [(dest, size, seed) for seed in seeds], chunksize=4)
            )
            payload = (json.dumps(reports, sort_keys=True, indent=2) + "\n").encode()
            (dest / "manifest.json").write_bytes(payload)
            print(size, len(reports), sha256(payload).hexdigest(), flush=True)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--workers", type=int, default=4)
    opt = cli.parse_args()
    generate(opt.root, opt.workers)
