"""Ordinary service only, on five complete spheres. Save local journals at the cuts."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import Settlement, prepare  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402


def paths(a):
    for x in a.near[0]:
        for y in a.near[x]:
            for z in a.near[y]:
                line = list(map(int, (x, y, z)))
                if len({0, *line}) != 4:
                    continue
                outer = [int(h) for i in line for h in a.near[i] if h not in line]
                if len(outer) == len(set(outer)) == 5 and all(a.active[line + outer]):
                    yield line, [0] + [h for h in outer if h]


def survey(level, seed, reverse):
    stock = {1513: 3, 1514: 5}.get(seed, 4)
    a = prepare(level, seed=seed, stock=stock, reverse_priority=seed % 2 == 0)
    line, outer = list(paths(a))[0 if seed < 1513 else -1]
    ready = Settlement(a).advance(reverse=reverse)
    assert ready.settled and (ready.stock[a.active] == 1).all()
    batches = [[outer[i % 5]] for i in range(48)]
    batches += [[outer[(i + j) % 5] for j in range(2 + i % 4)] for i in range(24)]
    bank = reserve(ready, [h for batch in batches for h in batch])
    homes = line + outer
    start = {h: len(bank.words(h)) for h in homes}
    cuts = []
    for batch in batches:
        advance_reserved(bank, batch, reverse=reverse)
        assert bank.settled and (bank.stock[a.active] == 1).all()
        cuts.append([len(bank.words(h)) - start[h] for h in homes])
    return dict(
        line=line, outer=outer, cuts=cuts,
        firstTape=sha256(ready.tape.tobytes()).hexdigest(),
        lastTape=sha256(bank.tape.tobytes()).hexdigest(),
        ports={str(h): dict(near=bank.near[h].tolist(), priority=bank.priority[h].tolist())
               for h in homes},
        words={str(h): bank.words(h)[start[h]:].tobytes().hex() for h in homes},
    )


def run():
    data = {}
    for level in range(5):
        for seed in (1511, 1512, 1513, 1514):
            row = survey(level, seed, False)
            assert survey(level, seed, True) == row
            data[f"{level}/{seed}"] = row
            print(level, seed, row["line"], row["outer"], flush=True)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "whole-books.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
