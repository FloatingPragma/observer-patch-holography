"""Collect native peer marks at observer 0 and 47 along the archived free flights."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[1]
lab = run_path(str(FREE / "acquire.py"))
HOMES = (0, 47)


def acquire(seed):
    source = lab["source_archive"](seed)["modes"]["location"]["runs"]
    old_path = FREE / ("held-books.json.gz" if seed == 1503 else "books.json.gz")
    old = json.loads(gzip.decompress(old_path.read_bytes()))
    opening = replace(
        lab["prepare"](202, seed=seed, stock=4, reverse_priority=True), bea=47
    )
    cold = lab["Settlement"](opening).advance()
    result = {}
    for mask in range(16):
        base = lab["settle"](cold, lab["grants"](mask, lab["PAIRS"], "location"))
        assert lab["since"](base, lab["checkpoint"](cold)) == source[str(mask)]["words"]
        bank = lab["reserve"](base, {47: 64})
        limits = [[int(bank.credit[h]) for h in HOMES]]
        for flight in old[f"{seed}/{mask}"]["flights"]:
            start = lab["checkpoint"](bank)
            lab["advance_reserved"](bank, [47])
            assert bank.settled
            assert lab["since"](bank, start) == flight
            limits.append([int(bank.credit[h]) for h in HOMES])
        fronts = [
            bank.front[i, limits[0][i] : limits[-1][i]].tolist() for i in range(2)
        ]
        result[str(mask)] = dict(limits=limits, fronts=fronts)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    for seed in (1502, 1503):
        data = json.dumps(acquire(seed), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"fronts-{seed}.json.gz"
        if args.record:
            path.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(path.read_bytes()) == data
        print(
            f"Confirmed all clock fronts and 1,024 archived flights on {seed}.",
            flush=True,
        )
