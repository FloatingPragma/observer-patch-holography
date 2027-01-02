"""Repeat all independent payments on the native engine. Reserve once per opening."""

from argparse import ArgumentParser
from copy import deepcopy
import gzip
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
PRE = R["PRE"]


def acquire(seeds=PRE["SEEDS"], on_warm=None):
    law = run_path(str(R["CUT"] / "acquire.py"))
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    cuts = list(
        run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, geo["sink"])
    )
    funders = sorted({v for _, v in cuts[8][1]})
    assert len(funders) == 40
    enrolled = load(R["FRESH"] / "books.json.gz")
    controls = load(HERE / "native.json.gz")
    data = {}
    for seed in seeds:
        warm = law["Settlement"](
            law["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        assert warm.settled
        if on_warm is None:
            assert PRE["ledger"](warm) == load(HERE.parent / f"prior-{seed}.json.gz")
        else:
            on_warm(seed, warm, sorted(sites), enrolled[str(seed)]["warm"])
        reserve = law["reserve"](warm, [0, 3, 9, 4, 6, *funders])
        cases = {}
        for key in R["KEYS"]:
            mask, donor = map(int, key.split("/"))
            grants = [donor, *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i))]
            bank = deepcopy(reserve)
            law["advance_reserved"](bank, grants)
            assert bank.settled and (bank.stock[bank.a.active] == 1).all()
            assert (
                law["paid_words"](warm, bank)
                == enrolled[str(seed)]["arms"][key]["source"]
            )
            rows = {}
            for i, u in enumerate(funders):
                child = deepcopy(bank)
                law["advance_reserved"](child, [u], reverse=not bool(i % 2))
                assert child.settled and (child.stock[child.a.active] == 1).all()
                rows[str(u)] = law["paid_words"](bank, child)
            if seed == 1524 and key in controls:
                assert controls[key] == rows
            cases[key] = rows
        data[str(seed)] = cases
        print("Closed", seed, flush=True)
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "all.json.gz"
    result = PRE["raw"](acquire())
    if args.record:
        path.write_bytes(gzip.compress(result, mtime=0))
    assert result == gzip.decompress(path.read_bytes())
