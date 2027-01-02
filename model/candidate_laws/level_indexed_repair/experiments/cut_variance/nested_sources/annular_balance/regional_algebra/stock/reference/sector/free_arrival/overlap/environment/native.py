"""Acquire the two registered independent-background controls from the reference engine."""

from argparse import ArgumentParser
import gzip
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
load = R["load"]
PRE = R["PRE"]


def acquire():
    law = run_path(str(R["CUT"] / "acquire.py"))
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    cuts = list(
        run_path(str(R["CUT"] / "shared/measure.py"))["rims"](sites, geo["sink"])
    )
    funders = sorted({v for _, v in cuts[8][1]})
    assert len(funders) == 40
    enrolled = load(R["FRESH"] / "books.json.gz")["1524"]["arms"]
    base = law["Settlement"](
        law["prepare"](202, seed=1524, stock=4, reverse_priority=True)
    ).advance()
    assert base.settled and PRE["ledger"](base) == load(
        HERE.parent / "prior-1524.json.gz"
    )
    data = {}
    for key, grants in (("1/0", [0, 9]), ("2/3", [3, 4])):
        bank = law["settle"](base, grants)
        assert law["paid_words"](base, bank) == enrolled[key]["source"]
        rows = {}
        for i, u in enumerate(funders):
            child = law["reserve"](bank, [u])
            law["advance_reserved"](child, [u], reverse=bool(i % 2))
            assert child.settled and (child.stock[child.a.active] == 1).all()
            rows[str(u)] = law["paid_words"](bank, child)
            if i % 10 == 9:
                print(key, i + 1, flush=True)
        data[key] = rows
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "native.json.gz"
    result = PRE["raw"](acquire())
    if args.record:
        path.write_bytes(gzip.compress(result, mtime=0))
    assert result == gzip.decompress(path.read_bytes())
