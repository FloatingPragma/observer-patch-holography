"""Record one last unmarked release on each completed preparation of 1522."""

from argparse import ArgumentParser
from copy import deepcopy
import gzip
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE.parent / "all_native.py"))
R = N["R"]
PRE = N["PRE"]
load = N["load"]


def acquire():
    law = run_path(str(R["CUT"] / "acquire.py"))
    sources = load(R["FRESH"] / "books.json.gz")["1522"]["arms"]
    enrolled = load(HERE.parent / "all.json.gz")["1522"]
    warm = law["Settlement"](
        law["prepare"](202, seed=1522, stock=4, reverse_priority=True)
    ).advance()
    assert warm.settled
    assert PRE["ledger"](warm) == load(HERE.parents[1] / "prior-1522.json.gz")
    starts = sorted(map(int, enrolled["2/0"]))
    reserve = law["reserve"](warm, [0, 3, 9, 4, 6, *starts, 226, 144])
    result = {}
    for key in R["KEYS"]:
        mask, donor = map(int, key.split("/"))
        bank = deepcopy(reserve)
        law["advance_reserved"](
            bank, [donor, *(h for i, h in enumerate((9, 4, 6)) if mask & (1 << i))]
        )
        assert bank.settled
        assert law["paid_words"](warm, bank) == sources[key]["source"]
        result[key] = {}
        for i, m in enumerate(starts):
            child = deepcopy(bank)
            law["advance_reserved"](child, [m], reverse=not bool(i % 2))
            assert child.settled
            assert law["paid_words"](bank, child) == enrolled[key][str(m)]
            selected = key in ("2/0", "3/0") and m in (105, 113, 185, 187)
            row = {}
            for u in (226, 144) if selected else (226,):
                for reverse in (False, True) if selected else (bool(i % 2),):
                    trial = deepcopy(child)
                    law["advance_reserved"](trial, [u], reverse=reverse)
                    assert trial.settled and (trial.stock[trial.a.active] == 1).all()
                    book = law["paid_words"](child, trial)
                    assert book == row.setdefault(str(u), book)
            result[key][str(m)] = row
        print("Closed", key, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    path = HERE / "trips.json.gz"
    args = parser.parse_args()
    data = PRE["raw"](acquire())
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
