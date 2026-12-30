"""Make the two early payments on the normal kernel. Release every stop thereafter."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LABFILE = run_path(str(HERE / "apparatus.py"))
PROBE, LAB = (LABFILE[k] for k in ("PROBE", "LAB"))
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
PAY = run_path(str(LAW / "experiments/particle_identification/propagation/ordinary_front/work/acquire.py"))["pay"]
TEMPLATE = run_path(str(LAB["legacy"] / "mirror_run.py"))["template"]


def acquire(level, rotation, descending, reverse):
    table, line = LABFILE["TABLE"], LABFILE["ORBIT"]
    numbers, roster = LABFILE["layout"](level, rotation)
    results = {}
    reference = None
    for name, phases in LABFILE["ARMS"].items():
        bank, coords, _ = PROBE["prepare"](
            TEMPLATE, (level, rotation, descending, 0), reverse, changes=(),
            hands=tuple(tuple(h for h, _ in lane) for lane in table),
            counts=tuple(k for _, k in table[0]),
        )
        early = []
        for phase in phases:
            for step in (-2, -1):
                i = (phase + step) % 8
                ticket = PAY(bank, coords[line[i]])
                assert ticket and list(map(int, ticket[:2])) == [numbers[i], numbers[(i+1)%8]]
                early.append(ticket)
        order = {h: k for k, h in enumerate(bank.a.names)}
        indices = {key: 2 * order[h] + key % 2 for key, (h, _) in roster.items()}
        cut = bank.credit + bank.debit
        bank.advance(reverse=reverse)
        assert bank.settled
        total = int(bank.sent.sum())
        if reference is None:
            reference = tuple(arr.copy() for arr in (bank.stock, bank.hand, bank.sent))
        assert all(np.array_equal(a, b) for a, b in zip(reference, (bank.stock, bank.hand, bank.sent), strict=True))
        books = {str(u): bank.words(k)[cut[k]:].tobytes().hex() for u, k in indices.items()}
        results[name] = dict(early=early, books=books, total=total)
    return results


def main():
    archive = {}
    for level in (5, 202):
        for rotation in range(3):
            for descending in (False, True):
                for reverse in (False, True):
                    key = f"{level}/{rotation}/{int(descending)}/{int(reverse)}"
                    archive[key] = acquire(level, rotation, descending, reverse)
                print(level, rotation, descending, flush=True)
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
