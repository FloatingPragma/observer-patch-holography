"""Which collector prices are determined by the boundary survey and 72 earlier totals?"""

from collections import defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path
import struct


HERE = Path(__file__).resolve().parent
HALF = HERE.parent
ARCHIVE = HALF.parent


def paid_records():
    for name in ("books", "biased", "after_collection/books"):
        with gzip.open(ARCHIVE / (name + ".json.gz"), "rt") as stream:
            data = json.load(stream)
        if "gates" in data:
            for gate, group in data["gates"].items():
                for arm, record in group["panel"].items():
                    yield (name, gate, arm), record["paid"]
        else:
            for gate, group in data.items():
                for arm, record in enumerate(group):
                    yield (name, gate, arm), record["paid"]


def reduced_rows(matrix):
    # An echelon basis for the homogeneous changes of the aggregate readings.
    # Eliminate above each pivot as well so fixed coordinates can be read directly.
    basis = {}
    for row in matrix:
        work = [Fraction(x) for x in row]
        for pivot, other in sorted(basis.items()):
            factor = work[pivot]
            if factor:
                work = [x - factor * y for x, y in zip(work, other, strict=True)]
        pivot = next((i for i, x in enumerate(work) if x), None)
        if pivot is None:
            continue
        reference = [x / work[pivot] for x in work]
        for key, other in basis.items():
            factor = other[pivot]
            if factor:
                basis[key] = [x - factor * y for x, y in zip(other, reference, strict=True)]
        basis[pivot] = reference
    return basis


def certify():
    sites, _, exits = run_path(str(HALF.parents[4] / "outlet_fraction/read.py"))["graph"]()
    outlet = defaultdict(list)
    for u, k in exits:
        outlet[u].append(k)
    ordered = sorted(u for u in outlet if len(outlet[u]) == 2)
    assert len(outlet) == 326 and len(ordered) == 104 and len(exits) == 430
    index = {u: i for i, u in enumerate(sites)}
    matrix = []
    isolated = []
    for label, encoded in paid_records():
        raw = bytes.fromhex(encoded)
        assert len(raw) == 12 * len(sites)
        counts = {(u, k): struct.unpack_from("<I", raw, 12 * index[u] + 4 * k)[0]
                  for u, k in exits}
        if sum(counts.values()) == counts[6259, 0] == 1:
            isolated.append(label)
        # Once each boundary sum is measured, the two prices at a paired
        # outlet can only change as +delta and -delta.
        matrix.append([counts[u, outlet[u][0]] - counts[u, outlet[u][1]] for u in ordered])
    assert len(matrix) == 72
    assert ("books", "253", "3046/0/1") in isolated and outlet[6259] == [0, 2]
    basis = reduced_rows(matrix)
    fixed = sorted(ordered[j] for j, row in basis.items() if sum(bool(x) for x in row) == 1)
    assert len(basis) == 18 and len(ordered) - len(basis) == 86
    assert fixed == [6251, 6253, 6259, 6261, 6263, 6267, 6271, 6277, 6283, 6295, 6370]
    assert all(row[ordered.index(6250)] == 0 for row in matrix)
    print("72 totals fix both collector prices at 11 of 104 paired outlets, including 6259.")
    print("86 independent differences remain. At 6250, prices 1/2 and 3/2 preserve every total.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    certify()
