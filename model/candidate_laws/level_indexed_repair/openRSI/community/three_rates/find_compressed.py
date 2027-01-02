"""Optional certificate search for COMPRESSED.md. Requires NumPy and SciPy.

Write candidate arrays into an empty directory, never over the checked data.
Use python3 -B find_compressed.py OUTDIR from the source directory.
"""

from fractions import Fraction
from gzip import compress
from json import dumps
from math import lcm
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from compressed import ELIGIBLE, RECORDS, WALSH, ZERO, cases, check


def constraints(n, d, mixed):
    rows, rhs, col = [], [], 0
    for z in RECORDS[1:]:
        # Failed-coordinate characters are independent of demands on successes.
        indices = ELIGIBLE[z, ZERO]
        f = z.count(0)
        target = (2 * n) ** (3 - f) * (4 * (d - n)) ** f
        if mixed:
            target = 2 * target - d**3 * 2**f
        for k, chars in enumerate([[1] * 64] + WALSH[z]):
            row = np.zeros(152)
            row[col : col + len(indices)] = [chars[i] for i in indices]
            rows.append(row)
            rhs.append(0 if k else target)
        col += len(indices)
    assert len(rows) == 98 and col == 152
    return np.asarray(rows), np.asarray(rhs)


def generate(directory, n, d, mixed):
    name = "mixture" if mixed else "compressed"
    path = directory / f"{name}_{n}_{d}.json.gz"
    if path.exists():
        raise FileExistsError(path)
    rows, rhs = constraints(n, d, mixed)
    data = []
    for i, j, m in cases():
        table_ids = [t for z in RECORDS[1:] for t in ELIGIBLE[z, m[z]]]
        capacity = np.zeros((64, 152))
        capacity[table_ids, np.arange(152)] = 1
        result = linprog(
            np.zeros(152), A_ub=capacity, b_ub=np.full(64, d**3), A_eq=rows, b_eq=rhs
        )
        assert result.success, (i, j, result.message)
        proposed = [Fraction(float(v)).limit_denominator(100000) for v in result.x]
        den = lcm(*(x.denominator for x in proposed))
        row = [den] + [int(x * den) for x in proposed]
        check(row, m, n, d, mixed)
        data.append([i, j, *row])
    assert len(data) == 4142
    with path.open("xb") as out:
        out.write(compress(dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=True)
    generate(folder, 22, 49, False)
    generate(folder, 9, 19, True)
