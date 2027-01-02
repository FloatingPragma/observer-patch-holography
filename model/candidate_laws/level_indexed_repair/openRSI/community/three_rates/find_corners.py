"""Optional LP search for the integer witnesses in corners.json.gz."""

from fractions import Fraction
from gzip import compress
from json import dumps
from math import lcm
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from compressed import ELIGIBLE, RECORDS, cases
from corners import CORNERS, check, row_mass, total, two_constants
from find_compressed import constraints


def search():
    mat, record_rows = constraints(1, 2, False)
    laws = []
    for c in CORNERS:
        rhs = np.zeros(len(mat))
        rhs[record_rows != 0] = [row_mass(c, z) for z in RECORDS[1:]]
        laws.append((c, rhs, np.full(64, total(c))))
    for i, j, m in cases():
        ids = [t for z in RECORDS[1:] for t in ELIGIBLE[z, m[z]]]
        capacity = np.zeros((64, 152))
        capacity[ids, np.arange(152)] = 1
        rows = []
        for c, rhs, bound in laws if two_constants(m) else laws[:1]:
            result = linprog(
                np.zeros(152), A_ub=capacity, b_ub=bound, A_eq=mat, b_eq=rhs
            )
            assert result.success, (c, i, j, result.message)
            proposed = [Fraction(float(v)).limit_denominator(100000) for v in result.x]
            den = lcm(*(x.denominator for x in proposed))
            row = [den] + [int(x * den) for x in proposed]
            check(c, m, row)
            rows.append(row)
        yield [i, j, *rows]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    path = Path(sys.argv[1])
    if path.exists():
        raise FileExistsError(path)
    data = list(search())
    assert len(data) == 4142
    with path.open("xb") as out:
        out.write(compress(dumps(data, separators=(",", ":")).encode(), mtime=0))
