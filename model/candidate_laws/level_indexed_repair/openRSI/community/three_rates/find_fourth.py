"""Optional regeneration of fourth.json.gz with NumPy and SciPy."""

from fractions import Fraction as Q
from gzip import compress
from json import dumps
from math import lcm
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from compressed import ELIGIBLE, RECORDS, cases
from corners import check
from find_compressed import constraints


def search():
    mat, active = constraints(1, 2, False)
    row = (35, 30, 24, 19)
    rhs = np.zeros(len(mat))
    rhs[active != 0] = [8 * 2 ** z.count(0) * row[3 - z.count(0)] for z in RECORDS[1:]]
    for i, j, m in cases():
        ids = [k for z in RECORDS[1:] for k in ELIGIBLE[z, m[z]]]
        cap = np.zeros((64, 152))
        cap[ids, np.arange(152)] = 1
        r = linprog(np.zeros(152), A_ub=cap, b_ub=np.full(64, 216), A_eq=mat, b_eq=rhs)
        assert r.success, (i, j, r.message)
        ratios = [Q(float(v)).limit_denominator(10000) for v in r.x]
        u = lcm(*(x.denominator for x in ratios))
        values = [u] + [int(x * u) for x in ratios]
        check((-2, 2, 20, 152), m, values)
        yield [i, j, *values]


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
