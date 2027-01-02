"""Optional search for the 160 new transports only. Requires SciPy and NumPy."""

from fractions import Fraction
from gzip import compress
from json import dumps
from math import lcm
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from find_compressed import constraints
from order_cases import C, patterns


def search():
    mat, rhs = constraints(1, 2, False)
    for m in patterns():
        ids = [t for z in C["RECORDS"][1:] for t in C["ELIGIBLE"][z, m[z]]]
        cap = np.zeros((64, 152))
        cap[ids, np.arange(152)] = 1
        result = linprog(
            np.zeros(152), A_ub=cap, b_ub=np.full(64, 8), A_eq=mat, b_eq=rhs
        )
        assert result.success, result.message
        values = [Fraction(float(x)).limit_denominator(10000) for x in result.x]
        den = lcm(*(x.denominator for x in values))
        row = [den] + [int(x * den) for x in values]
        C["check"](row, m, 1, 2, False)
        yield row


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    path = Path(sys.argv[1])
    if path.exists():
        raise FileExistsError(path)
    data = list(search())
    assert len(data) == 160
    with path.open("xb") as out:
        out.write(compress(dumps(data, separators=(",", ":")).encode(), mtime=0))
