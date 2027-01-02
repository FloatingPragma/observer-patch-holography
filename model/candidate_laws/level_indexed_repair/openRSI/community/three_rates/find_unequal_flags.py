"""Optional search for asymmetric flag certificates. Requires SciPy and NumPy."""

from fractions import Fraction
from gzip import compress
from json import dumps
from math import lcm
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from find_compressed import constraints
from unequal_flags import C, check, checks, subset, weights


def search():
    mat, rhs = constraints(1, 2, False)
    for name, m in checks():
        ids = [t for z in C["RECORDS"][1:] for t in C["ELIGIBLE"][z, m[z]]]
        cap = np.zeros((64, 152))
        cap[ids, np.arange(152)] = 1
        rhs[rhs != 0] = [
            weights(name)[subset(z)] * 2 ** z.count(0) for z in C["RECORDS"][1:]
        ]
        result = linprog(
            np.zeros(152), A_ub=cap, b_ub=np.full(64, 8000), A_eq=mat, b_eq=rhs
        )
        assert result.success, (name, result.message)
        values = [Fraction(float(x)).limit_denominator(10000) for x in result.x]
        den = lcm(*(x.denominator for x in values))
        row = [den] + [int(x * den) for x in values]
        check(row, m, name)
        yield row


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    path = Path(sys.argv[1])
    if path.exists():
        raise FileExistsError(path)
    data = list(search())
    with path.open("xb") as out:
        out.write(compress(dumps(data, separators=(",", ":")).encode(), mtime=0))
