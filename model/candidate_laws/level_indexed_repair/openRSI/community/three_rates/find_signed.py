"""Optional LP search for signed_weights.json.gz."""

from fractions import Fraction as Q
from gzip import compress
from json import dumps
from math import lcm
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog

from compressed import ELIGIBLE, RECORDS, cases
from find_compressed import constraints
from corners import two_constants

# Coefficients per support of size 0,1,2,3. Divide by the weighted sum.
LAWS = (
    (4, 3, 3, 2),
    (35, 25, 24, 18),
    (202, 159, 138, 107),
    (6, 6, 4, 4),
    (192, 172, 123, 123),
)


def search():
    mat, record_rows = constraints(1, 2, False)
    laws = []
    for c in LAWS:
        den = c[0] + 3 * c[1] + 3 * c[2] + c[3]
        rhs = np.zeros(len(mat))
        rhs[record_rows != 0] = [
            8 * c[3 - z.count(0)] * (2 ** z.count(0)) for z in RECORDS[1:]
        ]
        laws.append((c, rhs, np.full(64, den)))
    for i, j, m in cases():
        ids = [t for z in RECORDS[1:] for t in ELIGIBLE[z, m[z]]]
        cap = np.zeros((64, 152))
        cap[ids, np.arange(152)] = 1
        rows = []
        for c, rhs, bound in laws if two_constants(m) else laws[:3]:
            r = linprog(np.zeros(152), A_ub=cap, b_ub=bound, A_eq=mat, b_eq=rhs)
            assert r.success, (i, j, c, r.message)
            proposed = [Q(float(x)).limit_denominator(100000) for x in r.x]
            d = lcm(*(x.denominator for x in proposed))
            rows.append([d] + [int(x * d) for x in proposed])
        yield [i, j, *rows]


if __name__ == "__main__":
    path = Path(sys.argv[1])
    if path.exists():
        raise FileExistsError(path)
    data = list(search())
    assert len(data) == 4142
    with path.open("xb") as out:
        out.write(compress(dumps(data, separators=(",", ":")).encode(), mtime=0))
