"""A three-gateway comparison of two supplied responses. See LOOP.md for bounds."""

from fractions import Fraction
from math import isqrt
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW))
try:
    ports = run_path(str(LAW / "ports.py"))
finally:
    sys.path.pop(0)

# Times are decimal rationals. The fifth pulse stays fixed in the enclosure.
TIMES = """
-1.6397729059466508  -1.3937205958432386  -2.5040902162467296
-0.8178037665780632   5.509290544514195   -1.8341447841480307
 3.8414339586000463   6.160093616287148    0.10687934485937785
-6.805721655616201   -2.426430953992672    3.137501868296402
 1.848491139992692    0.4420964290791211  -1.810302659023182
"""
S = 10**80


def generators():
    """Each entry is represented by an integer, in units of 1/S."""
    phi = (S+isqrt(5*S*S))//2
    installed = ports["A"].astype(object)*S + ports["B"].astype(object)*phi
    # The three weak directions have pairwise dot product -1/sqrt(5).
    d = isqrt(S*S//5)
    z = isqrt(S*(S-2*d)//3)
    r = isqrt(S*S-z*z)
    y = isqrt(3*r*r//4)
    weak = []
    for a, b in ((r, 0), (-r//2, y), (-r//2, -y)):
        real = np.array([[S+z, a], [a, S-z]], dtype=object)
        imag = np.array([[0, -b], [b, 0]], dtype=object)
        # Realification of -i Q, ordered Re(up,down), Im(up,down).
        weak.append(np.block([[imag, real], [-real, imag]])//2)
    return installed, weak


def pulse(x, t):
    """Integer Taylor and squaring. The generator is skew before rounding."""
    small = x*t//(256*S)
    term = total = np.eye(len(x), dtype=object)*S
    for j in range(1, 33):
        term = (term @ small)//(j*S)
        total = total+term
    for _ in range(8):
        total = (total @ total)//S
    return total


def endpoint(axes, times):
    """Product followed by its fifteen derivatives, in chronological order."""
    moves = [pulse(axes[j % 3], t) for j, t in enumerate(times)]
    start = end = np.eye(len(axes[0]), dtype=object)*S
    partial = []
    for j, move in enumerate(moves):
        start = (move @ start)//S
        partial.append((axes[j % 3] @ start)//S)
    for j in reversed(range(len(moves))):
        partial[j] = (end @ partial[j])//S
        end = (end @ moves[j])//S
    return [start, *partial]


def inverse_norm(matrix):
    """Infinity norm of the inverse of an exact rational matrix."""
    n = len(matrix)
    rows = [[Fraction(x, S) for x in row] + [Fraction(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for i in range(n):
        k = next(k for k in range(i, n) if rows[k][i])
        rows[k], rows[i] = rows[i], rows[k]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for k in range(n):
            if k != i:
                rows[k] = [x-rows[k][i]*y for x, y in zip(rows[k], rows[i], strict=True)]
    return max(sum(map(abs, row[n:])) for row in rows)


def verify():
    assert ports["run"]()["gatewayPorts"] == [0, 1, 7]
    times = [int(Fraction(t)*S) for t in TIMES.split()]
    assert len(times) == 15 and max(map(abs, times)) < 7*S
    assert 18137*S < 10000*sum(times) < 18139*S
    x, weak = generators()
    u = endpoint([x[j] for j in ports["GATEWAYS"]], times)
    w = endpoint(weak, times)
    assert np.max(abs(u[0]-np.eye(13, dtype=object)*S)) < S//10**12
    columns = []
    for left, right in zip(u, w, strict=True):
        trace = [int(np.sum(axis*left)//S) for axis in x]
        columns.append(trace + [right[0, 0], right[2, 0]])
    assert max(map(abs, columns[0])) < S//10**12
    jac = np.array(columns[1:5]+columns[6:], dtype=object).T
    assert jac.shape == (14, 14)
    assert inverse_norm(jac) < 3
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    verify()
    print("Fixed point checks passed for the fifteen-pulse comparison.")
