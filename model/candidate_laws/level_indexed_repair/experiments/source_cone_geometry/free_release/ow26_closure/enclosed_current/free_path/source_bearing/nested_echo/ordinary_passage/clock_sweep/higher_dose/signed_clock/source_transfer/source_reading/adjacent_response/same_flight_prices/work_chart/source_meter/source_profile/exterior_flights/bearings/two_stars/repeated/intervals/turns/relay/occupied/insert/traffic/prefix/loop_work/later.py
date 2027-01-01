"""Can an observer use the cleared work bill to price an already completed trip?"""
from fractions import Fraction
from pathlib import Path
from runpy import run_path

import numpy as np

W = run_path(str(Path(__file__).with_name("work.py")))
U, V = 16, 7


def enclosure(a):
    """Enclose three times the grounded dipole drop using exact integer residuals."""
    near, active, radius = W["grounded"](a)
    h, scale = [0]*(a.sink+1), 1

    def residual():
        values = [0]*(a.sink+1)
        for i in active:
            values[i] = (scale*((i == U)-(i == V))
                         - 3*h[i] + sum(h[j] for j in near[i]))
        return values

    for _ in range(3):
        rhs = np.array(residual(), dtype=float)[:, None]
        factor, (correction,) = W["solve"](a, rhs)
        h = [factor*x+y for x, y in zip(h, correction, strict=True)]
        scale *= factor
    assert h[a.sink] == 0
    error = radius*sum(map(abs, residual()))
    drop = h[U]-h[V]
    return (Fraction(3*(drop-2*error), scale), Fraction(3*(drop+2*error), scale))


def certificate(a):
    W["tail"](a)
    low, high = enclosure(a)
    p, b, r, d = 1154227738, 581596731, 3167918027, 1596262772
    assert r*b-p*d == 1 and b+d > 2**31
    assert min(low-Fraction(p, b), Fraction(r, d)-high) > Fraction(1, 10**19)
    return b+d


def finite(a):
    """Find one telescoping contradiction per bid using 2 to 8 blocks."""
    near = a.near.tolist()
    terminal = W["archive"]()["terminal"]
    cap = 4095
    copies = [W["tally"](near, terminal, u, cap*8) for u in (U, V)]
    k = [0]
    for left, right in zip(*copies, strict=True):
        k.append(left[U]-left[V]-right[U]+right[V])
    survivors = list(range(1, cap+1))
    counts = []
    for q in range(2, 9):
        survivors = [n for n in survivors if k[q*n] == q*k[n]]
        counts.append(len(survivors))
        if q == 7:
            assert survivors == [234]
    assert counts == [529, 110, 29, 7, 2, 1, 0]
    assert (k[234], k[8*234]) == (464, 3713)
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    a = W["prepare"](202, seed=1477)
    print(certificate(a), flush=True)
    print(finite(a))
