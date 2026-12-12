"""Audit the charging scale with exchange followed by the declared electric step."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import expm

from . import charged_edge as edge, edge_clock as clock


def matrices(m):
    v = np.diag(edge.costs(m))
    d = np.diff(np.eye(len(v), dtype=int), axis=0)
    return d.T@d, v


def inertia(matrix, v, shift):
    """Negative pivots of the lower comparison minus a rational shift."""
    a = [[F(int(x), 2592) for x in row] for row in matrix]
    count = 0
    for i, t in enumerate(v.diagonal()):
        a[i][i] -= shift+F(int(t < 0), 25000)
        if not a[i][i]:
            raise ArithmeticError("Zero pivot")
        count += int(a[i][i] < 0)
        neighbors = range(i+1, min(i+4, len(a)))
        for j in neighbors:
            for k in neighbors:
                a[j][k] -= a[j][i]*a[i][k]/a[i][i]
    return count


def certificate(m):
    """Enclose the smallest eigenangle. Every other angle exceeds 1/36."""
    lap, v = matrices(m)
    if v.min() < -3 or v.max() > 4:
        raise ValueError("Electric comparison out of range")
    cubic = lap@lap@lap
    base = 216*lap+cubic+36*v
    if inertia(base, v, F(1, 16000)) or inertia(base, v, F(1, 60)) != 1:
        raise ArithmeticError("Unresolved count of small angles")
    # Rayleigh test on the upper comparison at angle zero.
    x = [F(1)]
    for t in (6, 3, 4, 4)+(3, 3, 4, 4)*(m-1):
        x.append(x[-1]*t/6)
    x = np.array(x)
    linear = F(1, 12)*(x@lap@x)+F(1, 72)*(x@v@x)
    high = F(1, 12**3)*(x@cubic@x)+F(1, 72**3)*(x@(np.maximum(v, 0)**3)@x)
    upper = 2*(linear+F(3, 8)*high)/(x@x)
    if upper >= F(1, 36):
        raise ArithmeticError("Upper test outside certified interval")
    return F(1, 10000), upper


def scores(m):
    """The two independent random waits by binary averaging, no mode filter input."""
    lap, v = matrices(m)
    step = np.diag(np.exp(-1j*v.diagonal()/36))@expm(-1j*lap/6)
    mean, power = np.eye(len(v)), step
    if clock.WIDTH != 4096:
        raise ValueError("Expected two 12-bit waits")
    for _ in range(12):
        mean = (mean+power@mean)/2
        power = power@power
    x = (mean@mean)[:, 0]
    out = [x[0]]
    for _ in range(14):
        out.append((step@x)[0])
        step = step@step
    return np.array(out)


def run():
    bounds = {m: list(map(float, certificate(m))) for m in range(1, 17)}
    z = scores(11)
    rng = np.random.default_rng(26612683)
    counts = rng.binomial(clock.SHOTS, (1+np.column_stack((z.real, z.imag)))/2)
    return dict(bounds=bounds, delay=8192, positive=counts.tolist(), phase=clock.infer(counts))


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
