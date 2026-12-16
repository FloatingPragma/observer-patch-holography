"""Exterior-independent bounds from three field writes after a signed kick."""

from collections import defaultdict
from fractions import Fraction as F
import json
from math import comb, exp, sqrt

from .........openwave.row_26 import q_release
from . import read

ALPHA = F(3, 4)


def moments(chart, gates, load, retain=True):
    """Measure D^k j through k=3 and use the Gram matrix through degree six."""
    coeff = read.LOAD[load]
    drive = defaultdict(F)
    z = [F()] * len(chart.area)
    for d, sign in zip(gates, coeff, strict=True):
        q_release.fb.add(drive, d, F(sign))
        for edge in (d, d[::-1]):
            i = chart.index[edge]
            z[i] -= drive[edge]/chart.area[i]
    e = defaultdict(F)
    columns = [drive]
    for k in range(3):
        if any(d[::-1] not in chart.index for i, a in enumerate(z)
               if a for d in chart.boundary[i]):
            raise ValueError("The exterior can contribute")
        e, z = q_release.fb.step(chart, (e, z))
        # A third write can put current on a known outer link. The
        # removed-link control has no such electric reading at all.
        if not retain:
            for d in list(e):
                if d not in chart.index or d[::-1] not in chart.index:
                    if k < 2 and e[d]:
                        raise ValueError("Check smaller stencil before the last write")
                    e[d] = F()
        columns.append(e)
    _, a, b, c = columns
    # E1=-9Dj, E2=-9(2-D)Dj, E3=-9(3-4D+D²)Dj.
    rows = {d: [drive[d], -a[d]/9, (b[d]-2*a[d])/9,
                (-c[d]+4*b[d]-5*a[d])/9] for d in set(drive) | set(c)}
    out = []
    for k in range(7):
        values = {sum(r[i]*r[k-i] for r in rows.values())/2
                  for i in range(4) if 0 <= k-i <= 3}
        if len(values) != 1:
            raise ValueError("Inconsistent reciprocal Gram entries")
        out.append(values.pop())
    return out


def bounds(mu):
    """Rational bounds on total occupation squared and principal field work."""
    if len(mu) != 7 or min(mu) <= 0:
        raise ValueError("Need six moments of a resolved pulse")
    mean = mu[2]/mu[1]
    if mean > F(4, 3):
        raise ValueError("Unstable field")
    low2 = (ALPHA*mu[1])**2/(mean*(1-mean/4))
    terms = [v/4**j for j, v in enumerate(mu[1:])]
    high2 = ALPHA**2*mu[0]*(sum(terms)+terms[-1]/2)
    prices = [v/((2*j+1)*comb(2*j, j)) for j, v in enumerate(mu[1:])]
    minimum = ALPHA*sum(prices)
    maximum = minimum+ALPHA*prices[-1]/2
    return dict(number_squared=[low2, high2], work=[minimum, maximum],
                elastic=[exp(-sqrt(high2)), exp(-sqrt(low2))])


def run():
    chart, gates, source, digest = read.apparatus()
    mu = {name: moments(chart, gates, name) for name in read.LOAD}
    cut = {name: moments(chart, gates, name, False) for name in read.LOAD}
    return dict(manifest=source["manifest"], flux_sha256=digest, gates=gates,
                moments=mu, bounds={k: bounds(x) for k, x in mu.items()},
                omitted=cut, omitted_bounds={k: bounds(x) for k, x in cut.items()})


if __name__ == "__main__":
    print(json.dumps(run(), default=str, allow_nan=False))
