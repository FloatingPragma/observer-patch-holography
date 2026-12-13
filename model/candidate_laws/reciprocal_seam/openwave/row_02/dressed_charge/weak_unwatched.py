"""An unmonitored, continuously open contact between the two complete chambers."""

from fractions import Fraction
import json
from math import comb, factorial

import numpy as np

from . import weak_revisit as r

inv, c = r.inv, r.c
ORDER = 192
SCALE, ROOT = 10**15, 2236067977499789


def angular_packet():
    """Integer approximation to the exact projection of the two-slot input."""
    rows, base, (h, _, _) = inv.chamber()
    lift = base+base[inv.SWAP]
    block = (h[rows] @ lift).toarray()
    eigen, q = np.linalg.eigh(block)
    assert inv.count_below(block, q) == [0, 1, 2, 3]
    column = np.rint(q[:, 1]*2**44).astype(np.int64)
    assert np.max(abs(column)) <= 2**44 and np.max(abs(h).sum(axis=1)) <= 132
    y = lift @ column
    residual = (h @ y).astype(object)*10**11-y.astype(object)*893949335104
    assert 10**20*int(residual @ residual) < 10**22*sum(int(t)**2 for t in y)
    bank = np.column_stack([inv.move(p) @ y for p in c.angular.actions()[0]])
    a, b = np.split(inv.source(True), 2, axis=1)
    src = (a[:, 0]-a[:, 1]).astype(object)*SCALE+(b[:, 0]-b[:, 1]).astype(object)*ROOT
    assert ROOT**2 < 5*SCALE**2 < (ROOT+1)**2
    assert max(abs((b[:, 0]-b[:, 1]))) <= 16
    weights = bank.T @ src
    packet = bank @ weights
    denom = 3*SCALE*15*sum(int(t)**2 for t in y)
    rate = Fraction(int(packet @ packet), 2*3840*denom**2)
    assert Fraction(31650, 10**7) < rate < Fraction(31652, 10**7)
    return packet


def blank():
    """Integer numerator of the oriented ground wedge in the receiving chart."""
    adj = c.angular.w.ob.marker.geometry()[0].astype(int)
    opp = c.angular.w.ob.chamber()[2]
    x = (np.eye(12, dtype=int)-np.eye(12, dtype=int)[opp])[:, [4, r.hop.A]]
    z = adj @ x

    def wedge(a, b):
        i, j, k = c.TRIPLES.T
        return (a[j]-a[i])*(b[k]-b[i])-(a[k]-a[i])*(b[j]-b[i])

    a = 5*wedge(*x.T)+wedge(*z.T)
    b = wedge(x[:, 0], z[:, 1])+wedge(z[:, 0], x[:, 1])
    assert a @ a+5*(b @ b) == 3840 and a @ b == 0
    return a.astype(object)*SCALE+b.astype(object)*ROOT


def moments(packet, b):
    """Integer moments on one side. Avoid a 24-slot matrix."""
    i = r.hop.A
    valid = ~(c.WORDS == i).any(axis=1)
    where = np.column_stack([c.WORDS[valid], np.full(valid.sum(), i)]) @ inv.KEY
    v = np.zeros(len(valid), dtype=object)
    v[valid] = packet[inv.INDEX[where]]
    a = np.repeat(b, 9)*(c.WORDS[:, 3] == i)
    k = c.chamber()[0].tocoo()
    assert k.dtype.kind in "iu"
    data = k.data.astype(object)
    out = []
    for _ in range(ORDER+1):
        out.append(int(a @ v))
        v = multiply(k, data, v)
    return out, int((packet @ packet)*(b @ b))


def multiply(k, data, v):
    result = np.zeros(len(v), dtype=object)
    np.add.at(result, k.row, data*v[k.col])
    return result


def integral(values, norm):
    """Square the two equal local propagators, shift energy, then integrate."""
    both = [sum(comb(n, k)*values[k]*values[n-k] for k in range(n+1))
            for n in range(ORDER+1)]
    # 2K is integral. Centre K_A+K_B at 7.2336787 and keep the factor two.
    shift, scale = -144673574, 10**7
    shifted = [scale**n*value for n, value in enumerate(both)]
    powers = [shift**n for n in range(ORDER+1)]
    result = [Fraction(), Fraction()]
    for n in range(ORDER+1):
        m = sum(comb(n, k)*shifted[k]*powers[n-k] for k in range(n+1))
        sign = (1, -1, -1, 1)[n % 4]
        result[n % 2] += Fraction(sign*m, 6*norm*(2*scale)**n*factorial(n+2))
    return result


def certificate():
    values, norm = moments(angular_packet(), blank())
    assert values[0] == 0
    slope_square = Fraction(values[1]**2, 4*norm)
    assert Fraction(708, 100000) < slope_square < Fraction(709, 100000)
    assert 10**16*53**(ORDER+1) < factorial(ORDER+1)
    real, imag = integral(values, norm)
    assert Fraction(-102, 10**7) < real < Fraction(-101, 10**7)
    assert Fraction(678, 10**7) < imag < Fraction(679, 10**7)
    # Allow 3e-7 for angular projection, centring, radical and series errors.
    lower = Fraction(678, 10**7)-Fraction(3, 10**7)
    gain = Fraction(1, 500)
    amplitude = gain**2*lower-gain**3/48
    assert amplitude > Fraction(1, 10**10)
    return dict(order=ORDER, gain=str(gain), amplitude_lower=str(amplitude),
                transfer_probability_above="1e-20", price_assignment=None)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(json.dumps(certificate(), indent=2))
