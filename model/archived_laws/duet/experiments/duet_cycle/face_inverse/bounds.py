"""Certified enclosures for the public three-price reader."""
from itertools import product

from flint import arb, arb_mat, ctx
import numpy as np
from scipy.stats import beta

from .design import A, DEN, STOPS, check

# See README for the binary64 error recurrence. Use only for n <= 11.
RADIUS = 2.0**-25
SUFFIXES = 3**10


def alphabet():
    return [((arb(5).sqrt()-3)/16 - arb(i)/32).exp() for i in range(3)]


def coefficients():
    rates = alphabet()
    check(all(arb("0.894") < x < arb("0.954") for x in rates), "rate range")
    exact = [[1-x, x/3] for x in rates]
    c = np.array([[float(z) for z in row] for row in exact])
    for row, approx in zip(exact, c):
        for z, f in zip(row, approx):
            check(abs(arb(float(f))-z) < 2.0**-52, "coefficient enclosure")
    return c


def batches(prefix, size=1024):
    check(len(prefix) == 10 and set(prefix) <= {0, 1, 2}, "prefix")
    powers = 3**np.arange(9, -1, -1)
    for start in range(0, SUFFIXES, size):
        codes = np.arange(start, min(start+size, SUFFIXES))
        suffix = codes[:, None] // powers % 3
        yield np.column_stack((np.tile(prefix, (len(codes), 1)), suffix))


def exhaustive(prefix, source=batches):
    index = 0
    for profiles in source(prefix):
        check(profiles.shape[1] == 20 and np.all(profiles[:, :10] == prefix)
              and np.isin(profiles[:, 10:], [0, 1, 2]).all()
              and np.array_equal(profiles[:, 10:] @ (3**np.arange(9, -1, -1)),
                                 np.arange(index, index+len(profiles))), "suffix order")
        index += len(profiles)
        yield profiles
    check(index == SUFFIXES, "missing suffix")


def evaluate(profiles, c):
    # R transpose has nonnegative rows of sum one.
    d = c[profiles, 1, None]*A
    h = np.arange(20)
    d[:, h, h] = c[profiles, 0]
    prev = np.eye(20)[:, :5]
    cur = d[:, :, :5]
    out = []
    for n in range(1, 12):
        if n in STOPS:
            out.append(cur.diagonal(axis1=1, axis2=2)**2)
        if n < 11:
            prev, cur = cur, 2*(d @ cur)-prev
    p = np.stack(out, axis=1)
    check(np.isfinite(p).all() and p.max() <= 1+RADIUS, "invalid probabilities")
    return p


def exact_returns(profile, stops=STOPS, paid=False):
    """Symmetric projected formula with outward rounding for final decisions."""
    p = [((arb(5).sqrt()-3)/32 - arb(a)/64).exp() for a in profile]
    t = [x/64 if paid else arb(0) for x in p]
    hop = [x*y.sinc().sqrt() for x, y in zip(p, t)]
    d = arb_mat([[t[i].cos()-hop[i]**2 if i == j
                  else hop[i]*hop[j]*int(A[i,j])/3 for j in range(20)] for i in range(20)])
    prev, cur = arb_mat(np.eye(20, dtype=int).tolist()), d
    out = []
    for n in range(1, max(stops)+1):
        if n in stops:
            out.append([cur[i,i]**2 for i in range(20)])
        if n < max(stops):
            prev, cur = cur, 2*(d*cur)-prev
    return out


def early(x, u, v, w):
    return (2*((1-x)**2+x*(u+v+w)/9)-1)**2


def cp_outer(k, n, denominator=DEN):
    """Prove outward endpoints by the exact monotone binomial tail."""
    check(denominator == 57000 and 0 <= k <= n, "CP contract")
    def lower(hits):
        if hits == 0:
            return 0.
        q = max(0., float(beta.ppf(1/denominator, hits, n-hits+1))-1e-10)
        # Round down to a dyadic so 1-q is also exact.
        q = int(q*2**48)*2.0**-48
        if q:
            tail = arb(q).beta_lower(hits, n-hits+1, regularized=True)
            check(tail < arb(1)/denominator, "uncertain outer endpoint")
        return q
    with ctx.workprec(192):
        return lower(k), 1-lower(n-k)


def accepted(k, n, p):
    """Return None on unresolved boundaries. Equality is retained."""
    check(0 <= k <= n, "count")
    if k == 0:
        tail = (1-p)**n
    elif k == n:
        tail = p**n
    else:
        left = p.beta_lower(k, n-k+1, regularized=True)
        right = (1-p).beta_lower(n-k, k+1, regularized=True)
        if left*DEN < 1 or right*DEN < 1:
            return False
        return True if left*DEN >= 1 and right*DEN >= 1 else None
    if tail*DEN < 1:
        return False
    return True if tail*DEN >= 1 else None
