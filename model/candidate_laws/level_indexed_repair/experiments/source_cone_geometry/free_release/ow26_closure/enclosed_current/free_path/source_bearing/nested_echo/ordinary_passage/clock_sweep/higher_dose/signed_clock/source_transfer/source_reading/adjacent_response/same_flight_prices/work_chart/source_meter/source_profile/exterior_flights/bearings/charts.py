"""Certify two local four-site geometries with identical measured distances."""
from fractions import Fraction as Q
from itertools import permutations
from math import acos, degrees, prod, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))


def cosh_box(x):
    """Rational enclosure for cosh(sqrt(x)) at a measured squared distance."""
    if x == 0:
        return Q(1),Q(1)
    term = total = Q(1)
    for n in range(1,25):
        term *= x / ((2*n)*(2*n-1))
        total += term
    ratio = x / (50*49)
    assert 0 < ratio < 1
    remainder = term*ratio/(1-ratio)
    scale = 10**14
    lower = Q((total*scale).__floor__(),scale)
    upper = Q(((total+remainder)*scale).__ceil__(),scale)
    assert upper-lower <= Q(2,scale)
    return lower,upper


def determinant(matrix):
    """Leibniz expansion for small matrices of nonnegative entry intervals."""
    left = right = Q(0)
    for p in permutations(range(len(matrix))):
        term = [matrix[i][j] for i,j in enumerate(p)]
        assert all(0 <= a <= b for a,b in term)
        lo,hi = (prod(v[k] for v in term) for k in (0,1))
        if sum(p[i]>p[j] for j in range(len(p)) for i in range(j)) % 2:
            left -= hi
            right -= lo
        else:
            left += lo
            right += hi
    return left,right


def chart(d, sites):
    origin = sites[0]
    flat = [[(d[origin,i]+d[origin,j]-d[i,j],)*2 for j in sites[1:]] for i in sites[1:]]
    for n in (1,2,3):
        assert determinant([row[:n] for row in flat[:n]])[0] > 0
    lorentz = {(i,j):cosh_box(16*d[i,j]) for i in sites for j in sites}
    for n in (1,2,3,4):
        minor = determinant([[lorentz[i,j] for j in sites[:n]] for i in sites[:n]])
        assert (minor[0]>0 if n%2 else minor[1]<0)
    return lorentz


def cosine_sq(matrix, origin, u, v):
    a,b,c = matrix[origin,u],matrix[origin,v],matrix[u,v]
    lower = a[0]*b[0]-c[1]
    upper = a[1]*b[1]-c[0]
    assert lower > 0 and a[0]>1 and b[0]>1
    return (lower**2/((a[1]**2-1)*(b[1]**2-1)),
            upper**2/((a[0]**2-1)*(b[0]**2-1)))


def compare():
    results = READ["run"]()
    first, second, _ = READ["FORECAST"]["CASES"]
    for buyer,(_,home,back,side) in READ["FORECAST"]["JUNCTIONS"].items():
        out,d,_,flat = results[first,buyer,6]
        other,d2,_,flat2 = results[second,buyer,6]
        assert d == d2 and flat2 > flat
        h = chart(d,sorted((5,home,back,side)))
        a = cosine_sq(h,home,5,out)
        b = cosine_sq(h,home,5,other)
        if home == 16:
            assert a[0] > b[1]  # Second outgoing contact is farther from the beacon.
        else:
            assert b[0] > a[1]
        angle = lambda box: degrees(acos(sqrt(float(sum(box)/2))))
        print(f"Receiver {home}, curvature −16: angle to 5 {angle(a):.4f} to {angle(b):.4f} degrees.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
