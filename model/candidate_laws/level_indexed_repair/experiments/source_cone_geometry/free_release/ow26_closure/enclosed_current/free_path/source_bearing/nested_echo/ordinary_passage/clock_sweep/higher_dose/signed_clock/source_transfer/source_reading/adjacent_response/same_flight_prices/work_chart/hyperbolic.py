"""Certify a five-site Lorentz Gram rank obstruction and a four-site Ptolemy obstruction."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "curvature.py"))
FIVE = (5,7,18,52,25)
STOP = 76
CUT = {6:Q(11,2), 12:Q(25,4), 24:Q(25,4)}


def determinant_coefficients(D, homes, unit):
    """Coefficients of det cosh(t√D_ij), in units t^(2m)/((2m)! unit^m)."""
    m = len(homes)
    distance = [[int(D[u,v]*unit) for v in homes] for u in homes]
    assert all(distance[i][j]==D[u,v]*unit for i,u in enumerate(homes) for j,v in enumerate(homes))
    powers = {d:[d**i for i in range(STOP+1)] for row in distance for d in row}
    binomial = [[comb(2*n,2*i) for i in range(n+1)] for n in range(STOP+1)]
    # Leibniz expansion by subsets of columns. Each factor contributes only
    # even powers and denominators (2i)!, giving the integer binomial product.
    partial = {0:[1]+[0]*STOP}
    for mask in range(1,1<<m):
        row = mask.bit_count()-1
        values = [0]*(STOP+1)
        for j in range(m):
            if not (mask >> j) & 1:
                continue
            old = partial[mask ^ (1<<j)]
            sign = (-1)**((mask>>(j+1)).bit_count())
            d = distance[row][j]
            if d==0:
                for n,v in enumerate(old):
                    values[n] += sign*v
                continue
            residues = powers[d]
            for n in range(STOP+1):
                values[n] += sign*sum(binomial[n][i]*old[n-i]*residues[i] for i in range(n+1))
        partial[mask] = values
    return partial[(1<<m)-1]


def finite_interval(D, bid, cut):
    """Bernstein enclosure for det(cosh)/t^8, including its limit at t=0."""
    unit = 3*bid
    coeff = determinant_coefficients(D,FIVE,unit)
    assert coeff[:4] == [0]*4
    # Transform the truncated power series in k=t² to Bernstein coefficients
    # on 0 ≤ k ≤ cut², using u^i = sum_j (j choose i)/(n choose i) B_j,n(u).
    degree = STOP-4
    power = [Q(v,unit**m*factorial(2*m))*cut**(2*(m-4)) / comb(degree,m-4)
             for m,v in enumerate(coeff) if m >= 4]
    lower = min(sum(power[i]*comb(j,i) for i in range(j+1)) for j in range(degree+1))
    # Each Leibniz term is a product of ≤5 coshes. Its even coefficients
    # are bounded by those of cosh(5√M t), by product-to-sum over the signs.
    m = STOP+1
    lam = 25*max(D[i,j] for i in FIVE for j in FIVE)
    ratio = lam*cut**2/((2*m+1)*(2*m+2))
    assert 0<ratio<1
    remainder = factorial(5)*lam**m*cut**(2*(m-4)) / (factorial(2*m)*(1-ratio))
    assert 0 < remainder < Q(1,10**20) and lower-remainder > Q(39,100)
    return (1000*(lower-remainder)).__floor__()


def sqrt_box(d):
    den = 10**6
    n = isqrt((d*den**2).__floor__())
    lo,hi = Q(n,den),Q(n+1,den)
    assert lo*lo <= d < hi*hi
    return lo,hi


def exp_minus_upper(x):
    assert x>0
    # A partial sum gives a positive lower bound for exp(x).
    return 1/sum(x**k/factorial(k) for k in range(16))


def ptolemy_tail(D,cut):
    """One fixed four-receiver opposite pairing violates Ptolemy for every t≥cut."""
    a,b = (sqrt_box(D[i,j])[0] for i,j in ((7,35),(18,52)))
    left = (1-exp_minus_upper(cut*a))*(1-exp_minus_upper(cut*b))
    right = 0
    for other in (((7,18),(35,52)),((7,52),(18,35))):
        gap = a+b-sum(sqrt_box(D[i,j])[1] for i,j in other)
        assert gap > 0
        right += exp_minus_upper(cut*gap/2)
    assert left-right > Q(1,100)
    return (1000*(left-right)).__floor__()


def main():
    for bid,D in sorted(READ["prices"]()):
        cut = CUT[bid]
        finite = finite_interval(D,bid,cut)
        tail = ptolemy_tail(D,cut)
        print("bid",bid,"cut in sqrt(-curvature)",cut,
              "scaled five-site determinant ≥",Q(finite,1000),
              "four-site exponential margin ≥",Q(tail,1000))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
