"""Exclude a single three-dimensional space form for each six-observer work survey."""
from fractions import Fraction as Q
from math import acos, comb, degrees, factorial, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHART = HERE.parents[4]
HYPER = run_path(str(CHART / "hyperbolic.py"))
STOP = HYPER["STOP"]


def minor_polynomial(d, homes):
    """Return the scaled determinant series in z = minus sectional curvature."""
    unit = lcm(*(d[u,v].denominator for u in homes for v in homes))
    c = HYPER["determinant_coefficients"](d, homes, unit)
    assert len(homes) == 5 and c[:4] == [0]*4
    return [Q(c[j], factorial(2*j)*unit**j) for j in range(4, STOP+1)]


def tail_bound(d, limit):
    # Each of the 5! signed determinant terms is a product of five coshes.
    # Product-to-sum bounds the absolute coefficient by (25 max d)^m/(2m)!,
    # also for cosines by the alternating analytic continuation. Remove z^4.
    a = 25*max(d.values())
    m = STOP+1
    ratio = limit*a / ((2*m+1)*(2*m+2))
    assert 0 < ratio < 1
    return 120 * a**m * limit**(m-4) / (factorial(2*m)*(1-ratio))


def bernstein(poly, lo, hi):
    """Power coefficients at zero to Bernstein coefficients on [lo,hi]."""
    n = len(poly)-1
    shifted = [(hi-lo)**k * sum(poly[j] * comb(j,k) * lo**(j-k) for j in range(k,n+1))
               for k in range(n+1)]
    return [sum(shifted[i]*Q(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]


def split(values):
    """De Casteljau halves with a common positive scale for every coefficient."""
    # Multiplying the coefficients in each half by 2^degree avoids fractions
    # while preserving every sign and the comparison to the scaled tail error.
    n = len(values)-1
    row = values
    left, right = [], []
    for j in range(n+1):
        left.append(row[0] << (n-j))
        right.append(row[-1] << (n-j))
        row = [a+b for a,b in zip(row,row[1:])]
    return left,right[::-1]


def integers(values, error):
    denominator = lcm(error.denominator, *(q.denominator for q in values))
    return [int(q*denominator) for q in values], int(error*denominator)


def disjoint_zeros(polys, error):
    # The true normalized determinant lies between the extreme Bernstein
    # coefficients extended by the uniform truncation error. Both subframes
    # cover the same curvature box. One strict sign suffices to reject it.
    a,b = [integers(bernstein(poly,-10,49),error) for poly in polys]
    queue = [(a,b,0)]
    passed = 0
    while queue:
        left, right, depth = queue.pop()
        if any(min(coefs)>err or max(coefs)<-err for coefs,err in (left,right)):
            passed += 1
            continue
        assert depth < 22, "Unresolved common-curvature interval."
        halves = []
        for values,err in (left,right):
            first,second = split(values)
            scaled = err << (len(values)-1)
            halves.append(((first,scaled),(second,scaled)))
        queue.extend((first,second,depth+1) for first,second in zip(*halves))
    return passed


def hyperbolic_tail(d, opposite):
    # In the Poincaré ball, sinh(t d_uv/2) is the Euclidean chord divided
    # by separate endpoint factors. Euclidean Ptolemy therefore applies.
    # Divide by exp(t*(a+b)/2) and bound at t=7 for the entire t≥7 tail.
    box, exp_upper = HYPER["sqrt_box"], HYPER["exp_minus_upper"]
    u,v,w,x = opposite
    a,b = box(d[u,v])[0],box(d[w,x])[0]
    left = (1-exp_upper(7*a))*(1-exp_upper(7*b))
    right = Q(0)
    for first, second in (((u,w),(v,x)),((u,x),(v,w))):
        gap = a+b-box(d[first])[1]-box(d[second])[1]
        assert gap > 0
        right += exp_upper(7*gap/2)
    assert left-right > Q(1,25)
    return left-right


def certify(homes,d):
    assert all(d[i,i] == 0 for i in homes)
    assert max(d.values()) >= 1  # spherical shortest-arc domain K ≤ π²/max d < 10
    core = [u for u in homes if u not in (0,10)]
    polys = [minor_polynomial(d,(*core,v)) for v in (0,10)]
    err = tail_bound(d,Q(49))
    assert err < Q(1,10**20)
    boxes = disjoint_zeros(polys,err)
    pair = (7,5,29,0) if 16 in homes else (35,0,18,5)
    margin = hyperbolic_tail(d,pair)
    return boxes,margin


def multiply(a,b):
    corners = (a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(corners),max(corners)


def cos_interval(d,tlo,thi,hyperbolic,tools):
    """Monotone cosine or hyperbolic cosine on the root bracket."""
    if hyperbolic:
        return tools["cosh_box"](tlo**2*d)[0],tools["cosh_box"](thi**2*d)[1]
    curvature = HYPER["READ"]
    assert 0 <= thi**2*d < 9
    def bounded(t):
        k = t*t
        f = curvature["f_mid"](k,d)
        return 1-k*(f+curvature["EPS"]),1-k*f
    return bounded(thi)[0],bounded(tlo)[1]


def cosine(matrix, home, a, b, hyperbolic):
    x,y,z = matrix[home,a],matrix[home,b],matrix[a,b]
    xy = multiply(x,y)
    numerator = (xy[0]-z[1],xy[1]-z[0]) if hyperbolic else (z[0]-xy[1],z[1]-xy[0])
    den = []
    for side in (x,y):
        s,t = multiply(side,side)
        den.append((s-1,t-1) if hyperbolic else (1-t,1-s))
    low,high = multiply(*den)
    assert low > 0
    box = HYPER["sqrt_box"]
    return multiply(numerator,(1/box(high)[1],1/box(low)[0]))


def five_site_control(d):
    """Construct two geometries giving opposite angle changes on five shared observers."""
    sites = (5,7,16,29,10)
    four = sites[:4]
    tools = run_path(str(HERE.parent/"charts.py"))
    p = minor_polynomial(d,sites)
    def evaluate(z):
        total = Q(0)
        for a in reversed(p):
            total = a+z*total
        return total

    readings = []
    for hyperbolic,lower in ((False,"1.79738682"),(True,"7.15025934")):
        lo = Q(lower)
        hi = lo+Q(1,10**8)
        z = 1 if hyperbolic else -1
        a,b = evaluate(z*lo**2),evaluate(z*hi**2)
        err = tail_bound(d,hi**2)
        assert min(a,b) < -err and max(a,b) > err
        g = {(u,v):cos_interval(d[u,v],lo,hi,hyperbolic,tools) for u in four for v in four}
        if hyperbolic:
            for i in range(1,5):
                dl,du = tools["determinant"]([[g[u,v] for v in four[:i]] for u in four[:i]])
                assert (dl>0 if i%2 else du<0)
        else:
            assert hi**2 * max(d[u,v] for u in sites for v in sites) < 9
            HYPER["READ"]["certify_interval"](d,lo**2,hi**2,four)
        # At a zero in the bracket the four-site block is nondegenerate
        # with the required signature. Its sole Schur complement is zero.
        before = cosine(g,16,5,7,hyperbolic)
        after = cosine(g,16,5,29,hyperbolic)
        if hyperbolic:
            assert before[0] > after[1]
        else:
            assert after[0] > before[1]
        readings.append((lo,hi,before,after))
    return readings


def measured():
    # Independent record reader checks and returns the complete price tables.
    return run_path(str(HERE/"read.py"))["measure"]()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panels = measured()
    for name,(homes,row) in panels.items():
        boxes,margin = certify(homes,row)
        print(name,boxes,"signed-curvature boxes excluded; hyperbolic tail margin exceeds",
              f"{(margin*1000).__floor__()/1000:.3f}")
    _,d = panels["3,3,0,0,0",7]
    _,other = panels["4,1,1,0,0",7]
    assert all(d[u,v] == other[u,v] for u,v in d if 0 not in (u,v))
    for lo,hi,start,finish in five_site_control(d):
        approx = [degrees(acos(float((a+b)/2))) for a,b in (start,finish)]
        print(f"Five shared sites: inverse radius in ({float(lo):.8f}, {float(hi):.8f});"
              f" angles to 5 ≈ {approx[0]:.3f}° and {approx[1]:.3f}°.")
