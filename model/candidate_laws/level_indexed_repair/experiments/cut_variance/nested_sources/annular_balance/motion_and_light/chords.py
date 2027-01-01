"""Two overlapping four-marker comparisons. Read paid books first, then analytic controls."""
from fractions import Fraction as Q
from itertools import pairwise
from math import sin, cos, pi, sqrt, fsum, isclose
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
R = run_path(str(ROOT/"read.py"))


def patterns():
    # The parent replay checks the two donor admissions and their witnesses.
    earlier = R["check"]()["backgroundComparisons"]
    kit = run_path(str(ROOT.parent/"read.py"))
    layout = R["load"](R["LAB"]/"books-202-1500.json.gz")
    sites = {int(h): s for h, s in layout["sites"].items()}
    boundaries = list(kit["rims"](sites, layout["sink"]))
    assert {0,3} <= boundaries[3][0]
    out = {}
    for seed, data in R["load"](ROOT/"books.json.gz").items():
        out[seed] = []
        for mask in range(8):
            books = [R["decode"](data["arms"][f"{mask}/{h}"]) for h in (0,3)]
            rows = R["compare"](books, sites, boundaries, range(3,8), kit)["cuts"]
            assert rows[:3] == earlier[f"{seed}/{mask}"]["cuts"]
            bits = []
            for row in rows:
                # Recheck the two cohort decisions from whole words.
                edges = boundaries[row["cut"]][1]
                bit = all(any(books[0].get(h,b"") != books[1].get(h,b"")
                              for h in set(cohort)) for cohort in zip(*edges))
                assert bit == row["sharedBit"]
                bits.append(int(bit))
            out[seed].append(tuple(bits))
    assert set(out) == {"1500","1502"}
    for seed in sorted(out):
        words = ["".join(map(str, bits)) for bits in out[seed]]
        print(seed, "cuts 3 through 7, masks 0 through 7", *words)
        assert words == (["00000","01100","00000","11000",
                          "00000","00100","00000","01000"]
                         if seed == "1500" else ["11111"]*8)
    return out


def weights(radii):
    assert len(radii) == 4 and radii[0] > 0
    bands = list(pairwise(radii))
    assert all(a < b for a,b in bands)
    p = [2*(b**5-a**5)/(5*(b*b-a*a)) for a,b in bands]
    lam = (p[2]-p[1])/(p[2]-p[0])
    assert 0 < lam < 1
    w = (lam, -1, 1-lam)
    assert sum(w) == sum(x*y for x,y in zip(w,p)) == 0
    # Coefficients multiplying beta/(4 pi) at the four markers.
    c = [Q(0)]*4
    for i,(a,b) in enumerate(bands):
        c[i] -= w[i]*a/(b*b-a*a)
        c[i+1] += w[i]*b/(b*b-a*a)
    assert c[0] < 0 < c[1] and c[2] < 0 < c[3]
    return w, c


def power(a,b,n):
    assert n != -1
    return (b**(n+1)-a**(n+1))/(n+1)


def measures(radii, n):
    # Independent integrals for f=x^n. J/pi = 2 int_s^d x f dx.
    # Inserting each of the three closed ray profiles gives these primitives.
    d = radii[-1]
    if n == -3:
        terms = {-1:Q(2), 0:-2/d}
    elif n == 0:
        terms = {0:d*d, 2:-1}
    else:
        assert n == 2
        terms = {0:d**4/2, 4:-Q(1,2)}

    def j(x):
        return sum(coef*x**k for k,coef in terms.items())

    w, c = weights(radii)
    direct = from_shape = from_chords = accum = 0
    for weight,(a,b) in zip(w, pairwise(radii)):
        scale = 2*weight/(b*b-a*a)
        direct += scale*power(a,b,4+n)
        # -int K (x f') dlog x on one band. Accum is K(a).
        if n:
            from_shape -= n*((accum-scale*a**5/5)*power(a,b,n-1)
                             + scale*power(a,b,n+4)/5)
        accum += scale*power(a,b,4)
        j_integral = sum(coef*power(a,b,k+2) for k,coef in terms.items())
        from_chords += scale*(a**3*j(a)-b**3*j(b)+3*j_integral)/2
    from_markers = sum(t*2*x**(n+4)/(n+5) for t,x in zip(c,radii))
    assert accum == 0 and from_shape == direct == from_chords == from_markers
    assert (direct == 0) == (n in (-3,0))
    return direct


def echo(d,y,u,v):
    # For f=u+v*x^2, divide the normalized echo change by (d^2-y^2)^(3/2).
    # Integrate the straight chord's index relative to the surface reading.
    q = d*d-y*y
    optical = 2/d*(u*(1-Q(1,3))+v/2*(d*d+y*y-2*y*y/3-q/5))
    # Independent angular prediction from the integrated deflection.
    angular = 4/(3*d)*(u+v*(d*d-2*q/5))
    assert optical == angular != 0
    return angular



def angular_control():
    # Evaluate the transverse index gradient along each flat reference
    # chord independently of the analytic J used in measures(). For the
    # inverse-square term use z=y tan(theta) to avoid a narrow peak.
    from math import atan, tan
    d = 5.0
    def simpson(f, a, b, n):
        h = (b-a)/n
        return h/3 * (f(a)+f(b)+fsum((2+2*(i%2))*f(a+i*h) for i in range(1,n)))
    for n in (-3,0,2):
        for s in (1.,2.,3.,4.):
            # Substitute y^2=s^2+(d^2-s^2) sin^2(theta) in the outer integral.
            length = sqrt(d*d-s*s)
            def integrate(theta):
                y = sqrt(s*s+length**2*sin(theta)**2)
                half = length*cos(theta)
                ray = simpson(lambda t: (y*y+(y*tan(t))**2)**(n/2)*y/(cos(t)**2),
                              0.,atan(half/y),128)
                return 4*length*cos(theta)*ray
            result = simpson(integrate,0.,pi/2,256)/pi
            expected = 2*(d**(2+n)-s**(2+n))/(2+n)
            assert isclose(result, expected, rel_tol=2e-6)
    print("Twelve independent chord integrations agree within two parts per million.")


def check():
    bits = patterns()
    angular_control()
    for r in (tuple(map(Q,(1,2,3,4,5))), (Q(1,3),Q(1),Q(7,5),Q(11,4),Q(5))):
        windows = (r[:4],r[1:])
        coefficients = [weights(x)[1] for x in windows]
        for x in windows:
            for n in (-3,0,2):
                measures(x,n)
            echo(x[-1], x[1], Q(1,2), Q(-3,7))
        for mask,idx in ((7,1),(5,2)):
            assert bits["1500"][mask] == tuple(int(i==idx) for i in range(5))
            ratio = coefficients[1][idx-1]/coefficients[0][idx]
            assert ratio < 0
            print("Control radii", *(str(x) for x in r), "mask", mask, "transfer", ratio)
            # Marker gains vary. Each gain stays fixed between the two windows.
            for gain in ((1,)*5, (7,11,2,5,3)):
                def contrast(seed,m,k):
                    return sum(t*bit/g for t,bit,g in
                               zip(coefficients[k], bits[seed][m][k:k+4], gain[k:k+4]))
                first, held = (contrast("1500",mask,k) for k in (0,1))
                assert first*held < 0 and held == ratio*first
                for k in (0,1):
                    q1,q5,q7 = (contrast("1500",m,k) for m in (1,5,7))
                    assert q1 == q5+q7
                    assert len({contrast("1502",m,k) for m in range(8)}) == 1
                # Let the active marker's gain double between windows.
                assert held/2 != ratio*first


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
