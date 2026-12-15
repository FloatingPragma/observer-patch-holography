"""Use the four-receiver kinetic records to forecast a two-receiver electric twist."""

from math import cos, sin, sqrt

HOLDS = (9, 23)
SEED = 1013
TRIALS = 8_000_000


def forecast(charged, angle):
    out = []
    for row in charged["rows"]:
        a, b = row["rest"]
        x, y = row["readings"][0]["kinetic"]
        c, d = (x*x+2*a*x)/2, (y*y+2*b*y)/2
        for n in HOLDS:
            lo, hi = n*angle[0], n*angle[1]
            if not 0 < lo < hi < 1:
                raise ValueError("Check the two active momentum ports")
            fast = (sqrt(a*a+4*c*cos(hi/2)**2), sqrt(b*b+4*d*cos(lo/2)**2))
            slow = (sqrt(a*a+4*c*sin(lo/2)**2), sqrt(b*b+4*d*sin(hi/2)**2))
            out.append(dict(field=row["field"], holds=n, angle=(lo, hi),
                            predicted=(fast[0]-slow[1], fast[1]-slow[0])))
    return out
