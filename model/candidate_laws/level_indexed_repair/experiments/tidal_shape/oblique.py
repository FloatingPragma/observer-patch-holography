"""Oblique shape from six range readings and exact release controls."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parent/"source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/joint/read.py"))
S = J["S"]


def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-c[(i+1)%3]*b[(i+2)%3])
               for i in range(3))


def shape(d, third):
    # Squared volume of the parallelepiped, in cubed counting units.
    def r(i,j):
        return d.get((i,j),d.get((j,i),0))
    tips = (7,35,third)
    g = [[Q(r(i,18)+r(j,18)-r(i,j),2) for i in tips] for j in tips]
    v2 = det(*g)
    return v2, [Q(r(i,18)**3,v2) for i in tips[:2]] if v2 else []


def survey():
    old = S["read"](J["HERE"].parent/"held.json.gz")
    data = S["read"](J["HERE"]/"books.json.gz")
    roster = old["roster"]
    for name,row in data.items():
        inside = {i:{str(h):row["sales"][str(i)]["books"][str(h)] for h in J["IN"]}
                  for i in J["OUT"]}
        remote = J["forecast"](inside,old["cases"][name]["blank"],roster)
        full = J["actual"](row,roster)
        assert shape(remote,9)[0] == 0 < shape(full,9)[0]
        for label,chart in (("remote",remote),("full",full)):
            vol,ratio = shape(chart,20)
            assert vol > 0
            print(name,label,"exp(2F)",[round(float(x),6) for x in ratio])


def release(j, k, rate, spin):
    # j lists three independent separation columns. k is the symmetric tide.
    def action(x):
        return [sum(a*b for a,b in zip(r,x)) for r in k]
    def velocity(x):
        return [rate*x[0]-spin*x[1],rate*x[1]+spin*x[0],rate*x[2]]
    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))
    a,b,c = j
    u,v,w = map(velocity,j)
    d,e,f = map(action,j)
    volume = det(a,b,c)
    slope = det(u,b,c)+det(a,v,c)+det(a,b,w)
    acc = (det(d,b,c)+det(a,e,c)+det(a,b,f)
           +2*(det(u,v,c)+det(u,b,w)+det(a,v,w)))
    l1 = Q(dot(u,a),dot(a,a))
    l2 = Q(dot(u,u)+dot(d,a),dot(a,a))-2*l1**2
    assert 3*l1==Q(slope,volume)
    return 3*l2-Q(acc,volume)+Q(slope,volume)**2


def check():
    survey()
    j = ((2,0,0),(1,3,0),(-2,1,5))
    for h,s,a,b,c in product((-2,0,3),repeat=5):
        k = ((a,2,1),(2,b,-1),(1,-1,c))
        assert release(j,k,h,s)==2*a-b-c+s*s
    print("243 oblique releases including undetectable first-order rotation pass.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
