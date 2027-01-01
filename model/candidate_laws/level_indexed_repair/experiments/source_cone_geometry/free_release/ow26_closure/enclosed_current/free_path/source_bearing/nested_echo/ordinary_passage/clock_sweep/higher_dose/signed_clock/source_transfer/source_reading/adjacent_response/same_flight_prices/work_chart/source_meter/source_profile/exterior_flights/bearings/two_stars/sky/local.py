"""Use only 18's words for the predictions. Check the witnesses separately."""
from fractions import Fraction as Q
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE/"read.py"))
R, P, AXES, PAIRS = (S[k] for k in ("R","P","AXES","PAIRS"))


def column(word, priority):
    codes = bytes.fromhex(word)
    assert all(x < 6 for x in codes)
    out = sum(x < 3 for x in codes)
    return [3*codes.count(3+priority.index(h))-out for h in AXES]


def local(words, blank, priority, q):
    # The delivery code at 18 identifies the payer. No peer issue count enters.
    cols = {}
    for donor,word in words.items():
        cols[donor] = [x-y for x,y in zip(column(word,priority), column(blank,priority))]
        assert sum(cols[donor]) == (-3*q if donor == 18 else 0)
    # Each direct receipt from a given neighbour stands for three of its issues.
    radial = [cols[h][i]-cols[18][i] for i,h in enumerate(AXES)]
    across = [cols[AXES[i]][i]-cols[AXES[j]][i]+cols[AXES[j]][j]-cols[AXES[i]][j]
              for i,j in PAIRS]
    return cols, radial+across


def cosine_band(raw, i):
    # Angle to axis 9. In units of 1/(3q), numerator error <= 2+2+4.
    a,b,c = raw[i], raw[2], raw[4+i]
    assert min(a,b) > 2 and a+b-c > 8
    return (Q((a+b-c-8)**2, 4*(a+2)*(b+2)),
            Q((a+b-c+8)**2, 4*(a-2)*(b-2)))


def centered(m,t):
    sums = [sum(row)/3 for row in m]
    mean = sum(sums)/3
    return [[m[i][j]-t*(sums[i]+sums[j])+t*t*mean for j in range(3)] for i in range(3)]


def plane_test(m):
    # The angle between a pair of vectors is unaffected by an overall length unit.
    # Bound every matrix element for the whole centering interval on each subinterval.
    sums = [sum(row)/3 for row in m]
    mean = sum(sums)/3
    count = 128
    for k in range(count):
        mid = Q(2*k+1,2*count)
        a = centered(m,mid)
        err = [[abs(2*mid*mean-sums[i]-sums[j])/(2*count)+abs(mean)/(4*count**2)
                for j in range(3)] for i in range(3)]
        ratios = []
        for i in (0,1):
            lo,hi = a[i][i]-err[i][i], a[i][i]+err[i][i]
            x,y = a[i][2]-err[i][2], a[i][2]+err[i][2]
            assert lo > 0
            ratios.append((x*abs(x)/(hi if x >= 0 else lo), y*abs(y)/(lo if y >= 0 else hi)))
        assert ratios[0][1] < ratios[1][0]
    a = centered(m,Q(1))
    assert all(sum(row)==0 for row in a)
    assert all(a[i][j] < 0 for i,j in PAIRS)
    return [degrees(acos(a[i][j]/sqrt(a[i][i]*a[j][j]))) for i,j in PAIRS]


def product_bounds(pred):
    # Nine times the squared centroid distances, in 1/(3q) units.
    across = pred[3:]
    lengths = [2*sum(across)-3*x for x in reversed(across)]
    assert lengths == [55386,51129,55377]
    # Each transverse reading has an error of at most four counts.
    a,b,c = lengths
    assert Q(min(a,c)-20,b+20) > Q(104,100)**2
    assert Q(max(b,c)+20,a-20) < Q(1001,1000)**2


def check():
    data = S["read"](HERE/"held.json.gz")
    later = S["read"](HERE/"transfer.json.gz")
    small = S["read"](HERE/"sky.json.gz")
    priority = data["roster"]["18"][1]
    assert set(priority) == set(AXES)
    totals = [0]*6
    shared = None
    checks = 0
    for name, large in data["cases"].items():
        for trial in (large,small["cases"][name],*later[name].values()):
            menu = trial["sales"]
            if "18" in menu:
                menu = {"2880":menu}
            for n,sales in menu.items():
                q = int(n)
                columns, pred = local({int(k):v["books"]["18"] for k,v in sales.items()},
                                      trial["blank"]["18"],priority,q)
                checks += 1
                if q == 5760:
                    assert columns == {7:[5925,-2424,-3501],35:[-3070,6098,-3028],
                                       9:[-3542,-2423,5965],18:[-5989,-5344,-5947]}
                    assert columns[7][0]*columns[35][1] != columns[7][1]*columns[35][0]
                    assert cosine_band(pred,0)[1] < cosine_band(pred,1)[0]
                    product_bounds(pred)
                    if shared is None:
                        shared = pred
                    assert shared == pred
                # Open the other observers' books only to score the local predictions.
                pairs = [(18,i) for i in AXES]+[(AXES[i],AXES[j]) for i,j in PAIRS]
                truth = [3*q*R["squared"](sales,i,j,q) for i,j in pairs]
                errors = [abs(a-b) for a,b in zip(pred,truth)]
                assert all(e <= limit for e,limit in zip(errors,[2,2,2,4,4,4]))
                totals = list(map(max,totals,errors))
                if q == 5760:
                    m = [[Q(0)]*3 for _ in range(3)]
                    for i in range(3):
                        m[i][i] = truth[i]/(3*q)
                    for k,(i,j) in enumerate(PAIRS):
                        m[i][j] = m[j][i] = (truth[i]+truth[j]-truth[k+3])/(6*q)
                    assert P["positive"](m)
                    print(name, "angles after removing the mean", plane_test(m))
    assert checks == 21 and totals == [1,2,2,3,4,4]
    print("Local predictions at 5760",shared)
    print("Worst errors in 126 comparisons",list(map(int,totals)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
