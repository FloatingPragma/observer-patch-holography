"""Match the signed local contacts and actual range purchases on one free flight."""
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE/"forecast.py"))
F = P["F"]


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def positive_pivots(matrix):
    """Sylvester elimination using exact Schur complements on a symmetric Gram matrix."""
    matrix = [[Fraction(e) for e in row] for row in matrix]
    pivots = []
    while matrix:
        pivot = matrix[0][0]
        assert pivot > 0
        pivots.append(pivot)
        matrix = [[matrix[i][j]-matrix[i][0]*matrix[0][j]/pivot
                   for j in range(1,len(matrix))] for i in range(1,len(matrix))]
    return pivots


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    prediction = json.loads((HERE/"forecast.json").read_text())
    old = read(HERE.parent/"books.json.gz")
    new = read(HERE/"books.json.gz")
    flights = read(HERE.parents[1]/"books.json.gz")
    data,roster,*_ = P["P"]["P"]["inputs"]()
    sink = data["sink"]
    for base in (old,new):
        for u,v in base["roster"].items():
            assert int(u) not in roster or roster[int(u)]==v
            roster[int(u)] = v
    for q in ("95","97"):
        pages = flights[q]["12-14"]["12"]
        path,_ = F["P"]["FREE_READ"]["recorded_route"](12,pages,roster,sink)
        for a,b in ((33,52),(16,7)):
            indices = [i for i in range(len(path)-2) if path[i:i+3]==[a,b,a]]
            assert len(indices)==int(q=="97")
            if q=="97":
                tape = list(bytes.fromhex(pages[str(b)]))
                pair = [3+roster[b][1].index(a),roster[b][0].index(a)]
                assert sum(tape[i:i+2]==pair for i in range(len(tape)-1))==1
    assert new["books"].keys()==prediction.keys()=={"6","12","24"}
    for k,tapes in new["books"].items():
        assert set(tapes)=={"16","33"}
        bids = old["books"]["97"]["bids"][k]
        assert not set(tapes)&set(bids)
        n = {int(u):F["BASE"]["tickets"](t,roster,sink)[1] for u,t in (tapes|bids).items()}
        def square(a,b):
            return n[a][a]+n[b][b]-n[a][b]-n[b][a]
        values = {u:square(5,u) for u in (7,16,33,52)}
        assert values=={int(u):v for u,v in prediction[k].items()}
        assert 0<values[33]<values[52] and 0<values[7]<values[16]
        # Additional geometric comparison requested after the range forecast.
        for a,b in ((33,52),(16,7)):
            ra,rb,chord = square(5,a),square(5,b),square(a,b)
            assert chord>0
            twice_dot = ra-rb-chord
            four_det = 4*ra*rb-(ra+rb-chord)**2
            print(k, a,b,"squared numerators",ra,rb,chord,"twice radial dot numerator",twice_dot,
                  "four triangle Gram determinant numerator",four_det)
            assert four_det>0 and twice_dot<0
        centers = {u:tuple(square(u,a)-square(u,b)-square(a,b) for a,b in ((33,52),(16,7)))
                   for u in n}
        assert {u for u,both in centers.items() if max(both)<0}==n.keys()-{7,52}
        if k=="24":
            assert centers[5]==centers[25]==(-53,-39)
        sites = sorted(n.keys()-{5})
        gram = [[square(5,u)+square(5,v)-square(u,v) for v in sites] for u in sites]
        pivots = positive_pivots(gram)
        print("full Euclidean work rank",len(pivots),"for",len(sites)+1,"priced homes")
        assert len(pivots)==8
        # For five hypothetical 3-D points, take a unit affine dependence x.
        # It has xᵀD'x=0. If all numerator errors are ≤e, |xᵀ(D−D')x|≤4e
        # since sum_{i≠j}|x_i x_j|≤4. The positive matrix below proves −xᵀDx>4e.
        e,homes = {"6":(3,(5,7,16,25,52)), "12":(7,(5,7,25,33,35)),
                   "24":(15,(5,16,18,25,52))}[k]
        *basis,origin = homes
        reduced = [[square(origin,i)+square(origin,j)-square(i,j)-4*e*(1+int(i==j))
                    for j in basis] for i in basis]
        assert len(positive_pivots(reduced))==4
        print("3D simultaneous squared-range error exceeds",e,"/",3*int(k),"on",homes)


if __name__=="__main__":
    main()
