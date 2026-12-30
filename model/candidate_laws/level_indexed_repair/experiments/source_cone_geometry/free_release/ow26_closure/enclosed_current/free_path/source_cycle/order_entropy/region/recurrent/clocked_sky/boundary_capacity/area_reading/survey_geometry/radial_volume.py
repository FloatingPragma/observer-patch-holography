"""Check a conditional area bound and radial echoes on the unprobed donor cohorts."""
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "read.py"))


def product(x, y):
    """Multiply exact coefficients of 1 and sqrt(3) for the equality example."""
    a,b = x
    c,d = y
    return a*c+3*b*d, a*d+b*c


def area_bounds():
    # These squared radii are checked separately against the observed matrices.
    r7 = (Q(1),Q(1),Q(1,3))
    r65 = (Q(1,3),Q(1),Q(1))
    assert r7[0]*(r7[1]+r7[2]) == 2*r65[0]*(r65[1]+r65[2]) == Q(4,3)
    assert 1-Q(8,9) == Q(1,3)**2 and 2*(1-Q(1,3)) == 1+Q(1,3)
    # For normalized projected squared lengths X,Y <= 1, XY >= d, the
    # donor-7 lower envelope decreases in X and Y for d >= 2/3:
    # Y²-3(XY-d) >= (1-Y)(2-Y)+3d-2; 3X²-(XY-d) >= 3d²-(1-d).
    floor = Q(2,3)
    assert 3*floor-2 == 0 and 3*floor**2-(1-floor)>0
    # At equality both v,w are perpendicular to u and have relative-angle
    # cosine +s or -s according to donor, with (1+sqrt(3))*s = 1.
    s = (Q(-1,2),Q(1,2))
    assert product((1,1),s) == (1,0)
    assert product(s,s) == (1,Q(-1,2))
    assert product((0,Q(1,2)),(0,Q(1,2))) == (Q(3,4),0)
    assert Q(2,3)**2 < Q(3,4) < Q(8,9)**2
    return r7,r65


def main():
    r7,r65 = area_bounds()
    rec = G["SPEC"]["REC"]
    panel = G["SPEC"]["R"]["load"](rec.parents[2]/"books.json.gz")["2026/1"]
    sky = rec/"clocked_sky"
    warm = len(G["SPEC"]["F"]["LAB"]["WARM"])
    patterns = ((7,0,33),(7,0,65,0,33),(65,0,33))
    trials = (
        ("equal",sky/"continuous/books.json.gz",864,(8,4,12)),
        ("fixed",sky/"boundary_capacity/fixed-books.json.gz",3456,(48,24,24)),
        ("plus",HERE.parent/"plus-books.json.gz",1728,(34,17,3)),
        ("minus",HERE.parent/"minus-books.json.gz",2160,(2,1,51)),
    )
    for name,path,n,expected in trials:
        book = json.loads(gzip.decompress(path.read_bytes()))
        rows = list(G["routes"](panel,book))[warm:warm+n]
        assert len(rows) == n
        matrices = G["signed_spokes"](panel,rows)
        for door in (0,1):
            hits = Counter(tuple(route) for route,mark,_ in rows
                           if mark==(33,door) and route[0] in (7,65))
            assert hits == dict(zip(patterns,expected,strict=True))
            for donor,radii in ((7,r7),(65,r65)):
                M = matrices[door,donor]
                assert tuple(M[i][i] for i in range(3)) == radii
                assert all(M[i][j] == 0 for i in range(3) for j in range(3) if i!=j)
        print(name,"on each numbered 33 mark, unprobed route counts",expected)
    print("Sharp squared-volume floor for strict area ordering: sqrt(3)/2.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
