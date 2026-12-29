"""Compare in-flight work, face challenges, and the input-independent curvature test."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
FIELD = runpy.run_path(str(HERE.parent / "field_release/read.py"))
load, tickets, field = (FIELD[k] for k in ("load", "tickets", "face_read"))
GATE, INLET, OUTLET = 2011, 1994, 2004


def delta(a, b):
    assert all(b.get(k, "").startswith(v) for k, v in a.items())
    return {u: t[len(a.get(u, "")):] for u,t in b.items() if a.get(u, "") != t}


def sub(a, b):
    return tuple(x-y for x,y in zip(a, b, strict=True))


def main():
    data = load(HERE / "books.json.gz")
    archive = load(HERE.parent / "field_release/books.json.gz")
    faces, roster, rows = data["faces"], data["roster"], data["rows"]
    assert faces == archive["faces"] and len(rows) == 21
    boundary = set(faces[0]) | set(faces[1])
    assert len(boundary) == 10 and GATE not in boundary
    assessments = {}
    continuations = set()
    for key, row in rows.items():
        sense, configuration, source = key.split("/")
        assert row["grant"] == {"flight": 1940, "local": INLET, "dark": 189}[source]
        cut = row["cut"]
        prefix = cut["history"]
        flow = tickets(prefix, roster)
        dark = source == "dark"
        assert (flow[INLET,GATE], sum(n for (u,v),n in flow.items() if u == GATE)) == (
            int(not dark), 0)
        assert not set(map(str, data["dormant"][sense])) & prefix.keys()
        if dark:
            assert prefix == row["capture"] == {}
        else:
            assert prefix[str(GATE)] == bytes([3+sorted(roster[str(GATE)]).index(INLET)]).hex()
            if source == "flight":
                reference = archive["runs"][sense+"/flight"][0]["history"]
                assert row["capture"] == reference
                assert flow[1940,2035] == 1 and flow.total() == {"1":5, "-1":7}[sense]
            else:
                assert flow == Counter({(INLET,GATE):1})
            more = delta(prefix, row["capture"])
            onward = tickets(more, roster)
            assert onward[GATE,OUTLET] == onward[417,160] == 1
            continuations.add(tuple(sorted(more.items())))
        b = tuple(field(f, cut, roster) for f in faces)
        cost = {}
        assert set(map(int, row["prices"])) == boundary | {GATE}
        for name, attempts in row["prices"].items():
            u = int(name)
            assert all(retry == [False,{}] for retry in attempts[:-1])
            ok, proof = attempts[-1]
            task = tickets(proof,roster)
            assert ok and task.total() == 1 and len(task) == 1
            payer, payee = next(iter(task))
            assert u == payer
            cost[u] = len(attempts)-1
            if u == GATE:
                assert payee == OUTLET
            else:
                independently_paid = cut["doorReports"][name]
                ready = next(k for k in bytes.fromhex(independently_paid[name]) if k < 3)
                assert roster[name][ready] == payee
        assert all(cost[u] == 1 + int(u == 1992) for u in boundary)
        assert cost[GATE] == int(dark)
        assessments[sense,configuration,source] = (b,1-cost[GATE])
    assert len(continuations) == 1

    directions = []
    for sense, settings, displacement in (
        ("1", ("002000", "002001", "102000", "010021"), (-2,2)),
        ("-1", ("0002", "0021", "0022"), (4,1)),
    ):
        base = []
        square_differences = []
        for name in settings:
            blank, dry = assessments[sense,name,"dark"]
            initial, direct = assessments[sense,name,"local"]
            final, science = assessments[sense,name,"flight"]
            assert blank == initial and (dry,direct,science) == (0,1,1)
            assert sub(final,initial) == displacement
            base.append(initial)
            square_differences.append(sum(x*x for x in final)-sum(x*x for x in initial))
        assert sub(base[1],base[0]) == (1,0) and sub(base[2],base[0]) == (0,1)
        if sense == "1":
            assert base == [(2,1),(3,1),(2,2),(4,-1)]
            assert assessments[sense,settings[3],"flight"][0] == base[0]
        else:
            assert base == [(0,1),(1,1),(0,2)]
        assert square_differences == ([4,0,8,-12] if sense=="1" else [19,27,21])
        directions.append(displacement)
        print(sense, "initial pair", base, "flight shift", displacement,
              "unit squared-norm contrast", square_differences)
    a,b = directions
    det = a[0]*b[1]-a[1]*b[0]
    assert det == -10
    inverse = ((F(b[1],det),F(-b[0],det)), (F(-a[1],det),F(a[0],det)))
    assert inverse == ((F(-1,10),F(2,5)),(F(1,5),F(1,5)))
    print("Every flight and last-link substitute: one grant saved at 2011, unchanged prices at all ten face stations.")
    print("Determinant -10: zero quadratic curvature in the two-face work model. Linear terms and additional field variables remain open.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
