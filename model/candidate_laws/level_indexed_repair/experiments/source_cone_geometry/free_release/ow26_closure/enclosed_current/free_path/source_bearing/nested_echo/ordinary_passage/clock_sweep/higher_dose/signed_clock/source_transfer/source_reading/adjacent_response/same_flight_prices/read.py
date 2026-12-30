"""Read work ranges directly from signed books and test the moves of the actual donor."""
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE/"forecast.py"))
F = P["F"]


def compare_steps(a,b,c):
    """Sign of the first square-root increment minus the second, by exact integer arithmetic."""
    t = 4*b-a-c
    if t < 0:
        return -1
    diff = t*t - 4*a*c
    return int(diff > 0) - int(diff < 0)


def below_half(a,b,c):
    """2(√c−√b) < √b−√a in integer arithmetic."""
    left = 9*b-a-4*c
    return left > 0 and left*left > 16*a*c


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    expected = json.loads((HERE/"forecast.json").read_text())
    record = json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    flights = json.loads(gzip.decompress((HERE.parent/"books.json.gz").read_bytes()))
    data, roster, _, _, old, _ = P["P"]["inputs"]()
    for name,doors in record["roster"].items():
        u = int(name)
        assert u not in roster or roster[u] == doors
        roster[u] = doors
    sink = data["sink"]
    def issues(t):
        return F["BASE"]["tickets"](t,roster,sink)[1]
    paths = {q:F["P"]["FREE_READ"]["recorded_route"](12,x["12-14"]["12"],roster,sink)[0]
             for q,x in flights.items()}
    assert paths["95"][:2] == [12,25] and paths["97"][:2] == [12,5]
    # Retrospective linkage to the prior independently recorded q98 donor-0 flight.
    before = {}
    for q in ("97","98"):
        panel = data["panels"][q]
        baseline = old["books"][q]["flights"]["0"]
        before[q] = {}
        for u in ("7","18","35","52"):
            opening = panel["source"].get(u,"") + panel["trials"]["18/1/1"]["books"].get(u,"")
            before[q][u] = opening + (baseline.get(u,"") if q=="97" else "")
    donor12 = flights["97"]["12-14"]["12"]
    donor0 = old["books"]["98"]["flights"]["0"]
    previous = F["P"]["FREE_READ"]["recorded_route"](0,donor0,roster,sink)[0]
    assert len(previous)==len(paths["97"])==41 and previous[1:]==paths["97"][1:]
    assert previous[:2]==[0,5] and paths["97"][:2]==[12,5]
    for u, credit in (("7",91),("18",52),("35",35),("52",32)):
        assert (before["97"][u] == before["98"][u]) == (u!="7")
        assert all(sum(op>=3 for op in bytes.fromhex(before[q][u]))==credit for q in before)
        assert donor12[u] == donor0[u]
    four = [7,18,35,52]
    for q,walk in paths.items():
        assert sum(walk[i:i+4] == four for i in range(len(walk)-3)) == int(q=="97")
    assert record["books"].keys() == expected.keys() == paths.keys() == {"95","97"}
    for q,row in record["books"].items():
        assert len(row["opening"]) == 2 and not row["opening"][0]
        assert issues(row["opening"][1]) == {388:1}
        assert row["bids"].keys() == {"6","12","24"}
        for k,book in row["bids"].items():
            assert set(map(int,book)) == set(P["SITES"])
            n = {u:issues(book[str(u)]) for u in P["SITES"]}
            r = {u:n[u][u]+n[5][5]-n[u][5]-n[5][u] for u in P["SITES"]}
            assert r == {int(u):v for u,v in expected[q][k].items()}
            assert 0 == r[5] < r[12] < r[25]
            a,b,c,d = (r[u] for u in four)
            if q=="97":
                assert a < b < c <= d
                assert compare_steps(a,b,c) == compare_steps(b,c,d) == 1
                assert below_half(a,b,c) and below_half(b,c,d)
                assert (d==c) == (k=="24")
            if q=="95" and k=="6":
                assert c<b
            if q=="95" and k=="12":
                assert 0 < b < c < d and compare_steps(b,c,d) == -1
            print(q,k,"12,25",r[12],r[25],"7,18,35,52",a,b,c,d,"denominator",3*int(k))


if __name__ == "__main__":
    main()
