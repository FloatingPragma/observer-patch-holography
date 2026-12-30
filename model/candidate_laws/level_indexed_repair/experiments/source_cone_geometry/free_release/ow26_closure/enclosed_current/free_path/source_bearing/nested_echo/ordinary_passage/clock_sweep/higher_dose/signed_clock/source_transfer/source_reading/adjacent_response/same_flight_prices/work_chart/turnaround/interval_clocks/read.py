"""Read the registered source and clock comparisons from bilateral local journals."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE/"forecast.py"))
D = run_path(str(F["PROFILE"]/"read.py"))
EXT = run_path(str(F["PROFILE"]/"exterior_flights"/"read.py"))
ROUTE = EXT["BASE"]["P"]["FREE_READ"]["recorded_route"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def compare_order(left, right):
    earlier = [a < b for a,b in zip(left,right)]
    switches = sum(a != b for a,b in zip(earlier,earlier[1:]))
    return earlier, switches


def fractional_date(s, j):
    z = s * 2**j
    return z / (1+z)


def check_all_pairs(actual_a, actual_b, dates_a, dates_b):
    assert all(x != y for x in dates_a for y in dates_b)
    assert [(a<b) for a in actual_a for b in actual_b] == [
        (x<y) for x in dates_a for y in dates_b]


def register(roster, enrolled):
    for label, contacts in enrolled.items():
        home = int(label)
        assert home not in roster or roster[home] == contacts
        roster[home] = contacts


def earlier_study(roster, sink):
    prior = load(F["PROFILE"]/"books.json.gz")
    shots = load(F["PROFILE"]/"exterior_flights"/"books.json.gz")
    register(roster,prior["enrolled"])
    register(roster,shots["roster"])
    pilot, = [k for k,r in prior["cases"].items() if r["funding"]=={"12":1,"25":4}]
    archive_counts = Counter()
    affected = Counter()
    for key, probes in shots["flights"].items():
        for buyer, books in probes.items():
            route,_ = ROUTE(int(buyer),books,roster,sink)
            visits = defaultdict(list)
            for j,u in enumerate(route[1:],1):
                visits[u].append(j)
            if key == pilot and buyer == "7":
                a,b = visits[5], visits[7]
                assert (a,b)==([2,14,16,18], [4,6,10,20,62])
                # Parameters and offsets fixed by the original eight-receipt plan.
                five = [fractional_date(Fraction(3),i)-Fraction(3,4) for i in range(len(a))]
                seven = [fractional_date(Fraction(1,24),i)-Fraction(1,25) for i in range(len(b))]
                offset = (five[1]-seven[2])/2
                check_all_pairs(a,b,five,[t+offset for t in seven])
            largest = 0
            for u,v in combinations([n for n in visits if len(visits[n])>=4],2):
                _, switches = compare_order(visits[u],visits[v])
                if switches>=3:
                    archive_counts[switches] += 1
                largest = max(largest,switches)
            for cutoff in (3,4):
                affected[cutoff] += largest>=cutoff
    assert archive_counts == {3:202,4:9} and affected == {3:19,4:3}
    print("Eight calibration receipts fit. The ninth recorded receipt has no equal-ordinal partner.")
    print("Archive census: 211 observer pairs on 19 flights exceed two order changes; nine on three exceed three.")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE/"books.json.gz")
    expected = json.loads((HERE/"forecast.json").read_text())
    _,_,roster,sink,_ = F["F"]["PRIOR"]["input_opening"]()
    register(roster,data["enrolled"])
    earlier_study(roster,sink)
    table = D["F"]["codebook"](roster)
    opening = table[D["query_code"](data["initial"],roster)]
    assert len(expected)==len(data["trials"])==2
    for trial, forecast in zip(data["trials"],expected,strict=True):
        boundary = {str(v):trial["science"].get(str(v),"") for v in D["OUTSIDE"]}
        amounts,_,_ = D["decode"](boundary,trial["questions"],opening,table,roster)
        assert list(amounts)==forecast["amounts"]
        assert {str(u):n for u,n in zip(D["HOMES"],amounts) if n}==trial["funding"]
        route,_ = ROUTE(7,trial["flight"],roster,sink)
        assert route == forecast["walk"]
        a,b = (F["arrivals"](route,u) for u in (0,16))
        assert a==forecast["receiver0"] and b==forecast["receiver16"]
        for station, steps in ((0,a),(16,b)):
            takes = [op for op in bytes.fromhex(trial["flight"][str(station)]) if op>=3]
            assert [roster[station][1][op-3] for op in takes] == [route[j-1] for j in steps]
        earlier, changes = compare_order(a,b)
        if amounts==(5,6,1):
            assert earlier==[True,False,True,True,False,True,True] and changes==4
        else:
            assert amounts==(5,7,0) and earlier==[False]*4 and changes==0
            # An existence witness chosen from the control's predicted ordinals.
            # The two local interval charts are increasing fractional functions of 2**j.
            dates0 = [3+Fraction(96*(2**j-1),1+3*2**j) for j in range(len(a))]
            dates16 = [Fraction(512*2**j,512+2**j) for j in range(len(b))]
            check_all_pairs(a,b,dates0,dates16)
        print(amounts,len(route)-1,"matched transfers; observers 0 and 16 recorded",changes,"switches")


if __name__=="__main__":
    main()
