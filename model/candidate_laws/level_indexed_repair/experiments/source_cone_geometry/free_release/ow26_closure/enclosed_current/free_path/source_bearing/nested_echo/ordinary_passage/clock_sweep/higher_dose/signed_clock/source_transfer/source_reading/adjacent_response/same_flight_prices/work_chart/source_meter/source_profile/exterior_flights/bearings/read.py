"""Recover both turning comparisons from signed purchase and continuation records."""
from fractions import Fraction as Q
from itertools import combinations
import json
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORECAST = run_path(str(HERE / "forecast.py"))
OLD = run_path(str(HERE.parent / "read.py"))
BASE = OLD["BASE"]
load = OLD["load"]
tickets = BASE["BASE"]["tickets"]
route = BASE["P"]["FREE_READ"]["recorded_route"]


def distances(paid, sites, bid):
    result = {}
    for u in sites:
        for v in sites:
            result[u,v] = Q(paid[u][u]+paid[v][v]-paid[u][v]-paid[v][u], 3*bid)
    return result


def euclidean_cos2(d, centre, a, b):
    if a == b:
        return Q(1)
    # Each angle in these measurements is acute.
    numerator = d[centre,a]+d[centre,b]-d[a,b]
    assert numerator > 0
    q = numerator**2/(4*d[centre,a]*d[centre,b])
    assert 0 < q < 1
    return q


def run():
    archive = load(HERE/"books.json.gz")
    predicted = json.loads((HERE/"forecast.json").read_text())
    previous = load(HERE.parent/"books.json.gz")
    sources = load(HERE.parent.parent/"books.json.gz")
    _, _, roster, sink, _ = OLD["P"]["PRIOR"]["input_opening"]()
    for registration in (sources["enrolled"],previous["roster"],archive["roster"]):
        for word, doors in registration.items():
            u = int(word)
            assert u not in roster or roster[u] == doors
            roster[u] = doors
    assert predicted.keys() == archive["panels"].keys()
    result = {}
    for case in FORECAST["CASES"]:
        name = FORECAST["FLIGHTS"]["label"](case)
        if case == FORECAST["FLIGHTS"]["EQUIVALENT"]:
            key = "replacement-at-27"
        else:
            funding = {str(u):n for u,n in zip((5,12,25,35,27),case) if n}
            key, = [n for n,science in sources["cases"].items() if science["funding"] == funding]
        for buyer,(cut,centre,back,side) in FORECAST["JUNCTIONS"].items():
            row = archive["panels"][name][str(buyer)]
            plan = predicted[name][str(buyer)]
            book = previous["flights"][key][str(buyer)]
            prefix, blank = row["prefix"], row["blank"]
            joined = {u:prefix.get(u,"")+blank.get(u,"") for u in prefix.keys()|blank.keys()}
            assert joined == book
            walk,_ = route(buyer,book,roster,sink)
            assert walk[cut-1:cut+1] == [back,centre] and not {5,12,25}&set(walk)
            out = walk[cut+1]
            assert out in (side,back)
            arrival = 3+roster[centre][1].index(back)
            assert bytes.fromhex(prefix[str(centre)]) == bytes([arrival])
            assert sum(len(bytes.fromhex(x)) for x in prefix.values()) == 2*cut
            assert bytes.fromhex(blank[str(centre)])[0] == roster[centre][0].index(out)
            _, quiet = tickets(blank,roster,sink)
            sites = sorted((5,centre,back,side))
            assert (plan["cut"],plan["sites"]) == (cut,sites)
            for n in FORECAST["BIDS"]:
                paid = {}
                for v in sites:
                    sale = row["bids"][str(n)][str(v)]
                    assert sale["grant"][0] == v and sale["grant"][2] == n
                    _, issues = tickets(sale["books"],roster,sink)
                    issues.subtract(quiet)
                    assert all(x>=0 for x in issues.values())
                    paid[v] = issues
                d = distances(paid,sites,n)
                assert [int(d[u,v]*3*n) for u,v in combinations(sites,2)] == plan["squared_numerators"][str(n)]
                c2 = euclidean_cos2(d,centre,back,out)
                az2 = euclidean_cos2(d,centre,5,out)
                result[case,buyer,n] = (out,d,c2,az2)
    first,second,replacement = FORECAST["CASES"]
    for buyer,(_,centre,back,side) in FORECAST["JUNCTIONS"].items():
        for n in FORECAST["BIDS"]:
            response,d,c2,az2 = result[first,buyer,n]
            response2,d2,c22,az22 = result[second,buyer,n]
            assert result[first,buyer,n] == result[replacement,buyer,n]
            assert {response,response2} == {back,side}
            assert (response == back) == (centre == 16)
            if n == 6:
                assert d == d2
            assert az22 > az2
            angle = lambda q: degrees(acos(sqrt(q)))
            print(f"Receiver {centre}, bid {n}: course {180-angle(c2):.2f} to {180-angle(c22):.2f};"
                  f" angle to 5 {angle(az2):.2f} to {angle(az22):.2f} degrees.")
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
