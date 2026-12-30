"""Decode all six bilateral work surveys at one incoming receipt."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import isqrt
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent/"read.py"))
DESIGN = run_path(str(HERE/"forecast.py"))
CHART = run_path(str(HERE.parent/"charts.py"))


def measure():
    old = P["load"](HERE.parent/"books.json.gz")
    new = P["load"](HERE/"books.json.gz")
    expected = json.loads((HERE/"forecast.json").read_text())
    _,_,roster,sink,_ = P["OLD"]["P"]["PRIOR"]["input_opening"]()
    for reg in (old["roster"],new["roster"]):
        for key,doors in reg.items():
            assert int(key) not in roster or roster[int(key)] == doors
            roster[int(key)] = doors
    result = {}
    for case in P["FORECAST"]["CASES"]:
        name = P["FORECAST"]["FLIGHTS"]["label"](case)
        for buyer, (_,home,back,side) in P["FORECAST"]["JUNCTIONS"].items():
            row = old["panels"][name][str(buyer)]
            fresh = new["panels"][name][str(buyer)]
            assert row["prefix"] == fresh["prefix"] and row["blank"] == fresh["blank"]
            _, quiet = P["tickets"](fresh["blank"],roster,sink)
            original, added = row["bids"]["6"],fresh["bids"]["6"]
            assert set(original).isdisjoint(added) and set(added)=={"0","10"}
            sites = sorted((5,home,back,side,*DESIGN["EXTRA"]))
            paid = {}
            for site,sale in (original|added).items():
                assert sale["grant"][0]==int(site) and sale["grant"][2]==6
                _, amount = P["tickets"](sale["books"],roster,sink)
                amount.subtract(quiet)
                assert all(v>=0 for v in amount.values())
                paid[int(site)] = amount
            d = P["distances"](paid,sites,6)
            observe = [d[u,v]*18 for u,v in combinations(sites,2)]
            assert expected[name][str(buyer)] == dict(sites=sites,squared=observe,denominator=18)
            result[name,buyer] = sites,d
    return result


def geometries(sites,d):
    origin = sites[0]
    gram = [[(d[origin,u]+d[origin,v]-d[u,v],)*2 for v in sites[1:]] for u in sites[1:]]
    assert all(CHART["determinant"]([row[:n] for row in gram[:n]])[0] > 0 for n in range(1,6))
    # The closed 3D chamber construction requires positive tube lengths and
    # triangle slacks greater than twice the chamber inradius (one sixteenth).
    scale = 100000
    bounds = {edge:isqrt((value*scale**2).__floor__()) for edge,value in d.items()}
    assert min(d[u,v] for u,v in combinations(sites,2)) > Q(1,8)**2
    assert all(Q(bounds[i,j]+bounds[j,k]-bounds[i,k]-1,scale) > Q(1,8)
               for i,j,k in permutations(sites,3))


def summary():
    result = measure()
    first,second,replacement = (P["FORECAST"]["FLIGHTS"]["label"](v) for v in P["FORECAST"]["CASES"])
    for buyer in P["FORECAST"]["JUNCTIONS"]:
        sites,d = result[first,buyer]
        assert result[replacement,buyer] == (sites,d)
        assert result[second,buyer][0] == sites
        other = result[second,buyer][1]
        for values in (d, other):
            geometries(sites,values)
        changed = [(i,j,18*d[i,j],18*other[i,j]) for i,j in combinations(sites,2) if d[i,j]!=other[i,j]]
        assert changed and all(i==0 for i,j,_,_ in changed)
        print("Launch",buyer,"changed pair numerators over 18:",[(i,j,int(a),int(b)) for i,j,a,b in changed])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    summary()
