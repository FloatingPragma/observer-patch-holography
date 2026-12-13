"""Handoff to the sharp Collider, independent current checks and a full chart test."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import subprocess

import networkx as nx
import numpy as np

from ....electric import repair_terms, swap_term
from ..charged_tags.columns import COLLIDER, digest, check_inputs
from ..charged_tags.measure import encode
from .survey import HERE, Wiring

LOCK = {
    "DESIGN.md": "7993d96ed5d29cd8ccf992a3737b671c89001c4df7cb7e3373a4c0f38e6b52a6",
    "ECHO.md": "023bc9ca1da6ed1d882a6e074ff8c3696d9bcb7474c223c241abfa11e07af53c",
    "stations.json": "9eb34b91e9416107dc7acce8befcc60c605c7431c1133eb92970eec1ddd0ef14",
    "L/docs/LSS/weak-star.js": "e806a9eb9d9afb22662d4d023f18ad50f23ae75a653e2304ed42b6ae50929a21",
    "L/tools/weak-star.mjs": "c681e278be2056dbfaae99479f24be9c4a6ab5059a89a54b95b0fddd8ffdb308",
}


def lock(collider=None):
    if not __debug__:
        raise RuntimeError("Use Python assertions")
    for name, want in LOCK.items():
        if name.startswith("L/") and not collider:
            continue
        actual = collider/name[2:] if name.startswith("L/") else HERE/name
        if digest(actual) != want:
            raise ValueError(f"Wrong receipt or revision {name}")


def chart(wiring):
    """Whole component, including every joined face, by the three-slot dart permutation."""
    component = {i for _, layer in wiring.layers() for i in layer}
    darts = [(int(i),s) for i in wiring.ids for s in range(3)]
    def back(d):
        a, t = d
        return int(wiring.nbr[a,t]), int(wiring.back[a,t])
    native = {}
    sizes = []
    for start in darts:
        if start in native:
            continue
        dart, size = start, 0
        while dart not in native:
            native[dart] = len(sizes)
            size += 1
            i, s = back(dart)
            dart = (i,(s+1)%3)
        assert dart == start and size in (5,6)
        sizes.append(size)
    assert sizes.count(5) == 12
    groups = nx.utils.UnionFind(range(len(sizes)))
    for dart in darts:
        a, t = dart
        if a not in component or t not in wiring.read(a):
            groups.union(native[dart],native[back(dart)])
    area = Counter()
    for k, size in enumerate(sizes):
        area[groups[k]] += F(size,6)
    borders = {}
    for a in component:
        for slot,(b,t,*_) in wiring.read(a).items():
            borders[a,b] = (groups[native[a,slot]],groups[native[b,t]])
    assert len(component)-len(borders)//2+len(area) == 2
    return borders, area


def field_test(stations, level):
    """A unit kick, a prompt circuit, and their blanks. Compare on both chart sizes."""
    actual = {}
    if level != "202":
        borders, area = chart(Wiring(int(level)))
        def coupling(x, y):
            f, g = borders[x]
            p, q = borders[y]
            return F(int(f == p)-int(f == q), area[f])-F(int(g == p)-int(g == q), area[g])
    for s in stations:
        def incidence(ring, edge):
            e = list(zip(ring,ring[1:]+ring[:1]))
            return int(edge in e)-int(edge[::-1] in e)
        for a in s["leaves"]:
            spoke = (a,s["o"])
            assert sum(abs(incidence(r, spoke)) for r in s["rings"]) == 2
        for k,r in enumerate(s["rings"]):
            y = r[4],r[3]
            # The colour arrives at the upper tip, hence f_y is minus one.
            assert swap_term(1,4).flux == -1
            for kick, sign in product([0,1],[-1,0,1]):
                results = []
                for leaf in s["leaves"]:
                    x = leaf,s["o"]
                    local = sum(incidence(ring,x)*incidence(ring,y) for ring in s["rings"])
                    if level != "202":
                        assert coupling(x,y) == local
                    results.append(str(F(kick*local,9)-sign*incidence(r,x)))
                actual.setdefault((k,kick,sign), set()).add(tuple(results))
    return {key:list(next(iter(values))) for key,values in actual.items() if len(values)==1}


def check(data, readings):
    assert set(readings) == set(data["levels"])
    common, routes, counts = None, {}, {}
    for k,r in readings.items():
        config = data["levels"][k]
        assert len(r["columns"]) == len(config["stations"]) == (0 if k=="1" else 3)
        assert len(r["links"]) == len(config["paths"]) == len(r["columns"])
        predicted = field_test(config["stations"],k)
        counts[k] = r["count"]
        for column,station in zip(r["columns"],config["stations"],strict=True):
            assert station["o"] == column["observer"]
            bare = {x:v for x,v in column.items() if x!="observer"}
            if common is None:
                common = bare
            assert bare == common
            assert len(bare["probes"]) == len(predicted) == 18
            assert predicted == {(p["face"],p["kick"],p["sign"]):p["shifts"] for p in bare["probes"]}
            assert bare["gram"] == [[6,-1,-1],[-1,6,-1],[-1,-1,6]]
        routes[k] = []
        for link,path in zip(r["links"],config["paths"],strict=True):
            assert link["ends"] == [path[0],path[-1]] and link["ping"] == [len(path)-1]*2
            assert len(link["accepted"]) == len(link["incomplete"]) == 3
            for j,line in enumerate(link["accepted"]):
                assert j==line["j"]==line["target"]
                assert line["a"]==line["end"]==[1,-3,0,11,6]
                assert line["b"]==line["left"]==[1,-3,0,9,0]
                assert line["moves"]==9*(4*len(path)-6)+3*3+6*9
                assert link["incomplete"][j][2]==-1
            routes[k].append(link)
    assert len(common["births"])==4
    for recorded,term in zip(common["births"],repair_terms(6,0),strict=True):
        assert recorded == dict(left=term.left,right=term.right,coin=term.collar[0],collar=term.collar[1],
                                amplitudeHalves=int(2*term.amplitude),changeThirds=term.flux)
    assert len(common["vertex"])==6
    for n,row in enumerate(common["vertex"]):
        is_neutral, j = divmod(n,3)
        assert len(row)==3
        for kk,outcome in enumerate(row):
            stock = (4 if is_neutral else 5) if kk==j else 6
            stock2 = 5 if is_neutral else 4
            assert outcome["write"] == swap_term(stock,stock2).flux
            assert outcome["prior"] == ([1,-3,0,11,6] if is_neutral else [1,0,-3,11,6])
            assert outcome["post"] == (([1,0,-3,11,6] if is_neutral else [1,-3,0,11,6])
                                       if j==kk else [2,-3,0,10,4])
            assert outcome["target"] == (j if kk==j else -1)
    assert common["permutations"] == [[1,0,2],[0,2,1],[2,1,0]]*2
    assert common["wrong"] == [1,-3,0,9,0] and common["falsePositive"] == [1,0,-3,9,0]
    return dict(release=data["release"],unit="One third charge. Probe load, charge, cut charge, cut load, contrast.",
                appointment="Eigenphases use the separate c4 field comparison. No phase measurement in the sharp kernel.",
                columns=common,counts=counts,links=routes)


def native(collider=COLLIDER):
    lock(collider)
    check_inputs(collider)
    inputs = (HERE/"stations.json").read_text()
    output = subprocess.run(["node",str(collider/"tools/weak-star.mjs")],input=inputs,
                            capture_output=True,text=True)
    if output.returncode:
        raise RuntimeError(output.stderr)
    return check(json.loads(inputs),json.loads(output.stdout))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--collider", type=Path, default=COLLIDER)
    ap.add_argument("--verify",action="store_true")
    args = ap.parse_args()
    receipts = encode(native(args.collider))
    if args.verify:
        assert receipts == (HERE/"columns.json").read_text()
    else:
        print(receipts,end="")
