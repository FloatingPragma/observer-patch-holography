"""Transfer the fixed-volume area/entropy comparison to the numbered observer-65 outlet clocks."""
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "read.py"))
B = run_path(str(HERE / "balance.py"))
SITES = B["SITES"]


def cohorts(data, opening):
    """Select disjoint archived purchases using only the opening and next funding name."""
    settings = Counter()
    selected = [[], []]
    second = dict(zip(SITES,(2,3,1,2),strict=True))
    for rec in data:
        route, _, closing = rec
        key = opening, route[0]
        index = settings[key]
        settings[key] += 1
        if index < 2:
            selected[0].append(rec)
        elif index < 2 + second[route[0]]:
            selected[1].append(rec)
        opening = closing
    assert len(settings) == 54*4 and all(n >= 2+second[u] for (_,u),n in settings.items())
    assert [len(rows) for rows in selected] == [432,432]
    return selected


def marked(rows, target, door):
    pairs, sources = Counter(), Counter()
    for route, mark, last in rows:
        if mark == (target,door):
            pairs[last[:2]] += 1
            sources[route[0]] += 1
    assert pairs.total() == sources.total() == 72
    return {u: Q(sources[u],72) for u in SITES}, {k:Q(v,72) for k,v in pairs.items()}


def main():
    rec = B["REC"]
    panel = B["SPEC"]["R"]["load"](rec.parents[2]/"books.json.gz")["2026/1"]
    path = rec/"clocked_sky/boundary_capacity/fixed-books.json.gz"
    all_routes = list(G["routes"](panel, json.loads(gzip.decompress(path.read_bytes()))))
    warm = len(B["SPEC"]["F"]["LAB"]["WARM"])
    base, changed = cohorts(all_routes[warm:-1],all_routes[warm-1][2])
    # Swap 33 and 65 in the predicted *source dictionary*. All observations
    # below are read afresh from the actual 65 tickets and their signed paths.
    target = 65
    transfer = {0:0,7:7,33:65,65:33}
    for group in (base, changed):
        signs = G["signed_spokes"](panel,group,target=target)
        for (door,u), gram in signs.items():
            assert door in (1,2)
            a,d,e = gram[0]
            _,b,f = gram[1]
            _,_,c = gram[2]
            volume2 = (a*b*c-a*f*f-b*e*e-c*d*d+2*d*e*f)/36
            area2 = (a*(b+c-2*f)-(e-d)**2)/16
            i = SITES.index(transfer[u])
            assert (volume2,area2) == (B["V2"][i], B["A2"][i])
    eta = (2/3)*log(10/7)/(sqrt(B["A2"][1])-sqrt(B["A2"][3]))
    for door in (1,2):
        q,p = marked(base,target,door)
        r,h = marked(changed,target,door)
        assert tuple(r[u]-q[u] for u in SITES) == (0,Q(1,24),-Q(1,24),0)
        assert sorted(p.values()) == sorted(Q(n,36) for n in (7,7,10,3,3,2,2,2))
        # 65's numbered outlet selects a different inner door pair from 33's.
        assert p[2,0] == p[2,1] == Q(7,36) and p[2,2] == Q(10,36)
        assert {k:h[k]-p[k] for k in p if h[k]!=p[k]} == {
            (2,0):-Q(1,72), (2,1):-Q(1,72), (2,2):Q(1,36)}
        area_change = sum(float(r[u]-q[u])*sqrt(B["A2"][SITES.index(transfer[u])]) for u in SITES)
        change = sum(-float(x)*log(x) for x in h.values()) - sum(-float(x)*log(x) for x in p.values())
        divergence = sum(float(h[k])*log(h[k]/p[k]) for k in p)
        assert abs(change + eta*area_change + divergence) < 1e-14
        print("65 door",door,"72 + 72 marks; entropy/area changes",change,area_change)
    print("Both numbered clocks give the 33-calibrated fixed-volume comparison.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
