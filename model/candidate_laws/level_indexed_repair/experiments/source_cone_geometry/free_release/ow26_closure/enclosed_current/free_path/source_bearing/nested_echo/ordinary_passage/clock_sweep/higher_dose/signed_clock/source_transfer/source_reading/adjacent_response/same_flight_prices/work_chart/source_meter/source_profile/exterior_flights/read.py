"""Verify the funded preparations, bilateral exterior paths, and whole-turn replacement."""
from collections import Counter, defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
F=run_path(str(HERE/"forecast.py"))
P=F["P"]
BASE=P["PRIOR"]["BASE"]
DONORS=F["DONORS"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def point_of_divergence(left,right):
    i=next(i for i,(a,b) in enumerate(zip(left,right)) if a!=b)
    assert i>=2
    return i-1,left[i-2:i+1],right[i-2:i+1]


def outside_source_reading(science, journals, routes):
    """After a completed free probe, how many exterior stations must compare notes?"""
    groups = defaultdict(list)
    for case, tape in science.items():
        exterior = tuple(sorted((u, word) for u, word in tape.items() if int(u) not in DONORS))
        groups[exterior].append(case)
    assert Counter(map(len, groups.values())) == {1:211, 2:1, 3:1}
    singles = [(int(u==5), int(u==12), int(u==25), 0, 0) for u in DONORS]
    aliases = {frozenset(group) for group in groups.values() if len(group)>1}
    control = ((1,1,1,0,0), (1,0,2,0,0))
    assert aliases == {frozenset(singles), frozenset(control)}
    for launch in (7,52):
        shots = [journals[k][str(launch)] for k in singles]
        walks = [routes[k][launch] for k in singles]
        approach = [w[:next(i for i,v in enumerate(w) if v in DONORS)+1] for w in walks]
        assert approach[0]==approach[1]==approach[2] and approach[0][-1]==25
        assert all(w[-1]==237 for w in walks)
        observers = set().union(*(map(int, shot) for shot in shots)) - set(DONORS)
        counts = {}
        for u in observers:
            local = [bytes.fromhex(shot.get(str(u), "")) for shot in shots]
            assert len(set(local)) < 3
            counts[u] = [sum(op >= 3 for op in tape) for tape in local]
        assert list(zip(counts[27], counts[42])) == [(0,0),(2,0),(2,1)]
        first, second = (journals[k][str(launch)] for k in control)
        assert first == second
    print("Observers 27 and 42 distinguish all three single funders on each exterior probe. A mixed pair stays indistinguishable.")


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    earlier=load(HERE.parent/"books.json.gz")
    predicted=load(HERE/"forecast.json.gz")
    # Decode the three admissions using only five boundary histories and three
    # first-exterior query receipts per copy. Do this before opening the probes.
    decoder=run_path(str(HERE.parent/"read.py"))
    surveyed={int(u):doors for u,doors in earlier["enrolled"].items()}
    table=P["codebook"](surveyed)
    opening=table[decoder["query_code"](earlier["opening_queries"],surveyed)]
    blind={}
    for key,reading in earlier["cases"].items():
        outside={str(u):reading["science"].get(str(u),"") for u in P["OUTSIDE"]}
        profile,_,_=decoder["decode"](outside,reading["queries"],opening,table,surveyed)
        blind[key]=(*profile,0,0)
    observed=load(HERE/"books.json.gz")
    opening,_,roster,sink,_=P["PRIOR"]["input_opening"]()
    for extra in (earlier["enrolled"],observed["roster"]):
        for name,doors in extra.items():
            u=int(name)
            assert u not in roster or roster[u]==doors
            roster[u]=doors
    routes,journals,sources={},{},{}
    regional_science = {}
    groups=defaultdict(list)
    assert observed["flights"].keys()==earlier["cases"].keys()|{"replacement-at-27"}
    for key,probes in observed["flights"].items():
        if key=="replacement-at-27":
            case=F["EQUIVALENT"]
            source=observed["replacement"]
        else:
            science=earlier["cases"][key]
            case=tuple(science["funding"].get(str(u),0) for u in (*DONORS,35,27))
            source=science["science"]
        assert case not in routes
        sources[case]=BASE["BASE"]["tickets"](source,roster,sink)
        routes[case]={}
        journals[case]=probes
        assert set(probes)=={"7","52"}
        for launch,tape in probes.items():
            u=int(launch)
            path,_=BASE["P"]["FREE_READ"]["recorded_route"](u,tape,roster,sink)
            assert path==predicted[F["label"](case)][launch]
            if key in blind:
                compatible=path==predicted[F["label"](blind[key])][launch]
                assert compatible==(case[3]==0)
                assert blind[key][:3]==case[:3]
            routes[case][u]=path
        if not any(case[3:]):
            regional_science[case] = source
            groups[sum(case),case[2]-case[0]].append(case)
    assert len(routes)==218 and len(predicted)==218
    outside_source_reading(regional_science, journals, routes)
    a,b=F["POSITIVE"]
    assert all(not set(route)&set(DONORS) for k in (a,b) for route in routes[k].values())
    for launcher,expected in ((7,(1,[7,16,7],[7,16,29])),(52,(16,[35,18,9],[35,18,35]))):
        l,r=routes[a][launcher],routes[b][launcher]
        assert l[1]==r[1] and l[-1]==r[-1]
        assert point_of_divergence(l,r)==expected
        station=expected[1][1]
        for case,path in ((a,l),(b,r)):
            msg=bytes.fromhex(journals[case][str(launcher)][str(station)])
            assert tuple(msg[:2])==(3+roster[station][1].index(expected[1][0]),roster[station][0].index(path[expected[0]+1]))
        print("launch",launcher,"first divergence",expected,"legs",len(l)-1,len(r)-1,"terminal",l[-1])
    for k in (a,b):
        paid,debits=sources[k]
        for u in (16,18):
            assert opening[u]==1 and sum(n for (_,v),n in paid.items() if v==u)==debits[u]
    assert [(sources[k][1][16],sources[k][1][18]) for k in (a,b)]==[(4,1),(5,3)]
    assert [routes[k][7][1:].count(7) for k in (a,b)]==[4,1]
    assert [routes[k][52][1:].count(7) for k in (a,b)]==[2,0]
    x,y=F["NEGATIVE"]
    assert journals[x]==journals[y]
    equivalent=F["EQUIVALENT"]
    assert journals[a]==journals[equivalent]
    difference=sources[a][0].copy()
    difference.subtract(sources[equivalent][0])
    assert {edge:n for edge,n in difference.items() if n}=={(12,u):1 for u in (5,25,27)}
    pairs=[pair for cases in groups.values() for pair in combinations(cases,2)]
    assert len(pairs)==132
    # Best possible deterministic two-route answer given only total work and moment.
    # Reading all outcomes first gives this coarse description its most favourable score.
    joint=[Counter((tuple(routes[k][7]),tuple(routes[k][52])) for k in pool)
           for pool in groups.values()]
    assert len(joint)==116 and sum(len(c)>1 for c in joint)==38
    assert sum(max(c.values()) for c in joint)==166
    assert sum(routes[x]==routes[y] for x,y in pairs)==65
    assert sum(all(routes[x][u]!=routes[y][u] and
                   not (set(routes[x][u])|set(routes[y][u]))&set(DONORS)
                   for u in F["LAUNCHES"]) for x,y in pairs)==8
    plain,extra=(2,3,4,0,0),(2,3,4,2,0)
    assert (routes[plain][7][1],routes[extra][7][1])==(0,16)
    print("65/132 moment-matched pairs share both routes; eight distinct pairs pass both entirely exterior controls.")


if __name__=="__main__":
    main()
