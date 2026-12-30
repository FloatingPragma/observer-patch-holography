"""Freeze the source-clock code and its post-purchase free-flight predictions."""
from collections import Counter, defaultdict
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
METER = HERE.parents[1]
P = run_path(str(METER / "forecast.py"))
DONORS = (5,12,25)
BUDGETS = tuple(range(6,25))
CONTROL = (6,12,24)
PASSAGE = (7,18,35,52)
PRIMARY = (3,*PASSAGE)


def opening():
    data,roster,stock,hands,old,_ = P["P"]["inputs"]()
    prior = P["F"]["BASE"]["load_file"](METER / "books.json.gz")
    for u,row in prior["roster"].items():
        assert int(u) not in roster or roster[int(u)]==row
        roster[int(u)] = row
    s,h,_ = P["F"]["prepare"](97,data,roster,stock,hands)
    P["F"]["update"](s,h,old["books"]["97"]["flights"]["0"],{0:1})
    assert 388 not in s and 388 not in h
    s[388] = 0
    # The independently archived two-unit admission at 388 bought this first signed door.
    first = prior["books"]["97"]["opening"]
    assert first[0]=={} and len(bytes.fromhex(first[1]["388"]))==1
    assert P["F"]["BASE"]["tickets"](first[1],roster,data["sink"])[1]=={388:1}
    h[388] = bytes.fromhex(first[1]["388"])[0]
    return s,h,roster,data["sink"],prior["books"]["97"]["bids"]


def credits(books):
    return Counter({int(u):sum(b>=3 for b in bytes.fromhex(tape)) for u,tape in books.items()})


def feature(counts,sites):
    return tuple(counts.get(site,0) for site in sites)


def choose(calibration):
    """The extra site must resolve both historical passage-only collisions without observer 3."""
    cases = [credits(calibration[str(n)][str(u)]) for u in DONORS for n in CONTROL]
    assert len({feature(row,PASSAGE) for row in cases})==7
    candidates = sorted(set.union(*(set(row) for row in cases))-set(PRIMARY)-set(DONORS))
    extra = next(u for u in candidates if len({feature(row,(*PASSAGE,u)) for row in cases})==9)
    return extra


def after_purchase(donor,budget,s,h,roster,sink):
    issues = P["counts"](donor,budget,s,h,roster,sink) if budget else Counter()
    paid = Counter()
    for u,n in issues.items():
        full,tail = divmod(n,3)
        for offset in range(3):
            v=roster[u][0][(h[u]+offset)%3]
            count = full + (offset<tail)
            if count:
                paid[u,v] += count
    receipts = Counter()
    for (_,v),n in paid.items():
        if v!=sink:
            receipts[v] += n
    S,H = s.copy(),h.copy()
    for v in set(issues)|set(receipts)|{donor}:
        S[v] += (budget if v==donor else 0)+receipts[v]-issues[v]
        assert S[v] in (0,1)
        if v in issues:
            H[v] = (h[v]+issues[v])%3
    return receipts,issues,S,H


def groups(keyed, indices):
    parts = defaultdict(list)
    for key, spec in keyed.items():
        parts[tuple(spec["counts"][i] for i in indices)].append(key)
    return parts


def classify(cases, indices, targets=None):
    parts = groups(cases,indices)
    answer = {name:0 for name in ("source","budget","pair","flight","first_exit",
                                  *(f"contacts_{u}" for u in PASSAGE))}
    selected = set(cases) if targets is None else set(targets)
    codes = collisions = 0
    aliases = []
    for cell in parts.values():
        target_count = len(selected.intersection(cell))
        if not target_count:
            continue
        codes += 1
        collisions += target_count*(len(cell)-target_count) + target_count*(target_count-1)//2
        source = {key.split("/")[0] for key in cell}
        dose = {key.split("/")[1] for key in cell}
        routes = {tuple(cases[key]["flight"]) for key in cell}
        sizes = dict((("source",len(source)),("budget",len(dose)),("pair",len(cell)),
                          ("flight",len(routes)),("first_exit",len({r[1] for r in routes}))))
        for u in PASSAGE:
            sizes[f"contacts_{u}"] = len({tuple((a,b) for a,v,b in zip(r,r[1:],r[2:]) if v==u)
                                         for r in routes})
        for what,size in sizes.items():
            if size==1:
                answer[what] += target_count
        if len(cell)>1:
            aliases.append(sorted(cell))
    return {"determined":answer,"codes":codes,"aliases":sorted(aliases),
            "collision_pairs":collisions}


def make():
    s,h,roster,sink,controls = opening()
    extra = choose(controls)
    sites = (*PRIMARY,extra)
    assert set(s[u] for u in sites) == {1} and not set(sites)&set(DONORS)
    panels = {"3":[0], "passage":[1,2,3,4], "primary":[0,1,2,3,4],
              "passage_plus":[1,2,3,4,5],"all":[0,1,2,3,4,5]}
    output = {}
    for donor,n in [(12,0)]+[(u,k) for u in DONORS for k in BUDGETS]:
        receipts,issues,stock,hand = after_purchase(donor,n,s,h,roster,sink)
        assert all(issues[v]==receipts[v] and stock[v]==1 for v in sites)
        if n in CONTROL:
            assert feature(credits(controls[str(n)][str(donor)]),sites)==feature(receipts,sites)
        route = P["F"]["BASE"]["local_route"](12,roster,sink,stock,hand)
        assert len(route)>1
        tag = f"{donor if n else 'blank'}/{n}"
        output[tag] = {"counts":list(feature(receipts,sites)),"flight":route}
    selection = {"all":output,
                 "historical":{k:v for k,v in output.items() if int(k.split("/")[1]) in CONTROL},
                 "held":{k:v for k,v in output.items() if int(k.split("/")[1]) not in (0,*CONTROL)}}
    report = {name:{p:classify(history,indices) for p,indices in panels.items()}
              for name,history in selection.items()}
    report["held_in_full_catalogue"] = {
        p:classify(output,indices,selection["held"]) for p,indices in panels.items()}
    return {"sites":sites,"panels":panels,"cases":output,"report":report}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes the prospective catalogue.")
    result = make()
    raw = json.dumps(result,sort_keys=True,separators=(",",":"))+"\n"
    path = HERE/"forecast.json"
    if sys.argv[1:]:
        with path.open("x") as file:
            file.write(raw)
    assert path.read_text()==raw
    for scope,groups_ in result["report"].items():
        for label,row in groups_.items():
            print(scope,label,row["codes"],row["collision_pairs"],row["determined"])
