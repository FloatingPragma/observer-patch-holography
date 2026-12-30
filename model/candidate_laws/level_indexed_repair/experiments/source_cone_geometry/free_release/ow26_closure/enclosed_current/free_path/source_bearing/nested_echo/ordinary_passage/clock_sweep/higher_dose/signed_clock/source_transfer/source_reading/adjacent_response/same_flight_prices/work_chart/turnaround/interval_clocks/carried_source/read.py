"""Check work at two moving cuts and at rest, pulse paths and the travelling work ruler."""
from collections import Counter
from math import fsum, sqrt
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE/"forecast.py"))
R = run_path(str(HERE.parent/"read.py"))
P = run_path(str(HERE.parents[2]/"displaced_input/treated_ruler/passage/read.py"))
TICKETS, ROUTE = P["TICKETS"], R["ROUTE"]


def local(tapes, home):
    return b"".join(bytes.fromhex(book.get(str(home),"")) for book in tapes)


def check_assay(assay, home, cut_credit, cut_debit, expected, roster, sink):
    versions = cut_credit+cut_debit
    assert len(assay["bids"])==3
    for job,amount in enumerate(expected):
        assert assay["bids"][job]==[[home, versions+job, 1]]*amount
    tape = assay["books"]
    word = bytes.fromhex(tape[str(home)])
    assert len(word)==3 and set(word)=={0,1,2}
    edges, issued = TICKETS(tape,roster,sink)
    assert issued==Counter({home:3})
    assert edges==Counter((home, v) for v in roster[home][0])
    return tape


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bank = R["load"](HERE/"books.json.gz")
    forecast = json.loads((HERE/"forecast.json").read_text())
    _,_,roster,sink,_ = F["F"]["PRIOR"]["input_opening"]()
    R["register"](roster,bank["enrolled"])
    price = P["D"]["PRICE"]
    source,_,_,_,first,_ = price["P"]["inputs"]()
    init = source["panels"]["97"]
    opening = (init["source"],init["trials"][price["F"]["WEAK"]]["books"],
               first["books"]["97"]["flights"]["0"],bank["science"])
    assert bank["funding"]=={"5":5,"12":6} and bank["input"]==[27,len(local(opening,27)),1]
    path,_ = ROUTE(27,bank["source"],roster,sink)
    assert path==forecast["source"] and len(path)==33 and path[-1]==207
    assert {n:forecast["cuts"][n]["stop"] for n in F["CUTS"]}=={"first12":12,"at25":25,"rest":207}
    probe_reference = {}
    first_departure = {"first12":(7,16,0,1), "at25":(38,21,61,2)}
    for label,step in F["CUTS"].items():
        u = path[step]
        cut = bank["cuts"][label]
        prefix = cut["prefix"]
        assert ROUTE(27,prefix,roster,sink)[0]==path[:step+1]
        local_word = local((*opening,prefix),u)
        credit = sum(op>=3 for op in local_word)
        debit = len(local_word)-credit
        assert cut["cut"]==[u,credit,debit]
        assert local_word[-1]==3+roster[u][1].index(path[step-1])
        original = cut["arms"]["original"]
        assert P["join_books"](prefix,original["suffix"])==bank["source"]
        assert cut["arms"]["parked"]["suffix"]=={}
        assert set(cut["arms"])=={"original","parked","replaced"}
        ordered = None
        for arm,run in cut["arms"].items():
            parked = [u,len(local_word),1]
            assert run["parked"]==(None if arm=="original" else parked)
            assert run["replacement"]==(parked if arm=="replaced" else None)
            first_bid = int(label=="rest")+int(arm=="parked")
            assay=check_assay(run["assay"],u,credit,debit,[first_bid,1,1],roster,sink)
            if ordered is None:
                ordered=assay
            else:
                assert ordered==assay
            if arm=="replaced":
                assert run["suffix"]==original["suffix"] and run["probes"]==original["probes"]
            for owner in F["BUYERS"]:
                p=run["probes"][str(owner)]
                assert p["purchase"]==[owner,len(local((*opening,prefix,run["suffix"]),owner)),1]
                trip,_=ROUTE(owner,p["books"],roster,sink)
                natural=forecast["probes"][str(owner)]
                assert trip==(forecast["cuts"][label]["removed"][str(owner)] if arm=="parked" else natural)
                if arm=="original":
                    assert probe_reference.setdefault(owner,p["books"])==p["books"]
                if label=="rest":
                    assert 207 not in trip and p["books"]==probe_reference[owner]
                if arm=="parked":
                    first_change=next((i for i,(x,y) in enumerate(zip(natural,trip)) if x!=y),None)
                    if label in first_departure:
                        station, natural_exit, parked_exit, issues = first_departure[label]
                        assert first_change is not None
                        assert natural[first_change-1:first_change+1]==[station,natural_exit]
                        assert trip[first_change-1:first_change+1]==[station,parked_exit]
                        paid_word = bytes.fromhex(original["suffix"][str(station)])
                        assert sum(op<3 for op in paid_word)==issues
                    print(label,"probe",owner,"transfers",len(trip)-1,"first changed arrival",first_change)
    loop = path[1:12]
    assert loop==forecast["loop"]==[12,5,0,7,0,3,10,3,0,5,12]
    takes = [op for op in bytes.fromhex(bank["source"]["12"]) if op>=3]
    assert takes[:2]==[3+roster[12][1].index(x) for x in (27,5)]
    assert path[1:12].count(12)==2
    blank = bank["cuts"]["first12"]["arms"]["original"]["suffix"]
    blank_edges, blank_issues = TICKETS(blank,roster,sink)
    for n in F["BIDS"]:
        pages = bank["prices"][str(n)]
        paid = {}
        for u in set(loop):
            packet=pages[str(u)]
            assert packet["purchase"]==[u,len(local((*opening,bank["source"]),u)),n]
            edges, paid[u] = TICKETS(packet["books"],roster,sink)
            if u==12:
                live=bank["live"][str(n)]
                assert live["purchase"]==[12,sum(bank["cuts"]["first12"]["cut"][1:]),n]
                extra=P["signed_increment"](live["books"],blank_edges,blank_issues,roster,sink)
                assert extra==(edges,paid[u])
        nums=[paid[x][x]+paid[y][y]-paid[x][y]-paid[y][x] for x,y in zip(loop,loop[1:])]
        assert nums==forecast["prices"][str(n)] and min(nums)>0
        length=fsum(sqrt(value/(3*n)) for value in nums)
        print(n,"ten measured leg numerators",nums,"total work range",round(length,6))
    print("Verified the one-unit source at 12,25,207; matched replacements; both terminal misses and all paid range checks.")


if __name__=="__main__":
    main()
