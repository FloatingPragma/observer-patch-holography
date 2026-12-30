"""Read both ends of each work range and the free release from the same treated opening."""
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent/"read.py"))
HOMES = (5,7,18,35)


def matrix(paid):
    return {u:[paid[u][u]+paid[v][v]-paid[u][v]-paid[v][u] for v in HOMES] for u in HOMES}


def controls():
    roster,sink,bids = D["historical"](json.loads((HERE.parent/"forecast.json").read_text()))
    F = D["PRICE"]["F"]
    edges = F["BASE"]["load_file"](F["FREE"]/"contacts.json.gz")["202/1477"]
    assert F["P"]["FREE_READ"]["ranges"](0,{int(k):v for k,v in edges.items()},sink)[194]==10
    setup,_,_,_,old,_ = D["PRICE"]["P"]["inputs"]()
    panel=setup["panels"]["97"]
    assert all("194" not in t for t in
               (panel["source"],panel["trials"][F["WEAK"]]["books"],old["books"]["97"]["flights"]["0"]))
    return roster,sink,bids,D["book"](HERE.parent/"books.json.gz")["cases"]["18/6"]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    plan = json.loads((HERE/"forecast.json").read_text())
    assert tuple(plan["homes"])==HOMES and plan["vacancy_probe"]==194
    roster,sink,old_bids,original=controls()
    archive=D["book"](HERE/"books.json.gz")
    D["enroll"](roster,archive["enrolled"])
    arms={"away":("7/minus",35),"toward":("7/plus",7)}
    assert set(archive["arms"])==set(plan["arms"])==set(arms)
    for label,(arm,target) in arms.items():
        data=archive["arms"][label]
        assert data["treatment"]==original[arm]["purchase"]
        assert data["grant_at_18"]==original[arm]["flights"]["18"] and data["vacancy"]=={}
        walk,_=D["PRICE"]["F"]["P"]["FREE_READ"]["recorded_route"](18,data["grant_at_18"],roster,sink)
        assert walk[:2]==[18,target] and all("194" not in data[k] for k in ("treatment","grant_at_18"))
        assert set(data["prices"])==set(plan["arms"][label])=={"6","12","24"}
        changes=[]
        for n in (6,12,24):
            prices=data["prices"][str(n)]
            expected=plan["arms"][label][str(n)]
            assert set(prices)==set(expected["bids"])==set(map(str,HOMES))
            after,before={},{}
            for u in HOMES:
                tape=prices[str(u)]
                edges,after[u]=D["BASE"]["tickets"](tape,roster,sink)
                assert [after[u][v] for v in HOMES]==expected["bids"][str(u)]["issues"]
                at_194=bytes.fromhex(tape.get("194",""))
                credits=sum(op>=3 for op in at_194)
                assert len(at_194)==credits==expected["bids"][str(u)]["terminal194"]
                assert credits==int(label=="away" and n==24 and u in (18,35))
                assert sum(k for (a,b),k in edges.items() if b==194)==credits
                _,before[u]=D["BASE"]["tickets"](old_bids[str(n)][str(u)],roster,sink)
            d,old=matrix(after),matrix(before)
            assert all(d[u]==expected["squared_numerators"][str(u)] for u in HOMES)
            assert all(d[u][j]==0 if u==v else d[u][j]>0 and d[u][j]==d[v][i]
                       for i,u in enumerate(HOMES) for j,v in enumerate(HOMES))
            j=HOMES.index(target)
            contrast=(d[5][j]-d[5][2], old[5][j]-old[5][2])
            changes.append(contrast)
            print(label,"bid",n,"first leg",walk[:2],"squared ranges from 5",
                  d[5][1:],"treated vs untreated step numerators",contrast,"over",3*n)
        assert changes=={"away":[(3,2),(4,6),(11,9)],"toward":[(-9,-7),(-10,-11),(-18,-17)]}[label]
    print("All 24 purchases, six bilateral prices per ruler, free contacts and vacancy controls passed.")


if __name__=="__main__":
    main()
