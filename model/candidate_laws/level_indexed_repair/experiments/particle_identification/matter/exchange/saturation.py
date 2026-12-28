"""A genuine receiving visit, a full three-door payout, and the returning door."""
import argparse
import gzip
import json
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from check import C,SOURCES,RAYS,prepare,peers,Settlement,reserve,advance_reserved,snapshot,decode


def acquire(radius,marks,hand,arms,extra):
    mesh,loc=prepare(radius,marks)
    mesh.stock[loc(C)]=1
    mesh.hand[loc(C)]=hand
    bank=reserve(Settlement(mesh).advance(),[loc(SOURCES[i]) for i in arms]+[loc(C)]*extra)
    advance_reserved(bank,[loc(SOURCES[i]) for i in arms],limit=3)
    assert bank.credit[loc(C)]==len(arms) and bank.debit[loc(C)]==0
    if extra:
        assert len(arms)==2
    advance_reserved(bank,{loc(C):extra} if extra else [],limit=1)
    first=snapshot(bank,loc,radius)
    advance_reserved(bank,limit=2)
    return dict(first=first,second=snapshot(bank,loc,radius))


def read(case,marks,hand,arms,extra):
    early,e_issues,e_receipts=decode(case["first"])
    late,issues,receipts=decode(case["second"])
    c=early[C]
    for i in arms:
        for u,v in zip(RAYS[i],RAYS[i][1:]):
            t=(u,peers(u).index(v),1)
            assert e_receipts[t]["tag"]==marks[i]
    assert all(r["incoming"] for r in c[:len(arms)])
    assert not any(r["incoming"] for r in c[len(arms):])
    observed=c[len(arms):]
    available=len(arms)+extra
    cycle=[peers(C)[(hand+k)%3] for k in range(3)]
    assert [s["peer"] for s in observed]==cycle[:min(3,available)]
    assert len({s["ticket"][1] for s in observed})==len(observed)
    union=0
    for i in arms:
        union |= marks[i]
    assert all(s["tag"]==union and s["credit"]==len(arms) for s in observed)
    assert all(e_receipts[s["ticket"]]["tag"]==union for s in observed)
    following=late[C][len(c):]
    if len(arms)==2:
        assert [r["peer"] for r in following]==([cycle[0]] if available==4 else [])
    elif following:
        # The unfunded ingress can send the original back if C paid that door.
        donor=RAYS[1-arms[0]][-2]
        assert cycle[0]==donor
        assert [(r["peer"],r["incoming"]) for r in following]==[(donor,True),(cycle[1],False)]
    if available==4:
        s,=following
        assert (s["credit"],s["tag"],s["ticket"])==(len(arms),union,(C,hand,2))
        assert receipts[s["ticket"]]["tag"]==union
    return dict(first=[s["peer"] for s in observed],tag=union,
                received=[[r["peer"],r["credit"],r["tag"]] for r in c[:len(arms)]],
                nextVisit=[dict(site=s["peer"],ticket=s["ticket"],incoming=s["incoming"],
                                receiverCredit=receipts[s["ticket"]]["credit"]) for s in following])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire",action="store_true")
    cli.add_argument("--write",action="store_true")
    args=cli.parse_args()
    archive=HERE/"saturation-books.json.gz"
    arms_menu={"A":[0],"B":[1],"pair":[0,1]}
    if args.acquire:
        data={}
        for a in (1,2):
            for b in (1,2):
                for h in range(3):
                    for name,arms in arms_menu.items():
                        for extra in (range(3) if name=="pair" else (0,)):
                            key=f"{a}{b}/{h}/{name}/{extra}"
                            case=acquire(16,(a,b),h,arms,extra)
                            assert case==acquire(17,(a,b),h,arms,extra)
                            data[key]=case
        raw=json.dumps(data,separators=(",",":")).encode()
        if args.write:
            archive.write_bytes(gzip.compress(raw,mtime=0))
        else:
            assert gzip.decompress(archive.read_bytes())==raw
    data=json.loads(gzip.decompress(archive.read_bytes()))
    reports={}
    for key,case in data.items():
        marks,h,name,extra=key.split("/")
        reports[key]=read(case,tuple(map(int,marks)),int(h),arms_menu[name],int(extra))
    for marks in ("11","12","21","22"):
        for h in range(3):
            one,two=(data[f"{marks}/{h}/pair/{n}"] for n in (1,2))
            assert one["first"]==two["first"]
    out=HERE/"saturation.json"
    raw=json.dumps(reports,indent=2)+"\n"
    if args.write:
        out.write_text(raw)
    else:
        assert out.read_text()==raw
    print(len(reports),"occupied-junction tests with three held initial sides")
