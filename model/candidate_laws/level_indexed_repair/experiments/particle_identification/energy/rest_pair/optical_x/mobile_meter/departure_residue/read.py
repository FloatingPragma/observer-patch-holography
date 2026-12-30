"""Check the route, both ends of every job, and blinded final exterior counts per opening."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
G = BASE["G"]
SITES, OUT = G["REMOTE"], G["OUT"]
X, P, Y = G["X"], G["P"], G["Y"]
T,Z,N = [G["MAP"][G["METER"][k]] for k in ("T","Z","N")]
PHASES = G["phases"]()


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def set_up(row, chart):
    if row[0] == "turn":
        BASE["ticket"](row[1],chart)
    else:
        assert row[0] == "fill"


def decode(shot, indices, chart):
    for row in shot["commissioning"]:
        set_up(row,chart)
    hands = {u:shot["initial"][str(u)][1] for u in SITES}
    assert all(shot["initial"][str(u)][0] == 1 for u in SITES)
    outputs = []
    distributions = [Counter() for _ in shot["buyers"]]
    endings = [set() for _ in shot["buyers"]]
    def paid(u, send, receive):
        assert 0 <= send <= 2 and 3 <= receive <= 5 and hands[u] == send
        v = chart[str(u)][0][send]
        assert chart[str(v)][1][receive-3] == u
        hands[u] = (hands[u]+1)%3
        return v
    for idx,(align, pulses) in zip(indices,shot["shots"],strict=True):
        setup = iter(bytes.fromhex(align))
        for u,want in zip(SITES,PHASES[idx],strict=True):
            while hands[u] != want:
                paid(u,next(setup),next(setup))
        assert next(setup,None) is None
        exits = Counter()
        for i,(start, raw) in enumerate(zip(shot["buyers"],pulses,strict=True)):
            u = start
            trace = bytes.fromhex(raw)
            for send,receive in zip(trace[::2],trace[1::2],strict=True):
                assert u in SITES
                u=paid(u,send,receive)
            assert u in OUT and bool(trace) == (start in SITES)
            exits[u] += 1
            distributions[i][u] += 1
            endings[i].add(tuple(hands[v] for v in SITES))
        terminal = tuple(hands[u] for u in SITES)
        outputs.append((tuple(exits[v] for v in OUT),terminal))
    if len(indices)==len(PHASES):
        assert all(ds == set(PHASES) for ds in endings)
    means = [Fraction(sum(n*BASE["WEIGHTS"].get(v,0) for v,n in exits.items()),len(indices))
             for exits in distributions]
    return outputs,means


def audit(row, base, route):
    ch=base["charts"]
    cases=row["cases"]
    assert cases["vacant"]["tickets"]==[] and cases["replacement"]==cases["original"]
    shot=cases["original"]
    assert shot["source"]==base["source"]
    clock={}
    for command in shot["setup"]:
        set_up(command,ch)
        if command[0]=="turn":
            BASE["ticket"](command[1],ch,clock)
    for t in shot["tickets"]+shot["rewind"]:
        BASE["ticket"](t,ch,clock)
    path=[*G["GUIDE"][:-1],*route]
    assert [t[:2] for t in shot["tickets"]]==[list(x) for x in zip(path,path[1:])]
    assert [t[:4] for t in shot["tickets"][:8]] == [
        t[:4] for t in base["cases"]["real"]["tickets"][:8]]
    funded, collected=list(zip(*(t[:2] for t in shot["rewind"])))
    departed=[P,*route[:-1]]
    assert list(funded)==[u for u in departed for _ in range(2)]
    assert shot["start"]==shot["end"]
    for j,(u,v) in enumerate(zip(departed,route,strict=True)):
        assert shot["start"][str(u)]==[1,ch[str(u)][0].index(v)]
        assert [v,*collected[2*j:2*j+2]]==[
            ch[str(u)][0][(shot["start"][str(u)][1]+k)%3] for k in range(3)]
    cases={
        "enter":([P,T],[0]),"exit":([route[-1],T],[0]),
        "funded":([P,T,*funded],[0]),
        "recovered":([route[-1],T,*collected],[0,*range(2,2+len(collected))]),
        "same_gain":([route[-1],Z,*collected],[0,*range(2,2+len(collected))]),
    }
    assert set(cases)==set(row["exposures"])
    readings,individual={},{}
    for k,(sources,held) in cases.items():
        exposure=row["exposures"][k]
        assert (exposure["buyers"],exposure["first_held"])==(sources,held)
        external=[u for u in sources if u in OUT]
        assert not external or all(u in collected for u in external)
        readings[k],individual[k]=decode(exposure,row["indices"],ch)
    assert readings["funded"]==readings["recovered"]
    count=len(row["indices"])
    mismatch=lambda k,l:sum(a!=b for (a,_),(b,_) in zip(readings[k],readings[l],strict=True))
    def avg(which):
        return sum(Fraction(sum(n*BASE["WEIGHTS"].get(u,0) for n,u in zip(hist,OUT,strict=True)),count)
                   for hist,_ in readings[which])
    expectations={k:avg(k) for k in readings}
    if count==len(PHASES):
        assert row["indices"]==list(range(count))
        assert expectations=={"enter":0,"exit":-2 if route==[Y] else 2,
                              "funded":-2,"recovered":-2,"same_gain":-2}
        debit,credit=(individual[k][2:] for k in ("funded","recovered"))
        trail=[sum(credit[k:k+2])-sum(debit[k:k+2]) for k in range(0,len(credit),2)]
        assert trail==([2] if route==[Y] else [-1,-1])
        # Independent restored 822-grant single-standard columns predict
        # every exterior receipt difference on the new mixed exposure.
        def standard(u):
            paid=BASE["match"](base["calibration"]["columns"][str(u)],ch)
            return [sum(n for (_,dest),n in paid.items() if dest==v) for v in OUT]
        actual=[sum(same[0][i]-recovered[0][i] for same,recovered in
                    zip(readings["same_gain"],readings["recovered"],strict=True))
                for i in range(len(OUT))]
        assert count==3*822
        assert actual==[3*(b-a) for a,b in zip(standard(T),standard(Z),strict=True)]
        assert (actual[OUT.index(33358340)],actual[OUT.index(33363996)])==(990,-798)
    else:
        assert row["indices"]==list(range(0,len(PHASES),137))
    return count,expectations,mismatch("enter","exit"),mismatch("funded","same_gain"),readings


if __name__ == "__main__":
    assert __debug__
    data=load(HERE/"receipts.json.gz")
    parent=load(HERE.parent/"books.json.gz")
    assert len(data)==4
    full={}
    matched=[]
    for key,row in sorted(data.items()):
        width,sense,protocol=key.split("/")
        base=parent[f"{sense}/{width}"]
        count,means,uncomp,swap,words=audit(row,base,[Y] if protocol=="old" else [N,Z])
        if width=="3":
            full[protocol]=words
            matched.append((count,swap))
        else:
            for mode,out in words.items():
                assert out==[full[protocol][mode][k] for k in row["indices"]]
        print(key,count,{k:str(v) for k,v in means.items()},"unequal outlet panels",uncomp,swap)
    deck=json.loads((HERE/"replay.json").read_text())
    assert (deck["id"],deck["rows"])==("departed-charge-account",["OW-01","OW-12"])
    assert matched==[(2466,1696)]*2
    assert [[x["value"] for x in f["values"]] for f in deck["frames"]]==[
        ["0","−2 / +2"],["2,466 / 2,466","+2 / −2"],["+990 / −798","1,696 / 2,466"]]
    assert all((HERE/f["evidence"]).is_file() for f in deck["frames"])
