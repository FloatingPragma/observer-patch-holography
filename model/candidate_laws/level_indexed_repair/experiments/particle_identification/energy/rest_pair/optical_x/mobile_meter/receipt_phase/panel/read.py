"""Decode receipt counts without a supplied total and certify the source menu."""
from collections import Counter
from fractions import Fraction
import gzip
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIFT = run_path(str(HERE.parent / "lift.py"))
T, P, Y, N, R, O, K = [LIFT[k] for k in ("T","P","Y","N","R","O","K")]
J, Z = 33358338, 33358343
PROBES = (("line",O,R,K),("line",J,T,Z),("line",N,P,Z),("branch",O,R,K))
SOURCE = (T,P,Y,N)
PERIOD = LIFT["PERIOD"]


def load(path):
    with gzip.open(path,"rt") as stream:
        return json.load(stream)


def solve(matrix, vector):
    """Solve the four measured linear equations over the rationals."""
    n = len(matrix)
    a = [[Fraction(x) for x in (*r,v)] for r,v in zip(matrix,vector,strict=True)]
    det = Fraction(1)
    for j in range(n):
        pivot = next(i for i in range(j,n) if a[i][j])
        if pivot != j:
            a[pivot],a[j] = a[j],a[pivot]
            det *= -1
        z = a[j][j]
        det *= z
        a[j] = [v/z for v in a[j]]
        for i in range(n):
            if i != j:
                q = a[i][j]
                a[i] = [v-q*w for v,w in zip(a[i],a[j],strict=True)]
    return tuple(r[-1] for r in a),det


def read_ticket_book(book, graph):
    issues, receipts = Counter(),Counter()
    for key, encoded in book.items():
        u=int(key)
        for op in bytes.fromhex(encoded):
            if op<3:
                issues[u,graph[key][0][op]]+=1
            else:
                assert 3<=op<6
                receipts[graph[key][1][op-3],u]+=1
    assert issues == receipts
    return issues


def check_run(row, mode, extra):
    assert row["bid"] is None
    for stage,clock_turns in (("setup",1),("books",21+2*PERIOD[mode])):
        book=row[stage]
        paid=read_ticket_book(book,row["graph"])
        for u in ((K,Z) if extra else (K,)):
            eyes=row["graph"][str(u)][0]
            assert set(eyes).isdisjoint(LIFT["WORKERS"][mode])
            assert bytes.fromhex(book[str(u)])==bytes((row["initial"][str(u)][1]+i)%3
                  for i in range(3*clock_turns))
            assert [paid[u,v] for v in eyes] == [clock_turns]*3


def records(row, receiver, source, pilot):
    key=str(receiver)
    ports=row["graph"][key][1]
    signal=bytes([3+ports.index(source)])
    tick=bytes([3+ports.index(pilot)])
    bins=[]
    for stage in ("setup","books"):
        page=bytes.fromhex(row[stage][key])
        chunks=page.split(tick)
        assert chunks.pop()==b"" and all(chunk==signal*len(chunk) for chunk in chunks)
        if stage=="setup":
            assert len(chunks)==1
        bins.extend(map(len,chunks))
    return tuple(accumulate(bins))


def gain(record, blank, mode):
    lead=[x-y for x,y in zip(record,blank,strict=True)]
    D=PERIOD[mode]
    assert len(lead)==22+2*D
    assert lead[21:-D]==lead[21+D:]
    return sum(lead[21:21+D])


def harmonic(mode, row, observer):
    crew=LIFT["WORKERS"][mode]
    graph=row["graph"]
    pi=PERIOD[mode]
    operator=[[3*int(i==j)-int(v in graph[str(u)][0]) for j,v in enumerate(crew)]
              for i,u in enumerate(crew)]
    rhs=[pi*int(observer in graph[str(u)][0]) for u in crew]
    h,det=solve(operator,rhs)
    assert det and all(x.denominator==1 for x in h)
    return tuple(dict(zip(crew,h,strict=True)).get(u,0) for u in SOURCE)


def audit(data, old):
    assert data["flight"]==old["tickets"]
    lines=data["line"]
    branches={**old["rows"]["branch"],**data["branch"]}
    assert lines.keys()==branches.keys()
    rows={"line":lines,"branch":branches}
    for mode,by_name in rows.items():
        fixture=by_name["empty"]
        _,depth=LIFT["certify"](mode,fixture)
        assert depth==21
        for run in by_name.values():
            assert run["initial"]==fixture["initial"] and run["graph"]==fixture["graph"]
            check_run(run,mode,mode=="line")
    # Extra pilot leaves O's paid receipt calendar intact. Each additional
    # receiver gets one clock mark from Z and only its named science payer.
    for u,donor in ((J,T),(N,P)):
        assert set(lines["empty"]["graph"][str(u)][0]).intersection(LIFT["WORKERS"]["line"])=={donor}
    called={}
    for name in lines:
        called[name]=tuple(records(rows[mode][name],u,v,z) for mode,u,v,z in PROBES)
        if name in old["rows"]["line"]:
            assert called[name][0]==records(old["rows"]["line"][name],O,R,K)
    values={name:tuple(gain(seq,bl,mode) for seq,bl,(mode,*_) in
                     zip(words,called["empty"],PROBES,strict=True)) for name,words in called.items()}
    mat=tuple(zip(*(values[n] for n in ("T","P","Y","N")),strict=True))
    predicted=tuple(harmonic(mode,rows[mode]["empty"],u) for mode,u,_,_ in PROBES)
    assert mat==predicted==((1,8,21,0),(55,8,3,0),(8,64,24,0),(3,24,55,8))
    # Decode first. The reader below opens the comparison with the input log
    # only after obtaining all four counts from the four receipt panels.
    decoded={name:solve(mat,column)[0] for name,column in values.items()}
    assert solve(mat,(0,0,0,0))[1]==497664
    enrolled={"nineteen-P":(0,19,0,0),"mixture":(5,0,7,7),"substitute":(5,1,6,7),
              "four-P-seven-Y":(0,4,7,0),"seven-P-four-Y":(0,7,4,0)}
    assert all(decoded[key]==ans for key,ans in enrolled.items())
    # The signed meter has an economical readout on the qualified menu.
    # This independent linear identity follows from the four standards;
    # neither the N-axis reading nor a second mounting occurs in it.
    response,det=solve(tuple(zip(*mat,strict=True)),(1,-1,-3,0))
    assert response==(Fraction(-7,48),Fraction(1,48),0,0)
    for key,dose in enrolled.items():
        q = dose[0]-dose[1]-3*dose[2]
        o,j,_,_=values[key]
        assert Fraction(j-7*o,48)==q
    for mode,by_name in rows.items():
        for stage in ("setup","books"):
            assert by_name["nineteen-P"][stage][str(O)]==by_name["mixture"][stage][str(O)]
    assert decoded["empty"]==decoded["Z"]==(0,0,0,0)
    assert called["Z"]==called["empty"] and called["T"]!=called["empty"]
    # Strong domain control: the complete native event words of every
    # participant, given these deliberately fixed funding/permission rules.
    for mode,by_name in rows.items():
        assert by_name["Z"]==by_name["empty"]
    for name,run in data["fourth"].items():
        proper = {k:v for k,v in lines[name]["setup"].items() if v}
        assert run["setup"]==proper
        ch=lines[name]["graph"]
        issue=read_ticket_book(run["job"],ch)
        u,v,out,inc,d,c=run["receipt"]
        assert issue=={(u,v):1} and u==Z and d>0 and c>0
        assert ch[str(u)][0][out]==v and ch[str(v)][1][inc-3]==u
        assert run["price"]==int(name!="Z")
    return mat,values,tuple(called["nineteen-P"][j][0] for j in range(4)),tuple(called["mixture"][j][0] for j in range(4))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data=load(HERE/"receipts.json.gz")
    old=load(HERE.parent/"counts.json.gz")
    checks=[audit(row,old[key]) for key,row in sorted(data.items())]
    assert len(checks)==2 and checks[0]==checks[1]
    mat,val,a,b=checks[0]
    print("Numerators",mat,"determinant",497664)
    for key in ("nineteen-P","mixture","substitute","four-P-seven-Y","seven-P-four-Y","Z"):
        print(key,val[key],tuple(map(int,solve(mat,val[key])[0])))
    print("Receipts before setup closes, nineteen P vs mixture",a,b)
    deck=json.loads((HERE/"replay.json").read_text())
    assert (deck["id"],deck["rows"])==("four-source-receipt-panel",["OW-01","OW-12"])
    def labels(values):
        return " / ".join(str(n) for n in values)
    decoded=[solve(mat,val[k])[0] for k in ("nineteen-P","mixture")]
    assert [[v["value"] for v in f["values"]] for f in deck["frames"]] == [
        [labels(a[1:3]),labels(b[1:3])],[*map(labels,decoded),"−19 / −16"],
        [labels(val["Z"]),"0 / 1 / 1"]]
    assert all((HERE/f["evidence"]).is_file() for f in deck["frames"])
