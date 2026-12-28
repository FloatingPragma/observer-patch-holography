"""Read moving signed stock contrasts from local intake and refill tickets."""
from collections import Counter, deque
from itertools import groupby
from pathlib import Path
from hashlib import sha256
import argparse
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from engine import Settlement, prepare

JUNCTION = 1228


def layout(mesh):
    d = {JUNCTION:0}
    q = deque([JUNCTION])
    while q:
        u = q.popleft()
        if d[u] == 14:
            continue
        for v in map(int,mesh.near[u]):
            assert v != mesh.sink
            if v not in d:
                d[v] = d[u]+1
                q.append(v)
    def ray(length, banned):
        path = [JUNCTION]
        for depth in range(1,length+1):
            path.append(min(int(v) for v in mesh.near[path[-1]]
                            if d[int(v)] == depth and int(v) not in banned))
        return path
    first = ray(4,set())
    second = ray(4,set(first[1:]))
    common = ray(3,set(first[1:]+second[1:]))
    return d, [first[::-1],second[::-1]], common


def acquire():
    evidence = {}
    for reversed_priority in (False,True):
        base = prepare(202,stock=1,seed=1477,placement=1,reverse_priority=reversed_priority)
        d, paths, common = layout(base)
        names = sorted(set(u for p in paths+[common] for u in p))
        homes = sorted(set(names) | {int(v) for u in names for v in base.near[u]})
        case = {}
        for arm in ("A","B","full"):
            mesh = prepare(202,stock=1,seed=1477,placement=1,reverse_priority=reversed_priority)
            for u in d:
                if u % 2 == 0:
                    mesh.stock[u] += 3
            if arm in ("A","B"):
                mesh.stock[paths[int(arm=="B")][0]] -= 1
            for path in paths+[common]:
                for u,v in zip(path,path[1:]):
                    mesh.hand[u]=(mesh.near[u].tolist().index(v)+1)%3
            root = Settlement(mesh).advance()
            assert root.settled
            case[arm] = dict(initialExtras=int(sum(mesh.stock[mesh.active]-1)),
                             collected=int(root.stock[mesh.sink]), books={})
            assert case[arm]["initialExtras"] == case[arm]["collected"]
            for u in homes:
                begin,end = root.start[u:u+2]
                case[arm]["books"][str(u)] = dict(opening=int(mesh.stock[u]),near=mesh.near[u].tolist(),
                       priority=mesh.priority[u].tolist(),words=root.tape[begin:end].tobytes().hex())
        evidence[str(reversed_priority)] = dict(paths=paths,common=common,cases=case)
    return evidence


def read(case):
    events, issued, received, groups = {}, {}, {}, {}
    books = {int(u):v for u,v in case["books"].items()}
    for u,book in books.items():
        credit = 0
        available = book["opening"]-1
        counts = Counter()
        rows = []
        for entry,word in enumerate(bytes.fromhex(book["words"]),1):
            op = word & 7
            counts[op] += 1
            incoming = op>=3
            before = available
            if incoming:
                credit += 1
                available += 1
                v = book["priority"][op-3]
                ticket = None if v not in books else (v,books[v]["near"].index(u),counts[op])
            else:
                available -= 1
                assert available >= 0
                v = book["near"][op]
                ticket = (u,op,counts[op])
            row=dict(home=u,peer=v,incoming=incoming,entry=entry,credit=credit,
                     ticket=ticket,mask=word>>3,before=before,after=available)
            rows.append(row)
            if ticket is not None:
                store = received if incoming else issued
                assert ticket not in store
                store[ticket]=row
        events[u] = rows
        slices=[(key,list(rows)) for key,rows in groupby(rows,key=lambda r:r["incoming"])]
        groups[u]=[(incoming,following) for (key,incoming),(k,following) in zip(slices,slices[1:]) if key and not k]
    for t,r in received.items():
        s = issued[t]
        assert (s["peer"],s["mask"],s["home"]) == (r["home"],r["mask"],r["peer"])
    return events,issued,received,groups


def observe(decoded,u,j):
    _,issued,received,groups=decoded
    intake,out=groups[u][(j-1)//2]
    assert intake[0]["before"]==0 and out[-1]["after"]==0
    assert all(r["ticket"] in issued for r in intake)
    assert all(s["ticket"] in received for s in out)
    return dict(width=len(intake), payout=len(out), incoming=[r["peer"] for r in intake],
                outgoing=[s["peer"] for s in out], entry=out[0]["entry"], credit=out[0]["credit"],
                surplusBefore=out[0]["before"],surplusAfterPayout=out[-1]["after"])


def confirm_refill(decoded, path):
    events,issued,received,groups = decoded
    chain = []
    for j,(u,v) in enumerate(zip(path,path[1:])):
        if j == 0:
            block = list(next(groupby(events[u],key=lambda r:r["incoming"]))[1])
        else:
            _,block = groups[u][(j-1)//2]
        assert len(block)==2 and all(not s["incoming"] and s["peer"]!=v for s in block)
        next_send = next(row for row in events[u][block[-1]["entry"]:] if not row["incoming"])
        assert next_send["peer"] == v
        if chain:
            assert next_send["entry"] > chain[-1]["receiptEntry"]
        intake,_ = groups[v][j//2]
        assert all(r["peer"]!=u for r in intake)
        next_intake,_ = groups[v][j//2+1]
        arrived=received[next_send["ticket"]]
        assert arrived in next_intake and issued[arrived["ticket"]]==next_send
        chain.append(dict(u=u,v=v,ticket=next_send["ticket"],issueEntry=next_send["entry"],
                     issueCredit=next_send["credit"],receiptEntry=arrived["entry"],receiptCredit=arrived["credit"]))
    return chain


def analyze(run):
    paths = run["paths"]
    common = run["common"]
    decoded = {name:read(case) for name,case in run["cases"].items()}
    assert run["cases"]["A"]["initialExtras"]==run["cases"]["B"]["initialExtras"]
    table = []
    for i,path in enumerate(paths):
        for j,u in enumerate(path[1:-1],1):
            rows={name:observe(d,u,j) for name,d in decoded.items()}
            delta=rows["B"]["surplusBefore"]-rows["A"]["surplusBefore"]
            assert delta == (1 if i==0 else -1)
            assert rows["full"]["width"] == 3
            table.append(dict(u=u,stage=j,sign=delta,arms=rows))
    joint = []
    for j,u in enumerate(common[:3],4):
        rows={name:observe(d,u,j) for name,d in decoded.items()}
        assert len(rows["A"]["incoming"])==len(rows["B"]["incoming"])==2 and rows["full"]["width"]==3
        assert rows["A"]["outgoing"]==rows["B"]["outgoing"]
        assert (set(rows["A"]["incoming"])==set(rows["B"]["incoming"])) == (j>4)
        joint.append(dict(u=u,stage=j,arms=rows))
    cert={arm:confirm_refill(decoded[arm],p+common[1:3]) for p,arm in zip(paths,("A","B"))}
    return dict(initialExtraA=run["cases"]["A"]["initialExtras"],initialExtraB=run["cases"]["B"]["initialExtras"],
                paths=paths,common=common,intermediate=table,joined=joint,positiveTickets=cert)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire",action="store_true")
    parser.add_argument("--write",action="store_true")
    arg=parser.parse_args()
    archive=HERE/"books.json.gz"
    if arg.acquire:
        raw=json.dumps(acquire(),separators=(",",":")).encode()
        if arg.write:
            archive.write_bytes(gzip.compress(raw,mtime=0))
        else:
            assert gzip.decompress(archive.read_bytes())==raw
    trials=json.loads(gzip.decompress(archive.read_bytes()))
    out={key:analyze(run) for key,run in trials.items()}
    out["booksSHA256"]=sha256(archive.read_bytes()).hexdigest()
    result=json.dumps(out,indent=2)+"\n"
    dump=HERE/"readings.json"
    if arg.write:
        dump.write_text(result)
    else:
        assert dump.read_text()==result
    for r in out["False"]["intermediate"]:
        print(r["u"],r["stage"],r["sign"],r["arms"]["A"]["credit"],r["arms"]["B"]["credit"])
    print("joined",[(r["u"],r["arms"]["A"]["credit"],r["arms"]["B"]["credit"]) for r in out["False"]["joined"]])
