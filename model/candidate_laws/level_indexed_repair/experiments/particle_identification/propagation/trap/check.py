"""Measure consumption of a physically deposited reserve by successive shortages."""
import argparse
from collections import Counter
from dataclasses import replace
from itertools import groupby
import gzip
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import front_opening, distances, peers, Settlement
from detector import Bank

TRAP = 2035
RAYS = ((2044,2035),(1936,1943,1940,2035),(1622,1617,1992,2033,2038,2035))
DONORS = (2044,1940)
assert [len(p)-1 for p in RAYS]==[1,3,5]
assert len({u for p in RAYS for u in p[:-1]})==9


def acquire(radius,reserve,bits,donors=DONORS):
    mesh,loc = front_opening(radius)
    stocks = np.where(mesh.active,4-3*(np.arange(mesh.sink+1)%2),0).astype(np.int32)
    hands = np.zeros_like(mesh.hand)
    for j,path in enumerate(RAYS):
        stocks[loc(path[0])] -= (bits>>j)&1
        for u,v in zip(path,path[1:]):
            hands[loc(u)] = (peers(u).index(v)+1)%3
    hands[loc(TRAP)] = 1
    for u in donors[:reserve]:
        hands[loc(u)] = peers(u).index(TRAP)
    mesh = replace(mesh,stock=stocks,hand=hands)
    prep = Bank(mesh,track=True)
    for u in donors[:reserve]:
        prep.fund(loc(u),1)
        _,v = prep.service(loc(u))
        assert v==loc(TRAP)
    bank = Settlement.after_device(mesh,prep)
    assert int(bank.stock[loc(TRAP)])==1+reserve
    assert np.array_equal(np.delete(bank.stock,loc(TRAP)),np.delete(stocks,loc(TRAP)))
    for path in RAYS:
        for u,v in zip(path,path[1:]):
            assert bank.hand[loc(u)]==(peers(u).index(v)+1)%3
    bank.advance(limit=9)
    watched = {u for p in RAYS for u in p}
    for _ in range(2):
        watched.update(v for u in list(watched) for v in peers(u))
    dist = distances(radius)
    assert max(dist[u//2] for u in watched)+9 <= radius
    words = {u:bank.words(loc(u)).tobytes().hex() for u in sorted(watched)}
    return dict(books=words,grants=list(donors[:reserve]),near={u:peers(u) for u in sorted(watched)})


def read(raw,reserve):
    books = {int(u):bytes.fromhex(w) for u,w in raw["books"].items()}
    near = {int(u):row for u,row in raw["near"].items()}
    by_station,issues,receipts = {},{},{}
    for u,book in books.items():
        counts = Counter()
        rows = []
        c = 0
        for entry,word in enumerate(book,1):
            op = word%8
            counts[op] += 1
            incoming = op>=3
            if incoming:
                v = sorted(near[u])[op-3]
                ticket = (v,near[v].index(u),counts[op]) if v in near else None
                c += 1
            else:
                v = near[u][op]
                ticket = (u,op,counts[op])
            row = dict(home=u,peer=v,incoming=incoming,entry=entry,credit=c,ticket=ticket,tag=word//8)
            if ticket is not None:
                store = receipts if incoming else issues
                assert ticket not in store
                store[ticket]=row
            rows.append(row)
        by_station[u]=rows
    for t,r in receipts.items():
        s = issues[t]
        assert (s["home"],s["peer"],s["tag"])==(r["peer"],r["home"],r["tag"])
    prefix = by_station[TRAP][:reserve]
    assert [r["peer"] for r in prefix]==raw["grants"]
    assert all(r["incoming"] and r["ticket"] in issues for r in prefix)

    def blocks(u):
        n = reserve if u==TRAP else int(u in raw["grants"])
        rows = by_station[u][n:]
        chunks = [(k,list(v)) for k,v in groupby(rows,key=lambda r:r["incoming"])]
        return [(a,b) for (k,a),(j,b) in zip(chunks,chunks[1:]) if k and not j]

    stock = reserve
    result = []
    for j,(incoming,out) in enumerate(blocks(TRAP)[:3]):
        assert all(r["ticket"] in issues for r in incoming)
        assert all(s["ticket"] in receipts for s in out)
        before = stock
        stock += len(incoming)-len(out)
        missed = sorted(set(near[TRAP])-set(r["peer"] for r in incoming))
        lost = sorted(set(near[TRAP])-set(r["peer"] for r in out))
        assert stock == max(0,before-len(missed))
        assert len(lost)==max(0,len(missed)-before)
        exterior = {}
        for v in near[TRAP]:
            seen,close = blocks(v)[j]
            from_trap = [r for r in seen if r["peer"]==TRAP]
            expected = [s["ticket"] for s in out if s["peer"]==v]
            assert [r["ticket"] for r in from_trap]==expected
            assert seen and close and all(r["ticket"] in issues for r in seen)
            assert close[0]["ticket"] in receipts
            exterior[v] = dict(payers=[r["peer"] for r in seen],closeEntry=close[0]["entry"],
                               closeCredit=close[0]["credit"])
        result.append(dict(bookEntry=out[0]["entry"],bookCredit=out[0]["credit"],
                           missed=missed,firstIssue=out[0]["peer"],lost=lost,
                           before=before,after=stock,exterior=exterior))
    assert len(result)==3
    approach = []
    for path in RAYS:
        stamps=[]
        for j,u in enumerate(path[1:-1],1):
            incoming,out = blocks(u)[(j-1)//2]
            assert all(r["ticket"] in issues for r in incoming)
            assert all(s["ticket"] in receipts for s in out)
            stamps.append(dict(home=u,firstIssueCredit=out[0]["credit"],
                               missed=sorted(set(near[u])-set(r["peer"] for r in incoming))))
        approach.append(stamps)
    return dict(deposits=[dict(payer=r["peer"],ticket=r["ticket"],credit=r["credit"]) for r in prefix],
                approach=approach,pulses=result)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire",action="store_true")
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    archive = HERE/"books.json.gz"
    if args.acquire:
        cases = {}
        for r in range(3):
            for b in range(8):
                case = acquire(16,r,b)
                assert case==acquire(17,r,b)
                cases[f"{r}-{b}"] = case
            donors = (1940,2038)
            held = acquire(16,r,7,donors)
            assert held==acquire(17,r,7,donors)
            cases[f"held-{r}"] = held
        raw = json.dumps(cases,separators=(",",":")).encode()
        if args.write:
            archive.write_bytes(gzip.compress(raw,mtime=0))
        else:
            assert raw==gzip.decompress(archive.read_bytes())
    cases = json.loads(gzip.decompress(archive.read_bytes()))
    data = {key:read(case,int(key.split("-")[0])) for key,case in cases.items() if not key.startswith("held-")}
    extras = {}
    for key,records in data.items():
        _,schedule = map(int,key.split("-"))
        for j,pulse in enumerate(records["pulses"]):
            expected = [RAYS[j][-2]] if schedule & (1<<j) else []
            if pulse["missed"] != expected:
                extras[key,j] = pulse["missed"]
    assert extras == {("0-2",2):[2044],("0-6",2):[2038,2044]}
    held_out = {}
    for r in range(3):
        control = data[f"{r}-0"]
        assert all(not trial["missed"] and not trial["lost"] for trial in control["pulses"])
        shots = data[f"{r}-7"]["pulses"]
        for i,row in enumerate(shots):
            assert row["missed"]==[RAYS[i][-2]] and bool(row["lost"])==(i>=r)
            assert row["after"]==max(0,r-i-1)
        for j,(path,stamps) in enumerate(zip(RAYS,data[f"{r}-7"]["approach"])):
            assert all(s["missed"]==[path[k]] for k,s in enumerate(stamps))
        held_case = cases[f"held-{r}"]
        assert 2044 not in held_case["grants"]
        # This receiver does not preload the trap and never reads the trap's book.
        words = bytes.fromhex(held_case["books"]["2044"])
        blocks = [(k,list(group)) for k,group in groupby(words,key=lambda w:(w%8)>=3)]
        intakes = [group for (k,group),(n,closing) in zip(blocks,blocks[1:]) if k and not n]
        who = [list(sorted(peers(2044))[(w%8)-3] for w in intake) for intake in intakes[:3]]
        first_miss = next(i for i,seen in enumerate(who) if TRAP not in seen)
        assert first_miss==r
        held_out[r] = dict(payers=who,inferredReserve=first_miss,
                           depositors=held_case["grants"],pulses=read(held_case,r)["pulses"])
    data["heldDonors"] = held_out
    raw = json.dumps(data,indent=2)+"\n"
    out = HERE/"readings.json"
    if args.write:
        out.write_text(raw)
    else:
        assert out.read_text()==raw
    for r in range(3):
        print(r,[(row["bookCredit"],row["lost"],row["after"]) for row in data[f"{r}-7"]["pulses"]])
