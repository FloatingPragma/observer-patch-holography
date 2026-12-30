"""One optical redemption, with paid door preparation and recorded vacancies.

Start from the eighth-contact P cut. Preserve its ready door to Y, commission
the nine receivers and seven pilots, and remove the named residents. In Y-cut
arms move the caught unit by the actual P→Y payment before parking it. Clear
every admission before each pilot turn. Bound the vacancy warmup by 364 T
admissions before the standard 49 T admissions and the complete survey.
"""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
S = LAB["S"]
CREW, PILOTS = LAB["CREW"], LAB["PILOTS"]
P, Y = LAB["P"], LAB["Y"]
VACANT_WARM = 364
CASES = {
    "full": ("none", (), None),
    "vacant-Y": ("none", (Y,), None),
    "vacant-Y-redeem-P": ("none", (Y,), P),
    "all-vacant": ("none", CREW, None),
    "all-vacant-redeem-P": ("none", CREW, P),
    "paid-turn": ("turn", (), None),
    "Y-cut-vacant-PY": ("flight", (P,Y), None),
    "Y-cut-vacant-PY-redeem-Y": ("flight", (P,Y), Y),
}


def acquire(width=5,sense=1):
    tickets,cuts = LAB["A"]["flight"](width,sense)
    cut = cuts[P]
    pilots = sorted(set(PILOTS.values()))
    roster = sorted({v for u in (*CREW,*pilots) for v in (u,*LAB["G"]["PEERS"](u))})
    def clone(parent):
        return LAB["OLD"]["Lab"](LAB["OLD"]["clone"](parent.b,parent.ids,space=24000,
                                                      roster=roster),parent.ids)
    parent = clone(cut)
    ids = parent.ids
    assert parent.b.stock[ids[P]] == 2 and parent.b.stock[ids[LAB["A"]["X"]]] == 0
    parent.park(P)
    for u in (*CREW,*pilots):
        if parent.b.stock[ids[u]] == 0:
            parent.funds(u,1)
        assert parent.b.stock[ids[u]] == 1
    graph = {v:[[parent.names.get(int(i)) for i in a[ids[v]]]
                for a in (parent.b.near,parent.b.priority)] for v in roster}
    assert graph[P][0][parent.b.hand[ids[P]]] == Y
    clock = []
    for v in pilots:
        i = ids[v]
        clock.extend((-i-1,3,i,i,i))
    donors = S["schedule"](VACANT_WARM+S["WARM"])
    rows = {}
    for key,(setting,holes,load) in CASES.items():
        lab=clone(parent)
        b=lab.b
        old=b.credit+b.debit
        receipt=None
        if setting in ("turn","flight"):
            if setting=="flight":
                b.stock[b.a.sink]-=1
            lab.funds(P,1)
            lab.command([ids[P]])
            receipt=lab.ticket(P)
            assert receipt[:2]==[P,Y]
            lab.park(Y)
        preparation=lab.pages(old)
        for u in holes:
            assert b.stock[ids[u]]==1
            lab.park(u)
        initial=lab.price_state(CREW)
        starts={u:[int(b.debit[ids[u]]),int(b.credit[ids[u]])] for u in roster}
        old=b.credit+b.debit
        if load is not None:
            assert load==(Y if setting=="flight" else P) and b.stock[b.a.sink]>0
            b.stock[b.a.sink]-=1
            lab.funds(load,1)
        fill=None
        for t,donor in enumerate((None,*donors)):
            if donor is not None:
                lab.funds(donor,1)
            while True:
                paid=False
                for u in CREW:
                    i=ids[u]
                    n=int(b.stock[i])-1
                    if n>0:
                        lab.command([i]*n)
                        paid=True
                if not paid:
                    break
            if t==0:
                loading=lab.pages(old)
            lab.command(clock)
            if fill is None and all(b.stock[ids[u]]==1 for u in CREW):
                fill=t
        assert fill is not None and fill<=VACANT_WARM
        rows[key]=dict(initial=initial,receipt=receipt,preparation=preparation,loading=loading,
                       start=starts,books=lab.pages(old),filled_at=fill)
        print(key,fill,flush=True)
    return dict(tickets=tickets,graph=graph,pilots=PILOTS,initial=parent.price_state(CREW),cases=rows)


if __name__=="__main__":
    assert __debug__ and sys.argv[1:] in ([],["--record"])
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    f=HERE/"books.json.gz"
    if sys.argv[1:] and not f.exists():
        f.write_bytes(gzip.compress(raw,mtime=0))
    assert gzip.decompress(f.read_bytes())==raw
