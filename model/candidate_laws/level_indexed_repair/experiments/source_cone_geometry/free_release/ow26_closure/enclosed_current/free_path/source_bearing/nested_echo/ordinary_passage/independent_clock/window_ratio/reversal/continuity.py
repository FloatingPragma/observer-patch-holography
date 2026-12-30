"""Join sequential signed books read by the same observers across purchase boundaries."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "context.py"))
W = C["W"]


def merge(parts):
    """Keep original local order and reindex both signed ends of every completed payment."""
    books = defaultdict(str)
    paid, got = {}, {}
    issued_count = Counter()
    for b,p,r in parts:
        offsets = {int(h):len(t)//2 for h,t in books.items()}
        totals = Counter()
        for (u,v,n),(x,_) in p.items():
            key = (u,v,n+issued_count[u,v])
            assert key not in paid
            paid[key] = (x+offsets.get(u,0),0)
            got[key] = (r[u,v,n][0]+offsets.get(v,0),0)
            totals[u,v]+=1
        issued_count.update(totals)
        for k,v in b.items():
            books[k]+=v
    return dict(books),paid,got



# Each pair of signed comparisons removes the arbitrary initial difference
# between the 52 and 56 clocks on that particular continuation.
PROOF = {
    (96,4,"2/4"): [((52,39),(56,25)),((56,41),(52,65))],
    (96,4,"221/1"): [((52,65),(56,39)),((56,21),(52,35))],
    (96,"110/1/52"): [((52,66),(56,39)),((56,43),(52,68))],
}


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    source = next((b,p,r) for (q,),b,p,r in W["preparations"]() if q==96)
    stages={l:[source,(b,p,r)] for l,b,p,r in W["samples"]() if l in PROOF}
    new=(96,"110/1/52")
    bb=json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))[new[1]]
    stages[new]=[source]
    stock,_,roster,_,_=C["R"]["OBS"]["PREP"]["survey"]()
    for u,b in zip((110,52),bb):
        record={"books":b,"grants":{str(u):[[0,1]]}}
        jobs,amb,p,r=C["R"]["OBS"]["decode"](record,stock,roster)
        assert not amb
        last=C["R"]["OBS"]["route"](u,jobs[u])[-1]
        assert not stock[last]
        stock[last]=1
        stages[new].append((b,p,r))
    assert stages.keys()==PROOF.keys()
    sums=Counter()
    relative_shift=Counter()
    for label,parts in stages.items():
        b,p,r=merge(parts)
        stages_by_page={u:[stage for stage,(part,_,_) in enumerate(parts)
                           for _ in bytes.fromhex(part.get(str(u),""))] for u in W["HOMES"]}
        comparisons=PROOF[label]
        for (u,x),(v,y) in comparisons:
            stage=stages_by_page[u][x-1]
            assert stage==stages_by_page[v][y-1]
            # Delta(stage) is the extra offset of 52 relative to 56.
            if stage:
                relative_shift[label,stage]+=int(v==52)-int(u==52)
        assert [a[0] for a,bp in comparisons] == [52,56]
        assert [bp[0] for a,bp in comparisons] == [56,52]
        rows,words=W["frontier"](b,p,r,"both_inlets")
        sums.update(W["lookup_rows"](rows,words,comparisons))
    assert {k:v for k,v in sums.items() if v}=={(52,"030203"):-1,(56,"050004"):-1}
    assert {k:v for k,v in relative_shift.items() if v} == {
        ((96,4,"2/4"),1):1, ((96,4,"221/1"),1):-1,
    }
    print("Six strict causal inequalities across three continuous source-96 histories"
          " would make two positive receipt intervals sum to a negative value."
          " All comparisons stay within a stage, so arbitrary common pauses cancel.")


if __name__=="__main__":
    main()
