"""Predict a remote source's path, recoverable work controls and held probe routes."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent/"forecast.py"))
F = TEST["F"]
CUTS = {"first12":1, "at25":12, "rest":32}
BUYERS = (7,52)
BIDS = (6,12)


def make():
    stock, hand, roster, sink, _ = F["PRIOR"]["input_opening"]()
    free = F["PRIOR"]["BASE"]["BASE"]["local_route"]
    buy = F["PRIOR"]["OLD"]["after_purchase"]
    _, stock, hand = F["settle"]((5,6,0,0),stock,hand,roster,sink)
    source = free(27,roster,sink,stock,hand)
    assert len(source)==33 and [source[j] for j in CUTS.values()]==[12,25,207]
    _,_,end,phase = buy(27,1,stock,hand,roster,sink)
    full = {str(v):free(v,roster,sink,end,phase) for v in BUYERS}
    cuts = {}
    for name, j in CUTS.items():
        touched = hand.copy()
        for v in source[:j]:
            touched[v] = (touched[v]+1)%3
        removed = {str(v):free(v,roster,sink,stock,touched) for v in BUYERS}
        cuts[name] = {"stop":source[j],"removed":removed}
    loop = source[1:12]
    assert loop[0]==loop[-1]==12 and loop.count(12)==2
    prices = {}
    for n in BIDS:
        counts = {v:buy(v,n,end,phase,roster,sink)[1] for v in set(loop)}
        prices[str(n)] = [counts[x][x]+counts[y][y]-counts[x][y]-counts[y][x]
                          for x,y in zip(loop,loop[1:])]
    return dict(source=source,probes=full,cuts=cuts,loop=loop,prices=prices)


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the advance forecast.")
    result = make()
    data = json.dumps(result,sort_keys=True,separators=(",",":"))+"\n"
    out = HERE/"forecast.json"
    if sys.argv[1:]:
        with out.open("x") as target:
            target.write(data)
    assert out.read_text()==data
    for name,row in result["cuts"].items():
        print(name,[(v,len(path)-1,path[-1]) for v,path in row["removed"].items()])
