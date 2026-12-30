"""Precompute new bid prices after each local treatment, independently of the free flight."""
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent/"forecast.py"))
S = D["S"]
HOMES = (5,7,18,35)


def make():
    s,h,roster,sink,old_prices=S["opening"]()
    model=S["P"]["F"]
    contacts=model["BASE"]["load_file"](model["FREE"]/"contacts.json.gz")["202/1477"]
    assert model["P"]["FREE_READ"]["ranges"](0,{int(k):v for k,v in contacts.items()},sink)[194]==10
    data,_,_,_,old,_ = S["P"]["P"]["inputs"]()
    panel=data["panels"]["97"]
    preparation=(panel["source"],panel["trials"][model["WEAK"]]["books"],old["books"]["97"]["flights"]["0"])
    assert all("194" not in word for word in preparation) and 194 not in s and 194 not in h
    s[194]=0  # inferred vacancy beyond the five filled layers; test with a separate bid
    results={}
    for label,grants in (("away",{9:3,35:3}),("toward",{7:4,9:1,35:1})):
        edges,stock,hand=D["settle"](grants,s,h,roster,sink)
        assert all(194 not in edge for edge in edges)
        arm={}
        for price in D["BIDS"]:
            cases={}
            for u in HOMES:
                received,issued,_,_=S["after_purchase"](u,price,stock,hand,roster,sink)
                assert issued[194]==0 and received[194]==int(label=="away" and price==24 and u in (18,35))
                cases[str(u)]={"issues":[issued[v] for v in HOMES],"terminal194":received[194]}
            matrix={str(u):[cases[str(u)]["issues"][i]+cases[str(v)]["issues"][j]-
                            cases[str(u)]["issues"][j]-cases[str(v)]["issues"][i]
                            for j,v in enumerate(HOMES)] for i,u in enumerate(HOMES)}
            assert matrix["5"][1]<matrix["5"][2]<matrix["5"][3]
            arm[str(price)]={"bids":cases,"squared_numerators":matrix}
        results[label]=arm
    return {"homes":HOMES,"arms":results,"vacancy_probe":194}


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze writes the forecast.")
    data=make()
    raw=json.dumps(data,sort_keys=True,separators=(",",":"))+"\n"
    out=HERE/"forecast.json"
    if sys.argv[1:]:
        with out.open("x") as file:
            file.write(raw)
    assert out.read_text()==raw
    for label,arm in data["arms"].items():
        print(label,[(n,arm[str(n)]["squared_numerators"]["5"][1:]) for n in D["BIDS"]])
