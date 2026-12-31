"""Release the separately funded peer under ordinary native service in every arm."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent/"acquire.py"))
A = P["A"]


def trial(start, label, reverse, route):
    has_source = label != "motor-only"
    n = int(label.split("/")[1]) if "/" in label else 3 if not has_source else 0
    funds = ({27:1} if has_source else {}) | ({16:n} if n else {})
    bank = P["reserve"](start,funds)
    begin = bank.credit+bank.debit
    grants, prefix = [], {}
    if has_source:
        grants.append(P["admit"](bank,27,1))
    if n and has_source:
        k = 4 if label.startswith("early/") else 11
        while int((bank.credit-start.credit).sum()) < k:
            assert not bank.settled
            bank.advance(limit=1,reverse=reverse)
        assert int((bank.credit-start.credit).sum()) == k
        prefix = P["words"](bank,begin)
        u,v = route[k-1:k+1]
        assert bank.words(v)[bank.credit[v]+bank.debit[v]-1] == 3+bank.priority[v].tolist().index(u)
    if n:
        grants.append(P["admit"](bank,16,n))
    bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    return dict(grants=grants,prefix=prefix,books=P["words"](bank,begin))


def acquire():
    expected=json.loads((HERE/"forecast.json").read_text())
    baseline=P["R"]["LAB"]["F"]
    calibration = baseline["calibration"]()[0]["panels"]["97"]
    first=baseline["BASE"]["load_file"](P["R"]["PURCHASE"]["METER"].parents[1]/"books.json.gz")
    prior=baseline["BASE"]["load_file"](HERE.parent/"books.json.gz")
    route=json.loads((HERE.parent/"forecast.json").read_text())["source"]
    mesh=A["prepare"](202,seed=1477)
    residents=np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))]=1
    quiet=A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        base,tape=P["shot"](quiet,5,97,reverse=reverse)
        assert tape==calibration["source"]
        grown=P["weak"](base,calibration["trials"][baseline["WEAK"]],reverse)
        opened,tape=P["shot"](grown,0,1,reverse=reverse)
        assert tape==first["books"]["97"]["flights"]["0"]
        source,science,paid=P["spend"](opened,{5:5,12:6},reverse)
        assert science==prior["science"] and paid==prior["funding"]
        arms={label:trial(source,label,reverse,route) for label in expected["arms"]}
        assert arms["source-only"]["books"]==prior["source"]
        seen=set().union(*(row["books"].keys() for row in arms.values()))
        result=dict(arms=arms,roster={u:[mesh.near[int(u)].tolist(),mesh.priority[int(u)].tolist()]
                                     for u in sorted(seen)})
        if reverse:
            assert result==reference
        else:
            reference=result
    return reference


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates the signed peer journals.")
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    path=HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced seven independently funded peer comparisons in both ordinary service orders.")
