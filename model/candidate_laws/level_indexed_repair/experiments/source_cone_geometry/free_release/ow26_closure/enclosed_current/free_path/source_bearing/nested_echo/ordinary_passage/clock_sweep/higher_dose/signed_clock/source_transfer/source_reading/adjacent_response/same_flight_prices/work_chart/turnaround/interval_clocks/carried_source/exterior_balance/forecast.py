"""Forecast local cuts and observer-to-feeder tickets before applying the exterior balance."""
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE=Path(__file__).resolve().parent
SOURCE=run_path(str(HERE.parent/"forecast.py"))
CUTS={"first12":(12,27), "at25":(25,12), "rest":(207,162)}
REFS=((89,60),(143,174))
ARMS=("original","parked","replaced")


def make():
    old=json.loads(gzip.decompress((HERE.parent/"books.json.gz").read_bytes()))
    prior=SOURCE["F"]["PRIOR"]
    s,h,r,sink,_=prior["input_opening"]()
    _,s,h=SOURCE["F"]["settle"]((5,6,0,0),s,h,r,sink)
    result={}
    for label,(u,v) in CUTS.items():
        cut=old["cuts"][label]
        assert cut["cut"][0]==u
        start={}
        for target,feeder in ((u,v),*REFS):
            turns={}
            opening_units={}
            for site in (target,feeder):
                prefix=bytes.fromhex(cut["prefix"].get(str(site),""))
                issues=sum(b<3 for b in prefix)
                paid,received = issues,len(prefix)-issues
                opening_units[site]=s.get(site,0)+int(site==27)+received-paid
                k=(h.get(site,0)+paid)%3
                turns[site]=r[site][0][k:]+r[site][0][:k]
            assert opening_units[feeder]==1 and turns[target][-1]==feeder and target in turns[feeder]
            assert opening_units[target]==(2 if target==u and label!="rest" else 1)
            start[str(target)]=dict(target=target,feeder=feeder,issues=turns[target],turn=turns[feeder],
                                    starting_units=opening_units[target])
        result[label]=start
    return result


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--freeze"]):
        raise SystemExit("Enable assertions. --freeze creates the forecast once.")
    data=make()
    raw=json.dumps(data,sort_keys=True,separators=(",",":"))+"\n"
    file=HERE/"forecast.json"
    if sys.argv[1:]:
        with file.open("x") as stream: stream.write(raw)
    assert file.read_text()==raw
    for label,meter in data.items():
        u,v=CUTS[label]
        print(label,"third payout goes to feeder",v,"after",4-meter[str(u)]["starting_units"],"marked turns")
