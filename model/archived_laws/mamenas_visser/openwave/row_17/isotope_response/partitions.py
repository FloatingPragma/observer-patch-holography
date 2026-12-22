"""All breakup partitions of 2P+2N on independently serviced fragment cells."""
import argparse
import json
from itertools import product
from pathlib import Path

from .all_sites import combine,verify_witnesses
from .instrument import Apparatus,num


def partitions(z,n,lower=(0,1)):
    if z==n==0:
        yield ()
        return
    for group in sorted(product(range(z+1),range(n+1))):
        if group==(0,0) or group<lower:
            continue
        for tail in partitions(z-group[0],n-group[1],group):
            yield (group,)+tail


def study():
    out={}
    for groups in partitions(2,2):
        if len(groups)==1:
            continue
        channel="+".join(f"{z}P{n}N" for z,n in groups)
        row={}
        for pbit,reverse in product((0,1),(False,True)):
            j=combine(((2,2),)+((0,0),)*(len(groups)-1),pbit,reverse,True)
            s=combine(groups,pbit,reverse,True)
            row[f"P{pbit}/{'descending' if reverse else 'ascending'}"]={
                "joined":j,"separated":s,"connected":num(j["maximum"]-s["maximum"])}
        out[channel]=row
    a=Apparatus()
    banks=verify_witnesses(a,out)
    return {"all_partitions":out,"held_banks":banks,"AA_BB_AB_minus":dict(sorted(a.banks.items()))}


if __name__=="__main__":
    cli=argparse.ArgumentParser(__doc__)
    cli.add_argument("--write",action="store_true")
    text=json.dumps(study(),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n"
    path=Path(__file__).with_name("PARTITIONS.json")
    if cli.parse_args().write: path.write_text(text)
    elif path.read_text()!=text: raise SystemExit("Four-mark breakup data changed.")
    print("Rebuilt every 2P+2N fragment partition and its independently held phase counts.")
