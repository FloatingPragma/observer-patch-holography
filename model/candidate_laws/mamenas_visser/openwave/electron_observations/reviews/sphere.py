"""Independent count- and byte-level OW-04/03 sphere review. Standard library only."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path


HERE=Path(__file__).resolve().parent
STUDY=HERE.parents[1]/"row_04/sphere_coincidence"
BUDGET=2**20


def read(folder,name):
    with gzip.open(folder/name,"rt") as f:
        return json.load(f)


def first_word(level,cell):
    m=2**64-1
    x=(((2026112900+level)^(cell<<9))+11400714819323198485)&m
    for shift,k in ((30,13787848793156543929),(27,10723151780598845931)):
        x=((x^(x>>shift))*k)&m
    return (x^(x>>31))&4095


def inspect_archive(formation,usb):
    windows={}
    for lev,region in formation["levels"].items():
        level=int(lev)
        words=[first_word(level,i) for i in range(4096)]
        assert region["initial_words"]==words
        singles={i for i,w in enumerate(words) if w.bit_count()==1}
        assert set(c["cell"] for c in region["cells"])==singles|set(range(16))
        windows[level]=[len(singles),len(region["cells"])]
        if not usb:
            continue
        protocol=(usb/"protocol.json").read_bytes()
        assert hashlib.sha256(protocol).hexdigest()==formation["protocol_sha256"]
        with (usb/f"L{level}.internal").open("rb") as f:
            first=f.read(9*4096)
        assert hashlib.sha256(first).hexdigest()==region["internal_prefix_sha256"]
        assert [int.from_bytes(first[t:t+2],"little")&4095 for t in range(0,len(first),9)]==words
        for c in region["cells"]:
            for suffix,hexbytes in c["cell_bytes_hex"].items():
                expected=bytes.fromhex(hexbytes)
                src=usb/f"L{level}.{suffix}"
                assert src.stat().st_size==20*4**level*len(expected)
                with src.open("rb") as f:
                    f.seek(c["cell"]*len(expected));assert f.read(len(expected))==expected
            for peer in c["peers"]:
                with (usb/f"L{level}.internal").open("rb") as f:
                    f.seek(peer["peer_cell"]*9)
                    word=int.from_bytes(f.read(2),"little")&4095
                assert word==first_word(level,peer["peer_cell"])
                assert (word>>peer["peer_port"])&1==peer["peer_sector"]
    return windows


def rate_certificate(curve,omega,mesh=64):
    # Interval branch and bound in both frequency and unknown axial fraction.
    # The original scalar inversion of each cosine is not used here.
    pending=[(omega[0]/mesh,omega[1]/mesh,0.,1.)]
    discarded=0
    for _ in range(150000):
        if not pending:
            return "excluded",discarded
        alo,ahi,zlo,zhi=pending.pop()
        a,z=(alo+ahi)/2,(zlo+zhi)/2
        scores=[(k,(1-(z+(1-z)*math.cos(k*a))**2)/2,lo,hi) for k,lo,hi in curve]
        if all(lo+1e-12<=p<=hi-1e-12 for k,p,lo,hi in scores):
            return "compatible",discarded
        if any(p+(ahi-alo)*k/2+(zhi-zlo)+1e-12<lo or p-(ahi-alo)*k/2-(zhi-zlo)-1e-12>hi
               for k,p,lo,hi in scores):
            discarded+=1
            continue
        if (ahi-alo)*max(k for k,_,_ in curve)>2*(zhi-zlo):
            pending.extend(((alo,a,zlo,zhi),(a,ahi,zlo,zhi)))
        else:
            pending.extend(((alo,ahi,zlo,z),(alo,ahi,z,zhi)))
    raise RuntimeError("independent frequency box search exhausted")


def audit(folder,usb=None):
    formation=read(folder,"formation.json.gz")
    old=read(folder,"counts.json.gz")
    new=read(folder,"long_counts.json.gz")
    contact=read(folder,"contact_counts.json.gz")
    windows=inspect_archive(formation,usb)
    n=old["shots"]
    eps=math.sqrt(math.log(2*BUDGET/.01)/(2*n))
    assert n==new["shots"]==2**20 and len(old["panels"])==len(new["panels"])==600
    curves,labels,pop={}, {}, Counter()
    unlike=[0,0]
    min_single=1.
    for key,bank in old["panels"].items():
        lev,i,port=map(int,key.split("/"))
        word=first_word(lev,i)
        s=(word>>port)&1
        launch=bank["native/0"]
        for counts in launch:
            assert sum(counts)==n
            assert counts[3*s+s]>0 and sum(counts[9:18])==0
            assert all(counts[3*a+b]==0 for a in range(2) for b in range(2) if (a,b)!=(s,s))
        labels[key]=s
        allpoints=[]
        peak=0
        for dataset in (old,new):
            for k in dataset["stops"]:
                rows=dataset["panels"][key][f"native/{k}"]
                assert all(sum(c)==n for c in rows)
                hit=[sum(c[9:18])/n for c in rows]
                peak=max(peak,min(c[9+3*s+s]/n for c in rows))
                allpoints.append((k,hit))
        curves[key]=allpoints
        if i<16:
            pop[lev,s,"address"]+=1
            pop[lev,s,"address_changed"]+=int(peak>eps)
        if word.bit_count()==1:
            pop[lev,s,"enrolled"]+=1
            pop[lev,s,"changed"]+=int(peak>eps)
            if s:
                min_single=min(min_single,peak)
        for k in old["control_stops"]:
            for c in bank[f"shifted_reference/{k}"]:
                # An unlike pair is recognized directly from the completed
                # two-label outcomes, without a reference address in the predicate.
                mixed=sum(c[9*t+3*a+1-a] for t in (0,1) for a in (0,1))
                if mixed:
                    unlike[0]+=sum(c[9:18]);unlike[1]+=sum(c)
                for arm in ("idle","pump_first"):
                    assert all(sum(r[9:18])==0 for r in bank[f"{arm}/{k}"])
    reciprocal={}
    for port in (1,2,4,10):
        target=f"13/0/{port}"
        for station in (0,1):
            acceptable=[other for other,curve in curves.items() if labels[other]==labels[target] and
                        all(abs(x[station]-y[1-station])<=2*eps for (_,x),(_,y) in zip(curves[target],curve))]
            assert acceptable==[target]
            reciprocal[f"{port}/{station}"]=acceptable
    freq=old["range_radians_per_radar_trip"]["1"]
    outer=(min(f[0] for f in freq),max(f[1] for f in freq))
    inner=(max(f[0] for f in freq),min(f[1] for f in freq))
    allbands=[(k,max(hit)-eps,min(hit)+eps) for k,hit in curves["13/0/8"]]
    short=rate_certificate(allbands[:len(old["stops"])],inner)
    extended=rate_certificate(allbands,outer)
    assert (short[0],extended[0])==("compatible","excluded")
    singleton_rate_matches=[]
    for material,curve in curves.items():
        lev,cell,port=map(int,material.split("/"))
        if first_word(lev,cell)!=1<<port:
            continue
        material_bands=[(k,max(hit)-eps,min(hit)+eps) for k,hit in curve]
        for standard,intervals in old["range_radians_per_radar_trip"].items():
            union=(min(f[0] for f in intervals),max(f[1] for f in intervals))
            matched=rate_certificate(material_bands,union)[0]
            if matched=="compatible":
                shared=(max(f[0] for f in intervals),min(f[1] for f in intervals))
                assert rate_certificate(material_bands,shared)[0]=="compatible"
                singleton_rate_matches.append([material,standard])
    counts=Counter()
    bounds=[]
    for key,item in contact["sources"].items():
        lev,i,p=map(int,key.split("/"))
        assert first_word(lev,i)==1<<p
        for arm,entry in item["arms"].items():
            for station,table in enumerate(entry["draws"]):
                assert sum(table)==contact["shots"]
                active=Counter()
                for index,clicks in enumerate(table):
                    k=index
                    c=k%3;k//=3
                    b=k%3;k//=3
                    a=k%3;k//=3
                    sign=k%2;live=k//2
                    if 2 in (a,b,c):
                        counts[arm,"timeout"]+=clicks
                    else:
                        marks=a+b+c-1
                        counts[arm,marks]+=clicks
                        if live:
                            active[marks]+=clicks
                if arm=="conversion":
                    p2=active[2]/sum(active.values())
                    e=math.sqrt(math.log(2*16384/.01)/(2*sum(active.values())))
                    assert p2-e>0
                    bounds.append((p2-e,p2+e))
    assert counts["native",0]==counts["native",2]==0 and counts["native",1]>0
    assert counts["reset",0]>0 and counts["quarter_exchange",0]==counts["quarter_exchange",2]==0
    return {"windows":windows,"marked_changed":[pop[L,1,"changed"] for L in (12,13)],
            "unmarked_changed":[pop[L,0,"changed"] for L in (12,13)],"min_marked_joint":min_single,
            "address_panel":{f"{L}/{s}":[pop[L,s,"address_changed"],pop[L,s,"address"]]
                             for L in (12,13) for s in (0,1)},
            "singleton_rate_matches":singleton_rate_matches,
            "unlike_negatives_all":unlike,"reciprocal":reciprocal,"port8_short_long":[short,extended],
            "conversion_active_envelope":[min(x for x,_ in bounds),max(y for _,y in bounds)],
            "native_complete":counts["native",1],"native_timeouts":counts["native","timeout"],"family_eps":eps}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path,nargs="?",default=STUDY)
    parser.add_argument("--usb",type=Path)
    args=parser.parse_args()
    print(json.dumps(audit(args.folder,args.usb),indent=2))
