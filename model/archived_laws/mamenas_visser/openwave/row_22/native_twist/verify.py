"""Read original binary counts, independently recover the twist endpoints and propagate integer offers."""
import argparse
import cmath
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def count(x,n,p,eps):
    assert sum(x)==n and min(x)>=0
    assert abs(x[0]/n-p)<=eps+2e-12


def check(data,extra,mutate=False):
    for k,v in data["inputs"].items():assert sha256((HERE.parents[5]/k).read_bytes()).hexdigest()==v,k
    for k,v in extra["inputs"].items():assert sha256((HERE/k).read_bytes()).hexdigest()==v,k
    n=data["n"];eps=data["bin_radius_99"];edges=list(map(tuple,data["edges"]))
    faces=data["faces"];states=list(map(tuple,data["pins"]["pin_pairs"]))
    phases=[cmath.exp(2j*math.pi*i/3) for i in range(3)]
    assert len(data["cuts"])==380 and not data["full"]
    assert data["operator"]["matrix_blocks"]==15744
    def face_boundary(w):
        flux=[]
        for tri in faces:
            turns=zip(tri,tri[1:]+tri[:1])
            flux.append(sum((1 if a<b else -1)*w[edges.index(tuple(sorted((a,b))))] for a,b in turns)%3)
        return flux
    for c in data["cuts"]:
        f,g=c["faces"];wanted=[0]*len(faces);wanted[f]=1;wanted[g]=2
        assert face_boundary(c["base"])==face_boundary(c["shifted"])==wanted
    # Each of 30 offers can hold or commute its two physical tags, in 60 equiprobable outcomes.
    adjacent=[]
    for i,s in enumerate(states):
        counts=Counter({i:30})
        for e in edges:
            target=tuple(sorted(set(e)^set(s))) if (e[0] in s)!=(e[1] in s) else s
            counts[states.index(target)]+=1
        adjacent.append(counts)
    analytic={}
    for i,s in enumerate(states):
        v={i:1}
        for t in range(1,17):
            nxt=Counter()
            for j,z in v.items():
                for h,w in adjacent[j].items():nxt[h]+=z*w
            v=nxt
            if t in (1,4,16):
                panel=data["pins"]["magnitudes"][str(t)]
                ret=v[i]/60**t;hold=(adjacent[i][i]/60)**t
                assert abs(panel["return"][i]-ret)<1e-12 and abs(panel["unbroken_hold"][i]-hold)<1e-12
                analytic[s,t]=(ret,hold)
    charged_faces=0
    for lab in data["labs"]:
        for c in lab["cut_tomography"]:
            f,g=c["source_faces"];exponents=[]
            for x,y in zip(c["x"],c["y"],strict=True):
                signal=complex(2*x[0]/n-1,2*y[0]/n-1)
                k=min(range(3),key=lambda j:abs(signal-phases[j]));exponents.append(k)
                count(x,n,(1+phases[k].real)/2,eps);count(y,n,(1+phases[k].imag)/2,eps)
            wanted=[0]*len(faces);wanted[f],wanted[g]=(2,1) if mutate else (1,2)
            assert face_boundary(exponents)==wanted,"coherent cut endpoint charge changed"
            charged_faces+=2
        for row,raw in zip(data["loops"]["routes"],lab["loop_quadratures"],strict=True):
            R=row["rotation"];tr=sum(R[i][i] for i in range(3));co=(tr-1)/2;si=math.sqrt(max(0,1-co*co))
            for face,values in (("fundamental",(tr/3,0)),("circular_control",(co,si))):
                for pred,c,stored in zip(values,raw[face],row[face],strict=True):
                    assert abs(pred-stored)<5e-12
                    count(c,n,(1+pred)/2,eps)
            assert all(abs(dist**2-(6+tr))<2e-11 for dist in row["distance_to_twists"])
        for row in lab["untwisted_pin_counts"]:
            for i,s in enumerate(states):
                for j,k in enumerate(("return","unbroken_hold")):count(row[k][i],n,analytic[s,row["stop"]][j],eps)
        for arm,readings in lab["direct_colour_plus_sign"].items():
            for counts in readings:count(counts,n,1 if arm=="trace" else .5,eps)
    entries=0
    for lab in extra["labs"]:
        for run in lab["runs"]:
            for x in run["records"]:
                for pred,stored,obs in zip(analytic[tuple(x["pins"]),x["stop"]],x["return_hold"],x["plus_no"],strict=True):
                    assert abs(stored-pred)<1e-12
                    count(obs,extra["starts"],pred,extra["radius_99"])
                    entries+=1
    assert entries==396
    return charged_faces,entries


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--mutate",action="store_true");args=p.parse_args()
    primary=json.loads((HERE/"results.json").read_bytes());extra=json.loads((HERE/"cut_pins.json").read_bytes())
    ends,banks=check(primary,extra,args.mutate)
    print(f"380 centre pairs and cut deformations, {ends} decoded endpoint signs and {banks} new pin banks verified.")
