"""Decode the two-circle transport test from the public records using standard Python."""
import cmath
from collections import Counter
import gzip
import json
import math
from pathlib import Path


HERE=Path(__file__).resolve().parent
BUDGET=32768
ALPHA=.01


def estimate(k,n):
    if not 0<=k<=n or n==0:
        raise ValueError("invalid sample")
    if k==0:
        return [0.,0.,-math.expm1(math.log(ALPHA/BUDGET)/n)]
    eps=math.sqrt(math.log(2*BUDGET/ALPHA)/(2*n))
    return [k/n,max(0.,k/n-eps),min(1.,k/n+eps)]


def classify(rows,expected):
    original=accepted=violation=half=fresh_half=negative=neg_wrong=0
    global_counts=Counter()
    for word,j,k,a,b,final_a,final_b,count in rows:
        if count<0 or not all(isinstance(x,int) for x in (word,j,k,a,b,final_a,final_b,count)):
            raise ValueError("invalid raw bin or outcome")
        original+=count
        global_counts[a+b]+=count
        if word%2:
            continue
        negative+=count
        neg_wrong+=count*int(a+b!=2)
        if j!=k:
            continue
        accepted+=count
        violation+=count*int(a+b!=2)
        half+=count*int(a==b==1)
        fresh_half+=count*int(final_a==final_b==1)
    if original!=expected:
        raise ValueError("missing original starts")
    return {"herald_count":accepted,"herald":estimate(accepted,original),
            "nonunit":estimate(violation,accepted),"double_half":estimate(half,accepted),
            "persistent_double_half":estimate(fresh_half,accepted),
            "sign_only_nonunit":estimate(neg_wrong,negative),
            "all_loads_in_half_bins":dict(sorted(global_counts.items()))}


def phase_read(banks,shots,speed_bound=2):
    zs,errors=[],[]
    for xy in banks:
        angles,radii=[],[]
        for flags in xy:
            if sum(map(sum,flags))!=shots:
                raise ValueError("missing phase outcomes")
            yes,no=flags[1]
            if yes+no==0:
                return {"winding_if_closed":None,"end_real":None,"initial_amplitude":None}
            angles.append((yes-no)/(yes+no))
            radii.append(math.sqrt(2*math.log(2*BUDGET/ALPHA)/(yes+no)))
        zs.append(complex(*angles))
        errors.append(math.hypot(*radii))
    # Within a grid step, |d E exp(i q θ)/dθ| <= 2 for all admitted charges.
    # An error-expanded disk about the left datum contains the true arc and
    # its central chord. If it avoids zero, that segment cannot hide a winding.
    step=math.tau/(len(zs)-1)
    compatible=abs(zs[-1]-zs[0])<=errors[0]+errors[-1]
    visible=all(abs(z)>e+speed_bound*step for z,e in zip(zs,errors))
    winding=None
    if compatible and visible:
        angle=sum(cmath.phase(b*a.conjugate()) for a,b in zip(zs,zs[1:]+zs[:1]))
        winding=round(angle/math.tau)
    return {"winding_if_closed":winding,"endpoint_compatible":compatible,
            "minimum_visibility_lower":min(max(0.,abs(z)-e) for z,e in zip(zs,errors)),
            "end_real":[zs[-1].real-errors[-1],zs[-1].real+errors[-1]],
            "initial_amplitude":abs(zs[0])}


def plus(a,b,sign=1):
    return [a[0]+sign*b[0],a[1]+min(sign*b[1],sign*b[2]),a[2]+max(sign*b[1],sign*b[2])]


def divide(a,b):
    if b[1]<=0:
        raise ValueError("uncalibrated remote clock")
    ends=[x/y for x in a[1:] for y in b[1:]]
    return [a[0]/b[0],min(ends),max(ends)]


def read_field(rows,standards,n,scaling):
    ref=[estimate(x[1],sum(x)) for x in standards]
    gain=plus(ref[1],ref[0],-1)
    clock,work=[0.,0.,0.],[0.,0.,0.]
    for row in rows:
        bank=row["counts"]
        if sum(v for f in bank for pair in f for v in pair)!=n:
            raise ValueError("missing remote starts")
        accepted=bank[1]
        tot=sum(map(sum,accepted))
        sign=1 if (row["port"],row["emitter"]) in ((1,0),(8,3)) else -1
        clock=plus(clock,estimate(sum(accepted[1]),tot),sign)
        work=plus(work,estimate(sum(x[1] for x in accepted),tot),sign)
    return {"clock":[x*scaling for x in divide(clock,gain)],
            "force":[x*scaling for x in work]}


def summarize(raw):
    shots=raw["shots"]
    output=[]
    used=0
    for lab in raw["labs"]:
        summaries=[]
        standards=lab["force_standards"]
        for name,k in (("empty",0),("one_mark",2),("two_marks",4),("one_hole",-2)):
            if len(standards[name])!=41 or standards[name][k%41]!=shots:
                raise ValueError("force standards failed")
        for row in lab["sources"]:
            rec={k:row[k] for k in ("source","approach","basis")}
            rec.update({k:classify(row[k],shots) for k in ("fixed","moving")})
            used+=20
            if "phases" in row:
                rec["phases"]={k:phase_read(b,shots,4 if k=="rotor_double" else 2) for k,b in row["phases"].items()}
                used+=sum(2*len(b) for b in row["phases"].values())
            if "field" in row:
                scale=2*raw["clock_ages"]/(2*raw["clock_edges"])
                rec["field"]={k:read_field(v,lab["remote_clock_standards"],raw["remote_shots"],scale)
                              for k,v in row["field"].items()}
                used+=40
            summaries.append(rec)
        output.append({"seed":lab["seed"],"sources":summaries})
    if used>BUDGET:
        raise ValueError("error budget exceeded")
    primary=[lab["sources"][0] for lab in output]
    return {"coverage":1-ALPHA,"bounds_used_upper":used,"stations":output,
            "station_summaries":[{"seed":lab["seed"],"acceptance":r["fixed"]["herald"][0],
             "nonunit_upper":r["fixed"]["nonunit"][2],"double_half_moving":r["moving"]["double_half"][0],
             "electric_winding":r["phases"]["total"]["winding_if_closed"],"field":r["field"]["retained"]}
             for lab,r in zip(output,primary)]}


def read():
    with gzip.open(HERE/"counts.json.gz","rt") as f:
        return summarize(json.load(f))


if __name__=="__main__":
    result=read()
    # JSON keys for the signed-bin dictionary are text when saved.
    if json.loads(json.dumps(result))!=json.loads((HERE/"results.json").read_text()):
        raise SystemExit("published summaries disagree with the signed counts")
    print(json.dumps(result["station_summaries"],indent=2))
