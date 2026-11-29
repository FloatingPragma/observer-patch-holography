"""Bounded replay for mixed-seam electron candidates. Standard Python only."""
from fractions import Fraction
import gzip
import json
from math import cos,expm1,log,sqrt,tau
from pathlib import Path


HERE=Path(__file__).resolve().parent
BUDGET=131072
ALPHA=.01


def binary_radius(n):
    return sqrt(log(2*BUDGET/ALPHA)/(2*n))


def zero_upper(n):
    return -expm1(log(ALPHA/BUDGET)/n)


def row_read(row,n):
    pairs,spin=row["pair"],row["spin"]
    if len(pairs)!=64 or len(spin)!=24 or sum(pairs)!=n or sum(spin)!=n:
        raise ValueError("incomplete mixed pair ledger")
    minus=wrong=two=contradiction=changed=0
    addresses=[0]*4
    for first in range(2):
        for sectors in range(4):
            for last in range(2):
                for x in range(2):
                    for y in range(2):
                        ix=(((first*4+sectors)*2+last)*2+x)*2+y
                        count=pairs[ix]
                        wrong+=count*int(sectors not in (1,2))
                        addresses[first*2+int(sectors==2)]+=count
                        minus+=count*last
                        two+=count*x*y
                        contradiction+=count*int((last==1 and x==y) or x+y==0)
                        changed+=count*int(last==1 and x+y==1 and sectors in (1,2))
    sp=[sum(spin[h::3]) for h in range(3)]
    if any(type(v) is not int or v<0 for v in pairs+spin):
        raise ValueError("invalid count")
    if wrong or contradiction or minus!=changed:
        raise ValueError("charge or joint orientation schema failed")
    if max(abs(k/n-.25) for k in addresses)>binary_radius(n):
        raise ValueError("unbiased mixed contact failed")
    return {"joint_charge_changed_orientation":changed/n,"both_aligned":two/n,
            "spin_axial":sp[1]/n,"signed_polarization":(sp[0]-sp[2])/n,
            "charge_violations":wrong,"first_sign_address_counts":addresses}


def shell_prediction(seams,bright,port,reverse):
    # Exact dyadic fractions distinguish true survival from cancellation to zero.
    w=[Fraction(int(i==port)) for i in range(12)]
    loss=[]
    stops={}
    weights={}
    for sweep in range(13):
        edges=reversed(seams) if reverse and sweep==12 else seams
        for a,b in edges:
            s=w[a]+w[b]
            miss=s/2 if bright else (w[a]-w[b])**2/2
            w[a]=w[b]=s/(4 if bright else 2)
            loss.append(miss)
        if sweep in (0,3,11,12):
            h=sum(w) if bright else sum(v*v for v in w)
            stops[(sweep+1)*30]=float(h)
            weights[(sweep+1)*30]=[float(v) for v in w]
    assert sum(loss)+h==1
    return [float(v) for v in loss]+[float(h)],stops,weights


def angle_masses(w,perm,bright):
    address=list(range(len(w)))
    overlap=[]
    for _ in range(5):
        if bright:
            overlap.append(sum(w[i] for i,j in enumerate(address) if i==j))
        else:
            overlap.append(sum(w[i]*w[j] for i,j in enumerate(address)))
        address=[perm[j] for j in address]
    if address!=list(range(len(w))):
        raise ValueError("address rotation did not close in five turns")
    return [1-overlap[0]]+[sum(x*cos(tau*k*q/5) for k,x in enumerate(overlap))/5 for q in range(5)]


def decode(data):
    n,ns=data["starts"],data["shell_starts"]
    ep=binary_radius(n)
    if len(data["sources"])!=22 or len(data["shell"])!=48:
        raise ValueError("missing sources or spatial test arms")
    reports={}
    all_signed=[]
    seen=0
    for key,stock in data["sources"].items():
        p=int(key.split("/")[-1]);q=stock["partner"];word=stock["cell_word"]
        if not (word>>p)&1 or (word>>q)&1:
            raise ValueError("the tested seam was not mixed")
        arms={}
        for arm in ("native","idle","erased"):
            rows=[]
            for tick in data["exposures"]:
                f=[row_read(s,n) for s in stock["readings"][f"{arm}/{tick}"]]
                seen+=len(f)*72
                for x in f:
                    val=x["joint_charge_changed_orientation"]
                    if arm=="idle" and val!=0:
                        raise ValueError("parked return changed")
                    if arm=="erased" and abs(val-1/3)>ep:
                        raise ValueError("erased orbital record outside interval")
                    if abs(x["both_aligned"]-x["spin_axial"])>2*ep:
                        raise ValueError("independent alignment changed")
                    all_signed.append(abs(x["signed_polarization"]))
                rows.append({"tick":tick,"stations":f})
            arms[arm]=rows
        peak=max(min(x["joint_charge_changed_orientation"] for x in t["stations"]) for t in arms["native"])
        reports[key]={"both_station_peak":peak,"arms":arms}
    shell={}
    for key,bank in data["shell"].items():
        bright,p,rev=map(int,key.split("/"))
        exact,stops,weights=shell_prediction(data["seams"],bright,p,rev)
        counts=[]
        for rows in bank["failures"]:
            if len(rows)!=391 or sum(rows)!=ns or max(abs(h/ns-v) for h,v in zip(rows,exact))>binary_radius(ns):
                raise ValueError("first-failure cemetery changed")
            seen+=391
            counts.append({str(k):sum(rows[k:]) for k in stops})
        angles={}
        for k,cohorts in bank.get("angles",{}).items():
            predicted=angle_masses(weights[int(k)],data["fivefold_permutation"],bright)
            for c in cohorts:
                if len(c)!=6 or sum(c)!=ns or abs(sum(c[1:])/ns-stops[int(k)])>binary_radius(ns):
                    raise ValueError("angle exposure denominator changed")
                if any(abs(n/ns-pr)>binary_radius(ns) for n,pr in zip(c,predicted)):
                    raise ValueError("measured address bin differs from predicted action")
            angles[k]={"starts":ns,"banks":[list(c) for c in cohorts]}
            seen+=len(cohorts)*6
        shell[key]={"exact_survival":{str(k):v for k,v in stops.items()},"surviving_starts":counts,"angles":angles}
    if seen>BUDGET or max(all_signed)>2*ep:
        raise ValueError("simultaneous bounds or real-polarization null failed")
    bright360=[s["exact_survival"]["360"] for k,s in shell.items() if k.startswith("1/")]
    natural=[s["both_station_peak"] for key,s in reports.items() if not key.startswith("13/0/")]
    return {"coverage":1-ALPHA,"bounds_upper":seen,"binomial_radius":ep,"zero_event_upper_per_bank":zero_upper(n),
            "summary":{"sources":len(reports),"natural_sources_resolved":sum(v>ep for v in natural),
                       "smallest_natural_peak":min(natural),"largest_measured_signed_polarization":max(all_signed),
                       "charged_survival_range_360":[min(bright360),max(bright360)],
                       "charged_address0_360":shell["1/0/0"]["exact_survival"]["360"],
                       "charged_angle_survivors_360":sum(sum(c[1:]) for k,s in shell.items()
                           if k.startswith("1/") and k.endswith("/0") for c in s["angles"]["360"]["banks"])},
            "sources":reports,"shell":shell}


if __name__=="__main__":
    with gzip.open(HERE/"counts.json.gz","rt") as f:
        result=decode(json.load(f))
    if result!=json.loads((HERE/"results.json").read_text()):
        raise ValueError("readings differ from the published record")
    print(result["summary"])
