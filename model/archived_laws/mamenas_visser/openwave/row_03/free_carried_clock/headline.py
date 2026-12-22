"""Read every recorded arm and path with standard Python alone."""
import gzip
import json
import math
from pathlib import Path


HERE=Path(__file__).resolve().parent
N=2**18
ERROR=math.sqrt(math.log(2*131072/.01)/(2*N))


def terminal(h,mixed=False):
    assert len(h)%18==0
    plus=negative=ready=0
    for j,c in enumerate(h):
        sign,code=divmod(j%18,9)
        a,b=divmod(code,3)
        if a!=2 and b!=2:
            assert not c or ((a+b==1) if mixed else (a==b==1))
            ready+=c
        if sign:
            negative+=c
        else:
            plus+=c
    return plus,negative,ready


def decode(d):
    assert d["starts"]==N and d["times"]==[0,1,2,4,8,16,32,64,128]
    reports=[]
    for lab in d["labs"]:
        assert len(lab)==18
        output={}
        total_parked=[0,0]
        total_undo=[0,0]
        paid=positive_moves=0
        late={name:[] for name in ("encounter","negative")}
        weak_controls=[]
        lower_controls=[]
        optical_complete=optical_original=0
        for key,source in lab.items():
            start=int(key.rsplit("/",1)[1])
            curves={}
            for name in late:
                rates=[]
                for k in d["times"]:
                    for arm in ("parked","undo","clear_reference"):
                        h=source["curves"][f"{name}/{k}/{arm}"]
                        assert len(h)==216 and sum(h)==N
                        if k==0:
                            assert sum(h[18*start:18*(start+1)])==N
                        plus,minus,ready=terminal(h,arm=="clear_reference")
                        assert abs(ready/N-(1-137/65536)**2) < ERROR
                        if arm=="parked":
                            rates.append(minus/N)
                            if k==0:
                                assert minus==0
                        elif arm=="undo":
                            assert minus==0
                        else:
                            assert abs(minus/N-0.5) <= ERROR
                            optical_complete+=ready
                            optical_original+=N
                curves[name]=rates
                late[name].append(rates[-1])
            waiting={}
            for k in d["times"]:
                hist=source["waiting"][str(k)]
                assert sum(hist)==N
                if k:
                    # At least k negatives within 2k−1 fair encounters is exactly one half.
                    p=sum(hist[:k])/N
                    assert abs(p-0.5) <= ERROR
                    waiting[str(k)]=p
            donor_control=[]
            donor_lower=[]
            for kind in ("donor","transverse"):
                for k in range(7):
                    h=source["controls"][f"{kind}/{k}"]
                    assert len(h)==k+18 and sum(h)==N
                    accepted=sum(h[k:])
                    assert abs(accepted/N-2**(-k)) <= ERROR
                    plus,minus,_=terminal(h[k:])
                    if not k:
                        assert not minus
                    if kind=="donor":
                        donor_control.append(minus/accepted)
                        donor_lower.append(minus/accepted-ERROR*math.sqrt(N/accepted))
            weak_controls.append(max(donor_control))
            lower_controls.append(max(donor_lower))
            for i,(events,end,measurement) in enumerate(source["paths"]):
                assert sum(x[2] for x in events)==8
                p=start
                for q,ordering,neg,moved in events:
                    assert q in d["neighbors"][str(p)] and {ordering,neg,moved}<={0,1}
                    if moved:
                        p=q
                        positive_moves+=1-neg
                assert p==end and len(events)>=8
                paid+=len(events)
                sign,word=divmod(measurement,9)
                a,b=divmod(word,3)
                assert sign in (0,1) and a in (1,2) and b in (1,2)
                target=total_undo if i%2 else total_parked
                target[sign]+=1
            output[key]={"parked_negative_curve":curves,"wait_cdf_at_2k_minus_1":waiting,
                         "driven_donor_conditional_negative":donor_control}
        assert total_undo[1]==0
        reports.append({"sources":output,"last_parked_ranges":{n:[min(v),max(v)] for n,v in late.items()},
                        "weakest_peak_driven_donor_negative":min(weak_controls),
                        "weakest_simultaneous_driven_donor_lower":min(lower_controls),
                        "tracked_parked_signs":total_parked,"tracked_undo_signs":total_undo,
                        "all_logged_encounters":paid,"logged_positive_moves":positive_moves,
                        "clear_reference_completed_joint_optics":optical_complete,
                        "clear_reference_original_starts":optical_original})
    return {"shared_99_percent_original_rate_halfwidth":ERROR,"labs":reports}


def main():
    result=decode(json.loads(gzip.decompress((HERE/"counts.json.gz").read_bytes())))
    assert json.loads((HERE/"results.json").read_bytes())==result
    for lab in result["labs"]:
        print({k:v for k,v in lab.items() if k!="sources"})
    print("Original-rate simultaneous sampling half-width",ERROR)


if __name__=="__main__":
    main()
