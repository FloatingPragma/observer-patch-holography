"""Cross-review of OW-02/03. Only the original integer banks enter this calculation."""
import gzip
from itertools import product
import json
import math
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "row_02" / "rest_clock_closure"
PORTS = (1,2,4,10)
TRIALS = 2**22
ERROR = math.sqrt(2*math.log(2*32768/.01)/TRIALS)


def bank(source, filename):
    with gzip.open(source/filename,"rt",encoding="utf-8") as f:
        return json.load(f)


def observations(table):
    """Enumerate every first sign, second booking and ordered terminal pair."""
    scores = [0]*6
    for first, codes in enumerate(table):
        for code, both in enumerate(codes):
            product_sign = (-1)**(first + (code%2))
            for donor, received in product(range(3),repeat=2):
                count = both[donor][received]
                if not isinstance(count,int) or count < 0:
                    raise ValueError("not a detector count")
                scores[0] += count
                scores[1] += count*received
                scores[2] += count*(donor>=1)
                scores[3] += count*(donor==2)
                if min(donor,received)==0 and max(donor,received)>0:
                    scores[3+max(donor,received)] += count*product_sign
    if scores[0] != TRIALS:
        raise ValueError("incorrect original-start normalization")
    return tuple(x/TRIALS for x in scores[1:])


def passive_intersection(entries, incident, standard):
    """Enumerate all 32 corners for each necessary lower-gap interval."""
    hot_in, upper_in = sum(incident[1:])/TRIALS, incident[2]/TRIALS
    bounds = []
    for receiver,hot,upper,*_ in entries:
        loss = (hot-hot_in-ERROR,hot-hot_in+ERROR)
        if loss[0] <= 0 <= loss[1]:
            bounds.append((-math.inf,math.inf))
            continue
        u = (upper-upper_in-ERROR,upper-upper_in+ERROR)
        k = (receiver-ERROR,receiver+ERROR)
        values = [-(h*b+v*c)/a for a,b,c,h,v in product(loss,u,k,standard,standard)]
        bounds.append((min(values),max(values)))
    return max(x for x,_ in bounds),min(y for _,y in bounds)


def forget_first_sign(table):
    """Split each pooled terminal cell evenly across the two initial signs."""
    result = [[[[0]*3 for _ in range(3)] for _ in range(8)] for _ in range(2)]
    for code,donor,receiver in product(range(8),range(3),range(3)):
        count = table[0][code][donor][receiver]+table[1][code][donor][receiver]
        result[0][code][donor][receiver] = count//2
        result[1][code][donor][receiver] = count-count//2
    return result


def clock_band(settings, optical):
    first = sum(optical["1"])/2
    candidates = [(first-math.pi,first+math.pi)]
    matches, min_visibility = [], 2.
    for std in PORTS:
        lo,hi = optical[str(std)]
        match = True
        for t,k in product((1,8),(1,2)):
            xy = []
            for c in (0,1):
                a = settings[std,t,c][2+k]
                b = settings[std,t,c+2][2+k]
                xy.append((a-b)/2)
            visibility = math.hypot(*xy)
            min_visibility = min(min_visibility,visibility)
            if visibility <= math.sqrt(2)*ERROR:
                return [],[],min_visibility
            angle = math.atan2(xy[1],xy[0])
            radius = math.asin(math.sqrt(2)*ERROR/visibility)
            match &= abs(angle) <= radius + k*t*(hi-lo)/2
            spacing = math.tau/(k*t)
            center = (lo+hi)/2+angle/(k*t)
            delta = (hi-lo)/2 + radius/(k*t)
            survivors = []
            for left,right in candidates:
                for winding in range(math.floor((left-center-delta)/spacing)-1,
                                      math.ceil((right-center+delta)/spacing)+2):
                    low = max(left,center+winding*spacing-delta)
                    high = min(right,center+winding*spacing+delta)
                    if low<=high:
                        survivors.append((low,high))
            candidates = survivors
        if match:
            matches.append(std)
    return matches,candidates,min_visibility


def audit(source):
    compensated = bank(source,"counts.json.gz")
    bare = bank(source,"bare-counts.json.gz")
    out, gains, coherent_changes = [],[],[]
    for comp_lab,bare_lab in zip(compensated["labs"],bare["labs"],strict=True):
        assert comp_lab["station"]==bare_lab["station"] and comp_lab["optical_intervals"]==bare_lab["optical_intervals"]
        o = comp_lab["optical_intervals"]
        for comp,full in zip(comp_lab["sources"],bare_lab["sources"],strict=True):
            port = comp["port"]
            assert port == full["port"]
            data = {(s["standard"],s["wait"],s["phase_quarters"]):observations(s["native"])
                    for s in comp["settings"]}
            assert set(data)==set(product(PORTS,(0,1,8),range(4)))
            gains.extend(v[0] for v in data.values())
            matches,bands,amp = clock_band(data,o)
            stripped = {(s["standard"],s["wait"],s["phase_quarters"]):observations(forget_first_sign(s["native"]))
                        for s in comp["settings"]}
            assert all(stripped[k][:3]==data[k][:3] for k in data)
            assert matches==[port] and len(bands)==1 and clock_band(stripped,o)[:2]==([],[])
            h = o[str(port)]
            bare_settings = {(s["standard"],s["wait"],s["phase_quarters"],s["reverse"]):observations(s["native"])
                             for s in full["settings"]}
            assert set(bare_settings)==set(product(PORTS,(0,1,8),range(4),(False,True)))
            rejected = passive_intersection([v for k,v in bare_settings.items() if k[0]==port],full["initial_donor"],h)
            rescued = passive_intersection([v for k,v in data.items() if k[0]==port],full["initial_donor"],h)
            assert rejected[0]>rejected[1] and max(rescued[0],h[0])<=min(rescued[1],h[1])
            selected = {s["phase_quarters"]:s["coherent"] for s in comp["settings"]
                        if s["standard"]==port and s["wait"]==8}
            diff = sum(k*(selected[0][d][k]-selected[2][d][k]) for d,k in product(range(3),repeat=2))/TRIALS
            coherent_changes.append(diff)
            out.append({"station":comp_lab["station"],"port":port,"matched":matches[0],
                        "clock_band":bands[0],"smallest_fringe":amp,
                        "zero_work_bare_lower_upper":rejected,"compensated_lower_upper":rescued})
    assert max(abs(v-.5) for v in gains) < ERROR
    return {"compensated_gain":[min(gains),max(gains)],"coherent_control":[min(coherent_changes),max(coherent_changes)],
            "signed_or_rung_error":ERROR,"sources":out}


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT),indent=2))
