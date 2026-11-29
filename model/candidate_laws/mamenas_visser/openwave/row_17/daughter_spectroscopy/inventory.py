"""Form and measure every axial/upper composition of the two-, three- and four-site parent."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb

import numpy as np
from .instrument import pulse_read


def gather(size):
    launch=sum(1 << (2*k) for k in range(size))
    core=sum(1 << (k%12) for k in range(2-size,2))
    wave={launch:1}
    denominator=1
    refusals=[]
    for _ in range(3):
        for phase in (1,0):
            for a in range(phase,12,2):
                edge=(1<<a) | (1<<((a+1)%12))
                exchanged={w^edge if (w&edge).bit_count()==1 else w:c for w,c in wave.items()}
                keys=wave.keys() | exchanged.keys()
                denominator*=4
                refusals.append(Fraction(sum((wave.get(w,0)-exchanged.get(w,0))**2 for w in keys),denominator))
                wave={w:wave.get(w,0)+exchanged.get(w,0) for w in keys}
    admit=Fraction(wave.get(core,0)**2,denominator)
    other=Fraction(sum(x*x for x in wave.values()),denominator)-admit
    assert admit>0 and sum(refusals)+admit+other==1
    return {"launch_cycle_sites":[i for i in range(12) if launch&(1<<i)],
            "herald_cycle_sites":[i for i in range(12) if core&(1<<i)],
            "first_refusal_in_order":list(map(str,refusals)),
            "admission":str(admit),"other_survivors":str(other)}


def occupied_pair_components(total, upper):
    """Resolve the two active colours by an actual energy census on the other stocks."""
    components=defaultdict(int)
    for chosen in combinations(range(total),upper):
        occupied=set(chosen)
        active=tuple(sorted((1+int(0 in occupied),1+int(1 in occupied))))
        spectators=sum(1+int(i in occupied) for i in range(2,total))
        components[active,spectators]+=1
    return [(labels,background,Fraction(weight,comb(total,upper)))
            for (labels,background),weight in components.items()]


def growth(basis, gains):
    results={}
    for total in (2,3,4):
        rows={}
        for upper in range(total+1):
            cut=occupied_pair_components(total,upper)
            original=total+upper
            arms={}
            idle=[]
            for layout in ("joined","split"):
                dist=np.zeros(2*total+5)
                no_turn=np.zeros_like(dist)
                for tags, background, weight in cut:
                    _,energies=pulse_read(basis,layout,levels=tags,upper_fraction=upper/total)
                    dist[background:background+9]+=float(weight)*energies
                    _,energies=pulse_read(basis,layout,levels=tags,upper_fraction=upper/total,park_turn=True)
                    no_turn[background:background+9]+=float(weight)*energies
                assert abs(sum(dist)-1)<1e-12
                assert abs(no_turn[original]-1)<1e-12
                idle.append(round(float(no_turn@np.arange(len(no_turn))),12))
                arms[layout]={"mean_quanta":round(float(dist@np.arange(len(dist))),12),
                              "total_quanta_bins":[round(float(z),12) for z in dist]}
            # Release a single occupied member and retain the remaining inventory.
            daughter={}
            for chosen in combinations(range(total),upper):
                k=1+int(1 in chosen)
                remaining=upper-(k-1)
                key=f"daughter_upper_{remaining}__emitted_{k}"
                daughter[key]=daughter.get(key,0)+gains[k]/comb(total,upper)
            rows[str(upper)]={"turn_idle_joined_and_separated_quanta":idle,
                              "one_contact_daughter_and_emission":{k:round(float(v),12) for k,v in daughter.items()},
                              "remaining_hot_prob":round(1.-sum(daughter.values()),12),
                              "same_calendar_pulse":arms}
        results[str(total)]={"formation":gather(total),"upper_tag_inventories":rows}
    return results
