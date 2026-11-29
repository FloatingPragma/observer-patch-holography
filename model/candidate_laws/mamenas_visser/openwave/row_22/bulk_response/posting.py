"""Observe the independent two-sign admission that guarantees zero live booking."""
import math
import numpy as np
from .medium import EDGES, SEEDS, take


def run(registered):
    # Each tracial, independent self pair has sharp negative probability 1/3.
    rejected=[4/9,2/9,2/9]
    delivered={}
    for s in (-1,1):
        val=math.sqrt(np.clip(-1-1-2*s,0,2))
        assert val==0
        delivered[str(s)]=val
    banks={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed+120)
        rec={}
        for r,case in registered['stationary_cases'].items():
            views={}
            for name in ('trace','cyclic','unchanged_delivered_stocks'):
                es={}
                for e in EDGES:
                    tag=','.join(map(str,e));p=case['theory'][name]['edges'][tag]['negative']
                    es[tag]=take(rng,[*rejected,(1-p)/9,p/9])
                views[name]=es
            rec[r]=views
        banks[str(seed+120)]=rec
    return {'admission_probability_per_offer':1/9,'both_negative_actual_contrast_by_AB_sign':delivered,
            'original_order':['AA+BB+','AA+BB-','AA-BB+','AA-BB-AB+','AA-BB-AB-'],
            'expected_pilot_pair_rounds_per_admitted_seam':9,'simulated_stations':banks}
