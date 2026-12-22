"""Actual retained-sector relocation and stationary/nonstationary material field censuses."""
from collections import Counter
from itertools import pairwise
import math

import numpy as np
from .contacts import SHOTS,emitted,outcomes
from .geometry import parked_visit,rank

WORK_STARTS=2**44
CAL_STARTS=2**43
WALKS=4096
STEPS=(1,8,32)
CAP=1536


def readiness_counts(rng,names,purity):
    probs={'link':.25,'blank':.25,'charge':round((1-purity)/2,12),'hole':1/3}
    banks={}
    for (p,q),success in sorted(names.items()):
        if not success:continue
        a,b=probs[p],probs[q]
        weight=a*b
        split=[(1-a)*(1-b),(1-a)*b,a*(1-b),weight/4,weight/4]
        failed=int(rng.negative_binomial(success,weight/2))
        stalled=outcomes(rng,failed,np.array(split)/sum(split))
        crossed=rng.multinomial(success,[.5,.5]).tolist()
        banks[p+','+q]=stalled+crossed
    return banks


def motion(g,offers,writer,rng):
    """Thin idle uniform-edge appointments and retain total declined calendars."""
    n,m=g['n'],g['m']
    where=np.zeros(WALKS,dtype=int);rows=np.arange(WALKS)
    bits=np.zeros((WALKS,m),dtype=np.uint8)
    live=np.ones(WALKS,bool); cut=np.zeros_like(bits)
    adj=np.array([sorted(row) for row in g['adj']])
    ids=np.zeros((n,n),int)
    for i,(a,b) in enumerate(g['edges']):ids[a,b]=ids[b,a]=i
    need=Counter();stops={};idle=0;tracked=Counter()
    idle_offers=np.zeros(m,dtype=np.int64)
    idle_choices=[np.array([i for i,e in enumerate(g['edges']) if site not in e],int) for site in range(n)]
    for step in range(1,max(STEPS)+1):
        dest=adj[where,rng.integers(0,3,WALKS)]
        e=ids[where,dest];before=bits[rows,e]
        orientations=where>dest
        for flipped,key in [(False,'charged_neutral'),(True,'neutral_charged')]:
            law=np.array(writer['contacts'][key]['even_odd_other_and_sharp_odd_by_input'])
            sel=live&(orientations==flipped);idx=rows[sel]
            p=law[before[sel]]
            t=rng.random(len(idx))
            bits[idx,e[sel]]=(t>=p[:,0])&(t<p[:,0]+p[:,1])
            live[idx[t>=p[:,0]+p[:,1]]]=False
        packed=where*n+dest
        keys,counts=np.unique(packed,return_counts=True)
        for k,num in zip(keys,counts):tracked[divmod(int(k),n)]+=int(num)
        # Every uniform nonincident choice receives two real, null-booked
        # blank visits. Both endpoint sector records are empty, so no charge
        # crossing is attempted. Count the actual staging material as well.
        origins,nums=np.unique(where,return_counts=True)
        for site,num in zip(origins,nums):
            refused=int(rng.negative_binomial(num,3/m))
            available=idle_choices[site]
            idle_offers[available]+=rng.multinomial(refused,np.full(len(available),1/len(available)))
            idle+=refused
        where=dest
        if step not in STEPS:continue
        flags=np.zeros((WALKS,n),dtype=np.uint8)
        for i,(a,b) in enumerate(g['edges']):
            flags[:,a]^=bits[:,i];flags[:,b]^=bits[:,i]
        expect=np.zeros_like(flags);expect[:,0]=1;expect[rows,where]^=1
        valid=(flags==expect).all(axis=1)&live
        stopped=np.count_nonzero(~live);fails=int(np.sum(live&~valid))
        cut_ok=int(np.sum((expect==0).all(axis=1)))
        stops[str(step)]={'gauss_agree_disagree_unresolved':[int(valid.sum()),fails,int(stopped)],
                          'uncoupled_agree_disagree':[cut_ok,WALKS-cut_ok],
                          'terminal_address':np.bincount(where,minlength=n).tolist(),
                          'observed_odd_link_counts':np.bincount(bits[live].sum(axis=1).astype(int),minlength=m+1).tolist(),
                          'uniform_calendar_idles':idle}
    for e,num in tracked.items():
        for name,count in offers[e][0].items():need[name]+=num*count
    mobile_total=sum(need.values())
    for (a,b),amount in zip(g['edges'],idle_offers):
        for i,j in ((a,b),(b,a)):
            for group,num in parked_visit(tuple(sorted(g['gateway'][i].values())),g['gateway'][i][j]).items():
                need[group]+=int(amount)*num
    issued=readiness_counts(rng,need,writer['purity'])
    return {'independent_walks':WALKS,'stops':stops,'transposition_dispositions_by_stock':issued,
            'total_mobile_transpositions':mobile_total,'total_transpositions_including_idle_offers':sum(need.values()),
            'probability_any_one_raw_transposition_needs_more_than_cap_upper':format((31/32)**CAP,'.12e'),
            'cap':CAP,'material_schedule':'unbounded retries with all original attempts counted'}


def tables(g,writer,meter,rng):
    n,m=g['n'],g['m']
    theory=meter['odd_read']['even_odd_bins']
    src=[s['theory'] for s in theory]
    calibration=[outcomes(rng,CAL_STARTS,s) for s in src]
    def energy(k):
        p=k/m
        return outcomes(rng,WORK_STARTS,[(1-p)*a+p*b for a,b in zip(*src)])
    K={key:np.round(np.array(writer['contacts'][key]['even_odd_other_and_sharp_odd_by_input'])[:,:2],12) for key in ('charged_neutral','neutral_charged')}
    def read(paths):
        pools={};mask=0
        for path in paths:
            for a,b in pairwise(path):
                e=g['idx'][tuple(sorted((a,b)))];pair=pools.get(e,np.array([1.,0.]))
                pools[e]=pair@K['charged_neutral' if a<b else 'neutral_charged']
                mask^=1<<e
        expected=sum(float(v[1]) for v in pools.values())
        error=sum(1-float(v[(mask>>e)&1]) for e,v in pools.items())
        return {'ideal_odd_count':mask.bit_count(),'incident_boundary':hex(g['boundary'](mask)),'finite_expected_odd':expected,
                'probability_any_wrong_or_outside_upper':max(0.,error)+4e-12*sum(max(0,len(path)-1) for path in paths),'work_original':energy(expected)}
    out={}
    for dist,path in g['paths'].items():
        end=path[-1]
        face=next((f for f in g['faces'] if end in f and
             (g['mask'](path)^g['mask']([*f,f[0]])).bit_count()>dist),None)
        assert face is not None
        j=face.index(end);face=[*face[j:],*face[:j],end]
        row={'pins':[0,end],'shortest_route':path,'face_detour':face,'minimum':read([path]),
             'same_ends_plus_one_closed_loop':read([path,face]),'undo_loop':read([path,face,face[::-1]]),
             'released_auxiliary_screens_the_pins':read([path,path]),'fusion_by_retrace':read([path,path[::-1]]),
             'same_motion_parked_coupling':energy(0),'cycle_hot_equilibrium_work':energy(m/2)}
        assert row['minimum']['ideal_odd_count']==dist and row['undo_loop']['ideal_odd_count']==dist
        assert row['released_auxiliary_screens_the_pins']['ideal_odd_count']==row['fusion_by_retrace']['ideal_odd_count']==0
        out[str(dist)]=row
    return {'original_work_starts_per_setting':WORK_STARTS,'original_calibration_starts':CAL_STARTS,
            'even_odd_raw_work_calibrations':calibration,'distances':out}


def bath(g,rng):
    """Independent complete endpoint sectors and locally proposed closed matter loops."""
    assert g['n']==20
    faces=g['fm']
    independent=[]
    for x in faces:
        if rank(independent+[x])>len(independent):independent.append(x)
    sectors=[0]
    for x in independent:sectors+=[i^x for i in sectors]
    assert len(set(sectors))==2048
    index={v:i for i,v in enumerate(sectors)}
    flips=np.array([[index[v^f] for f in faces] for v in sectors],int)
    result={}
    for d,path in g['paths'].items():
        origin=g['mask'](path);cost=np.fromiter(((origin^s).bit_count() for s in sectors),int)
        assert min(cost)==d and abs(np.mean(cost)-g['m']/2)<1e-14 and all(g['boundary'](s)==0 for s in sectors)
        table={}
        for beta in (0.,1.,4.):
            weights=np.exp(-beta*(cost-d));weights/=sum(weights)
            thermal=float(cost@weights)
            kernel=np.minimum(1.,np.exp(-beta*(cost[flips]-cost[:,None])))
            np.testing.assert_allclose(weights[:,None]*kernel,weights[flips]*kernel[flips,np.arange(len(faces))],atol=1e-13)
            # Every proposed face is a closed auxiliary path. Compare after a
            # finite number of steps from the charged insertion, not an iid
            # claim about successive times along one trajectory.
            IDs=np.zeros(WALKS,int)
            dist=np.zeros(len(cost));dist[0]=1
            sums=[]
            for step in range(1,129):
                fs=rng.integers(0,len(faces),WALKS)
                changed=rng.random(WALKS)<kernel[IDs,fs];IDs[changed]=flips[IDs[changed],fs[changed]]
                new=dist*(1-kernel.mean(axis=1))
                for j in range(len(faces)):
                    new+=((dist*kernel[:,j])/len(faces))[flips[:,j]]
                dist=new
                if step in (1,16,128):
                    hist=np.bincount(cost[IDs],minlength=g['m']+1)
                    sums.append({'steps':step,'histogram':hist.tolist(),'exact_finite_mean':float(cost@dist)})
            table[str(beta)]={'thermal_mean':thermal,'ground_weight':float(np.sum(weights[cost==d])),
                               'direct_from_actual_charged_route':sums}
        result[str(d)]={'exact_histogram_all_fields':np.bincount(cost,minlength=g['m']+1).tolist(),'thermal':table}
    return result
