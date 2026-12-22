"""Read the raw reflected and time-ordered colour comparisons without importing the producer."""
import argparse
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def bounds(counts, shots, eps, sign=False):
    require(sum(counts)==shots, 'incomplete detector cohort')
    p=counts[0]/shots
    a,b=max(0.,p-eps),min(1.,p+eps)
    return [2*a-1,2*b-1] if sign else [a,b]


def geometric_character():
    phi=(1+math.sqrt(5))/2
    a,b=(0,1,phi),(1,phi,0)
    cross=[a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3)]
    theta=math.pi/5*math.sqrt(sum((math.sqrt(2)*(i+j)/4+k/4)**2 for i,j,k in zip(a,b,cross)))
    return [(1+2*math.cos(theta))/3, (1+2*math.cos(theta)+2*math.cos(2*theta))/5]


def determinants(original):
    shots=original['shots']
    eps=math.sqrt(math.log(2*126/.01)/(2*shots))
    tested=[]
    for row in original['rows']:
        labs={}
        for seed,raw in row['joint_detector_counts'].items():
            a,b,c=[bounds(k,shots,eps,True) for k in raw]
            require(min(b+c)>0, 'positive original colour amplitudes')
            labs[seed]=[a[0]*c[0]-b[1]**2,a[1]*c[1]-b[0]**2]
        x,y,z=row['computed']
        tested.append({'cells':row['cells'],'hops':row['hops'],'determinant':x*z-y*y,
                       'intervals':labs,'both_negative':all(hi<0 for lo,hi in labs.values())})
    require(sum(t['both_negative'] for t in tested)==17,'original positive-transfer rejection')
    return tested


def compare(reflected, mutated):
    # The qutrit real-vector rotation representation tensored with itself has
    # scalar, axial and symmetric traceless pieces of multiplicity 1, 3, 5.
    p=8/27
    r,s=geometric_character()
    chars=[1.,r,s]
    h=1-p+p*r
    def rates(u):
        return [1-2*p+u+2*(p-u)*r+u*c for c in chars]
    levels={k: rates(u) for k,u in [('independent',p*p),('mixed',(p*p+p)/2),('paired',p)]}
    weights={'trace':[1.,0.,0.],'cyclic':[0.,.5,.5],'coherent':[.5,.25,.25],'axial_pair':[1/3,0,2/3]}
    n=reflected['shots']
    eps=math.sqrt(math.log(2*1024/.01)/(2*n))
    require(reflected['multiplicities']==[1,3,5] and len(reflected['simulated_observers'])==2,'complete observer instrument')
    for x,y in zip(reflected['characters'],chars):
        require(abs(x-y)<1e-12,'geometry-derived one-turn characters')
    for name,values in levels.items():
        require(max(abs(x-y) for x,y in zip(values,reflected['fields'][name]['eigenvalues']))<1e-12,'native transfer multiplets')
    summaries={}
    for seed,lab in reflected['simulated_observers'].items():
        run={}
        for field,lams in levels.items():
            u={'independent':p*p,'mixed':(p*p+p)/2,'paired':p}[field]
            flags=lab[field]['flags_00_01_10_11']
            require(sum(flags)==n,'flags denominator')
            for c,q in zip(flags,[1-2*p+u,p-u,p-u,u]):
                require(abs(c/n-q)<=eps,'same-source coincidence calibration')
            matrix={}
            for distance,vals in lab[field]['stopped'].items():
                for tag,cs in vals.items():
                    source,t=tag.rsplit('_',1)
                    time=int(t)
                    expected=sum(w*x**time for w,x in zip(weights[source],lams))
                    low,high=bounds(cs,n,eps,True)
                    require(low<=expected<=high, 'returned colour outside calibrated transfer')
                if int(distance) in (1,64):
                    matrix[distance]=bounds(vals['trace_1'],n,eps,True)
            run[field]={'coincidence':bounds([flags[-1],n-flags[-1]],n,eps), 'near_far_trace':matrix}
        ref=lab['independent']
        cal=bounds(ref['calibration_one_fresh_material_clock'],n,eps,True)
        require(cal[0]<=h<=cal[1], 'one fresh clock calibration')
        # The disagreement flag and the separate one-clock calibration predict the
        # trace-sector eigenvalue without fitting any of the held pair amplitudes.
        original=ref['flags_00_01_10_11']
        p_count=sum(original[2:])
        p_lo,p_hi=bounds([p_count,n-p_count],n,eps)
        drop_lo,drop_hi=(1-cal[1])/p_hi,(1-cal[0])/p_lo
        r_lower=1-drop_hi
        sym_lower=(9*r_lower*r_lower-3*r_lower-1)/5
        broad=min(2*cal[0]-1,1-p_hi*(1-sym_lower))
        run['ground_decay_ceiling_from_single_clock']=-math.log(2*cal[0]-1)
        run['every_source_decay_ceiling_from_calibration']=-math.log(broad)
        for field in levels:
            counts=lab[field]['flags_00_01_10_11']
            mismatch=sum(counts[1:3])
            d_lo,d_hi=bounds([mismatch,n-mismatch],n,eps)
            lo,hi=max(0,1-d_hi*drop_hi),min(1,1-d_lo*drop_lo)
            run[field]['ground_decay_from_sign_and_clock']=[-math.log(hi),-math.log(lo)]
            require(lo<=levels[field][0]<=hi,'ground transfer outside independently calibrated interval')
        bulk={}
        for length,raw in ref['filled_route_one_extra_clock_per_hop_and_visit'].items():
            exp=levels['independent'][0]**4*h**(4*int(length))
            lo,hi=bounds(raw,n,eps,True)
            require(lo<=exp<=hi,'filled-route positive control')
            bulk[length]=[lo,hi]
        if mutated:
            old=ref['stopped']['3']['trace_4']
            lo,hi=bounds(old,n,eps,True)
            require(lo<=levels['independent'][0]**4*h**12<=hi,
                    'native held endpoints reject three inserted clock turns per visit')
        run['inserted_native_clock_log_cost']=[-math.log(cal[1]),-math.log(cal[0])]
        run['filled_route_amplitudes']=bulk
        summaries[seed]=run
    return {'active_per_end':p,'native_single_clock':h,'independent_ground_decay':-math.log(levels['independent'][0]),
            'paired_ground_decay':-math.log(levels['paired'][0]),'multiplet_eigenvalues':levels,
            'all_background_ground_decay_upper':-math.log(rates(0)[0]),
            'all_sources_decay_upper':-math.log(min(rates(0)+rates(p))),
            'inserted_clock_decay_per_hop':-math.log(h),'new_count_half_width':eps,
            'counting_intervals':summaries}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--emit',action='store_true')
    parser.add_argument('--mutate',action='store_true',help='apply the filled-route kernel to the unchanged stationary detector')
    args=parser.parse_args()
    try:
        old=HERE/'ORIGINAL.json'
        new=HERE/'RECORDS.json'
        result={'original_sha256':hashlib.sha256(old.read_bytes()).hexdigest(),
                'reflected_sha256':hashlib.sha256(new.read_bytes()).hexdigest(),
                'original_gram':determinants(json.loads(old.read_bytes())),
                'new_transfer':compare(json.loads(new.read_bytes()),args.mutate)}
        content=json.dumps(result,indent=2)+'\n'
        if args.emit:
            print(content,end='')
        else:
            require(content==(HERE/'INFERENCE.json').read_text(),'stored inference replay')
            print('17 of 21 old contours violate the moment test. The reflected ground has no length slope in either uniform sign bath.')
    except ValueError as exc:
        raise SystemExit('FAIL: '+str(exc))
