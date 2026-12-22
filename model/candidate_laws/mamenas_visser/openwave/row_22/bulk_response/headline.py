"""Read original detector dispositions with simultaneous coverage, using only Python's standard library."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
FAMILY=32768
ALPHA=.01


def err(n):
    return math.sqrt(math.log(2*FAMILY/ALPHA)/(2*n))


def rate(b):
    assert len(b)==2 and min(b)>=0 and sum(b)>0
    return b[0]/sum(b)


def mean(b):
    return 2*rate(b)-1


def bound_failure(n,k):
    """Bonferroni exact one-sided binomial limit for rare conditional defects."""
    lo,hi=0.,1.
    for _ in range(70):
        p=(lo+hi)/2
        term=(1-p)**n
        total=term
        for i in range(k):
            term*=((n-i)/(i+1))*(p/(1-p))
            total+=term
        if total>ALPHA/(2*FAMILY):
            lo=p
        else:
            hi=p
    return hi


def local(codes,pins):
    return [k for k in codes if not set(map(int,k.split(',')))&set(pins)]


def connected(counts):
    a,b,c,d=counts
    n=sum(counts)
    x=(a+b-c-d)/n
    y=(a-b+c-d)/n
    return (a-b-c+d)/n-x*y


def minmax(x):
    return [min(x),max(x)]


def analyse(data,mutate):
    mat=data['stationary_material']
    n=mat['shots'];e=err(n)
    bulk=[]
    for name,lab in mat['simulated_stations'].items():
        for dist,banks in lab.items():
            pins=mat['stationary_cases'][dist]['address']
            tr=banks['unchanged_delivered_stocks' if mutate else 'trace']
            cy=banks['cyclic']; independent=banks['independent'];cut=banks['unchanged_delivered_stocks']
            ed=local(tr['edges'],pins);fa=local(tr['faces'],pins)
            # The counterfactual keeps the two source stocks out of the medium.
            # A fresh independent pair then evolves like its measured cut control.
            if mutate:cy=cut
            neg=[rate(cy['edges'][k]['negative'])-rate(tr['edges'][k]['negative']) for k in ed]
            dx=[mean(tr['faces'][k]['cycle_X'])-mean(cy['faces'][k]['cycle_X']) for k in fa]
            fidelity=[rate(tr['edges'][k]['trace_fidelity'])-rate(banks['dephased_trace']['edges'][k]['trace_fidelity']) for k in ed]
            cut_error=max(abs(rate(cut['edges'][k]['negative'])-rate(independent['edges'][k]['negative'])) for k in ed)
            # Primary endpoint here is entirely read from the two free-stock signs.
            if min(neg)<=2*e or min(dx)<=4*e or min(fidelity)<=2*e:
                raise ValueError('stationary source does not pass the registered bulk sign, face and colour comparison')
            live=[connected(tr['edges'][k]['two_signs']) for k in ed]
            reset=[connected(tr['edges'][k]['reset_between']) for k in ed]
            y=max(abs(mean(banks[src]['faces'][k]['cycle_Y'])) for k in fa for src in ('trace','cyclic'))
            assert min(live)>6*e and max(map(abs,reset))<=6*e and y<=2*e and cut_error<=2*e
            bulk.append({'station':name,'separation':int(dist),'source_free_edges_faces':[len(ed),len(fa)],
                    'negative_cyclic_minus_trace_range':minmax(neg),'smallest_face_X_trace_minus_cyclic':min(dx),
                    'smallest_Bell_trace_minus_dephased':min(fidelity),'largest_absolute_face_Y':y,
                    'live_connected_range':minmax(live),'largest_abs_reset_connected':max(map(abs,reset)),
                    'largest_abs_cut_minus_independent_negative':cut_error})
    direct=[]
    traj=data['trajectory_acquisition'];en=err(traj['shots'])
    for name,lab in traj['simulated_stations'].items():
        for dist,group in lab.items():
            bank=group['banks']
            dn=rate(bank['cyclic']['negative'])-rate(bank['trace']['negative'])
            df=rate(bank['trace']['trace_fidelity'])-rate(bank['cyclic']['trace_fidelity'])
            baseline=mat['stationary_cases'][dist]['theory']
            k=','.join(map(str,group['edge']))
            residual=max(abs(rate(bank[src][probe])-baseline[src]['edges'][k][probe]) for src in bank for probe in bank[src])
            assert dn>2*en and df>2*en and residual<=en
            direct.append({'station':name,'separation':int(dist),'edge':group['edge'],
                'negative_cyclic_minus_trace':dn,'trace_fidelity_difference':df,'max_trajectory_minus_exact':residual})
    clouds=[]
    for name,lab in data['screening']['simulated_stations'].items():
        for dist,stops in lab['runs'].items():
            for src,readings in stops['6'].items():
                if src not in ('trace','cyclic'):continue
                fail,yes,no=readings['joint_volume_first_herald_other_yes_no']
                raw,keep,loss=readings['old_remote_trace_first_herald_other_yes_no']
                adm=yes+no
                assert fail+adm==n and raw+keep+loss==n and abs(keep/(keep+loss)-1/9)<=err(keep+loss)
                upper=bound_failure(adm,no)
                assert upper<.0005
                clouds.append({'station':name,'distance':int(dist),'source':src,'both_admitted':adm,'both_volume_defects':no,
                               'conditional_volume_lower':1-upper,'old_remote_trace':keep/(keep+loss)})
    bridges=[]
    for name,lab in data['screening']['simulated_stations'].items():
        ref,py,pn,my,mn=lab['bridge_refusal_plus_both_other_minus_both_other']
        idle,good,bad=lab['bridge_parked_refusal_yes_no']
        admitted=n-ref; ferr=err(admitted)
        survived=(py+my)/admitted
        assert abs(survived-5/9)<ferr+.00001 and good/(good+bad)-survived>.40
        frames=lab['centre']; centre=[mean(x) for x in frames['changed_probe_plus_neutral_host_centre_XY']]
        three=[mean(x) for x in frames['three_fundamental_control_XY']]
        assert abs(centre[0]+.5)<=2*e and abs(centre[1]-math.sqrt(3)/2)<=2*e and abs(three[0]-1)<=2*e
        bridges.append({'station':name,'admitted':admitted,'conditional_both_volume':survived,
                        'bridge_conditional_half_width':ferr,'parked_both_volume':good/(good+bad),'changed_centre_XY':centre})
    for values in data['native_checks']['orientation_counts'].values():
        x,y=map(mean,values['oriented'])
        dx,dy=map(mean,values['dephased'])
        assert max(abs(x+.5),abs(y-math.sqrt(3)/2),abs(dx),abs(dy))<=2*e
    post=[]
    for name,station in data['zero_booking_realization']['simulated_stations'].items():
        for dist,sources in station.items():
            selected=[]
            for source,banks in sources.items():
                for edge,counts in banks.items():
                    assert len(counts)==5 and sum(counts)==n
                    total=sum(counts[3:])
                    ref=mat['stationary_cases'][dist]['theory'][source]['edges'][edge]['negative']
                    assert abs(total/n-1/9)<=e and abs(counts[-1]/total-ref)<=err(total)
                    selected.append(total)
            post.append({'station':name,'separation':int(dist),'admissions_across_all_edges':minmax(selected)})
    return {'posted_zero_pilot':post,'simultaneous_level' :1-ALPHA,'maximum_family_size':FAMILY,'unit_probability_half_width':e,
            'trajectory_half_width':en,'bulk':bulk,'direct_trajectories':direct,'conditional_clouds':clouds,'cross_tile_bridge':bridges}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    for option in ('--write','--check','--mutate'):mode.add_argument(option,action='store_true')
    args=p.parse_args()
    path=HERE/'RECORDS.json'
    try:
        out=analyse(json.loads(path.read_text()),args.mutate)
    except (ValueError,AssertionError) as exc:
        print(f'Readout rejected: {exc}',file=sys.stderr)
        return 1
    out['receipt_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()
    output=json.dumps(out,sort_keys=True,indent=1)+'\n'
    manifest=HERE/'INFERENCE.json'
    if args.write:manifest.write_text(output)
    elif args.check and output!=manifest.read_text():
        print('Stored readout differs from count replay',file=sys.stderr)
        return 1
    print('Stationary source, temporal signs and conditional screening passed count replay.')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
