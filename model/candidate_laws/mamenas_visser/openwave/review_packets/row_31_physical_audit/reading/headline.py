"""Small independent count reader; no numerical or producer imports."""
import argparse
import base64
import cmath
import json
import math
from pathlib import Path
import zlib

HERE=Path(__file__).resolve().parent


def observed(bank,n):
    return complex(*(2*p/(n-r)-1 for p,r in zip(bank['plus'],bank['refusals'],strict=True)))


def certify(data):
    total=data['ramsey_starts']
    raw=data['raw_starts']
    summary={}
    all_held=[]
    for name,board in data['boards'].items():
        n=len(board['hosts'])
        take=[]
        for lab,receipt in board['labs'].items():
            products=[]
            angles=[]
            for label in ('central_banks','uniform_banks'):
                phi=[x['phase'] for x in receipt[label]]
                products.append(cmath.exp(1j*sum(phi)))
                angles.append(sum(phi)/n)
                input_h=board['source_profile'] if label=='central_banks' else [1/board['ports']]*n
                bank_starts=data['self_and_cross_starts']
                pilot_eps=math.sqrt(math.log(2*4096/.01)/(2*bank_starts))
                for x,p in zip(receipt[label],input_h,strict=True):
                    aa,bb,ab=x['AA_BB_AB_minus']
                    assert bb==0 and abs(aa/bank_starts-p*(1-p))<pilot_eps
                    assert abs(ab/bank_starts-p/2)<pilot_eps
                    s=math.sqrt(max(0,min(2,(4*ab-2*aa-2*bb)/data['self_and_cross_starts'])))
                    assert abs(x['posted_s']-s)<3e-15
                    actual=complex(*(2*p/total-1 for p in x['parked_XYplus']))
                    park_gate=math.sqrt(4*math.log(2*4096/.01)/total)
                    assert abs(actual-cmath.exp(1j*x['phase']))<park_gate,(name,lab,'parked native turn')
            shift=angles[0]-angles[1]
            held={}
            # Each pair of quadratures is covered simultaneously by signed
            # Hoeffding bounds over up to 4,096 moving-coordinate banks.
            shortest=min(total-max(z['refusals']) for mode in receipt['lines'].values()
                         for z in mode['source_over_uniform_XYplus'].values())
            xyerr=math.sqrt(2*math.log(2*4096/.01)/shortest)
            angular=math.asin(min(1,math.sqrt(2)*xyerr))
            for k,mode in receipt['lines'].items():
                for j,source in enumerate(('source','uniform')):
                    inst=observed(mode[source+'_one_clock_XYplus'],total)
                    prediction=cmath.exp(1j*(angles[j]+2*math.pi*int(k)/n))
                    assert abs(inst-prediction)<math.sqrt(2)*xyerr, (name,lab,'one clock',k,inst,prediction)
                for m in (1,8,32):
                    t=m*n+1
                    inst=observed(mode['source_over_uniform_XYplus'][str(t)],total)
                    assert abs(inst-cmath.exp(1j*t*shift))<math.sqrt(2)*xyerr,(name,lab,'actual source shift',k,t)
                    if m==8:
                        # The independently read single-clock root determines the branch.
                        omega=(cmath.phase(inst)+2*math.pi*round((t*shift-cmath.phase(inst))/(2*math.pi)))/t
                        held[k]=[omega,angular/t]
                for a in ('X','Y'):
                    p=mode[f'{a}_address_plus_then_minus_t0']
                    q=mode[f'{a}_address_plus_then_minus_t{n+1}']
                    assert sum(p)==sum(q)==raw
                    limit=2*math.sqrt(math.log(2*8192/.01)/(2*raw))
                    assert max(abs(x-y)/raw for x,y in zip(p,q,strict=True))<limit
            for k,frac in [('1',.25),('2',1/9)]:
                gap=abs(held[k][0]-frac*held['0'][0])
                half=held[k][1]+frac*held['0'][1]
                all_held.append(gap/half)
            tape=zlib.decompress(base64.b85decode(receipt['movement']['raw_tape_b85_zlib']))
            flags=receipt['movement']
            assert list(tape[:len(flags['first_move_words'])])==flags['first_move_words']
            assert [tape.count(i) for i in range(7)]==flags['counts']
            assert flags['completed_moves']==flags['requested_transfers']==tape.count(5)+tape.count(6)
            assert sum(1 for i in tape if i>=7)==0
            groups=receipt['renewed_source']
            cond_z=[]
            for m,record in groups.items():
                result=[]
                for idx,axis in enumerate(('X','Y')):
                    cnt=record['activation_counts_total_plus_by_B'][axis]
                    assert sum(v[0] for v in cnt)==raw
                    predicted=sum(v[0]*(cmath.exp(-1j*board['raw_active_angle'][0]*b).real if idx==0 else
                                   cmath.exp(-1j*board['raw_active_angle'][0]*b).imag) for b,v in enumerate(cnt))/raw
                    val=2*sum(v[1] for v in cnt)/raw-1
                    # Weighted error on the complete conditional and unconditioned cohort.
                    eps=math.sqrt(2*math.log(2*1024/.01)/raw)
                    assert abs(val-predicted)<eps
                    assert abs(val-record['record_predicted_marginal'][idx])<eps
                    for b,(starts,plus) in enumerate(cnt):
                        if starts:
                            true=cmath.exp(-1j*board['raw_active_angle'][0]*b)
                            bound=math.sqrt(2*math.log(2*100000/.01)/starts)
                            assert abs(2*plus/starts-1-(true.real,true.imag)[idx])<bound
                    result.append(val)
                cond_z.append(abs(complex(*result)))
            ctrl=receipt['changed_pointer']
            take.append({'lab':lab,'common_shift':shift,'held_measured_offsets':held,'spacing':2*math.pi/n,
                      'held_deviation_over_halfwidth_min':min(abs(held[k][0]-f*held['0'][0])/
                            (held[k][1]+f*held['0'][1]) for k,f in [('1',.25),('2',1/9)]),
                      'changed_instrument_below_uniform':ctrl['below_reference'],
                      'changed_first_three':ctrl['source_minus_reference_sorted'][:3],
                      'raw_marginal_return_moduli':cond_z,'attempts':len(tape)})
        summary[name]=take
    assert min(all_held)>1.,'unresolved held distinction'
    return summary


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=HERE/'results.json')
    print(json.dumps(certify(json.loads(p.parse_args().source.read_text())),indent=2))
