"""Independent bounded reduction of the published counts and finite-mode table."""
import argparse
import cmath
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def signed(bank):
    out=[]
    mins=[]
    for label in ('X','Y'):
        a,b,w,r=bank[label]
        assert a+b+w+r==2**59
        g=a+b+w
        assert abs(g/2**59-1/64)<1e-8
        out.append((a-b)/g)
        mins.append(g)
    eps=math.sqrt(2*math.log(2*8192/.01)/min(mins))
    return complex(*out),math.sqrt(2)*eps


def reduced_spectrum(pairs,record):
    # Independent bounded signed-interval forest, using all positive and
    # negative centres from the separately computed unscaled native matrix.
    intervals=[]
    below=own=0
    for p,r in pairs:
        assert math.isfinite(p) and -math.pi<p<=math.pi and 0<r<1+2e-12
        width=2*math.asin(min(1,max(0,(1-r)/(2*math.sqrt(r)))))
        intervals.append((p-width,p+width))
        below+=p< -1e-12
        own+=p+width< -1e-12
    groups=[]
    for lo,hi in sorted(intervals):
        if not groups or lo>groups[-1][1]:
            groups.append([lo,hi,1])
        else:
            groups[-1][1]=max(groups[-1][1],hi)
            groups[-1][2]+=1
    found=[x for x in groups if x[1]<0]
    assert len(pairs)==record['all_finite_roots'] and below==record['below_uniform']
    assert own==record['own_width_below_uniform']
    assert len(found)==len(record['isolated_below_edge_bands'])
    for real,stored in zip(found,record['isolated_below_edge_bands'],strict=True):
        assert real[2]==stored[2] and all(abs(x-y)<2e-10 for x,y in zip(real[:2],stored[:2],strict=True))
    return found


def certify(data,parked=False):
    for lab,g in data['local_gate'].items():
        words=g['word_labels']
        for name,a in g['preparations'].items():
            assert sum(a['words'])==g['starts']
            ok=a['words'][words.index('-1,1;-1,0')]
            assert abs(ok/g['starts']-1/64)<.0012
            assert sum(a['granted_position'])==ok
            assert sum(a['Y_vacuum_plus_minus'])==a['independent_Y_grants']
        moved=g['preparations']['left']['granted_position']
        expected=0. if parked else math.sin(math.pi/10)**2
        assert abs(moved[2]/sum(moved)-expected)<.009,'coloured travelling mark failed the native splitting gate'
        for _,tape in g.get('complete_examples',[]):
            assert all(word and word[-1]==3 and 3 not in word[:-1] for word in tape)
    out={}
    full=json.loads((HERE/'root_spectra.json').read_text()) if data['boards'] else {}
    for cells,bd in data['boards'].items():
        labs=[]
        for seed,lab in bd['labs'].items():
            if 'source_booking' in lab:
                pilots=data['pilot_pairs_per_public_bank']
                tol=math.sqrt(math.log(2*131072/.01)/(2*pilots))
                for field,h in [('source_booking',bd['source_profile']),('uniform_booking',[1/bd['ports']]*bd['ports'])]:
                    book=lab[field]
                    assert book['BBminus']==0
                    for a,c,p in zip(book['AAminus'],book['ABminus'],h,strict=True):
                        assert abs(a/pilots-p*(1-p))<tol and abs(c/pilots-p/2)<tol
            omega=[]
            for x in lab['free_modes']+lab.get('separated_free',[]):
                v,e=signed(x['one_clock'])
                k=x['laplacian_q2'];n=x['gradient_starts'];odd=x['odd']
                pp=k/(2*bd['seams'])
                # A multiplicative binomial tail bound (Bernstein) with an
                # additive low-probability term works at k=0 as well.
                conf=math.log(2*8192/.01)
                assert abs(odd/n-pp)<math.sqrt(2*pp*conf/n)+2*conf/(3*n)
                pred=1+(cmath.exp(1j*math.pi/5)-1)*pp
                assert abs(v-pred)<e,('free complete clock',cells,seed,k)
                omega.append([k,cmath.phase(v),math.asin(e/abs(v))])
            linear_reject=[]
            for k,y,e in omega[2:]:
                ratio=math.sqrt(k/omega[1][0])
                linear_reject.append(abs(y-ratio*omega[1][1])/(e+ratio*omega[1][2]))
            uniform,eu=signed(lab['uniform_edge_clock'])
            assert abs(cmath.phase(uniform)-lab['uniform_edge_phase'])<math.asin(eu/abs(uniform))
            measured=[]
            for row in lab['low_source_modes']:
                z,e=signed(row['one_clock'])
                expected=row['radius']*cmath.exp(1j*(row['phase']+lab['uniform_edge_phase']))
                assert abs(z-expected)<e,('source receiver',cells,seed,row['phase'])
                p=cmath.phase(z)-cmath.phase(uniform)
                de=math.asin(e/abs(z))+math.asin(eu/abs(uniform))
                measured.append([p,de])
            gaps=[]
            for j,frac in [(1,.25),(2,1/9)]:
                gaps.append(abs(measured[j][0]-frac*measured[0][0])/
                            (measured[j][1]+frac*measured[0][1]))
            labs.append({'lab':seed,'quadratic_vs_linear_halfwidths':linear_reject,
                         'separated_calibration_highest_discrepancy':max(linear_reject),'first_three_phases_and_halfwidths':measured[:3],
                         'held_ratio_deviation_halfwidths':gaps})
        cen=bd.get('all_roots',{})
        if cen:reduced_spectrum(full[cells],cen)
        out[cells]={'finite_roots':bd['ports'],'below_uniform':cen.get('below_uniform'),
                    'isolated_bands':cen.get('isolated_below_edge_bands'),
                    'two_labs':labs}
    return out


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--source',type=Path,default=HERE/'results.json')
    cli.add_argument('--mutate',action='store_true',help='compare the recorded moving mark to a parked native mixing pulse')
    args=cli.parse_args()
    try:
        print(json.dumps(certify(json.loads(args.source.read_text()),args.mutate),indent=2))
    except AssertionError as e:
        raise SystemExit('FAIL: '+str(e))
