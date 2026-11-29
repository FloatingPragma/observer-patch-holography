"""Cross-review of stationary isotope candidates and the separate coherent-exchange ring."""
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import argparse
import cmath
import hashlib
import json
import math
import sys

import numpy as np
from scipy.sparse import coo_matrix

FAMILY=65536
PORTS=range(12)
GROUPS={'2H_n':((1,1),((1,0),(0,1))),
        '3H_n':((1,2),((1,1),(0,1))),'3He_p':((2,1),((1,1),(1,0))),
        '4He_p':((2,2),((1,2),(1,0))),'4He_n':((2,2),((2,1),(0,1))),
        '6He_2n':((2,4),((2,2),(0,1),(0,1))),'6He_nn_cluster':((2,4),((2,2),(0,2)))}


def eps(n):
    return math.sqrt(math.log(2*FAMILY/.01)/(2*n))


def phase_bank(panel,t,anchor,words):
    axes=[]; ns=[]
    for matrix in panel['XY_word_mode_bright_dark'][str(t)]:
        assert sum(sum(v) for key in matrix for v in key)==2**21
        bins=[mat[k] for i,mat in enumerate(matrix) if i in words for k in (0,1)]
        n=sum(sum(x) for x in bins)
        axes.append(sum(x-y for x,y in bins)/n)
        ns.append(n)
    z=complex(*axes)
    raw=cmath.phase(z)
    value=(raw+2*math.pi*round((anchor*t-raw)/(2*math.pi)))/t
    return value, math.asin(2*math.sqrt(2)*eps(min(ns))/abs(z))/t


def all_site(root,n,part):
    # Only the fundamental six-level candidate and the public incidence labels
    # may be imported. The two experiment implementations are never imported.
    sys.path.insert(0,str(root))
    from model.candidate_laws.mamenas_visser import candidate as source
    edges=sorted(tuple(e) for e in source.LABELLING)
    incident=[[e for e in edges if i in e] for i in PORTS]
    neighbour=[[b if i==a else a for a,b in row] for i,row in enumerate(incident)]
    cell=np.array(list(product(range(3),repeat=6)),dtype=int)
    powers=np.array([3**k for k in reversed(range(6))])
    edge_blocks={}
    for e in edges:
        field=[]
        for d in range(3):
            op=sum(source.seam_kraus(e,d/math.sqrt(6)))
            assert np.max(abs(op[:3,3:]))<1e-14 and np.max(abs(op[3:,:3]))<1e-14
            field.append([op[:3,:3].real,op[3:,3:].real])
        edge_blocks[e]=np.array(field)
    # Put four individually labelled constituents into nonempty named bins.
    # Quotient by the order of the bins and by indistinguishability within species.
    decompositions=set()
    for k in (2,3,4):
        for where in product(range(k),repeat=4):
            if len(set(where))!=k:continue
            blocks=tuple(sorted((where[:2].count(j),where[2:].count(j)) for j in range(k)))
            decompositions.add(blocks)
    labels={'+'.join(f'{a}P{b}N' for a,b in blocks):((2,2),blocks) for blocks in decompositions}
    assert len(labels)==8 and set(labels)==set(part['all_partitions'])
    groups={**GROUPS, **labels}
    reports={**n['all_site_full_cell'],**part['all_partitions']}
    out={}
    for flip in (False, True):
        local=[]
        for site in PORTS:
            table=np.tile(np.eye(3),(len(cell),2,1,1))
            order=range(5) if not flip else reversed(range(5))
            for t in order:
                delta=abs(cell[:,0]-cell[:,t+1])
                table=edge_blocks[incident[site][t]][delta]@table
            sin=np.linalg.norm(np.stack([table[...,2,1]-table[...,1,2],
                table[...,0,2]-table[...,2,0],table[...,1,0]-table[...,0,1]]),axis=0)/2
            cos=(np.trace(table,axis1=2,axis2=3)-1)/2
            local.append(np.arctan2(sin,cos))

        @lru_cache(maxsize=None)
        def maximum(z,k,pcode):
            words=[]
            for first in combinations(PORTS,z):
                for second in combinations(sorted(set(PORTS)-set(first)),k):
                    x=[1]*12
                    for i in first:x[i]=pcode
                    for i in second:x[i]=2-pcode
                    words.append(x)
            x=np.array(words)
            lo=[];gain=[]
            for i in PORTS:
                key=x[:,[i,*neighbour[i]]]@powers
                a,b=local[i][key].T
                lo.append(np.where(x[:,i]==2,b,a))
                gain.append(np.where(x[:,i]==1,b-a,-np.inf))
            cnt=12-z-k
            delta=np.sort(np.stack(gain).T,axis=1)[:,::-1][:,:cnt]
            prefix=np.column_stack((np.zeros(len(x)),np.cumsum(delta,axis=1)))
            return np.max(sum(lo)[:,None]+prefix,axis=0),len(x)

        def best(parts,pcode):
            tables=[maximum(*part,pcode) for part in parts]
            b=sum(len(x)-1 for x,_ in tables)
            choices=(b//2,(b+1)//2)
            ans=max(sum(t[0][i] for t,i in zip(tables,ks))
                for ks in product(*(range(len(t[0])) for t in tables)) if sum(ks) in choices)
            return ans,[count for _,count in tables]

        for physical,(joined,separate) in groups.items():
            for phase in (0,1):
                tag=f"P{phase}/"+('descending' if flip else 'ascending')
                rec=reports[physical][tag]
                sides=[]
                for arm,part in [('joined',(joined,)+((0,0),)*(len(separate)-1)),('separated',separate)]:
                    val,sizes=best(part,phase*2)
                    assert abs(val-rec[arm]['maximum'])<2e-10 and sizes==rec[arm]['placement_counts']
                    sides.append(val)
                conn=sides[0]-sides[1]
                assert abs(conn-rec['connected'])<2e-10
                out.setdefault(physical,[]).append(conn)
    return {key:[min(v),max(v)] for key,v in out.items()}


def direct(n):
    primary={}
    curve=lambda t:math.pi*math.sqrt(5)*t*math.sqrt(4+t*t)/20
    t=1/math.sqrt(6);target=curve(2*t)-2*curve(t)
    exact=n['pair']['01']['exact']['connected_by_matched_blank_word']
    assert exact['00']<0<exact['11'] and all(abs(exact[k]-target)<1e-10 for k in ('10','01'))
    for which in ('pair','pair_without_commutator'):
        sims=[]
        for lab in ('east','west'):
            v=[]
            for arm in ('joined','separated'):
                panel=n[which]['01'][lab][arm]['balanced']
                a,b=phase_bank(panel,1,0,[0,1]);c,d=phase_bank(panel,4,a,[0,1])
                assert abs(c-a)+b+d<math.pi/4
                v.append((c,d))
            val=v[0][0]-v[1][0];e=v[0][1]+v[1][1]
            assert abs(val-(target if which=='pair' else 0))<e
            sims.append([val,e])
        primary[which]=sims
    original=n['posting_trials_per_AA_BB_AB']
    for key,bins in n['posting_negative_counts_AA_BB_AB'].items():
        fractions=[float(i) for i in key.split('/')[-1].split('-')]
        x,y=[1/3 if abs(s-1/3)<1e-5 else s for s in fractions]
        for count,a,b in zip(bins,(x,y,x),(x,y,y)):
            p=(1-((1-a)*(1-b)+a*b)/3)/2
            assert abs(count/original-p)<eps(original)
    # All bright/dark keys enter the original enrollment. Modal selection is declared.
    four=[]
    for channel in ('4He_n','4He_p'):
        for sides in n['all_site_witness_banks'][channel].values():
            for lab in ('east','west'):
                v=[]
                for arm in ('joined','separated'):
                    d=sides[arm][lab]
                    norm=0
                    for x,y in d['one_site_XY_plus_minus_other']:
                        for c in (x,y):
                            assert sum(c)==2**21
                        z=complex((x[0]-x[1])/(x[0]+x[1]),(y[0]-y[1])/(y[0]+y[1]))
                        norm+=cmath.phase(z)
                    f,e=phase_bank(d['ramsey'],4,norm,[0])
                    assert abs(f-d['posted_width'])<e
                    v.append((f,e))
                four.append((v[0][0]-v[1][0],v[0][1]+v[1][1]))
    assert min(v-e for v,e in four)>0
    catalogue={}
    axial={}
    for view,panels in n['composite']['calendars'].items():
        vals=[]
        for lab,case in panels.items():
            w=[]
            measured=[]
            for arm in ('joined','separated'):
                lines=case[arm]['by_reference_word_pair']
                w.append(max(v['resolved_lower_to_axial_width'] for v in lines.values()))
                if lab!='exact':
                    allm=case[arm]['modal_resolved_floor_bright_dark']
                    assert sum(sum(x) for x in allm)==2**21
                    vals.append(sum(x[0] for x in allm))
                    # Uniform axial reference key, averaged over all nine blank words.
                    xy=[];tol=[]
                    for axis in case[arm]['ramsey']['XY_word_mode_bright_dark']['1']:
                        assert sum(sum(x) for w in axis for x in w)==2**21
                        bright=sum(w[1][0] for w in axis); dark=sum(w[1][1] for w in axis)
                        xy.append((bright-dark)/(bright+dark));tol.append(2*eps(bright+dark))
                    measured.append([xy,tol])
            if lab!='exact':
                (a,e),(b,f)=measured
                gap=a[0]-b[0];radius=e[0]+f[0]
                assert gap-radius>0 and max(abs(a[1]),abs(b[1]))<max(e[1],f[1])
                axial[view+'/'+lab]=[gap,radius]
            assert abs(case['connected_resolved_width']-(w[0]-w[1]))<2e-12 and w[0]-w[1]<-.58
        catalogue[view]=vals
    for d in n['determinant_and_charge_witness'].values():
        for word,report in d.items():
            assert word==report['terminal_sector']
            for row in report['analysis_basis_by_27_tags']:
                assert sum(row)==32768
                for j,b in enumerate(row):
                    if b:assert len({j//9,(j//3)%3,j%3})==3
    samples=[]
    for lab,row in n['stationarity_and_sector']['independent_census'].items():
        for t,read in row['six_catalogue_faces'].items():
            h=read['nuclear_second_count_0_through_18']
            assert h[8]==sum(h)==2**21 and read['candidate_daughter_9']==0
            samples.append([lab,int(t),h[8]])
    return {'one_edge_formula':target,'two_station_held_and_radius':primary,'minimum_4He_held_lower':min(v-e for v,e in four),
            'catalogue_spectral_floor_brights_by_arm_station':catalogue,'observed_joined_minus_separated_axial_X':axial,'beta_censuses':samples}


def partition_read(part):
    key='0P1N+0P1N+1P0N+1P0N'
    vals=[]
    for aset,sides in part['held_banks'][key].items():
        for station in ('east','west'):
            arms=[]
            for arm in ('joined','separated'):
                r=sides[arm][station]
                total=0.
                for x,y in r['one_site_XY_plus_minus_other']:
                    assert sum(x)==sum(y)==2**21
                    total+=cmath.phase(complex((x[0]-x[1])/(x[0]+x[1]),(y[0]-y[1])/(y[0]+y[1])))
                phase,rad=phase_bank(r['ramsey'],4,total,[0])
                assert abs(phase-r['posted_width'])<rad
                arms.append((phase,rad))
            diff=arms[0][0]-arms[1][0];err=arms[0][1]+arms[1][1]
            assert diff+err<-.60
            vals.append([diff,err])
    return vals


def spin(n,r,qs):
    # Graph Laplacian on actual r-mark words; diagonalize in independently formed
    # translation character subspaces. A bond contributes (I-P_transpose)/2.
    masks=[sum(1<<j for j in s) for s in combinations(range(n),r)]
    pos={w:i for i,w in enumerate(masks)};rr=[];cc=[];vv=[]
    for i,w in enumerate(masks):
        active=0
        for j in range(n):
            b=(j+1)%n
            if ((w>>j)^(w>>b))&1:
                active+=1;rr.append(pos[w^(1<<j)^(1<<b)]);cc.append(i);vv.append(-.5)
        rr.append(i);cc.append(i);vv.append(active/2)
    full=coo_matrix((vv,(rr,cc)),shape=(len(masks),len(masks))).tocsr()
    seen=set();orbits=[]
    for w in masks:
        if w in seen:continue
        o=[]
        while w not in seen:
            seen.add(w);o.append(pos[w]);w=((w<<1)&((1<<n)-1))|(w>>(n-1))
        orbits.append(o)
    levels={}
    for q in qs:
        a=[];b=[];v=[];k=0
        for o in orbits:
            if q*len(o)%n:continue
            for j,i in enumerate(o):
                a.append(i);b.append(k);v.append(cmath.exp(2j*math.pi*q*j/n)/math.sqrt(len(o)))
            k+=1
        basis=coo_matrix((v,(a,b)),shape=(len(masks),k)).tocsr()
        h=(basis.conjugate().T@full@basis).toarray()
        levels[q]=float(np.linalg.eigvalsh(h)[0])
    return levels


def exchange(g):
    n=20;b=g['spatial']['rings'][str(n)]
    m=b['momentum_spectra'];norm=g['spatial']['shots_per_random_bond_read']
    levels={1:{q:1-math.cos(2*math.pi*q/n) for q in range(n)}}
    for s in (2,3,4):
        levels[s]=spin(n,s,range(n) if s<4 else (0,n//2))
    for s,qs in levels.items():
        for q,val in qs.items():
            assert abs(m[str(s)][q]['energy']-val)<2e-10
    bindings={}
    for s in (2,3,4):
        bindings[s]={}
        for q in (0,10):
            split=min(levels[i][j]+levels[s-i][(q-j)%n] for i in range(1,s) for j in range(n))
            binding=split-levels[s][q]
            assert abs(binding-m[str(s)][q]['binding'])<2e-10
            bindings[s][q]=binding
    intervals=[]
    for key,station in g['mediator']['stations'].items():
        x0,x1=station['modes']['odd_energy_read']['hand_XY']['X']
        z=(x0-x1)/(x0+x1); dz=2*eps(x0+x1)
        xbounds=(max(-1,z-dz),min(1,z+dz))
        assert xbounds[1]<0
        for k,arr in b['observers'][key]['candidate_bond_readiness_timeout_then_sign_and_return'].items():
            assert len(arr)==10 and sum(arr)==norm
            a,q=map(int,k.split(','))
            p=arr[8]/norm;dp=eps(norm)
            box=[n*(144*81*v-2-2*x)/(-4*x) for x in xbounds
                  for v in (max(0,p-dp),p+dp+1e-16)]
            ref=m[str(a)][q]['energy']
            assert min(box)<=ref+1e-12 and max(box)>=ref-1e-12
            intervals.append(box)
    return {'N20_ground_and_zone_edge_fragment_binding':bindings,'two_station_random_bond_cohorts':len(intervals)}


def supplement(data):
    # Read all seven original dispositions after each of two coherent gates.
    c=data['composition']
    starts=c['two_gate_raw_starts'];a=math.log(2*FAMILY/.01)
    measured={}
    for lab,modes in c['two_gate_observed'].items():
        for mode,run in modes.items():
            z=cmath.exp(1j*data['mediator']['stations'][lab]['modes'][mode]['angular_calibration']['circular_phase'])
            v=np.array([1,0,0],dtype=complex);lost=[]
            for i,j in [(0,1),(1,2)]:
                swapped=v.copy();swapped[i],swapped[j]=v[j],v[i]
                incoming=float(np.vdot(v,v).real)
                v=(z*v+swapped)/108
                lost.extend([incoming*80/81,incoming/81-float(np.vdot(v,v).real)])
            assert abs(np.vdot(v,v).real-run['original_two_return_probability'])<1e-13
            y=0
            for axis,sign in [('X',1),('Y',-1j)]:
                counts=run['ramsey_exit_1_2'][axis]
                assert len(counts)==7 and sum(counts)==starts
                probs=lost+[abs(v[1]+sign*v[2])**2/2,abs(v[1]-sign*v[2])**2/2,abs(v[0])**2]
                for count,p in zip(counts,probs):
                    assert abs(count/starts-p)<=math.sqrt(2*p*(1-p)*a/starts)+2*a/(3*starts)
                if axis=='Y':y=(counts[4]-counts[5])/(counts[4]+counts[5])
            measured[lab+'/'+mode]=y
    from model.executable_model import carrier
    board=carrier.federation(0)
    for section in ('native_move_or_live_edges','native_hand_seams'):
        for u,v in c['physical_routes'][section]:assert v in board.neighbours[u]
    shifts={}
    for geom,sub in c['moving_ring'].items():
        for lab,arms in sub['labs'].items():
            vals=[]
            for key in ('central','uniform'):
                arm=arms[key];phases=[cmath.exp(1j*b['phase']) for b in arm['pilot_banks']]
                pred=sum(phases)/len(phases); observed=[]
                for axis,target in [('X',pred.real),('Y',pred.imag)]:
                    hi,lo,other=arm['wave_clock_original_XY'][axis]
                    total=hi+lo+other
                    assert total==c['source_only_shots']
                    value=(hi-lo)/total
                    assert abs(value-target)<=2*eps(total)+1e-12
                    observed.append(value)
                vals.append(observed[1])
            shifts[geom+'/'+lab]=vals[1]-vals[0]
            assert shifts[geom+'/'+lab]>4*eps(c['source_only_shots'])
    return {'two_gate_conditional_Y':measured,'source_only_uniform_minus_central_Y':shifts,
            'total_move_and_hand_edge_records':sum(len(c['physical_routes'][k]) for k in ('native_move_or_live_edges','native_hand_seams'))}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repository',type=Path);parser.add_argument('--mutate',action='store_true')
    args=parser.parse_args()
    root=args.repository.resolve()
    base=root/'model/candidate_laws/mamenas_visser/openwave'
    isotope=base/'row_17/isotope_response/RESULTS.json'
    mediator=base/'observer_metrology/mediated_exchange/RESULTS.json'
    partfile=isotope.with_name('PARTITIONS.json')
    data=json.loads(isotope.read_bytes());other=json.loads(mediator.read_bytes());part=json.loads(partfile.read_bytes())
    if args.mutate:data['pair']=data['pair_without_commutator']
    try:
        result={'stationary':direct(data),'all_site_exact':all_site(root,data,part),'four_free_held_phases':partition_read(part),'partitions_sha256':hashlib.sha256(partfile.read_bytes()).hexdigest(),'mediated_exchange':exchange(other),'supplementary_source_and_two_gate':supplement(other),
                'isotope_sha256':hashlib.sha256(isotope.read_bytes()).hexdigest(),'mediated_sha256':hashlib.sha256(mediator.read_bytes()).hexdigest()}
    except AssertionError:
        raise SystemExit('Independent audit rejected the proposed records') from None
    print(json.dumps(result,sort_keys=True,indent=1))


if __name__=='__main__':
    main()
