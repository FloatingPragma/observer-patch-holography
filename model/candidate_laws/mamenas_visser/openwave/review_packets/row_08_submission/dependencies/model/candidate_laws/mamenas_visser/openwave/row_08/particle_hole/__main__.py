"""Compute complete native charge-neutralization and neutral-energy transcripts."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read,run_cli
from ...row_02.acquisition import analyzers,histogram,projector
from ...row_09.__main__ import frame

HERE=Path(__file__).resolve().parent
SOURCE=(0,1)
RECEIVERS=((0,5),(1,7))
SHOTS=2**24
RAMSEY=2**26
SEEDS=(828061,828073)
FAMILY=262144


def references():
    w=sum(law.seam_kraus(SOURCE,math.sqrt(2)))
    modes=[];gaps=[];h=np.zeros((6,6),complex)
    for b in (0,1):
        m=np.pad(frame(SOURCE,b),((3*b,3*(1-b)),(0,0)))
        diagonal=m.conj().T@w@m
        if np.max(abs(diagonal-np.diag(np.diag(diagonal))))>1e-12:
            raise ArithmeticError('the calibrated source rays changed')
        frequencies=-np.angle(np.diag(diagonal));order=np.argsort(frequencies)
        m=m[:,order];levels=frequencies[order]-min(frequencies)
        h+=m@np.diag(levels)@m.conj().T
        modes.append(m);gaps.append(levels)
    return modes,gaps,h


def branches(edge,retained=True,turn_enabled=True):
    swap=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    out=[]
    for sign in (1,-1):
        s=math.sqrt(2) if sign==-1 and turn_enabled else 0.
        ops=law.pair_kraus(law.seam_kraus(edge,s))
        out.append([k@(np.eye(36)+sign*swap)/2 if retained else k for k in ops])
    return out


def source_rows():
    modes,levels,h=references()
    meter=np.kron(np.column_stack(modes),np.column_stack(modes))
    ops=branches(SOURCE)
    rows=[];max_residual=0.
    for b0,l0,b1,l1 in np.ndindex(2,3,2,3):
        v=np.kron(modes[b0][:,l0],modes[b1][:,l1]);rho=projector(v)
        for sign,ks in enumerate(ops):
            p=sum(abs(meter.conj().T@k@v)**2 for k in ks).reshape(2,3,2,3)
            for c0,j0,c1,j1 in np.ndindex(2,3,2,3):
                value=float(p[c0,j0,c1,j1])/36
                if value < -2e-13:raise ArithmeticError('negative source fate')
                if value<1e-26:continue
                rows.append({'input':[b0,l0,b1,l1],'source_sign':sign,
                    'output':[c0,j0,c1,j1],'probability':value,
                    'output_heterogeneous':c0!=c1,
                    'clock_discrepancy':float(levels[c0][j0]+levels[c1][j1]-levels[b0][l0]-levels[b1][l1])})
    if abs(sum(r['probability'] for r in rows)-1)>2e-12:
        raise ArithmeticError('source enrollment or complement outcomes missing')
    if max(abs(r['clock_discrepancy']) for r in rows)>2e-12:
        raise ArithmeticError('the source event changed total commissioned clock energy')
    return rows


def receiving_response(index,level,retained=True,turn_enabled=True,sector=None):
    modes,levels,h=references();sector=index if sector is None else sector;m=modes[sector]
    v=np.kron(m[:,level],m[:,0]);rho=projector(v)
    out=np.zeros((2,4,4))
    effects=[projector(m[:,i]) for i in range(3)]+[law.SECTORS[1-sector]]
    for sign,ops in enumerate(branches(RECEIVERS[index],retained,turn_enabled)):
        density=law.channel(ops,rho)
        if not retained:
            density*=1. if level==0 and sign==0 else 0. if level==0 else .5
        for a,e in enumerate(effects):
            for b,f in enumerate(effects):out[sign,a,b]=law.probability(density,np.kron(e,f))
    if out.min() < -2e-13 or abs(out.sum()-1)>2e-12:
        raise ArithmeticError('incomplete source/receiver response')
    if retained:
        expected=1. if level==0 else .25
        if abs(out[0,0,level]-expected)>2e-12:
            raise ArithmeticError('the sufficient plus-only transfer is absent')
    return out


def audit():
    modes,levels,h=references()
    total=np.kron(h,np.eye(6))+np.kron(np.eye(6),h)
    q=np.kron(law.SECTORS[1],np.eye(6))+np.kron(np.eye(6),law.SECTORS[1])
    result={}
    for edge in (SOURCE,*RECEIVERS):
        ops=branches(edge)
        complete=float(np.max(abs(sum(k.conj().T@k for ks in ops for k in ks)-np.eye(36))))
        plus_energy=max(float(np.max(abs(total@k-k@total))) for k in ops[0])
        all_energy=max(float(np.max(abs(total@k-k@total))) for ks in ops for k in ks)
        charge=max(float(np.max(abs(q@k-k@q))) for ks in ops for k in ks)
        if max(complete,plus_energy,charge)>2e-12:raise ArithmeticError('the complete native branch audit failed')
        if edge==SOURCE and all_energy>2e-12:raise ArithmeticError('source energy inventory is not conserved')
        result[str(edge)]={'completeness_residual':complete,'plus_branch_energy_commutator':plus_energy,
            'all_branch_energy_commutator':all_energy,'all_branch_sector_charge_commutator':charge}
    return result


def clock_read(rng):
    modes,levels,h=references();ops=law.seam_kraus(SOURCE,math.sqrt(2));reads=[]
    for m,e in zip(modes,levels,strict=True):
        out=law.channel(ops,projector((m[:,0]+m[:,2])/math.sqrt(2)))
        banks={a:histogram(rng,[law.probability(out,x) for x in analyzers(m[:,0],m[:,2],a)],RAMSEY) for a in ('X','Y')}
        phase=angle_read(banks,FAMILY);interval=[-phase[1],-phase[0]]
        if not 0<interval[0]<e[2]<interval[1]:raise ArithmeticError('clock read missed its gap')
        reads.append({'banks':banks,'positive_gap_interval_99':interval})
    return reads


def binomial_interval(count,n):
    alpha=.01/FAMILY
    return [float(beta.ppf(alpha/2,count,n-count+1)) if count else 0.,
            float(beta.ppf(1-alpha/2,count+1,n-count)) if count<n else 1.]


def run():
    from .attachment import compute as coulomb_attachment
    from .phase import compute as phase_transfer
    source=source_rows();modes,levels,h=references()
    refs=[{'record':list(r),'probability':1/36,'cold_pair_eligible':r[1]==r[3]==0 and r[0]!=r[2]}
          for r in np.ndindex(2,3,2,3)]
    responses={f'{i}_{b}_{l}':receiving_response(i,l,sector=b)
               for i in (0,1) for b in (0,1) for l in (0,1,2)}
    original=[];selectors={k:[] for k in ('high_high','two_excited','any_positive')};blocks=[]
    for ri,ref in enumerate(refs):
        r0,_,r1,_=ref['record']
        for i,row in enumerate(source):
            b,l,c,j=row['output']
            continuing=ref['cold_pair_eligible'] and (b,c)==(r0,r1)
            if not continuing:
                original.append(row['probability']/36)
                for select in selectors.values():select.append(False)
                blocks.append({'reference_row':ri,'source_row':i,'response_shape':None,'count_slice':[len(original)-1,len(original)]})
                continue
            p=row['probability']/36*responses[f'0_{b}_{l}'][:,:,:,None,None,None]*responses[f'1_{c}_{j}'][None,None,None,:,:,:]
            start=len(original);original.extend(p.ravel().tolist())
            charged=row['input'][0]==1-r0 and row['input'][2]==1-r1
            for key,select in selectors.items():
                chosen=np.zeros(p.shape,bool)
                levels_ok=(l==j==2) if key=='high_high' else (l>0 and j>0) if key=='two_excited' else (l+j>0)
                if charged and levels_ok:chosen[0,0,l,0,0,j]=True
                select.extend(chosen.ravel().tolist())
            blocks.append({'reference_row':ri,'source_row':i,'response_shape':list(p.shape),'count_slice':[start,len(original)]})
    original=np.array(original);selectors={k:np.array(v) for k,v in selectors.items()}
    if abs(original.sum()-1)>2e-12:raise ArithmeticError('incomplete original-start composed law')
    probability={k:float(original[v].sum()) for k,v in selectors.items()}
    expected={'high_high':1/20736,'two_excited':1/5184,'any_positive':5/5184}
    if max(abs(probability[k]-v) for k,v in expected.items())>2e-12:
        raise ArithmeticError('the sufficient neutral-emission channel changed')
    labs=[]
    for seed in SEEDS:
        rng=np.random.default_rng(seed);clocks=clock_read(rng)
        p=np.maximum(0.,original.round(15));p/=p.sum()
        counts=rng.multinomial(SHOTS,p)
        events={}
        for key,selection in selectors.items():
            count=int(counts[selection].sum());bounds=binomial_interval(count,SHOTS)
            if not bounds[0]<probability[key]<bounds[1] or bounds[0]<=0:
                raise ArithmeticError('the count check missed the positive finite channel')
            events[key]={'count':count,'probability_interval_99':bounds}
        labs.append({'seed':seed,'clock_calibrations':clocks,'complete_original_start_transcript_counts':counts.tolist(),
            'original_starts':SHOTS,'sufficient_neutral_departure_events':events})
    controls={}
    for r0,r1 in ((0,1),(1,0)):
        panel={}
        for label,initial in {'charged_high_high':[1-r0,2,1-r1,2],'charged_ground_ground':[1-r0,0,1-r1,0],
                              'neutral_high_high':[r0,2,r1,2],'first_high_only':[1-r0,2,1-r1,0],
                              'second_high_only':[1-r0,0,1-r1,2],'neutral_ground_ground':[r0,0,r1,0]}.items():
            selected=[r for r in source if r['input']==initial and (r['output'][0],r['output'][2])==(r0,r1)]
            energy=sum(levels[r['output'][0]][r['output'][1]]+levels[r['output'][2]][r['output'][3]] for r in selected)/len(selected)
            depart=sum(36*r['probability']*responses[f"0_{r0}_{r['output'][1]}"][0,0,r['output'][1]]*
                       responses[f"1_{r1}_{r['output'][3]}"][0,0,r['output'][3]] for r in selected)
            panel[label]={'input':initial,'neutral_word_probability':sum(36*r['probability'] for r in selected),
                'plus_only_complete_departure_probability':float(depart),'departed_clock_excitation':float(energy),
                'initial_source_excess_sector_charges':[initial[0]-r0,initial[2]-r1]}
        controls[f'{r0}{r1}']=panel
    ordinary=float(receiving_response(0,2,False,sector=0)[0,0,2]*receiving_response(1,2,False,sector=1)[0,0,2])*.5
    disabled=float(receiving_response(0,2,True,False,sector=0)[0,0,2]*receiving_response(1,2,True,False,sector=1)[0,0,2])*.5
    if abs(ordinary)>2e-12 or abs(disabled-1/32)>2e-12:raise ArithmeticError('the instrument controls failed')
    return {'schema':'oph.mv.particle_hole_departure.v2','law_sha256':sha256(Path(law.__file__).read_bytes()).hexdigest(),
        'protocol_sha256':sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),
        'summary':{'uniform_source_class_probability':1/36,'uniform_reference_class_probability':1/36,
            'eligible_cold_reference_probability':2/36,'conditional_charged_high_pair_departure_probability':1/32,
            'all_original_start_departure_probability':probability,'positive_high_pair_departed_clock_excitation':float(sum(e[2] for e in levels)),
            'initial_source_sector_excess':[[1,-1],[-1,1]],'final_source_sector_excess':[0,0],'receiver_sector_excess':[0,0],
            'selected_clock_energy_discrepancy':0.,'ordinary_specimen_departure_probability':ordinary,
            'turn_disabled_conditional_departure_probability':disabled},
        'reference_rows':refs,'source_rows':source,'receiving_responses':{k:v.tolist() for k,v in responses.items()},
        'transcript_blocks':blocks,'transcript_order':'Independent reference row, then source_row; then source0/receiver5 sign,source level,receiver level; then source1/receiver7 same three indices. Noncontinuing reference/source rows have one terminal fate.',
        'controls':controls,'operator_audit':audit(),'labs':labs,
        'coulomb_source_attachment':coulomb_attachment(),'neutral_source_phase_transfer':phase_transfer(),
        'scope':'Native regional particle/hole sector-charge cancellation and positive, neutral, departing clock excitation. Physical electric/radiation interpretation and source ancestry need their stated theorem or measurement attachments.'}


if __name__=='__main__':run_cli(__file__,run)
