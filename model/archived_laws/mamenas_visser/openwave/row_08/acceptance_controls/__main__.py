"""Keep charge/material motion while removing the actual source energy generator."""
from hashlib import sha256
from pathlib import Path
import math

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import angle_read,run_cli
from ...row_02.acquisition import projector,analyzers,histogram
from ..observer_time.__main__ import fiducials
from ..particle_hole.__main__ import references
from ..matched_clock_wire.__main__ import compile_wire,sampler_distribution

HERE=Path(__file__).resolve().parent
SHOTS=2**24;COLLECTION=2**26;FAMILY=32768
SEEDS=(927101,927109);EXPOSURES=(.25,1.,2.)
SWAP=np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)


def generator(theta,setting=math.sqrt(2)):
    gamma,delta=law.cell_seam_terms((0,1))
    return -theta*(1j*setting*gamma+setting**2*delta)


def partial(theta,t,setting=math.sqrt(2)):
    return law.kraus(expm(-1j*t*generator(theta,setting)))


def source_rows(theta):
    modes,_,_=references();basis=np.column_stack(modes);meter=np.kron(basis,basis)
    branches=[]
    for sign in (1,-1):
        ks=law.pair_kraus(partial(theta,1.,0. if sign==1 else math.sqrt(2)))
        branches.append([k@(np.eye(36)+sign*SWAP)/2 for k in ks])
    rows=[];maximum=0.
    for b,l,c,j in np.ndindex(2,3,2,3):
        v=np.kron(modes[b][:,l],modes[c][:,j])
        complete=0.
        for sign,ops in enumerate(branches):
            probabilities=sum(abs(meter.conj().T@k@v)**2 for k in ops).reshape(2,3,2,3)
            complete+=probabilities.sum()
            for d,n,e,m in np.ndindex(2,3,2,3):
                p=float(probabilities[d,n,e,m])
                if p< -1e-12:raise ArithmeticError('negative source probability')
                if p<1e-13:continue
                rows.append({'input':[b,l,c,j],'sign':sign,'output':[d,n,e,m],'probability':p/36})
        maximum=max(maximum,abs(float(complete)-1))
    if maximum>2e-12:raise ArithmeticError('incomplete actual source instrument')
    return rows,maximum


def collection(rows,gaps):
    fates=[];qualifies=[]
    for ref in np.ndindex(2,3,2,3):
        eligible=ref[1]==ref[3]==0 and ref[0]!=ref[2]
        for i,row in enumerate(rows):
            b,l,c,j=row['output'];energy=float(gaps[b][l]+gaps[c][j]);hot=[p for p,n in enumerate((l,j)) if n>0]
            restored=eligible and (b,c)==(ref[0],ref[2])
            charged=eligible and (row['input'][0],row['input'][2])==(1-ref[0],1-ref[2])
            if restored and len(hot)==1:
                g=compile_wire(0,hot[0])
                for k,p in enumerate(g['terminal_probabilities']):
                    complete=k==len(g['primitive_swaps'])
                    fates.append({'reference':list(ref),'source_row':i,'wire_terminal':k,'probability':row['probability']*p/36,'complete':complete,'source_pair_excess':energy,'receiver_excess':energy if complete else None})
                    qualifies.append(charged and complete)
            else:
                fates.append({'reference':list(ref),'source_row':i,'wire_terminal':None,'probability':row['probability']/36,'complete':False,'source_pair_excess':energy if restored else None,'receiver_excess':0.})
                qualifies.append(False)
    p=sampler_distribution([r['probability'] for r in fates])
    return fates,p,np.array(qualifies)


def run():
    modes,_,_=references();models={}
    for name,theta in (('native',law.THETA),('zero_generator',0.)):
        h=generator(theta);gaps=[]
        for m in modes:
            diagonal=m.conj().T@h@m
            if np.max(abs(diagonal-np.diag(np.diag(diagonal))))>2e-12:raise ArithmeticError('source rays do not diagonalize actual control generator')
            gaps.append((np.diag(diagonal).real-diagonal[0,0].real).tolist())
        rows,source_error=source_rows(theta);fates,p,qualified=collection(rows,gaps)
        moved=float(np.sum(p[qualified]));expected=(1-2**-20)**12/324
        if abs(moved-expected)>2e-11:raise ArithmeticError('changed law stopped material collection')
        labs=[]
        for seed in SEEDS:
            rng=np.random.default_rng(seed);process={};phases={}
            for b,m in enumerate(modes):
                for t in EXPOSURES:
                    ks=partial(theta,t)
                    for i,v in enumerate(fiducials(m)):
                        density=law.channel(ks,projector(v))
                        for j,w in enumerate(fiducials(m)):
                            effect=projector(w)
                            values=[law.probability(density,effect),law.probability(density,law.SECTORS[b]-effect),law.probability(density,law.SECTORS[1-b])]
                            process[f'{b}/{t}/{i}/{j}']=histogram(rng,values,SHOTS)
                    g,e=m[:,:2].T;density=law.channel(ks,projector((g+e)/math.sqrt(2)))
                    banks={a:histogram(rng,[law.probability(density,x) for x in analyzers(g,e,a)],SHOTS) for a in ('X','Y')}
                    interval=angle_read(banks,FAMILY)
                    if (name=='native' and interval[1]>=0) or (name=='zero_generator' and not interval[0]<=0<=interval[1]):raise ArithmeticError('native/null phase contrast unresolved')
                    phases[f'{b}/{t}']={'banks':banks,'phase_interval_99':interval}
            draws=rng.multinomial(COLLECTION,p)
            weights=[int(round(float(f['source_pair_excess'] or 0.)*10**12)) for f in fates]
            energy_units=sum(int(n)*w for n,w,q in zip(draws,weights,qualified,strict=True) if q)
            labs.append({'seed':seed,'complete_process_banks':process,'source_phase_banks':phases,
                         'collection':{'original_starts':COLLECTION,'draws':draws.tolist(),'qualified_count':int(draws[qualified].sum()),'qualified_source_energy_sum_integer_1e12_units':energy_units,'qualified_receiver_energy_sum_integer_1e12_units':energy_units}})
        models[name]={'theta':theta,'actual_host_relative_generator_gaps':gaps,
            'complete_source_error':f'{source_error:.6e}','source_rows':rows,'collection_fates':fates,
            'charged_material_collection_probability':moved,'positive_energy_primary':bool(max(max(g) for g in gaps)>1e-12 and moved>0),'labs':labs}
    if np.max(abs(generator(0.)))!=0:raise ArithmeticError('null energy generator is not zero')
    paths=[HERE/'DESIGN.md',HERE/'__main__.py',Path(law.__file__),HERE.parents[1]/'clock_readout.py',
           HERE.parents[1]/'row_02/acquisition.py',HERE.parent/'observer_time/__main__.py',
           HERE.parent/'matched_clock_wire/__main__.py',HERE.parent/'particle_hole/__main__.py']
    return {'schema':'oph.mv.annihilation_primary_changed_law.v1','shots_per_bank':SHOTS,'collection_starts':COLLECTION,
            'wire_geometry':[{k:g[k] for k in ('level','source','target','primitive_swaps','complete_probability')} for level in range(3) for source in (0,1) for g in [compile_wire(level,source)]],
            'exposures':list(EXPOSURES),'native_frame_scope':'Same frozen canonical source preparations and meters in both laws; no old energy assigned to null law.',
            'models':models,'source_hashes':{str(p.relative_to(HERE.parents[5])):sha256(p.read_bytes()).hexdigest() for p in paths},
            'result':'Sharp comparisons retain charge and material movement in both laws; only the native law has a nonzero source-time generator and positive energy-export clause.',
            'null_clock_scope':'No division by a stopped material hand. Identity full-M3 time flow forces zero host-relative generator gap under every positive time regraduation.'}


if __name__=='__main__':run_cli(__file__,run)
