"""Independent closed-form passive-component and product-reader audit.

A=exp(-i g sigma_x/M) diag(z_parent,z_daughter exp(-i E/M)).
Four isometric embeddings preserve A and all original complete record
effects while changing individual product masses, charges and counts.
This script imports no model or reviewer module.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent


def propagate(a,loss,mesh,stops):
    amp=np.zeros(len(loss),complex);amp[0]=1
    refused=np.zeros(len(loss));out={}
    for tick in range(1,mesh*max(stops)+1):
        refused+=loss*abs(amp)**2;amp=a@amp
        if tick%mesh==0 and tick//mesh in stops:
            out[str(tick//mesh)]=np.stack([abs(amp)**2,refused])
    return out


def compute(data,mutation=None):
    rows={};worst=0.
    mesh=data['mesh'];stops=data['stops']
    for name,c in data['charts'].items():
        z=np.array(c['native_return_eigenvalues_re_im']);z=z[:,0]+1j*z[:,1]
        e=c['emitted_energy'];g=c['vertex_coefficient']
        cosine=math.cos(g/mesh);sine=math.sin(g/mesh)
        free=np.array([z[2],z[1]*np.exp(-1j*e/mesh)])
        a=np.array([[cosine,-1j*sine],[-1j*sine,cosine]])@np.diag(free)
        source=propagate(a,1-abs(free)**2,mesh,stops)
        reference=max(float(np.max(abs(p-np.array(c['source_kept_refused_laws'][t])))) for t,p in source.items())
        alternatives={}
        for key,particles in c['kinematic_completions'].items():
            particles=np.array(particles);dim=2 if len(particles)==1 else 4
            occ=np.array([[0],[1]]) if dim==2 else np.array([[0,0],[0,1],[1,0],[1,1]])
            en=occ@particles[:,0];momentum=occ@particles[:,1];charge=occ@particles[:,3]
            v=np.zeros((2*dim,2),complex);v[0,0]=1;v[2*dim-1,1]=1
            angle=0. if mutation=='blocked' else g/mesh
            u=np.eye(2*dim,dtype=complex);i=2*dim-1
            u[0,0]=u[i,i]=math.cos(angle);u[0,i]=u[i,0]=-1j*math.sin(angle)
            f=np.repeat(z[[2,1]],dim)*np.tile(np.exp(-1j*en/mesh),2)
            extended=u@np.diag(f)
            residual=float(np.max(abs(extended@v-v@a)))
            completed=propagate(extended,1-abs(f)**2,mesh,stops)
            terminal=max(float(np.max(abs(completed[t][:,[0,i]]-source[t]))) for t in source)
            effect=np.diag(np.tile((occ.sum(1)>0).astype(float),2))
            if mutation=='detector':effect=np.zeros_like(effect)
            reader=float(np.max(abs(v.conj().T@effect@v-np.diag([0.,1.]))))
            shell=float(np.max(abs(particles[:,0]**2-particles[:,1]**2-particles[:,2]**2)))
            residual=max(residual,terminal,reader,shell,reference)
            worst=max(worst,residual)
            if residual>2e-11:raise ValueError('source/completion/reader equivalence failed')
            alternatives[key]={'conditional_product_count':int(occ[-1].sum()),
                'individual_rest_masses':particles[:,2].tolist(),
                'individual_electric_charges':particles[:,3].tolist(),
                'total_energy_momentum_charge':[float(en[-1]),float(momentum[-1]),float(charge[-1])]}
        rows[name]={'terminal_kept_refused_laws':{t:p.tolist() for t,p in source.items()},
                    'completions':alternatives}
    return {'verdict':'HOLD','max_equivalence_residual_below':2e-11,
        'max_equivalence_residual_scientific':format(worst,'.8e'),'charts':rows,
        'unclosed_primary_clauses':['Individual electric neutrality','Low rest mass on the emitted product']}


def canonical(x):
    if isinstance(x,dict):return {k:canonical(v) for k,v in x.items()}
    if isinstance(x,list):return [canonical(v) for v in x]
    if isinstance(x,float):return round(x,12) or 0.
    return x


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group();mode.add_argument('--check',action='store_true');mode.add_argument('--record',action='store_true')
    p.add_argument('--require-full',action='store_true');p.add_argument('--mutate',choices=['blocked','detector'])
    args=p.parse_args()
    try:result=canonical(compute(json.loads((HERE/'INPUT.json').read_text()),args.mutate))
    except (ValueError,ArithmeticError) as e:raise SystemExit(str(e)) from e
    text=json.dumps(result,indent=2,ensure_ascii=False)+'\n'
    if args.record:(HERE/'headline_results.json').write_text(text)
    elif args.check:
        saved=json.loads((HERE/'headline_results.json').read_text())
        # Residuals depend on floating arithmetic; their bound is the reproducible
        # statement, and every source probability and other field is compared.
        saved.pop('max_equivalence_residual_scientific');check=result.copy();check.pop('max_equivalence_residual_scientific')
        if saved!=check:raise SystemExit('headline results changed')
        print('OW-09: complete-source equivalence reproduced; full criterion HOLD')
    else:print(text,end='')
    if args.require_full:raise SystemExit('HOLD: individual charge and low mass are unestablished')


if __name__=='__main__':main()
