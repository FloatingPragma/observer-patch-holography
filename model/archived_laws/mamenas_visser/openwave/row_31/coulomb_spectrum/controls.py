"""Complete source trajectories on real folded contacts and relocated original one-tag field."""
import argparse
import gzip
import json
import math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.stats import binom
from ...row_20.comparison_green.instrument import one_contact,schedule
from ..central_probe.field import AGES
from ..bulk_dispersion import gate
from ..bulk_dispersion.bulk import gamma
from .__main__ import HERE,LABS,blob,nominal,routes
from .source import axis_field,folded_index


def ages(board,source):
    k=len(schedule(board));t=AGES[board.cells];L=board.laplacian().tocsr()
    load=np.full(board.n,-1/board.n);load[source]+=1
    v=np.r_[spsolve(L[:-1,:-1],load[:-1]),0.];v-=v.mean()
    lim=math.ceil(math.sqrt(t*math.log(2e16)))
    weight=2*binom.pmf(t-np.arange(lim+1),2*t,.5);weight[0]/=2
    S=sparse.eye(board.n,format='csr')-L/k
    x,y=v,S@v;ex=weight[0]*x+weight[1]*y
    for c in weight[2:]:
        x,y=y,2*(S@y)-x;ex+=c*y
    error=np.linalg.norm(L@v-load)+2*k/t*np.linalg.norm(v)*2*binom.sf(t+lim,2*t,.5)
    out=1/board.n+2*k/t*(v-ex)
    assert abs(sum(out)-1)<1e-10 and min(out)>-1e-12 and error<1e-10
    return out,float(error)


def walks(lab,guides,b,dim):
    rng=np.random.default_rng([lab,b,dim,43]);n=8192
    half=2
    def address(axis,v):
        guide=guides[axis];center=len(guide)//2
        return guide[center-half+folded_index(v,half)]
    counts={};example=[]
    hit,escape,_,_=axis_field(b,3,dim)
    for kind,source in [('central',0),('receiver',3)]:
        pos=np.zeros((n,3),int);pos[:,0]=source;alive=np.ones(n,bool);seen=np.zeros(n,bool)
        ticks=0;turnings=0;signs=np.zeros((2,2),int)
        while np.any(alive):
            idx=np.flatnonzero(alive);axis=rng.integers(3,size=len(idx))
            request=2*rng.integers(2,size=len(idx))-1
            moved=rng.integers(2,size=len(idx));sign=rng.integers(2,size=len(idx))
            t=axis<dim;before=pos[idx,axis]
            turnings+=int(np.sum(t&(np.mod(before+half,2*half)==0)))
            np.add.at(signs,(sign[t],moved[t]),1)
            if idx[0]==0 and kind=='central':
                a=int(axis[0]);x=int(before[0]);d=int(request[0]);p=address(a,x);q=address(a,x+d)
                prob=one_contact((p,q),1,0,'retained')
                assert np.allclose(prob[:,[1,2]],.25)
                example.append([a,x,d,p,q,int(sign[0]),int(moved[0]),bool(t[0])])
            pos[idx,axis]+=request*moved*t
            seen[idx]|=np.all(pos[idx]==(3,0,0),axis=1)
            alive[idx]=np.max(abs(pos[idx]),axis=1)<b
            ticks+=1
        yes=int(np.sum(seen if kind=='central' else ~seen))
        target=hit[2] if kind=='central' else escape[2]
        assert abs(yes/n-target)<math.sqrt(math.log(2000)/(2*n))
        counts[kind]={'yes':yes,'complete_originals':n,'longest':ticks,'fold_visits':turnings,
                      'sign_and_moved':signs.tolist(),'finite_probability':target}
    return {'counts':counts,'first_complete_central_tape':example}


def run():
    rods=routes();data={'one_tag':{},'folded_source':{},'commissioned_source_plates':{}}
    for r in (29,59,119):
        board,rail,_=rods[r]
        h,error=ages(board,rail[r]);p=h[rail[r+1:-1]]
        data['one_tag'][str(r)]={'central_native_port':rail[r],'one_tag_hits_along_same_radial_ports':p.tolist(),
                                'residual':error,'radial_result':nominal(p)}
    for lab in LABS:
        for b in (7,15):
            for d in (2,3):
                data['folded_source'][f'{lab}/{b}/{d}']=walks(lab,rods[119][2],b,d)
    raw=json.loads(gzip.decompress((HERE/'RECORDS.json.gz').read_bytes()))
    locations=raw['registered_routes']['479']['positive_radial_cartridges']
    for lab in LABS:
        rows=raw['source']['1048576/3/2']['stations'][str(lab)]
        max_error=0.
        for edge,a,c in zip(locations,rows['AAminus'],rows['ABminus'],strict=True):
            s=math.sqrt(max(0.,(4*c-2*a)/2**51))
            angle=gamma(s)
            frame=gate.physical_rotation(edge,s)
            actual=max(np.angle(np.linalg.eigvals(frame)))
            divided=gate.phase_gate(-angle/2,edge)
            max_error=max(max_error,abs(actual-angle),abs(divided-np.exp(-.5j*angle)))
        assert max_error<2e-13
        data['commissioned_source_plates'][str(lab)]={
            'actual_ordered_native_cartridges':len(locations),'full_and_half_angles_within':2e-13}
    return data


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');p.add_argument('--check',action='store_true')
    a=p.parse_args();body=blob(run());path=HERE/'CONTROLS.json'
    if a.write:path.write_bytes(body)
    elif body!=path.read_bytes():raise SystemExit('Complete control re-acquisition differs.')
    print('131,072 full source trajectories and three relocated one-tag controls reproduced.')
