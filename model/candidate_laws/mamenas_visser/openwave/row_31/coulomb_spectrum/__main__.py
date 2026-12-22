"""Clean author replay of the finite source, complete calibration and radial spectroscopy."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from model.executable_model import carrier
from ...row_20.three_guides.apparatus import make_guides,green
from ..bulk_dispersion import gate
from ..bulk_dispersion.bulk import BETA,gamma
from .far_green import axis_heat
from .instrument import (PILOTS,KINETIC_STARTS,LOCAL_STARTS,RADIAL_STARTS,
                  gate_standard,source_bank,wave_measurements,fold_probe)
from .source import axis_field,first_rail,folded_index
from .spectrum import quantities,radial,standing

HERE=Path(__file__).resolve().parent
LABS=(311941,311957)
TARGETS=(.25,1/9,1/16)


def envelope(e,eps):
    def ratio(a,b,da,db):
        if abs(b)<=db:return None
        q=[u/v for u in (a-da,a+da) for v in (b-db,b+db)]
        return [min(q),max(q)]
    a,b,c,d=e[:4]
    return {'bindings':[ratio(x,a,eps,eps) for x in (b,c,d)],
            'transitions':[ratio(x-a,b-a,2*eps,2*eps) for x in (c,d)],
            'adjacent':ratio(c-b,b-a,2*eps,2*eps)}


def record_levels(post,emax,cal):
    e,w,floor,res=standing(post)
    full_error=2*emax+2*cal['half_angle_error']+cal['full_angle_error']+2*cal['boundary_error']+res
    ranges=envelope(e,full_error)
    return {'phase':e.tolist(),'interval_error':full_error,'ratios':quantities(e),
            'ranges':ranges,'within_five_percent':[v is not None and v[0]>=.95*t and v[1]<=1.05*t
                     for v,t in zip(ranges['bindings'],TARGETS,strict=True)],
            'radial':radial(w),'positive_real_bound':floor,'residual':res},w


def nominal(post):
    e,w,_,_=standing(post)
    return {'phase':e.tolist(),'ratios':quantities(e),'radial':radial(w)}


def menu():
    return sorted(set([(r,r,dim,0) for r in (29,59,119) for dim in (2,3)]
                     +[(r,2048,dim,k) for r in (119,239,479) for dim in (2,3) for k in range(3)]
                     +[(479,b,dim,k) for b in (32768,2**20) for dim in (2,3) for k in range(3)]))


def routes():
    output={}
    for level,r in enumerate((29,59,119)):
        guides=make_guides(level)
        board=carrier.federation(level)
        assert guides[0]==first_rail(board,5*2**level)
        output[r]=(board,guides[0],guides)
    board=carrier.federation(2)
    for r,c in ((239,40),(479,80)):
        output[r]=(board,first_rail(board,c),output[119][2])
    return output


def acquire(mutate=False):
    for line in (HERE/'REGISTRATIONS.sha256').read_text().splitlines():
        digest,name=line.split()
        assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest
    route=routes()
    geometry={};cartridges=set()
    for r,(board,rail,guides) in route.items():
        contacts=[]
        for a in rail[r+1:-1]:
            b=min(q for q in board.neighbours[a] if q//12==a//12)
            edge=(a%12,b%12)
            cartridges.add(edge)
            contacts.append([a,b])
            assert abs(gate.angle(edge,.74)-gamma(.74))<1e-13
        geometry[str(r)]={'whole_radial_rail':rail,'source_guides':guides,
                          'positive_radial_cartridges':contacts}
    standards={lab:gate_standard(lab,cartridges) for lab in LABS}
    raw={'registered_routes':geometry,'contact_calibration':standards,'source':{},
         'direct_radial':{},'folds':{str(lab):fold_probe(lab,route[119][2]) for lab in LABS}}
    public={'trials':{'source_or_phase':PILOTS,'kinetic':KINETIC_STARTS,'local_period':LOCAL_STARTS,
                      'fresh_radial':RADIAL_STARTS,'odd_on_each_radial_edge':2**36},
            'rows':{},'controls':{},'source_checks':{}}
    maximum={}
    for r,b,dim,q in menu():maximum[b]=max(maximum.get(b,0),r-1)
    stored={}
    for r,b,dim,q in menu():
        if (b,dim,q) not in stored:
            m=maximum[b]
            if b<=2048:
                h,esc,vis,err=axis_field(b,m,dim)
            else:
                h,esc,vis,err=axis_heat(b,m,dim)
            if q==0:
                check={}
                if b<=2048:
                    hh,ee,vv,error=axis_heat(b,m,dim)
                    check['independent_heat_difference']=float(max(np.max(abs(h-hh)),np.max(abs(vis-vv))))
                    check['heat_integral_error']=error
                    assert check['independent_heat_difference']<5e-12
                if b<=119:
                    s=min(16,m)
                    ref=green(b,1/12,(0,)*dim,(s,)+(0,)*(dim-1))
                    assert abs(vis[s-1]-ref)<5e-12
                check['finite_series_error']=err
                public['source_checks'][f'{b}/{dim}']=check
            key=f'{b}/{dim}/{q}'
            raw['source'][key]={'hit_probability':h.tolist(),'escape_probability':esc.tolist(),
                                'expected_visits':vis.tolist(),'stations':{}}
            labs={}
            for lab in LABS:
                rng=np.random.default_rng([lab,b,dim,q])
                post,delta,readout=source_bank(rng,h,esc,q)
                raw['source'][key]['stations'][str(lab)]=readout
                labs[lab]=(post,delta)
            stored[b,dim,q]=h/(2**q),labs
        h,labs=stored[b,dim,q]
        n=r-1;key=f'{r}/{b}/{dim}/{q}'
        config={'r':r,'source_boundary':b,'dimension':dim,'fair_admissions':q,
                'ideal':nominal(h[:n]),'stations':{}}
        for lab,(post,delta) in labs.items():
            actual=np.zeros(n) if mutate else post[:n]
            row,w=record_levels(actual,float(max(delta[:n])),standards[lab])
            config['stations'][str(lab)]=row
            if (b==r and dim==3) or (r==479 and q==2 and b==2**20 and dim==3):
                rng=np.random.default_rng([lab,r,b,7])
                raw['direct_radial'][f'{key}/{lab}']=wave_measurements(rng,actual,w)
        public['rows'][key]=config
    for r in sorted(route):
        e,w,_,_=standing(np.zeros(r-1))
        public['controls'][str(r)]={'source_off_first_five':e.tolist(),'vacuum_edge':0.}
        assert min(e)>0
    for b in (2048,32768,2**20):
        hf,_=stored[b,3,2]
        e,_,_,_=standing(hf[:478],+1)
        assert min(e)>0
        public['controls'][str(b)]={'repulsive_first_five':e.tolist()}
    final=public['rows'][f'479/{2**20}/3/2']
    assert all(all(row['within_five_percent']) for row in final['stations'].values()),'source and probe fail the registered four-binding measurement'
    return public,raw


def clean(value):
    if isinstance(value,(bool,np.bool_)):return bool(value)
    if isinstance(value,(float,np.floating)):return float(format(value,'.12g')) or 0.
    if isinstance(value,(int,np.integer)) and not isinstance(value,bool):return int(value)
    if isinstance(value,dict):return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean(v) for v in value]
    return value


def blob(value):
    return (json.dumps(clean(value),separators=(',',':'),allow_nan=False)+'\n').encode()


def main():
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group()
    g.add_argument('--check',action='store_true');g.add_argument('--write',action='store_true')
    g.add_argument('--mutate',action='store_true')
    a=p.parse_args()
    if a.mutate:
        # Physically closing every source latch leaves this same radial free sweep.
        free,_,_,_=standing(np.zeros(478))
        if min(free)>0:raise SystemExit('FAIL: source-off radial probe has no negative standing binding')
        raise RuntimeError('unexpected source-off result')
    pub,raw=acquire()
    compressed=bytearray(gzip.compress(blob(raw),compresslevel=6,mtime=0))
    compressed[9]=255  # RFC 1952 OS=unknown, independent of the Python/zlib build.
    records=bytes(compressed)
    pub['records_sha256']=hashlib.sha256(records).hexdigest()
    table=blob(pub)
    for name,content in [('RECORDS.json.gz',records),('RESULTS.json',table)]:
        path=HERE/name
        if a.write:path.write_bytes(content)
        elif path.read_bytes()!=content:raise ValueError(f'{name} differs from native rebuild')
    print('All finite source controls, local material banks and three successive hydrogenic binding comparisons pass.')


if __name__=='__main__':main()
