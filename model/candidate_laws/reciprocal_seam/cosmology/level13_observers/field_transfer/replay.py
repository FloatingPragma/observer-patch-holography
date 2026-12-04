"""Match coarse electric readouts on enrolled Level 10, 13 and 202 apertures."""

import argparse
from collections import Counter, deque
from copy import deepcopy
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np
import sympy as sy

from ....electric import CHARGE_THIRDS, ElectricField, swap_term


RELEASE = '20261203-electric-seams-v1'
ARCHIVE = Path('/Volumes/My Passport/OPH Universes/Reciprocal Seam') / RELEASE / 'observations'
EXPECTED = {
    'level10': ('e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b', 16533747),
    'level13': ('33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45', 0),
    'level202-r3000': ('4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47', 1597170299),
}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def sides(face):
    return tuple(zip(face,(*face[1:],face[0]),strict=True))


def edge(a,b):
    return min(a,b),max(a,b)


def expected_graph(with_tail):
    g = {edge(0,j) for j in range(1,7)} | {edge(j,j%6+1) for j in range(1,7)}
    return g | ({(1,7)} if with_tail else set())


def gram(faces):
    incidences = [{edge(a,b):1 if a<b else -1 for a,b in sides(f)} for f in faces]
    count = len(incidences)
    K = sy.Matrix(count,count,lambda i,j:sum(v*incidences[j].get(e,0) for e,v in incidences[i].items()))
    g = {(i,j) for i in range(count) for j in range(i+1,count) if K[i,j]}
    require(g==expected_graph(count==8) and all(K[i,j]==-1 for i,j in g)
            and all(K[i,i]==6 for i in range(count)), 'Different selected oriented face Gram matrix')
    return K


def select(archive, name):
    expected, anchor = EXPECTED[name]
    folder = archive/name
    binpath = folder/'material'
    raw = (folder/'manifest.json').read_bytes()
    require(sha256(raw).hexdigest()==expected, 'Different release run manifest')
    m = json.loads(raw)
    require(m['release']==RELEASE and m['run']==name, 'Different release or run')
    gec = (binpath/'geometry.json').read_bytes()
    require(sha256(gec).hexdigest()==m['files'][f'{name}/material/geometry.json']['sha256'],'Different geometry receipt')
    g = json.loads(gec)

    def mmap(file, dtype, columns):
        f=binpath/file
        require(f.stat().st_size==m['files'][f'{name}/material/{file}']['bytes'],f'{file} has different extent')
        return np.memmap(f,mode='r',dtype=dtype,shape=(g['owners'],columns))

    offsets = mmap('keys.u64','<u8',1)[:,0] if name.startswith('level202') else None
    core = mmap('core-mask.u8','u1',1)[:,0] if offsets is not None else None
    rows, nv, rv, ev = (mmap('rows.u8','u1',48), mmap('neighbors.u32','<u4',3),
                        mmap('reverse.u8','u1',3), mmap('electric.i8','i1',8))
    start = int(np.searchsorted(offsets,anchor)) if offsets is not None else anchor
    require(start < g['owners'] and (offsets is None or int(offsets[start])==anchor), 'Unknown registered search anchor')

    @cache
    def enrolled(a,s):
        b,t = int(nv[a,s]),int(rv[a,s])
        if b>=g['owners'] or t>=3 or (core is not None and not (core[a] and core[b])):
            return None
        require(int(nv[b,t])==a and int(rv[b,t])==s, 'Selected gateway is not reciprocal')
        if not ((int(rows[a,7])>>s)&(int(rows[b,7])>>t)&1):
            return None
        require(int(ev[a,s])!=-128 and int(ev[a,s])==-int(ev[b,t]), 'Missing opposite signed archive comparisons')
        return b,t

    @cache
    def face(a,s):
        cycle=[]
        begin=(a,s)
        for _ in range(6):
            e = enrolled(a,s)
            if e is None:
                return None
            cycle.append(a)
            a,t=e
            s=(t+1)%3
        return tuple(cycle) if (a,s)==begin and len(set(cycle))==6 else None

    def across(a,b):
        slots = np.flatnonzero(nv[b]==a)
        return face(b,int(slots[0])) if len(slots)==1 else None

    def e_set(ring):
        return set(edge(a,b) for a,b in sides(ring))

    pending = deque([(start,0)])
    seen = {start}
    distinct_centres, tries = set(),0
    match = None
    while pending and len(seen)<=3200:
        a,radius = pending.popleft()
        for s in range(3):
            ring=face(a,s)
            if ring is None or frozenset(ring) in distinct_centres:
                continue
            distinct_centres.add(frozenset(ring))
            outer = tuple(across(a1,b1) for a1,b1 in sides(ring))
            if any(f is None for f in outer):
                continue
            tries+=1
            for rotation in range(6):
                h = outer[rotation:]+outer[:rotation]
                c = ring[rotation:]+ring[:rotation]
                x = (c,*h)
                derived = [e_set(f) for f in x]
                if {(i,j) for i in range(7) for j in range(i+1,7) if derived[i]&derived[j]} != expected_graph(False):
                    continue
                for a1,b1 in sides(h[0]):
                    tail=across(a1,b1)
                    if tail is not None and [i for i,z in enumerate(derived) if z&e_set(tail)] == [1]:
                        match, selected_radius = (*x,tail), radius
                        break
                if match is not None:
                    break
            if match is not None:
                break
        if match is not None:
            break
        for s in range(3):
            b=int(nv[a,s]); t=int(rv[a,s])
            if b<g['owners'] and t<3 and b not in seen and (core is None or core[b]):
                require(int(nv[b,t])==a and int(rv[b,t])==s,'Nonreciprocal search edge')
                seen.add(b)
                pending.append((b,radius+1))
    require(match is not None, f'No 8-face comparison chart in bounded search {name}')
    K = gram(match)
    visited = sorted({q for f in match for q in f})
    fingerprint = sha256()
    for q in visited:
        fingerprint.update(q.to_bytes(8,'little'))
        for rows_ in (nv,rv,rows,ev):
            fingerprint.update(rows_[q].tobytes())
        if offsets is not None:
            fingerprint.update(offsets[q].tobytes())
            fingerprint.update(core[q].tobytes())
    observed = [[int(ev[a1,int(np.flatnonzero(nv[a1]==b1)[0])]) for a1,b1 in sides(f)] for f in match]
    full = lambda q:int(g.get('address_base','0'))+(int(offsets[q]) if offsets is not None else q)
    info = {'manifest_sha256':expected,'geometry_receipt_sha256':sha256(gec).hexdigest(),
            'search_seed_native_address':str(full(start)), 'search_seed_to_selected_distance':selected_radius,
            'whole_material_shards_rehashed':False, 'sampled_material_rows_sha256':fingerprint.hexdigest(),
            'sampled_named_owners':len(visited), 'balanced_preparation_distinct_from_archived_primary_flux':True,
            'named_faces_oriented':[[str(full(q)) for q in f] for f in match],
            'archive_primary_signed_flux_by_oriented_face':observed}
    return match,K,info


def traces(faces, mode):
    K = gram(faces)
    es = sorted({edge(a,b) for f in faces for a,b in sides(f)})
    graph = {a:set() for f in faces for a in f}
    for a,b in es:
        graph[a].add(b); graph[b].add(a)
    winding = ((3,1),(4,-1)) if mode=='cancel' else ((0,1),)
    require(mode in ('cancel','centre'),'Unregistered pulse preparation')
    home=min(set.intersection(*(set(faces[j]) for j,_ in winding)))
    references=sorted(set(graph)-set.union(*(set(faces[j]) for j,_ in winding)))[:3]
    require(len(references)==3,'No three parked charge references')
    routes={home:(home,)}
    queue=deque([home])
    while queue:
        a=queue.popleft()
        for b in sorted(graph[a]-routes.keys()):
            routes[b]=(b,*routes[a]);queue.append(b)
    initial=Counter()
    stocks=dict.fromkeys(graph,4)
    stocks[home]=5
    for a in references:
        stocks[a]=1
        for p,q in pairwise(routes[a]):
            initial[edge(p,q)] += 1 if p<q else -1
    expect={a:CHARGE_THIRDS[s] for a,s in stocks.items()}
    parked=ElectricField(es,initial,faces=faces)

    def run(sense):
        field=deepcopy(parked); stock=stocks.copy()
        for j,k in winding:
            k*=sense
            if not k:
                continue
            f=faces[j]; r=f.index(home); f=f[r:]+f[:r]
            if k<0:
                f=(f[0],*reversed(f[1:]))
            for a,b in sides(f):
                term=swap_term(stock[a],stock[b],field.read(a,b))
                stock[a],stock[b]=term.left,term.right
                field.apply_term(a,b,term)
        require(stock==stocks,'Circuit did not return its stock')
        output=[]
        for _ in range(6):
            require(dict(field.divergence())==expect,'Enclosed charge changed on free chart')
            require(all(field.read(a,b)==-field.read(b,a) for a,b in es),'Peer seam readouts disagree')
            output.append(sy.Matrix([sum(field.read(a,b) for a,b in sides(f)) for f in faces]))
            field.step(Q(1,3))
        return output

    pos,neg,zero = run(1),run(-1),run(0)
    diffs=[p-z for p,z in zip(pos,zero,strict=True)]
    require(all(n-z==-v for n,z,v in zip(neg,zero,diffs,strict=True)),'Signed launch control failed')
    active = sy.zeros(len(faces),1)
    for j,k in winding:
        active[j]=k
    require(diffs[0]==3*K*active,'Actual launch differs from signed face winding')
    require(diffs[1]==(sy.eye(len(faces))-K/9)*diffs[0],'First kick differs')
    require(all(c==(2*sy.eye(len(faces))-K/9)*b-a for a,b,c in zip(diffs[:-2],diffs[1:-1],diffs[2:],strict=True)),
            'Second-order curl comparison fails')
    return diffs


def pooled(n,groups):
    return sy.Matrix([[int(j in g) for j in range(n)] for g in groups])


def ranks(M,K):
    return [sy.Matrix.vstack(*[M*K**i for i in range(j+1)]).rank() for j in range(5)]


def held(readings,K):
    p,q = readings[:2]
    for target in readings[2:]:
        p,q = q,(2*sy.eye(K.rows)-K/9)*q-p
        require(q==target,'Held coarse circulation forecast fails')


def audit(archive):
    common, results = None,{}
    for name in EXPECTED:
        faces,K,notes=select(archive,name)
        strength = traces(faces[:7],'centre')
        before, after = traces(faces[:7],'cancel'),traces(faces,'cancel')
        M7 = pooled(7,[(0,),range(1,7)])
        M8 = pooled(8,[(0,),range(1,7),(7,)])
        symmetry = pooled(8,[(0,),(7,),(1,),(4,),(2,6),(3,5)])
        Q7=sy.Matrix([[6,-1],[-6,4]])
        Q8=(symmetry*K*symmetry.T)*(symmetry*symmetry.T).inv()
        require(M7*K[:7,:7]==Q7*M7 and symmetry*K==Q8*symmetry,'Claimed closed coarse dynamics fails')
        require(ranks(M7,K[:7,:7])==[2]*5 and ranks(M8,K)==[3,4,5,6,6],'Observable rank unexpectedly changes')
        require(all(M7*x==sy.zeros(2,1) for x in before),'Symmetric coarse control resolves forbidden change')
        require([M8*x for x in after[:3]]==[sy.zeros(3,1),sy.zeros(3,1),sy.Matrix([0,0,-sy.Rational(1,27)])],
                'First two coarse samples no longer hide the perturbation')
        pos = [M7*x for x in strength]
        require(pos[0]!=sy.zeros(2,1),'Positive coarse response not resolved')
        held(pos,Q7)
        signed_six = [symmetry*x for x in after]
        held(signed_six,Q8)
        low_band_check = [max((6*sy.eye(k.rows)-k)**2*sy.ones(k.rows,1)) for k in (K[:7,:7],K)]
        require(low_band_check==[18,19] and max(low_band_check)<25, 'Low free modes are not excluded')
        model={'symmetric_star':{'closure_of_CtE_in_centre_and_ring_sum':Q7.tolist(),
                                 'centre_launch_coarse_readouts_first_six':[[str(q) for q in x] for x in pos],
                                 'held_future_samples_from_first_two':4,'max_row_sum_of_face_adjacency_squared':18},
               'star_plus_tail':{'closure_in_six_orbit_sums':Q8.tolist(),
                                 'krylov_observable_rank_first_five_spans':ranks(M8,K),
                                 'held_future_samples_from_first_two_six_coordinate_records':4,
                                 'max_row_sum_of_face_adjacency_squared':19,
                                 'signed_coarse_readouts_first_six':[[str(q) for q in M8*x] for x in after],
                                 'fine_face_circulations_first_six':[[str(q) for q in x] for x in after]}}
        model=json.loads(json.dumps(model,default=lambda a:int(a)))
        if common is None:
            common=model
        else:
            require(model==common,'Matched coarse or fine histories do not agree across levels')
        results[name]=notes
    return {'release':RELEASE,'runs':results,'identical_prepared_readout_model':common,
            'scope':'Declared free electric aperture after booked matched charged windings, not a natural full sphere field history, expanding geometry or physical time.'}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--verify',action='store_true')
    opt=p.parse_args()
    raw=json.dumps(audit(opt.archive),sort_keys=True,indent=2)+'\n'
    if opt.verify:
        require(raw==Path(__file__).with_name('receipt.json').read_text(),'Run differs from registered bounded receipt')
        print('Verified shared coarse electric closure and exact held-read failure on Levels 10, 13 and 202.')
    else:
        print(raw,end='')
