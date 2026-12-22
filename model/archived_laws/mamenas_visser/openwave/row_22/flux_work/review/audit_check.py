"""Independent source/gateway/Gauss/work audit. No producer imports."""
from collections import Counter,deque
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm
from scipy.stats import beta

TAIL=.01/(2*131072)
GOLD=(1+math.sqrt(5))/2


def interval(k,n):
    lo=beta.ppf(TAIL,k,n-k+1) if k else 0.
    hi=beta.isf(TAIL,k+1,n-k) if k<n else 1.
    return (float(lo),float(hi))


def energy(count,cal,m):
    y=interval(count[-1],sum(count))
    p=[interval(c[-1],sum(c)) for c in cal]
    ext=[m*(a-b)/(c-b) for a in y for b in p[0] for c in p[1]]
    return max(0,min(ext)),min(m,max(ext))


def rot(s):
    a=np.array([0,1,GOLD]);b=np.array([1,GOLD,0])
    x,y,z=-(np.pi/5)*(s*(a+b)/4+s*s*np.cross(a,b)/8)
    return expm([[0,-z,y],[z,0,-x],[-y,x,0]])


def writer(station,shots,pilots):
    w=station['writer']
    banks={}
    for tag in ('charged_runs','null_runs','tracial_runs','unfiltered_null'):
        entries=w[tag]
        for i,r in enumerate(entries):
            a,b,c=r['minus']
            s=math.sqrt(max(0.,2*(2*c-a-b)/pilots))
            assert abs(s-r['s'])<2e-10
            if tag=='null_runs':assert (s==0)==(i==len(entries)-1)
        banks[tag]=s
    ch,neutral=banks['charged_runs'],banks['null_runs']
    eigen,axes=np.linalg.eig(rot(ch))
    x=axes[:,np.argmin(abs(eigen-1))];y=axes[:,np.argmax(np.angle(eigen))]
    xy,yx=np.kron(x,y),np.kron(y,x)
    even=(xy+yx)/np.sqrt(2);odd=(xy-yx)/np.sqrt(2)
    sw=np.eye(9).reshape(3,3,9).transpose(1,0,2).reshape(9,9)
    po=(np.eye(9)-sw)/2
    settings={'neutral_neutral':(neutral,neutral,6),'charged_neutral':(ch,neutral,6),
             'neutral_charged':(neutral,ch,6),'charged_charged':(ch,ch,6),
             'parked_charge':(neutral,neutral,6),'three_visits':(ch,neutral,3),
             'tracial_charge':(banks['tracial_runs'],neutral,6),'unfiltered_neutral':(banks['unfiltered_null'],neutral,6)}
    for key,(a,b,steps) in settings.items():
        op=np.kron(np.linalg.matrix_power(rot(a),steps),np.linalg.matrix_power(rot(b),steps))
        for i,v in enumerate((even,odd)):
            out=op@v;rate=float(np.vdot(out,po@out).real)
            r=w['contacts'][key]['original'][i]
            k,n=r['sharp_minus_plus'];lo,hi=interval(k,n+k)
            assert lo-1e-11<=rate<=hi+1e-11,(key,rate,lo,hi)
            expect=[abs(np.vdot(even,out))**2,abs(np.vdot(odd,out))**2]
            for j,p in enumerate(expect):
                lo,hi=interval(r['even_odd_other'][j],shots)
                assert lo-1e-11<=p<=hi+1e-11
    h=station['hardware']
    for k,row in h['one_two_three_like_charge_final_minus_plus'].items():
        op=np.kron(np.linalg.matrix_power(rot(ch),6*int(k)),np.eye(3))
        v=op@even;p=float(np.vdot(v,po@v).real);lo,hi=interval(row[0],sum(row))
        assert lo-1e-11<=p<=hi+1e-11
    for label,flag in [('charged_neutral/active',1),('charged_neutral/park',2),
                       ('neutral_neutral/active',0),('neutral_neutral/park',0)]:
        b=h['receiver'][label]['field_receiver_00_01_10_11']
        assert interval(b[flag],sum(b))[0]>.99999
    transfer=np.zeros((81,81))
    for a in range(9):
        for b in range(9):transfer[9*b+a,9*a+b]=1
    donor=np.kron(po,np.eye(9));receiver=np.kron(np.eye(9),po)
    assert np.array_equal(transfer.T@donor@transfer,receiver)
    assert np.array_equal(transfer.T@(donor+receiver)@transfer,donor+receiver)
    # The mediator and the hit stock have this marginal after the first
    # sharp negative. The other data stock is untouched and still has D.
    D=np.diag([.5,.5,0.]);rho=po@np.kron(D,np.eye(3)/3)@po
    post=np.trace(rho.reshape(3,3,3,3),axis1=0,axis2=2)/np.trace(rho)
    assert np.max(abs(post-(np.eye(3)+D)/4))<1e-14
    # Keep the spectator second data register of an actual encoded
    # two-link superposition when checking the first conditioned contact.
    data0=np.eye(9)[:,1];data1=np.eye(9)[:,3]
    pair=(data0+data1)/np.sqrt(2)
    tri=np.kron(np.outer(pair,pair),np.eye(3)/3)
    perm=np.eye(27).reshape(3,3,3,27).transpose(2,1,0,3).reshape(27,27)
    proj=(np.eye(27)-perm)/2
    after=proj@tri@proj
    marginal=np.einsum('abcaec->be',after.reshape((3,)*6))/np.trace(after)
    assert np.max(abs(marginal-D))<1e-15
    factors=[1/12,.25*(1-np.trace(post@post))/2]
    for kind,m in station['meter'].items():
        assert np.allclose(factors,m['ready_factors'],atol=1e-10)
        for axis in ('X','Y'):
            bins=m['parity_raw_XY_by_working_links']['1'][axis]
            if kind not in ('balanced','inverse'):continue
            y=(bins[0]-bins[1])/(bins[0]+bins[1])
            assert abs(y-(0 if axis=='X' else -1 if kind=='balanced' else 1))<.001
    for name,c in h['centre_or_real_XY'].items():
        expected={'native_real_normalized_trace':complex(np.trace(rot(ch))/3),
                  'supplied_fundamental_centre':np.exp(2j*np.pi/3),
                  'supplied_three_fundamentals':1}[name]
        for a,p in zip(c,((1+expected.real)/2,(1+complex(expected).imag)/2)):
            lo,hi=interval(a[0],sum(a));assert lo-1e-10<=p<=hi+1e-10


def reduce_masks(face_masks):
    pivots={}
    for initial in face_masks:
        v=initial
        while v and v.bit_length() in pivots:v^=pivots[v.bit_length()]
        if v:pivots[v.bit_length()]=v
    return list(pivots.values())


def visit_mesh(data,raw,cells,root):
    with np.load(root/f'model/executable_model/carriers/FEDERATION_LEVEL{(20,80,320).index(cells)}.npz') as f:
        gateway=sorted((int(a),int(b)) for a,b in f['edges'] if a//12!=b//12)
    g=data['geometry'][str(cells)];links=[tuple(pair) for pair in g['edges']]
    mapping={tuple(sorted((a//12,b//12))):tuple(sorted((a,b))) for a,b in gateway}
    assert sorted(mapping)==links and [mapping[e] for e in links]==list(map(tuple,g['gateways']))
    assert len({x for edge in gateway for x in edge})==2*len(links)
    index={e:i for i,e in enumerate(links)};m=len(index);adj=[set() for _ in range(cells)]
    for a,b in links:adj[a].add(b);adj[b].add(a)
    assert all(len(a)==3 for a in adj)
    dist={0:0};todo=deque([0])
    while todo:
        u=todo.popleft()
        for v in adj[u]:
            if v not in dist:dist[v]=dist[u]+1;todo.append(v)
    def mask(path):
        result=0
        for a,b in zip(path,path[1:]):result^=1<<index[tuple(sorted((a,b)))]
        return result
    faces=g['faces'];inc=Counter()
    for f in faces:
        assert len(f) in (5,6) and len(set(f))==len(f)
        inc.update(tuple(sorted((a,b))) for a,b in zip(f,f[1:]+f[:1]))
    assert set(inc)==set(links) and set(inc.values())=={2}
    independent=reduce_masks(mask(f+f[:1]) for f in faces)
    assert len(independent)==m-cells+1==g['cycle_space_rank']
    sectors=[0]
    if cells==20:
        for f in independent:sectors.extend([s^f for s in sectors])
        assert len(set(sectors))==2048
    b=raw['boards'][str(cells)];held=b['held_work'];cal=held['even_odd_raw_work_calibrations']
    before=None;steps=[];screen_max=0
    for d in range(max(dist.values())+1):
        row=held['distances'][str(d)];u,v=row['pins']
        assert u==0 and dist[v]==d
        path=row['shortest_route'];detour=row['face_detour'];h=mask(path);loop=mask(detour)
        assert path[0]==0 and path[-1]==v==detour[0]==detour[-1] and len(path)==d+1
        for name,target in [('minimum',h),('same_ends_plus_one_closed_loop',h^loop),('undo_loop',h),
                           ('released_auxiliary_screens_the_pins',0),('fusion_by_retrace',0)]:
            c=row[name]
            boundary=0
            for k,(a,bv) in enumerate(links):
                if (target>>k)&1:boundary^=(1<<a)^(1<<bv)
            assert int(c['incident_boundary'],16)==boundary and c['ideal_odd_count']==target.bit_count()
            lo,hi=energy(c['work_original'],cal,m)
            assert lo-1e-10<=target.bit_count()<=hi+1e-10
            if name=='released_auxiliary_screens_the_pins':screen_max=max(screen_max,hi)
            if name=='minimum':current=(lo,hi)
        if before:
            steps.append((current[0]-before[1],current[1]-before[0]))
        before=current
        if cells==20:
            hist=[0]*(m+1)
            for s in sectors:hist[(h^s).bit_count()]+=1
            expected=raw['finite20_closed_face_bath'][str(d)]
            assert hist==expected['exact_histogram_all_fields']
            assert next(i for i,x in enumerate(hist) if x)==d
            for t,row in expected['thermal'].items():
                weights=np.asarray(hist)*np.exp(-float(t)*(np.arange(m+1)-d))
                assert abs(row['thermal_mean']-np.dot(np.arange(m+1),weights)/sum(weights))<2e-9
    shots=b['source_transport']['stops']['32']
    assert shots['gauss_agree_disagree_unresolved']==[4096,0,0]
    issued=b['source_transport']['transposition_dispositions_by_stock']
    success=sum(sum(v[-2:]) for v in issued.values())
    assert success==b['source_transport']['total_transpositions_including_idle_offers']
    admission={'hole':1/3,'blank':1/4,'link':1/4,'charge':(1-raw['writer']['purity'])/2}
    for kinds,row in issued.items():
        one,two=[admission[x] for x in kinds.split(',')]
        observed=sum(row[-2:])/sum(row)
        rate=one*two/2
        assert abs(observed-rate)<max(.004,9*math.sqrt(rate/sum(row)))
    return [max(dist.values()),min(x[0] for x in steps),max(x[1] for x in steps),screen_max]


def main():
    root=Path(sys.argv[1] if len(sys.argv)>1 else '.').resolve()
    source=root/'model/candidate_laws/mamenas_visser/openwave/row_22/flux_work'
    blob=(source/'RECORDS.json').read_bytes();data=json.loads(blob)
    assert hashlib.sha256(blob).hexdigest()==json.loads((source/'INFERENCE.json').read_bytes())['records_sha256']
    result={}
    for lab,station in data['stations'].items():
        writer(station,data['local_originals'],data['pilots'])
        result[lab]={str(n):visit_mesh(data,station,n,root) for n in (20,80,320)}
    print(json.dumps(result,sort_keys=True))


if __name__=='__main__':main()
