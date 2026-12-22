"""Same-source three-stock filtering, neutral-representation and broken-cloud controls."""
from collections import deque
from itertools import combinations,permutations,product
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from .medium import EDGES,FACES,SEEDS,SHOTS,take

EYE=np.eye(3)
STEPS=(1,2,3,4,6)
VOLUME=np.zeros((3,)*3)
for p in permutations(range(3)):
    VOLUME[p]=(-1)**sum(p[i]>p[j] for i,j in combinations(range(3),2))/math.sqrt(6)
V=VOLUME.ravel()
P0=np.outer(V,V)
ID=np.eye(27)
SW=[ID.reshape((3,3,3,27)).swapaxes(i,j).reshape(27,27) for i,j in [(0,1),(1,2),(0,2)]]
NEG=[(ID-u)/2 for u in SW]


def address_cover():
    cover=next(combo for combo in combinations(FACES,4) if len(set(i for t in combo for i in t))==12)
    cohorts=[]
    home=next(t for t in cover if 0 in t)
    for hops,B in zip((1,3,14,32,64),(carrier.cell(),carrier.cell(),*(carrier.federation(i) for i in range(3)))):
        D={0:0}; queue=deque([0])
        while queue:
            u=queue.popleft()
            for x in B.neighbours[u]:
                if x not in D:
                    D[x]=D[u]+1;queue.append(x)
        end=min(n for n,d in D.items() if d==hops and n not in home)
        second=next(t for t in cover if end%12 in t)
        cohorts.append({'cells':B.cells,'pins':[0,end],'distance':hops,'port_slots':[home.index(0),second.index(end%12)],
                        'number_of_identical_triangular_instruments':4*B.cells})
    return cover,cohorts


def place(ray,site):
    # Source at any one of the three real vertices of the same fixed instrument.
    base=np.kron(ray,np.eye(9)/9).reshape((3,)*6)
    return base.swapaxes(0,site).swapaxes(3,site+3).reshape(27,27)


def returned(mat,site):
    rest=[j for j in range(3) if j!=site]
    axes=[site,*rest,site+3,*(j+3 for j in rest)]
    return np.trace(mat.reshape((3,)*6).transpose(axes).reshape(3,9,3,9),axis1=1,axis2=3)


def endpoints(K):
    q=float(np.trace(K@K.T)/27)
    clouds={}
    for site in range(3):
        effects=[]
        for i,j in product(range(3),repeat=2):
            M=np.outer(EYE[i],EYE[j])
            full=K@place(M,site)@K.T
            soft=returned(full,site)/q
            if i==0 and j==0:
                a=float((3*soft[0,0]-1)/2)
            expected=a*M+(1-a)*np.trace(M)*EYE/3
            np.testing.assert_allclose(soft,expected,atol=2e-13)
            effects.append(np.trace(full))
        np.testing.assert_allclose(np.array(effects).reshape(3,3),q*EYE,atol=2e-14)
        clouds[str(site)]=a
    return clouds


def representation():
    W=VOLUME.reshape(3,9).T*math.sqrt(3)
    assert np.max(abs(W.T@W-EYE))<3e-15
    max_err=0.
    phase=np.exp(2j*math.pi/3)
    for a,b in [f for edge in EDGES for f in (edge,edge[::-1])]:
        for s in (0.,.71,math.sqrt(2)):
            full=sum(law.seam_kraus((a,b),s))
            R=full[:3,:3]
            np.testing.assert_allclose(full[:3,3:],0,atol=1e-14)
            np.testing.assert_allclose(full[3:,:3],0,atol=1e-14)
            assert np.linalg.norm(R.imag)<1e-13 and abs(np.linalg.det(R)-1)<1e-13
            native=np.kron(R,R.conj())
            lifted=np.kron(R,native)
            d=max(np.max(abs(native@W-W@R)),np.linalg.norm(lifted@V-V))
            max_err=max(max_err,float(d))
    # A supplied SU(3) centre acts on the conjugate host with conjugate phase.
    centre=phase*EYE
    op=np.kron(centre,centre.conj())
    np.testing.assert_allclose(op,np.eye(9),atol=1e-14)
    net=complex(V@np.kron(centre,op)@V)
    three=complex(V@np.kron(centre,np.kron(centre,centre))@V)
    return {'tested_orders_and_exposures':180,'largest_intertwiner_or_volume_error':max_err,
            'neutral_pair_centre_XY':[1.,0.],'changed_probe_plus_neutral_host_centre_XY':[net.real,net.imag],
            'three_fundamental_control_XY':[three.real,three.imag]}


def bridge(rho):
    # Both neighbouring local specimens are individually admitted. Follow the
    # actual +/- projectors on the crossing pair, retaining their full sign.
    state=np.kron(rho,rho)
    v=np.kron(V,V)
    swapped=v.reshape((3,)*6).swapaxes(0,3).ravel()
    both=[]
    for sign,total in [(1,2/3),(-1,1/3)]:
        branch=(v+sign*swapped)/2
        restored=float(branch@state@branch)
        both.extend([restored,total-restored])
    return both


def run():
    cover,cohorts=address_cover()
    rep=representation()
    # The lexicographically first physical crossing between the first slots of
    # two different resident tiles. This selection uses geometry alone.
    first_slots={face[0]: face for face in cover}
    edge=next(e for e in EDGES if all(v in first_slots for v in e))
    bridge_hardware={'edge':edge,'tiles':[first_slots[v] for v in edge],'slots':[0,0]}
    prefix=ID.copy()
    previous=1.
    refusals=[]
    rounds={}
    for t in range(1,max(STEPS)+1):
        for neg in NEG[:2]:
            prefix=neg@prefix
            survival=float(np.sum(prefix*prefix)/27)
            refusals.append(previous-survival)
            previous=survival
        if t not in STEPS:continue
        rho=prefix@prefix.T/(27*survival)
        f=float(V@rho@V)
        hom=1+8*2.**(-4*t+2)
        np.testing.assert_allclose([survival,f],[hom/27,1/hom],atol=2e-14)
        rounds[str(t)]={'refusal_or_survival':refusals.copy()+[survival],'single_success':survival,
                        'local_volume_conditional':f,'both_success':survival**2,'both_volume_given_success':f**2,
                        'one_source_information_factors':endpoints(prefix)}
    newest=prefix@prefix.T/np.sum(prefix*prefix)
    bridge6=bridge(newest)
    perfect=bridge(P0)
    np.testing.assert_allclose(perfect,[4/9,2/9,1/9,2/9],atol=2e-14)
    idle=rounds['6']['local_volume_conditional']**2
    labs={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed+40)
        controls={}
        for name,val in rep.items():
            if 'XY' in name:
                controls[name]=[take(rng,[(1+v)/2,(1-v)/2]) for v in val]
        # Use original starts for all two-cloud, conditional tomography and bridge outcomes.
        both=rounds['6']['both_success']
        joint=take(rng,[1-both,*[both*x for x in bridge6]])
        parked=take(rng,[1-both,both*idle,both*(1-idle)])
        runs={}
        for co in cohorts:
            slots=co['port_slots']; out={}
            for tt,item in rounds.items():
                a,b=[item['one_source_information_factors'][str(x)] for x in slots]
                q=item['both_success']; f=item['both_volume_given_success']
                frame={}
                for name,F in [('trace',1),('cyclic',0)]:
                    remote=1/9+a*b*(F-1/9)
                    frame[name]={'joint_volume_first_herald_other_yes_no':take(rng,[1-q,q*f,q*(1-f)]),
                                 'old_remote_trace_first_herald_other_yes_no':take(rng,[1-q,q*remote,q*(1-remote)])}
                frame['single_tile_all_original_dispositions']=take(rng,item['refusal_or_survival'])
                out[tt]=frame
            runs[str(co['distance'])]=out
        labs[str(seed+40)]={'centre':controls,'runs':runs,'bridge_refusal_plus_both_other_minus_both_other':joint,
                            'bridge_parked_refusal_yes_no':parked}
    return {'cover':cover,'cohorts':cohorts,'rounds':rounds,'representation':rep,'bridge_hardware':bridge_hardware,
            'perfect_cloud_bridge':perfect,'realized_six_round_bridge':bridge6,'simulated_stations':labs}
