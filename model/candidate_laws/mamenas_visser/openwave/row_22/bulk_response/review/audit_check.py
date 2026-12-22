"""Independent stationary lineage, local-cloud spectra and static energy on routed pins."""
import argparse
from fractions import Fraction
from itertools import combinations,permutations,product
import json,math,sys
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh


def pin(n,d):
    """Direct opposite-pin compression on the entire 2^(n-2) Hilbert space."""
    free=[j for j in range(n) if j not in (0,d)]
    bits=np.array([[int(j==d) if j in (0,d) else (w>>free.index(j))&1 for j in range(n)]
                  for w in range(2**len(free))])
    labels=np.arange(len(bits))
    H=np.zeros((len(bits),len(bits)))
    for a in range(n):
        b=(a+1)%n
        different=bits[:,a]!=bits[:,b]
        i=labels[different]
        H[i,i]+=.5
        if a in free and b in free:
            j=i^(1<<free.index(a))^(1<<free.index(b))
            H[i,j]-=.5
    return float(eigh(H,subset_by_index=[0,0],eigvals_only=True)[0])


def run(root):
    b=root/'model/candidate_laws/mamenas_visser/openwave'
    path=b/'row_22/bulk_response'
    data=json.loads((path/'RECORDS.json').read_text())
    med=data['stationary_material'];edges=[tuple(e) for e in med['offered_edges']]
    pairs=list(combinations(range(12),2))
    assert len(edges)==30 and len(med['observed_faces'])==20
    dishes={'trace':1,'cyclic':0,'dephased_trace':1,'dephased_cyclic':0,'independent':1/3}
    n=med['shots'];eps=math.sqrt(math.log(2*32768/.01)/(2*n))
    banks=0;sibling_report=[]
    def swapped(pair,e):
        a,b=e
        return tuple(sorted(b if x==a else a if x==b else x for x in pair))
    for dist,arr in med['stationary_cases'].items():
        src=tuple(arr['address'])
        # Backward two-particle ancestry. On reload, separate terminal contacts
        # are cut, except a simultaneous source pair retains the common parent.
        P=np.zeros((66,66));rhs=np.zeros(66)
        for i,ab in enumerate(pairs):
            if set(ab).isdisjoint(src): P[i,i]+=1/31
            elif ab==src:rhs[i]=1/31
            for e in edges:
                P[i,i]+=1/62
                P[i,pairs.index(swapped(ab,e))]+=1/62
        w=np.linalg.solve(np.eye(66)-P,rhs)
        np.testing.assert_allclose(w,[float(Fraction(s)) for s in arr['sibling_weights']],atol=2e-14)
        sibling_report.append({'distance':int(dist),'interior_minmax':[float(min(w[i] for i,e in enumerate(pairs) if e in edges and set(e).isdisjoint(src))),float(max(w[i] for i,e in enumerate(pairs) if e in edges and set(e).isdisjoint(src)))]})
        for lab in med['simulated_stations'].values():
            for source,single in dishes.items():
                raw=lab[dist][source]
                def swapmean(e):return 1/3+(single-1/3)*w[pairs.index(tuple(sorted(e)))]
                for e in edges:
                    k=','.join(map(str,e));row=raw['edges'][k]
                    a,bn=row['negative']
                    assert a+bn==n and abs(a/n-(1-swapmean(e))/2)<eps
                    banks+=1
                    if set(e).isdisjoint(src):
                        post=sum(row['two_signs'][2:])/n
                        assert abs(post-(1-swapmean(e))/2)<eps
                        ps=np.array(row['two_signs'])/n
                        first=ps[0]+ps[1];second=ps[0]+ps[2]
                        assert ps[0]-first*second>.025
                        rr=np.array(row['reset_between'])/n
                        assert abs(rr[0]-(rr[0]+rr[1])*(rr[0]+rr[2]))<.002
                for triple in med['observed_faces']:
                    k=','.join(map(str,triple));row=raw['faces'][k]
                    sw=sum(w[pairs.index(pp)] for pp in combinations(triple,2))
                    cy=1/9+(single/3-1/9)*sw
                    prob=(1-sw)/27+sw*(1-single)/18
                    assert abs(row['volume_singlet'][0]/n-prob)<eps
                    assert abs(row['cycle_X'][0]/n-(1+cy)/2)<eps and abs(row['cycle_Y'][0]/n-.5)<eps
                    banks+=3
    # Full odd operators for the three-spin resident and broken bridge.
    eye=np.eye(27)
    F=[eye.reshape(3,3,3,27).swapaxes(a,b).reshape(27,27) for a,b in ((0,1),(1,2))]
    volume=np.zeros((3,3,3))
    for t in permutations(range(3)):
        volume[t]=(-1)**sum(t[i]>t[j] for i,j in combinations(range(3),2))/math.sqrt(6)
    sing=volume.ravel()
    cycle=(eye-F[1])@(eye-F[0])/4
    for rs,r in data['screening']['rounds'].items():
        k=np.linalg.matrix_power(cycle,int(rs))
        rho=k@k.T;g=np.trace(rho)/27;v=sing@rho@sing/np.trace(rho)
        assert abs(g-r['single_success'])<1e-11 and abs(v-r['local_volume_conditional'])<1e-11
    two=np.kron(sing,sing).reshape((3,)*6);cross=two.swapaxes(0,3)
    ret=[]
    for i in (1,-1):
        wave=(two+i*cross)/2
        total=np.vdot(wave,wave).real
        intact=abs(np.vdot(two,wave))**2
        ret.extend([intact,total-intact])
    np.testing.assert_allclose(ret,data['screening']['perfect_cloud_bridge'],atol=1e-12)
    pinned={}
    for length in (5,10,20):
        out={}
        for r in range(1,length//2+1):
            lower=sum(1/(2*(4*l-3)) for l in (r,length-r))
            upper=sum(l*(1-math.cos(math.pi/l))/4 for l in (r,length-r))
            exact=pin(length,r) if length<=10 else None
            if exact is not None: assert lower-1e-12<=exact<=upper+1e-12
            out[str(r)]=[lower,upper,exact]
        pinned[str(length)]=out
    assert pinned['10']['1'][2]>pinned['10']['5'][2]
    assert pinned['20']['1'][0]>pinned['20']['10'][1]
    sys.path.insert(0,str(root.resolve()))
    from model.executable_model import carrier
    spatial_board=carrier.federation(0)
    # Independent swap-word contraction in the complete 3×3×3 polarization
    # registers. Contracting two live sharp signs against the ancilla
    # preparation and return uses its diagonal weights, including actual hand phase.
    f=np.eye(27).reshape(3,3,3,27)
    s1=f.swapaxes(0,1).reshape(27,27)
    s2=f.swapaxes(1,2).reshape(27,27)
    word=(np.eye(27)-s2)@(np.eye(27)-s1)/4
    code=np.array([np.kron(x,y) for x in np.eye(3)[:2] for y in np.eye(3)[:2]]).T
    flip=np.eye(4).reshape(2,2,4).swapaxes(0,1).reshape(4,4)
    combined=json.loads((b/'observer_metrology/mediated_exchange/RESULTS.json').read_text())
    for lab in combined['mediator']['stations'].values():
        for name in ['balanced','conjugate','odd_energy_read']:
            mode=lab['modes'][name]
            u=mode['u'];z=np.exp(1j*mode['angular_calibration']['circular_phase'])
            block=word.reshape(3,3,3,3,3,3)
            reduced=sum(weight*block[:,j,:,:,j,:].reshape(9,9) for j,weight in enumerate([1,1,u*z]))/(2+u)
            np.testing.assert_allclose(code.T@reduced@code,(u*z*np.eye(4)+flip)/(4*(2+u)),atol=2e-14)
    successes=0
    routes_checked=0
    for length,ring in combined['spatial']['rings'].items():
        n=int(length)
        for sepd,limits in pinned[length].items():
            measured=ring['pinned'][sepd]
            assert abs(measured['entangled_lower']-limits[0])<1e-12
            assert abs(measured['twist_upper']-limits[1])<1e-12
            if limits[2] is not None:
                assert abs(measured['exact_small_ring_minimum']-limits[2])<1e-12
            for lab,obs in ring['observers'].items():
                mode=combined['mediator']['stations'][lab]['modes']['odd_energy_read']
                u=mode['u'];z=np.exp(1j*mode['angular_calibration']['circular_phase'])
                even,odd=[abs(u*z+s)**2/(16*(2+u)**2) for s in (1,-1)]
                for parity,y in [('even',even),('odd',odd)]:
                    assert abs(y-mode['preparations'][parity]['conditional_sign_return_or_fail']['--'][0])<2e-12
                cost=limits[1]/n
                prob=((1-cost)*even+cost*odd)/81
                counts=obs['twist_bond_readiness_timeout_then_sign_and_return'][sepd]
                shots=combined['spatial']['shots_per_random_bond_read']
                assert sum(counts)==shots and counts[1]==0
                tail=math.log(2*128/.01)
                assert abs(counts[-2]/shots-prob)<math.sqrt(2*prob*tail/shots)+2*tail/(3*shots)+1e-15
                successes+=1
    return {'stationary_compared_edges_and_faces':banks,'sibling_strengths':sibling_report,
            'routed_bonds':routes_checked,'live_word_matrix_verified':True,'twist_meter_gates':successes,'perfect_cloud_bridge':ret,'independent_opposite_pin_bounds':pinned}
if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('root',type=Path)
    print(json.dumps(run(cli.parse_args().root),indent=2))
