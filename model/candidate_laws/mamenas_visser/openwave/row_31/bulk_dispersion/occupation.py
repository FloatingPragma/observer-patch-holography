"""Check which material stays localized when complete random-edge records are pooled."""
import argparse
import json
from itertools import combinations
from pathlib import Path
import numpy as np
from model.executable_model import carrier
from .bulk import STEP,gamma,low

HERE=Path(__file__).resolve().parent


def sample():
    source=json.loads((HERE/'results.json').read_text())
    out={}
    for board in (carrier.cell(),*(carrier.federation(i) for i in range(3))):
        row=source['boards'][str(board.cells)]
        edges=np.array(board.seams);a,b=edges.T;ne=len(a)
        h=np.array(row['source_profile']);ph=-gamma(np.sqrt(2)*h)
        roots,modes,_=low(board.laplacian(),ph,-float(gamma(np.sqrt(2)/board.n)),8)
        assert all(any(c not in e and d not in e for c,d in board.seams) for e in board.seams)
        peak=np.ptp(ph)
        assert peak>1e-6
        from scipy.sparse.csgraph import shortest_path
        r=shortest_path(board.adjacency(),indices=0,unweighted=True).astype(int)
        rec={'each_edge_has_disjoint_partner':True,'source_phase_range':float(peak),'modes':{}}
        for i in (0,1,4):
            v=modes[:,i];f=np.exp(1j*ph)*v
            p=abs(v)**2
            propagated=p.copy()
            gradient=(f[a]-f[b])*STEP/2
            np.add.at(propagated,a,(abs(f[a]+gradient)**2-p[a])/ne)
            np.add.at(propagated,b,(abs(f[b]-gradient)**2-p[b])/ne)
            q=np.bincount(r,weights=p);qp=np.bincount(r,weights=propagated)
            labs={}
            for lab in (311823,311857):
                rng=np.random.default_rng([lab,board.n,4011,i])
                n=2**30;ad=int(rng.binomial(n,1/64))
                pre=rng.multinomial(n,q/q.sum()).tolist()
                post=rng.multinomial(ad,qp/qp.sum()).tolist()
                assert max(abs(np.array(pre)/n-q))<.0002 and max(abs(np.array(post)/ad-qp))<.0008
                labs[str(lab)]={'preparation_radius_counts':pre,'one_gate_radius_counts':post,'one_gate_refused':n-ad}
            rec['modes'][str(i)]={'preparation_radial_weights':q.tolist(),'after_one_grant_radial_weights':qp.tolist(),'labs':labs}
        if board.n==12:
            ident=np.eye(12);superop=np.zeros((144,144),complex)
            for a,b in board.seams:
                dif=(ident[a]-ident[b])/np.sqrt(2)
                u=(ident+STEP*np.outer(dif,dif))@np.diag(np.exp(1j*ph))
                superop+=np.kron(u,u.conjugate())/ne
            values=np.linalg.eigvals(superop)
            mods=np.sort(abs(values))
            assert abs(mods[-1]-1)<2e-13 and mods[-2]<1-1e-6
            fixed=np.eye(12)/12
            np.testing.assert_allclose(superop@fixed.ravel(),fixed.ravel(),atol=5e-16)
            w=modes[:,0];rho=np.outer(w,w.conj()).ravel()
            instead={}
            for t in (0,100,1000,10000,100000):
                post=(np.linalg.matrix_power(superop,t)@rho).reshape(12,12)
                instead[str(t)]=float(np.linalg.norm(post-fixed))
            rec['finite_channel_second_modulus']=float(mods[-2])
            rec['inferred_density_distance_vs_uniform']=instead
        out[str(board.cells)]=rec
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group()
    g.add_argument('--write',action='store_true');g.add_argument('--check',action='store_true')
    a=p.parse_args()
    from .__main__ import rounddata
    text=json.dumps(rounddata(sample()),indent=1)+'\n';file=HERE/'occupation.json'
    if a.write:file.write_text(text)
    elif text!=file.read_text():raise SystemExit('address return evidence changed')
    print('All four bulk address instruments and the one-cell stationary channel reproduced.')
