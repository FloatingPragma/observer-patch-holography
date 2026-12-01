"""Compile measured, booked gauge arms from the current native cell and its signed pulse words."""
import argparse, hashlib, itertools, json, struct, sys
from pathlib import Path
import numpy as np

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rer', type=Path, required=True)
    parser.add_argument('--repair', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    sys.path[:0] = [str(args.rer.resolve()), str((args.repair/'gauge').resolve())]
    from model.executable_model import carrier
    from model.experiments.joined_seam.current_epoch import oriented_cell_frames, probe_blades
    from pointed_chart import AmbiguousFrame, choose_frame
    real, other = (np.array(x.evalf(), dtype=float).T for x in oriented_cell_frames())
    real /= np.linalg.norm(real,axis=1)[:,None]
    other /= np.linalg.norm(other,axis=1)[:,None]
    pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
    projectors = []
    for v,w in zip(real,other,strict=True):
        x,y,z=v
        cross=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        p=np.zeros((5,5),complex); q=p.copy()
        p[:3,:3]=(np.eye(3)-np.outer(v,v)-1j*cross)/2
        q[3:,3:]=(np.eye(2)+np.einsum('i,ijk->jk',w,pauli))/2
        projectors.append((p,q))
    def pulse(p,t):
        P,Q=projectors[p]
        return np.eye(5) + np.expm1(1j*t)*P + np.expm1(-1j*t)*Q
    H=np.array([p-q for p,q in projectors])
    if np.linalg.matrix_rank(H.reshape(12,25))!=12:
        raise ValueError("Native generators lost rank")
    opposite=[int(np.argmin(np.linalg.norm(real+v,axis=1))) for v in real]
    rot=np.array([pulse(opposite[p],-2*np.pi/5)@pulse(p,2*np.pi/5) for p in range(12)])
    exact=json.loads((args.repair/'gauge/atomic-rechart.json').read_text())
    rows=exact['port_maps_and_native_word_witnesses']
    proper=[tuple(x['map']) for x in rows]
    def inverse(m):return tuple(m.index(p) for p in range(12))
    mul=np.array([[proper.index(tuple(i[p] for p in j)) for j in proper] for i in proper],dtype='u1')
    inv=np.array([proper.index(inverse(i)) for i in proper],dtype='u1')
    frames=np.full((12,12,12,12),255,dtype='u1')
    for mouths in itertools.combinations(range(12),3):
        for p in mouths:
            try:
                frames[*mouths,p]=proper.index(choose_frame(proper,mouths,p))
            except AmbiguousFrame:
                pass  # A rotationally ambiguous pointed mouth is not an admitted route.
    matrices=[]; sizes=[]; perms=[]
    for row in rows:
        word=min(row['vertex_generator_words'],key=lambda w:(len(w),w))
        u=np.eye(5,dtype=complex)
        for p in word:
            u=rot[p]@u
        permutation=tuple(row['map'])
        if not np.max(abs(u@H@u.conj().T-H[list(permutation)]))<1e-10:
            raise ValueError("Native pulse word does not implement its chart")
        matrices.extend((u,u.conj().T)); sizes.extend((len(word),len(word)))
        perms.extend((permutation,inverse(permutation)))
    # Every arm uses the same held reference, finite +/- response and both physical orders.
    theta=np.pi/6
    trials=[[]]+[[(p,s)] for p in range(12) for s in (1,-1)]
    trials += [[(a,1),(b,1)] for a,b in itertools.permutations(range(12),2)]
    analyzer=np.array([np.array(b.evalf(),dtype=complex) for _,b in probe_blades()])
    currents=[]
    for trial in trials:
        u=np.eye(5,dtype=complex)
        for port, sign in trial:
            u=pulse(port,theta*sign)@u
        currents.append(u)
    currents=np.array(currents)
    def paired_probability(mats):
        # Born effect (I+|iB><I|/5+|I><iB|/5)/2 on normalized vectorized U.
        identity=np.trace(mats,axis1=1,axis2=2)/5
        blades=-1j*np.einsum('bij,kji->kb',analyzer,mats)/5
        return 0.5+(identity[:,None].conj()*blades).real
    def spin_correlation(mats):
        W=mats[:,3:,3:]; wb=W.conj().transpose(0,2,1)
        # On an initially formed singlet the detector product expectation equals -R_ij.
        return -np.einsum('aij,kjl,blm,kmi->kab',pauli,W,pauli,wb).real/2
    tables=[]; spins=[]
    for chart in matrices:
        outward=currents @ chart
        returned=chart.conj().T @ outward
        tables.append(np.stack((paired_probability(outward),paired_probability(returned)),axis=-1))
        spins.append(np.stack((spin_correlation(outward),spin_correlation(returned)),axis=-1))
    prob=np.array(tables); spin=np.array(spins)
    if len(trials)!=157 or prob.shape!=(120,157,24,2) or spin.shape!=(120,157,3,3,2):
        raise ValueError("Incomplete native detector menu")
    if not (prob.min()>=-1e-12 and prob.max()<=1+1e-12 and abs(spin).max()<1+1e-12):
        raise ValueError("Invalid native detector probabilities or spin correlations")
    # Independent reversal test, normalized probability laws, nontrivial signed slopes.
    ident=proper.index(tuple(range(12)))*2
    signed=prob[ident,1:25:2,:,1]-prob[ident,2:25:2,:,1]
    if np.linalg.matrix_rank(signed)!=12 or not np.allclose(prob[:,0,:,1],0.5):
        raise ValueError("Held-code response lost rank or the idle return changed")
    comm_delta=[prob[ident,trials.index([(a,1),(b,1)]),:,1]-prob[ident,trials.index([(b,1),(a,1)]),:,1] for a,b in itertools.combinations(range(12),2)]
    if not max(np.linalg.norm(x) for x in comm_delta)>0.01:
        raise ValueError("Missing predicted ordering response")
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'tables.bin').open('wb') as f:
        f.write(b'RSCPv2\0\0'); f.write(frames.tobytes()); f.write(mul.tobytes()); f.write(inv.tobytes())
        f.write(np.asarray(sizes,dtype='u1').tobytes()); f.write(np.asarray(perms,dtype='u1').tobytes())
        f.write(np.asarray(prob,dtype='<f8').tobytes()); f.write(np.asarray(spin,dtype='<f8').tobytes())
    report={'chart_action_order':[list(v) for v in perms],'pulse_count_per_chart':[2*k for k in sizes],
            'receipt_source_sha256':hashlib.sha256((args.repair/'gauge/atomic-rechart.json').read_bytes()).hexdigest(),
            'trials':trials,'analyzers':[n for n,_ in probe_blades()],'detector_effects':'Born plus/minus on the same transported code and the original reference. Open and return are fresh matched cohorts. Formed stocks use terminal two-weak-spin detector axes on their original partner.',
            'positive_held_code_response_rank':int(np.linalg.matrix_rank(signed)),'order_controls':len(comm_delta),
            'maximum_absolute_chart_covariance_error':max(float(np.max(abs(u@H@u.conj().T-H[list(g)]))) for u,g in zip(matrices,perms)),
            'tables_sha256':hashlib.sha256((args.out/'tables.bin').read_bytes()).hexdigest()}
    (args.out/'table-contract.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Compiled 120 signed chart words and 157 finite detector arms.')
if __name__=='__main__':main()
