"""Sensitivity of later signs to 12 reversible responses at one coherent cut."""
import json

import numpy as np
from scipy.linalg import expm

from ..chime import ports
from ..unison import versions
from ..unison_dwell import read
from . import hands
from .law import BOOKINGS, HERE, PLUS, TEST


def transfer(selected, count=12):
    """Prefix and pulled-back analyser from the actual words. No use of observed sign values."""
    n = len(selected)
    block = np.tile(np.eye(5,dtype=complex),(n,1,1))
    tangents = []
    for k in range(count):
        p,z = map(np.array,zip(*(s.angles[k] for s in selected)))
        # Move the twelve angle derivatives into the initial frame.
        tangents.append((block.conj().transpose(0,2,1) @ ports.H[p] @ block).reshape(n,25))
        c = np.expm1(1j*z)[:,None,None]
        block += c*(ports.P[p]@block) + c.conj()*(ports.Q[p]@block)
    jac = np.stack(tangents,axis=1)
    smallest = np.linalg.svd(np.concatenate([jac.real,jac.imag],axis=2),compute_uv=False)[:,-1]
    before = block @ PLUS
    after = TEST[[s.end%2 for s in selected]].copy()
    # The scheduled central phase commutes with the whole current.
    after[:,3:] *= np.exp(1j*versions.THETA*np.array([s.age for s in selected]))[:,None]
    order = np.argsort([len(s.angles) for s in selected])[::-1]
    tail = [selected[i].angles[count:] for i in order]
    after = after[order]
    left = n
    for k in range(len(tail[0])):
        while len(tail[left-1])<=k:
            left -= 1
        p,z = map(np.array,zip(*(word[-1-k] for word in tail[:left])))
        c = np.expm1(-1j*z)[:,None]
        def apply(matrix):
            return np.einsum('nij,nj->ni',matrix[p],after[:left])
        after[:left] += c*apply(ports.P) + c.conj()*apply(ports.Q)
    return before,after[np.argsort(order)],smallest


def response(before,after):
    amplitude = np.sum(after.conj()*before,axis=1)
    def project(m):
        return np.einsum('ni,pij,nj->np',after.conj(),m,before,optimize=True)
    plus,minus = project(ports.P),project(ports.Q)
    rest = amplitude[:,None]-plus-minus
    jac = 2*(amplitude.conj()[:,None]*1j*(plus-minus)).real
    twirl = abs(rest)**2+abs(plus)**2+abs(minus)**2
    return abs(amplitude)**2,jac,twirl


def trial(key,book):
    info,tape,signs,receipts = read.receive(HERE/'records'/key)
    if book[key]['receipts'] != receipts or tape['rate'][:,:,3].any():
        raise ValueError('wrong receipt or launch')
    samples = [s for s in hands.paths(info,tape,signs!=0) if s.age>=5]
    assert all([x[0] for x in s.angles[:12]]==[x[0] for x in s.angles[:3]]*4 for s in samples)
    x,y,sv = transfer(samples)
    p,J,mix = response(x,y)
    last = hands.evolved(samples)
    np.testing.assert_allclose(p,abs(np.sum(TEST[[s.end%2 for s in samples]].conj()*last,axis=1))**2,
                               rtol=0,atol=2e-11)
    # Actual opposite pulses have exactly the same magnitude. Accidental equalities
    # can only remove more paths. Select before consulting any recorded outcomes.
    used = set()
    separate = np.zeros(len(samples),dtype=bool)
    for i in sorted(range(len(samples)),key=lambda j:(len(samples[j].angles),j)):
        keys = {abs(z) for _,z in samples[i].angles}
        if len(keys)==len(samples[i].angles) and used.isdisjoint(keys):
            used.update(keys)
            separate[i]=True
    return dict(x=x,y=y,last=last,separate=separate,p=p,J=J,mix=mix,sv=sv,obs=np.array([signs[s.write-1,s.end]>0 for s in samples]),
                slot=np.array([''.join(str(t[0]) for t in s.angles[:3]) for s in samples]),
                parity=np.array([s.end%2 for s in samples]),age=np.array([s.age for s in samples]))


def losses(obs,p,other):
    def score(q):
        return np.log(np.where(obs,q,1-q))
    return np.sum(score(p)[:,None]-score(other.T).T,axis=0)


def summarize(t,mask):
    x,y,p,J,mix,sv,obs,parity = [t[k][mask] for k in ('x','y','p','J','mix','sv','obs','parity')]
    weighted = J/np.sqrt(p[:,None]*(1-p[:,None]))
    _,s,V = np.linalg.svd(weighted,full_matrices=False)
    # Remove the final arbitrary suffix. This cut must lose directions.
    end = response(t['last'][mask],TEST[parity])[1]
    def displaced(v):
        return abs(np.sum(y.conj()*(x@expm(1j*np.einsum('p,pij->ij',v,ports.H)).T),axis=1))**2
    # One radian in each Fisher direction. Sign of singular vectors is arbitrary.
    plus,minus = [losses(obs,p,np.stack([displaced(a*v) for v in V],axis=1))
                  for a in (1,-1)]
    return dict(n=len(p), positives=int(obs.sum()), expected=float(p.sum()),
                prefix_minimum=float(sv.min()),prefix_median=float(np.median(sv)),
                prefix_over_threshold=int((sv>1e-9).sum()),
                rank=int(np.linalg.matrix_rank(weighted)),terminal_rank=int(np.linalg.matrix_rank(end,tol=1e-9)),
                singular_values=s.tolist(), twirl_loss=losses(obs,p,mix).tolist(),
                weaker_of_two_displacements=np.minimum(plus,minus).tolist())


def run():
    book = json.loads((HERE/'manifest.json').read_bytes())
    keys = [f'L{l}-{s}' for l,s in BOOKINGS]
    rows = {key:trial(key,book) for key in keys}
    longest = max(keys[4:],key=lambda k:book[k]['writes'])
    out = dict(eligible={k:len(row['obs']) for k,row in rows.items()},longest=longest)
    for label,group in [('L1',keys[:4]),('L2',keys[4:]),('shorter',[k for k in keys[4:] if k!=longest])]:
        table = {col:np.concatenate([rows[k][col] for k in group]) for col in rows[group[0]]}
        cases = {'all':table['age']>=5,'long':table['age']>=9}
        cases['separate'] = table['separate']
        cases.update({slot:table['slot']==slot for slot in np.unique(table['slot'])})
        out[label] = {name:summarize(table,mask) for name,mask in cases.items()}
    return out


if __name__=='__main__':
    result=run()
    (HERE/'response.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for key in ('L1','L2','shorter'):
        r=result[key]['all']
        print(key,r['n'], r['rank'],r['terminal_rank'],r['prefix_minimum'],
              r['singular_values'][-1],min(r['twirl_loss']),min(r['weaker_of_two_displacements']))
