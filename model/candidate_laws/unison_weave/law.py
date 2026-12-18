"""Three reciprocal port turns, a hand exchange and a signed Arc displacement."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from ..chime import ports, sphere
from ..unison import candidate, versions
from ..unison.round_screen import law as arc
from ..unison_dwell.read import receive

HERE = Path(__file__).parent
BOOKINGS = [(l,base+l+1) for l in (1,2) for base in (7300,8300,9300,17300)]
FACE = np.array([0,1,5])
BASE = np.array([0,1,0,2,1,2,1,3,0,3,2,3])
PLUS = np.array([1.,0,0,1,0],complex)/np.sqrt(2.)
TEST = np.stack([PLUS,PLUS*np.array([1,1,1,1j,1])])


def colours(level):
    """Four vertex colours. On refinement an old corner gets zero, a new one
    gets the XOR of its two parent colours. Each face has three distinct XORs.
    """
    corner = BASE
    for l in range(level):
        f = sphere.sphere(l)
        sides = np.stack((f,np.roll(f,-1,axis=1)),axis=-1).reshape(-1,2)
        i,j = np.unique(np.sort(sides,axis=1),axis=0).T
        corner = np.r_[np.zeros_like(corner),corner[i]^corner[j]]
    return corner


def setup(info):
    visits,order,idx,edges,_ = candidate.appointments(info)
    if visits!=info['partners']:
        raise ValueError('inconsistent appointment order')
    c = colours(info['level'])
    i,j = edges.T
    k = c[i]^c[j]
    if np.any(k==0):
        raise ValueError('uncoloured edge')
    return visits,order,idx,FACE[k-1]


def signed(flux,signs,order,idx):
    """Use the sign of the home gaining one load unit in that contact."""
    i,j = order.T
    f = flux[idx]
    mark = signs[np.where(f>0,i,j)]
    if np.any((f!=0)&(mark==0)):
        raise ValueError('missing hand')
    out = np.empty_like(flux)
    out[idx] = f*mark
    return out


class Weave(versions.Versions):
    def __init__(self,log,flag,source):
        super().__init__(log,flag,source)
        visits,order,self.idx,self.port = setup(log)
        self.order = np.array(order)
        self.layers = sphere._layers(order,visits)
        self.word = np.tile(PLUS,(self.n,1))
        self.pending = None

    def read(self,ask):
        sample = self.word[ask]
        view = TEST[self.basis[ask].astype(int)]
        prob = abs(np.sum(view.conj()*sample,axis=1))**2
        if not np.isfinite(prob).all() or np.any(prob>1+1.e-10):
            raise ArithmeticError('invalid hand')
        signs = np.zeros(self.n,dtype=np.int8)
        signs[ask] = np.where(self.source.random(len(prob))<prob,1,-1)
        self.word[ask] = PLUS
        return signs

    def interact(self,codes,lo,hi,flux):
        if self.pending is not None:
            raise ValueError('uncommitted sign')
        self.word[:,3:] *= np.exp(-1j*versions.THETA)
        z = np.sqrt(arc.S)*(lo-hi)/2
        c = np.expm1(1j*z)
        gates = np.eye(5)+c[:,None,None]*ports.P[self.port]+c.conj()[:,None,None]*ports.Q[self.port]
        for ids,i,j,left,_ in self.layers:
            u = gates[self.idx[ids]]
            a = np.einsum('nij,nj->ni',u,self.word[i])
            b = np.einsum('nji,nj->ni',u.conj(),self.word[j])
            words = codes[i,left].astype(int)
            odd = (words//27+words//9%3)%2
            swap = ((odd==1)&(flux[self.idx[ids]]!=0))[:,None]
            self.word[i] = np.where(swap,b,a)
            self.word[j] = np.where(swap,a,b)
        self.pending = self.read(versions.changes(codes))
        return signed(flux,self.pending,self.order,self.idx)

    def pulse(self,active,ask):
        if self.pending is None:
            # A final delivery advances the ordinary central hand only.
            self.word[active,3:] *= np.exp(-1j*versions.THETA)
            sign = self.read(ask)
        else:
            sign,self.pending = self.pending,None
        if np.any(ask & ~active) or not np.array_equal(sign!=0,ask):
            raise ValueError('wrong hand mask')
        self.hands.append(sign)
        return sign


def generate(root):
    for l,s in BOOKINGS:
        log,tape,book = candidate.simulate(l,s,meter=arc.Arc(),exchange=Weave)
        versions.audit(log,tape,book)
        folder = root/f'L{l}-{s}'
        folder.mkdir(parents=True,exist_ok=False)
        (folder/'home.json').write_text(json.dumps(log,sort_keys=True,separators=(',',':'))+'\n')
        np.savez_compressed(folder/'pass.npz',**tape)
        np.savez_compressed(folder/'versions.npz',**book)
        print(folder.name,log['passes'],log['strict_repairs'],flush=True)


def verify(root):
    result = {}
    for l,s in BOOKINGS:
        folder = root/f'L{l}-{s}'
        info,tape,signs,receipts = receive(folder)
        if ((0 in info['final_loads'] and 2 in info['final_loads']) or info['level']!=l or
                tape['rate'][:,:,3].any() or 'lab' in tape or len(signs)!=info['passes']):
            raise ValueError('wrong assembly')
        meta = json.loads((folder/'home.json').read_bytes())
        if meta['seed']!=s:
            raise ValueError('wrong seed')
        with np.load(folder/'versions.npz',allow_pickle=False) as book:
            versions.audit(meta,tape,dict(book))
        result[folder.name] = dict(writes=len(signs),strict=info['strict_repairs'],
            signs=int(np.count_nonzero(signs)),receipts=receipts,files={k:sha256((folder/k).read_bytes()).hexdigest()
            for k in ('home.json','versions.npz','pass.npz')})
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generate',action='store_true')
    parser.add_argument('--regenerate',action='store_true')
    args = parser.parse_args()
    root = HERE/'records'
    manifest = HERE/'manifest.json'
    if args.generate:
        generate(root)
        manifest.write_text(json.dumps(verify(root),indent=2)+'\n')
    else:
        ref = json.loads(manifest.read_bytes())
        if verify(root)!=ref:
            raise ValueError('different archives')
        if args.regenerate:
            with TemporaryDirectory() as tmp:
                generate(Path(tmp))
                if verify(Path(tmp))!=ref:
                    raise ValueError('regeneration differs')
