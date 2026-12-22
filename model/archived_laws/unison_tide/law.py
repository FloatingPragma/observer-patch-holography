"""Tide uses one mean per corner. No launches, rate feedback, or extra meter."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.special import expit

from ..chime import memory
from ..unison import versions
from ..unison.round_screen import law as arc, geometry
from ..unison_dwell import read
from ..unison_dwell.law import settle


HERE = Path(__file__).parent
BOOKINGS = [(l,base+l+1) for l in (1,2) for base in (2500,3500,4500,41700)]


class Tide(arc.Arc):
    # The optional laboratory callback adds no data. All settings follow
    # from the opening in the receiver's record.
    width = 0

    def __init__(self, enabled=True):
        if not enabled:
            raise ValueError('Tide has no disabled branch')
        super().__init__()

    def open(self,log,edges=None):
        if edges is None:
            return
        result = super().open(log,edges)
        self.c = geometry.chart(log['faces'])
        self.faces = np.asarray(log['faces'])
        z = (7.*(np.array(log['initial_loads'])-1)**2-2)/np.sqrt(10.)
        self.degree = np.bincount(self.faces.ravel())
        self.mean = np.bincount(self.faces.ravel(),weights=np.repeat(z,3))/self.degree
        self.count = 1
        self.d = expit(-self.mean)
        return result

    def share(self):
        return self.d

    def kick(self,x,p,count,first):
        # Only correct the edge part of the standard Arc kick.
        c = self.c
        extra = c.weight*(1-self.d[c.edges].mean(axis=1))*memory.differences(x,c.edges,c.area)
        p += arc.H/2*memory.divergence(extra,c.edges,c.area)
        return super().kick(x,p,count,first)

    def measure(self,count):
        if count!=self.count:
            raise ValueError("wrong active count")
        phases = versions.THETA*np.sqrt(self.d[self.faces]).mean(axis=1)
        return phases,np.empty((len(phases),0),dtype=np.int32)

    def commit_rate(self,rate):
        a,b = self.c.edges.T
        self.mean = (self.mean+np.bincount(a,weights=self.mean[b],minlength=len(self.mean))
                     +np.bincount(b,weights=self.mean[a],minlength=len(self.mean)))/(1+self.degree)
        self.count += 1
        self.d = expit(-np.sqrt(self.count)*self.mean)


def generate(root):
    for l,s in BOOKINGS:
        settle(l,s,True,root,cls=Tide)


def verify(root, bookings=BOOKINGS):
    table = {}
    for level,seed in bookings:
        key = f'L{level}-{seed}'
        folder = root/key
        info,tape,signs,receipts = read.receive(folder)
        if (info['level']!=level or tape['rate'][:,:,3].any() or
                (0 in info['final_loads'] and 2 in info['final_loads']) or
                tape['lab'].size or len(signs)!=info['passes']):
            raise ValueError('unverified settlement')
        original = json.loads((folder/'home.json').read_bytes())
        if original['seed']!=seed:
            raise ValueError('changed booking')
        with np.load(folder/'versions.npz',allow_pickle=False) as book:
            versions.audit(original,tape,dict(book))
        table[key] = dict(writes=info['passes'],strict=info['strict_repairs'],
                          signs=int((signs!=0).sum()),receipts=receipts,
                          files={k:sha256((folder/k).read_bytes()).hexdigest() for k in
                                 ['home.json','pass.npz','versions.npz']})
    return table


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root',type=Path,nargs='?',default=HERE/'records')
    parser.add_argument('--generate',action='store_true')
    parser.add_argument('--regenerate',action='store_true')
    args = parser.parse_args()
    manifest = HERE/'manifest.json'
    if args.generate:
        generate(args.root)
        manifest.write_text(json.dumps(verify(args.root),indent=2)+'\n')
    else:
        observed = verify(args.root)
        if observed!=json.loads(manifest.read_bytes()):
            raise ValueError('archive changed')
        if args.regenerate:
            with tempfile.TemporaryDirectory() as tmp:
                generate(Path(tmp))
                if verify(Path(tmp))!=observed:
                    raise ValueError('different regenerated records')
