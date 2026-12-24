"""An additional hypothesis: the comoving listener also receives its final packet."""
from functools import lru_cache
import json

import numpy as np
from scipy.special import erf
from scipy.sparse.csgraph import shortest_path

from ..chime import delivery
from ..unison import observer
from . import shutter
from .remote_trips import Visits, HERE, KEYS, toggle
from .repeated import option
from .latency import packet
from .contact_cone import bound


def select(key):
    info,_,_,_,_,_,_,B = packet(key)
    book = Visits(key)
    hit = (B!=0).astype(int)
    dist = shortest_path(hit.T@hit>0,unweighted=True,directed=False).astype(int)
    controls = shutter.actuators(book,B,16+int(dist.max())+1)
    @lru_cache(None)
    def start(e):
        return shutter.release(book,e)[1],dist[hit[e]!=0].min(axis=0)
    selected = {}
    for s in range(2,17):
        for i in sorted(range(book.M),key=book.edge.__getitem__):
            a,b = book.pair[i]
            if a in selected:
                continue
            event = option(book,(s-1)*book.M+i)
            if event is None:
                continue
            e = book.edge[i]
            prior,d = start(e)
            found = [(w,g,book.edge[p],p,n) for g in np.flatnonzero(d>=2)
                     for w,p,n in controls[g] if w+1<=s+d[g] and w-s-prior[p]>=3]
            if not found:
                continue
            if toggle(book,[event]) is None:
                raise ValueError('not isolated')
            w,g,f,p,n = min(found)
            source_corner = int(np.flatnonzero(hit[e])[0])
            left,right = book.pair[p]
            if source_corner not in info['faces'][a] or g not in info['faces'][left]:
                raise ValueError('no local reading')
            selected[a] = dict(source=a,peer=b,seam=e,s=s,start_loop=source_corner,
                            listener=left,control_peer=right,control=f,w=w,loop=int(g),
                            d=int(d[g]),opening=w-s-prior[p],net=n,
                            gap=book.T-s-3,limit=bound(book.T-s-3,1))
    return list(selected.values())


def receive(key,rows):
    # Use actual addressed deliveries to each named listener.
    folder = HERE/'records'/key
    logbook = json.loads((folder/'home.json').read_bytes())
    def arrays(file):
        with np.load(folder/file,allow_pickle=False) as z:
            return dict(z)
    tape,book = arrays('pass.npz'),arrays('versions.npz')
    expected = json.loads((HERE/'manifest.json').read_bytes())[key]['receipts'][0]
    full = list(observer.packets(logbook,tape,book))
    receipts = {}
    for who in sorted(set(x['listener'] for x in rows)):
        info,copies,_,receipt = observer.delivered(logbook,tape,book,who,corner_bundle=True)
        if receipt['active_sha256']!=expected['active_sha256']:
            raise ValueError('different active records')
        receipts[str(who)] = receipt
        items,routes = delivery.receive(logbook,full,who)
        by_source = {x['home']:x for x in items}
        path = {x[0]:x for x in routes}
        for row in rows:
            if row['listener']!=who:
                continue
            e = row['seam']
            x,y = row['source'],row['peer']
            def pair(h,peer):
                p = by_source[h]
                i = p['neighbors'].index(peer)
                return [float(p[k][-1,i]) for k in ['lo','hi']]
            ends = pair(x,y)
            if ends!=pair(y,x) or ends!=[float(copies[k][-1,e]) for k in ['lo','hi']]:
                raise ValueError('different openings')
            z = abs(ends[0]-ends[1])/np.sqrt(12)
            u = erf(z/np.sqrt(2))
            if not 0<u<1 or u==.5:
                raise ValueError('bin edge')
            row.update(last=info['passes'],values=ends,bit=int(u>.5),
                       receipt=info['passes']+path[x][1],peer_receipt=info['passes']+path[y][1])
    return receipts


if __name__=='__main__':
    data = {}
    for key in KEYS:
        rows = select(key)
        print(key,len(rows),len(set(r['listener'] for r in rows)),flush=True)
        data[key] = dict(cases=rows,receipts=receive(key,rows))
    (HERE/'final_bit.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
