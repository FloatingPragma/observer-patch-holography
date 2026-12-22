"""Compare version ancestry, actual hand events and ordered contact records."""
import json
from collections import deque
from hashlib import sha256

import numpy as np

from ..chime import sphere
from ..unison import candidate, observer
from .law import HERE, BOOKINGS
from .repeat import NEW


def distances(links,home):
    hops = np.full(len(links),-1,dtype=int)
    hops[home] = 0
    pending = deque([home])
    while pending:
        source = pending.popleft()
        for i in links[source]:
            if hops[i]<0:
                hops[i] = hops[source]+1
                pending.append(i)
    if (hops<0).any():
        raise ValueError('disconnected')
    return hops


def diamond(hops,signs,length):
    """Open ancestry interval from active write 1 to write 1+length."""
    if length<2 or length>=len(signs):
        raise ValueError('unavailable endpoints')
    t = np.arange(1,length)
    inside = hops[None,:]<=np.minimum(t,length-t)[:,None]
    shifted = len(signs)-length-1
    def triggers(offset):
        return int(np.count_nonzero(inside & (signs[offset+t]!=0)))
    return dict(span=length,versions=int(inside.sum()),widths=inside.sum(axis=1).tolist(),
                first_signs=triggers(0),last_signs=triggers(shifted))


def transfers(info):
    """Two consecutive contacts of j. First is i's last, second is k's last."""
    visits,order,*_ = candidate.appointments(info)
    if visits!=info['partners']:
        raise ValueError('appointments')
    layers = sphere._layers(order,visits)
    i = np.concatenate(layers,axis=1)[1]
    t = info['passes']
    code = sphere._codes(info).reshape(len(visits),t,3).astype(int)
    count = 0
    first = None
    for middle,row in enumerate(visits):
        for slot,(source,target) in enumerate(zip(row,row[1:])):
            if visits[source][-1]!=middle or visits[target][-1]!=middle:
                continue
            if target in visits[source]:
                raise ValueError('unexpected face triangle')
            start = code[middle,:,slot]
            finish = code[middle,:,slot+1]
            # At j, before and after pairs are (1,b) -> (b,1), then
            # (b,1) -> (1,b). Every retained report is matched at both ends.
            for b in (0,2):
                a = 27+9*b+3*b+1
                z = 27*b+9+3+b
                hits = np.flatnonzero((start==a)&(finish==z))
                if not len(hits):
                    continue
                if ((code[source,hits,2]!=z).any() or (code[target,hits,2]!=a).any()):
                    raise ValueError('disagreeing endpoint')
                count += len(hits)
                if first is None:
                    first = dict(write=int(hits[0])+1,homes=[source,middle,target],
                                 middle_slots=[slot+1,slot+2],b=b,codes_at_middle=[a,z])
    return dict(per_write=len(i),layers=len(layers),witnesses=count,example=first)


def trial(folder):
    log = json.loads((folder/'home.json').read_bytes())
    def read(name):
        with np.load(folder/name,allow_pickle=False) as data:
            return dict(data)
    tape,book = read('pass.npz'),read('versions.npz')
    homes = (0,len(log['faces'])-1)
    results = []
    for who in homes:
        info,received,signs,receipt = observer.delivered(log,tape,book,who,corner_bundle=True)
        if (received['lab'].size or received['rate'][:,:,3].any() or
                (0 in info['final_loads'] and 2 in info['final_loads'])):
            raise ValueError('wrong assembly')
        T,N = signs.shape
        links = info['neighbors']
        if any(len(set(row))!=3 or i in row or any(i not in links[j] for j in row)
               for i,row in enumerate(links)):
            raise ValueError('links')
        regions = {}
        for i in homes:
            hops = distances(links,i)
            regions[str(i)] = [diamond(hops,signs,length) for length in (4,6,8,12,16,24,32,48,64)
                               if length<T]
        edges = np.sort(np.asarray(links,dtype='<i4'),axis=1).tobytes()
        results.append(dict(key=folder.name,active_sha256=receipt['active_sha256'],
                            graph_sha256=sha256(edges).hexdigest(),homes=N,writes=T,
                            active_versions=N*T,signs=int(np.count_nonzero(signs)),
                            regions=regions,contacts=transfers(info)))
    if results[0]!=results[1]:
        raise ValueError('different interval or transfer from the two inboxes')
    return dict(receivers=list(homes),**results[0])


def run():
    rows = [trial(HERE/root/f'L{l}-{s}') for root,bookings in
            [('records',BOOKINGS),('repeat',NEW)] for l,s in bookings]
    summary = {}
    for N in (80,320):
        select = [r for r in rows if r['homes']==N]
        example = [row for row in select if row['contacts']['example'] is not None]
        summary[str(N)] = dict(graphs=len(set(x['graph_sha256'] for x in select)),
            active_versions=sum(x['active_versions'] for x in select),
            matched_contacts=sum(x['contacts']['per_write']*x['writes'] for x in select),
            witnesses=sum(x['contacts']['witnesses'] for x in select),
            runs_with_witness=len(example),signs=sum(x['signs'] for x in select))
    return dict(trials=rows,summary=summary)


if __name__=='__main__':
    result = run()
    HERE.joinpath('order.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['summary'])
