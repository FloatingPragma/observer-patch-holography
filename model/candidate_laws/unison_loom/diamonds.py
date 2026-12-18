"""Count actual Loom commitments between two local versions and the chains they contain."""
import json
from math import comb

import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import journal_range,order_rate
from .load_signal import Visits
from .latency import packet
from .law import HERE

SPANS = (8,16,32)


def order(key):
    info,tape,signs,*_ = packet(key)
    digest = json.loads((HERE/'manifest.json').read_bytes())[key]['receipts'][0]['active_sha256']
    parents,_,_ = journal_range.active_chain(info,tape,signs,digest)
    n = len(parents)
    edges = np.zeros((n,n),bool)
    edges[parents,np.arange(n)[:,None]] = True
    d = shortest_path(edges, directed=True, unweighted=True).astype(int)
    if not np.array_equal(d,d.T):
        raise ValueError('asymmetric import')
    wide = order_rate.delays(info,Visits(key),True)
    return signs,dict(parents=np.maximum(d,1),interior=d+1,contacts=np.maximum(wide,1),
                      consent=np.ones_like(d))


def interval_table(d,span):
    # M[t,i,j] counts all internal vertices of the open interval i to j.
    # Going via x allows t-d(i,x)-d(x,j)+1 possible internal labels, clipped at zero.
    n = len(d)
    width = 2*int(d.max())+1
    offset = np.arange(n)*width
    m = np.empty((span+1,n,n),np.int32)
    for i in range(n):
        hist = np.bincount((d[i,:,None]+d+offset).ravel(),minlength=n*width).reshape(n,width)
        data = hist.cumsum(1).cumsum(1)
        clip = min(span+1,width)
        m[:clip,i] = data[:,:clip].T
        if span>=width:
            m[clip:,i] = data[:,-1]+n*np.arange(1,span+2-width)[:,None]
    return m


def chains(d,spans):
    if not spans:
        return {}
    m = interval_table(d,max(spans))
    result = {}
    for k in spans:
        size = np.diag(m[k])
        pairs = np.zeros(len(d),np.int64)
        triples = np.zeros_like(pairs)
        forks = np.zeros_like(pairs)
        for t in range(1,k):
            inside = (d<=t)&(d.T<=k-t)
            before = inside*m[t].astype(np.int64)
            pairs += before.sum(1)
            after = inside*m[k-t].T.astype(np.int64)
            triples += (before*after).sum(1)
            forks += (before*(before-1)//2+after*(after-1)//2).sum(1)
        one = (size-2)*pairs-2*forks+triples
        result[k] = np.stack((size,pairs,triples,one),axis=1).tolist()
    return result


def triggers(d,signs,start,k):
    # Retain the inherited order on detections. Tips need no sign.
    t,j = np.nonzero(signs[start:start+k-1])
    t += 1
    values = []
    for i in range(len(d)):
        use = (d[i,j]<=t)&(d[j,i]<=k-t)
        s,a = t[use],j[use]
        # Count detections by local time and address, with no diagonal comparisons.
        table = np.zeros((k+1,len(d)),np.int32)
        table[s,a] = 1
        prefix = table.cumsum(0)
        col = np.arange(len(d))
        before = prefix[np.maximum(0,s[:,None]-d.T[a]),col].sum(1)
        after = (prefix[-1]-prefix[np.minimum(k,s[:,None]+d[a]-1),col]).sum(1)
        if before.sum()!=after.sum():
            raise ValueError('inconsistent pair counts')
        forks = (before*(before-1)+after*(after-1)).sum()//2
        one = (len(s)-2)*before.sum()-2*forks+before@after
        values.append([len(s),int(before.sum()),int(before@after),int(one)])
    return values


def summarize(values):
    a = np.array(values)
    counts = {}
    for x,n in enumerate(('events','pairs','triples','one')):
        q = a[:,x].astype(float)
        eligible = np.ones(len(q),bool)
        if x:
            denom = np.array([comb(int(z),min(x+1,3)) for z in a[:,0]])
            eligible = denom>0
            q = q[eligible]/denom[eligible]
        counts[n] = dict(valid=len(q),mean=float(q.mean()) if len(q) else None,
                         low=float(q.min()) if len(q) else None,high=float(q.max()) if len(q) else None)
    return counts


def run():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    layouts,ret = {},{}
    for key in manifest:
        signs,edges = order(key)
        T,n = signs.shape
        level = key[:2]
        spans = [k for k in SPANS if k<T]
        if level not in layouts:
            layouts[level] = edges['parents']
        if not np.array_equal(layouts[level],edges['parents']):
            raise ValueError('different parent order')
        block = dict(T=T)
        for label,d in edges.items():
            block[label] = {}
            for k,values in chains(d,spans).items():
                block[label][k] = dict(summary=summarize(values),counts=values)
        for start in [1,33]:
            group = {}
            for k in SPANS:
                if start+k>T:
                    continue
                values = triggers(edges['parents'],signs,start,k)
                group[k] = dict(summary=summarize(values),counts=values)
            if group:
                block['signs_'+str(start)] = group
        ret[key] = block
    return ret


if __name__=='__main__':
    doc = run()
    # Each compact row contains the counts for all centres of a given interval length.
    (HERE/'diamonds.json').write_text('{\n'+',\n'.join('  '+json.dumps(k)+': '+json.dumps(v,allow_nan=False) for k,v in doc.items())+'\n}\n')
    for key,block in doc.items():
        for label,vals in block.items():
            if label=='T' or (label in ('parents','interior','consent') and '609' not in key):
                continue
            print(key,label,[[round(x['mean'],5) if x['valid'] else None
                              for x in d['summary'].values()] for k,d in vals.items()])
