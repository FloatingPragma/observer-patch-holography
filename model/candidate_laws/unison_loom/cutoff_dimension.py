"""Short cycles and measured delay inequalities obstruct a plane with arbitrary clocks."""
import json
import numpy as np
from scipy.spatial.distance import cdist
from .cutoff_paths import HERE,KEYS,archive
from .cutoff_channels import wider


def directions(D):
    # Classical scaling. Fix the arbitrary basis with three independent rows.
    x = -.5*D.astype(float)**2
    gram = x-x.mean(0)-x.mean(1)[:,None]+x.mean()
    vals,v = np.linalg.eigh(gram)
    if vals[-3]-vals[-4]<1. or np.ptp(vals[-3:])>1.e-7:
        raise ValueError('ambiguous triple')
    raw = v[:,-3:]*np.sqrt(len(D)/3)
    anchors = [0,244,256]
    sub = raw[anchors]
    # Polar decomposition makes the chosen 3x3 submatrix positive.
    left,s,right = np.linalg.svd(sub)
    if s.min()<.1:
        raise ValueError('nearly dependent anchors')
    return raw@(left@right).T,vals[-4:]


def cycles(nbr):
    def visit(path):
        for x in nbr[path[-1]]:
            if x==path[0] and len(path)>=3 and path[1]<path[-1]:
                yield path
            if len(path)<6 and x>path[0] and x not in path:
                yield from visit(path+[x])
    for start in range(len(nbr)):
        yield from visit([start])


def boundary(path,idx):
    b = 0
    for a,c in zip(path,path[1:]):
        b ^= 1<<idx[tuple(sorted((a,c)))]
    return b


def proof(D):
    xyz,values = directions(D)
    n = len(D)
    opp = cdist(-xyz,xyz).argmin(axis=1)
    if (np.any(opp==np.arange(n)) or np.any(opp[opp]!=np.arange(n))
            or not np.array_equal(D,D[opp][:,opp])):
        raise ValueError('invalid pairing')
    nbr = [list(map(int,np.flatnonzero(row==1))) for row in D]
    path = [0]
    while path[-1]!=opp[0]:
        i = path[-1]
        path.append(next(j for j in nbr[i] if D[j,opp[0]]<D[i,opp[0]]))
    idx = {(i,j):k for k,(i,j) in enumerate(zip(*np.nonzero(np.triu(D==1))))}
    target = boundary(path,idx)^boundary(opp[path].tolist(),idx)
    faces = list(cycles(nbr))
    # Eliminate over F2. Keep an explicit list of cycles as a short certificate.
    pivot = {}
    for i,face in enumerate(faces):
        b,mask = boundary(face+[face[0]],idx),1<<i
        while b:
            j = b.bit_length()-1
            if j not in pivot:
                pivot[j] = b,mask
                break
            row,m = pivot[j]
            b,mask = b^row,mask^m
    mask = 0
    while target:
        b,m = pivot[target.bit_length()-1]
        target,mask = target^b,mask^m
    chosen = [f for k,f in enumerate(faces) if mask>>k&1]
    used = sorted(set(path+opp[path].tolist()+sum(chosen,[])))
    return dict(opposite=opp.tolist(),path=path,cycles=chosen,used=used,
                rank=len(pivot),spectrum=values.tolist())


def evidence(D,W,cert):
    # Witnesses for every origin. No flag, phase value or start time is fitted.
    nb = np.nonzero(D==1)[1].reshape(len(D),3)
    opposite = np.array(cert['opposite'])
    H = W[nb,opposite[:,None]]
    X = nb[np.arange(len(nb)),H.argmax(1)]
    lead = H.max(1)-2
    if min(lead)<3:
        raise ValueError('inadequate time comparisons')
    # For each origin i use i at 2, opposite at 5, and i at 8.
    out = []
    for i,j in enumerate(opposite):
        x,y = X[i],X[j]
        if not (4<W[x,j] and 4<W[y,i]):
            raise ValueError('missing order margin')
        out.append(list(map(int,[i,j,x,y])))
    return dict(rows=out,min_lead=int(min(lead)))


def narrow(D):
    # An arrival up to two labels early still cannot realize the four long/short pairs.
    a = [0,163,126,314]
    b = [163,0,314,126]
    out = []
    for i,j in zip(a,b):
        near = np.flatnonzero(D[i]==1)
        x = int(near[D[near,j].argmax()])
        if D[x,j]<21 or any(D[i,k]>11 for k in a if k not in (i,j)):
            raise ValueError('changed pair')
        out.append([i,j,x])
    return dict(arms=out,table=D[a][:,a].tolist(),labels=[2,13,24,35],middle=19,allow=2)


def run():
    doc = dict(histories={})
    for k in KEYS:
        y,D,_ = archive(k)
        if k==KEYS[0]:
            cert = proof(D)
            doc['certificate'] = cert
            doc['narrow'] = narrow(D)
            base = D
        if not np.array_equal(base,D) or len(y)<35:
            raise ValueError('different geometry or incomplete record')
        doc['histories'][k] = evidence(D,wider(k),cert)
    return doc


if __name__=='__main__':
    doc = run()
    (HERE/'cutoff_dimension.json').write_text(json.dumps(doc,separators=(',',':'))
                                              .replace('],[','],\n[')+'\n')
    c = doc['certificate']
    print(len(c['cycles']),len(c['used']),c['path'],c['spectrum'])
    for k,v in doc['histories'].items():
        print(k,v['min_lead'],v['rows'][0])
