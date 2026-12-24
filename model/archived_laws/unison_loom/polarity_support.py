"""Local reachability certificate with ball arithmetic at fixed comparison signs."""
import json
from flint import acb,acb_mat,arb,arb_mat,ctx
import numpy as np

from . import polarity as pol
from .phase_records import HERE,read

CASES = {
    'L2-6093/4': ([56,193,405,58,407,416],
                   ['4.00760748941845','-0.2742384341684085','-2.014533704074899']),
    'L2-6093/67': ([244,250,252,78,253,432],
                    ['-0.6191599805486794','2.651524992217823','4.456418174992713']),
    'L1-9092': ([91,97,98,94,95,96],
                ['4.826906473454191','1.3357793724587497','-2.595377660256576']),
    'L2-7093': ([3,66,253,0,240,250],
                ['-2.3636419590290174','2.4188320446613822','1.4342096598087535']),
    'L2-6093': ([4,244,245,0,240,250],
                ['4.1803299125103015','-4.7493636825876955','-4.742932317777107']),
}


def eye(n):
    return acb_mat([[int(i==k) for k in range(n)] for i in range(n)])


def generator(port):
    def axis(g):
        rows = [[0,1,g],[1,g,0],[-1,-g,0],[0,-1,-g],[1,-g,0],[g,0,1],
                [-g,0,-1],[-1,g,0],[g,0,-1],[-g,0,1],[0,1,-g],[0,-1,g]]
        return [v/(1+g*g).sqrt() for v in rows[port]]
    n = axis((1+arb(5).sqrt())/2)
    u,v,w = axis((1-arb(5).sqrt())/2)
    x,y,z = n
    cross = [[0,-z,y],[z,0,-x],[-y,x,0]]
    H = acb_mat(5,5)
    for i in range(3):
        for k in range(3):
            H[i,k] = acb(int(i==k)-n[i]*n[k],-cross[i][k])/2
    H[3,3],H[4,4] = -(1+w)/2,-(1-w)/2
    H[3,4],H[4,3] = -acb(u,-v)/2,-acb(u,v)/2
    return H


def frechet(A,B):
    block = acb_mat(10,10)
    for i in range(5):
        for j in range(5):
            block[i,j] = block[5+i,5+j] = A[i,j]
            block[i,j+5] = B[i,j]
    result = block.exp()
    return acb_mat([[result[i,j+5] for j in range(5)] for i in range(5)])


def mul(a,b):
    u,v = a[0],b[0]
    return [u*v]+[du*v+u*dv for du,dv in zip(a[1:],b[1:],strict=True)]


def adj(a):
    return [m.conjugate().transpose() for m in a]


def product(path):
    v = path[0]
    for u in path[1:]:
        v = mul(u,v)
    return v


def advance(circuits,needed,U,E,gain):
    D = len(next(iter(U.values())))
    force = {e:[acb_mat(5,5) for _ in range(D)] for e in needed}
    for ids,reverse in circuits.values():
        if not needed.intersection(ids):
            continue
        steps = [adj(U[e]) if r else U[e] for e,r in zip(ids,reverse,strict=True)]
        for k,e in enumerate(ids):
            if e not in needed:
                continue
            # Start at the lower address just before a forward step
            # or immediately after its reverse.
            j = k+int(reverse[k])
            V = product(steps[j:]+steps[:j])
            scale = arb(-3 if reverse[k] else 3)/len(ids)
            for a,(x,y) in enumerate(zip(V,adj(V),strict=True)):
                force[e][a] += (x-y)*scale
    I = eye(5)
    Y = acb_mat(5,5)
    for i in range(5):
        Y[i,i] = acb(0,1)/3 if i<3 else -acb(0,1)/2
    out,el = {},{}
    for e in needed:
        el[e] = [old-(f-I*(f.trace()/5))/3 for old,f in zip(E[e],force[e],strict=True)]
        el[e][0] += Y*int(gain[e])
        A = el[e][0]/3
        out[e] = mul(U[e],[A.exp()]+[frechet(A,B/3) for B in el[e][1:]])
    return out,el


def evaluate(d,centres,radius,cols):
    # Heights followed by unwrapped phase. Three readings at label 3.
    circuits = {int(f):(list(map(int,e)),r) for faces,edges,rev in d.mesh.rings
                for f,e,r in zip(faces,edges,rev,strict=True)}
    D = len(cols)+1
    last = {e for f in d.local for e in circuits[f][0]}
    def expand(s):
        return {e for q,_ in circuits.values() if s.intersection(q) for e in q}
    first = expand(last)
    tape = pol.packet(d.key)[1]
    H = {i:generator(i) for i in set(d.mesh.port)}
    U,E,Z = {},{},{}
    for e in expand(first):
        a,b = (arb(float(tape[k][0,e])) for k in ('lo','hi'))
        z = (a-b)/(2*arb(3).sqrt())
        if e in cols[:3]:
            trial = centres[cols.index(e)]+arb(0,radius)
            if not trial*z>0:
                raise ArithmeticError('changed comparator')
            z = trial
        Z[e] = [z]+[arb(int(e==k)) for k in cols]
        h = H[d.mesh.port[e]]
        v = eye(5)+h*acb(0,z.sin())+h*h*(z.cos()-1)
        U[e] = [v]+[v*h*acb(0,int(e==k)) for k in cols]
        E[e] = [acb_mat(5,5) for _ in range(D)]
    for t,needed in enumerate([first,last]):
        U,E = advance(circuits,needed,U,E,d.gains[t])
        for e in last:
            for j,v in enumerate(E[e]):
                Z[e][j] += sum(v[i,i].imag for i in range(3))/3
    heights,phase = [],[]
    for f in d.local:
        ids,reverse = circuits[f]
        angle = [sum(int(d.C[e,f])*Z[e][j] for e in ids)/2 for j in range(D)]
        V = product([adj(U[e]) if r else U[e] for e,r in zip(ids,reverse,strict=True)])
        unwrapped = [(m[3,3]+m[4,4])*acb(0,angle[0]).exp()/2 for m in V]
        w = unwrapped[0]
        a = [w]+[dw+w*acb(0,x) for dw,x in zip(unwrapped[1:],angle[1:],strict=True)]
        if not all(v.imag.contains(0) for v in a):
            raise ArithmeticError('trace phase')
        heights.append([v.real for v in a])
        phase.append(angle)
    return heights+phase


def values(d,x,cols):
    q = evaluate(d,x,0,cols[:3])
    return arb_mat([[v[0]] for v in q[:3]]),arb_mat([v[1:] for v in q[:3]])


def listener(key):
    if '/' in key:
        return int(key.split('/')[1])
    return 31 if key=='L1-9092' else 0


def local(key):
    k = key.split('/')[0]
    d = read(k)
    d.local = np.array(pol.packet(k)[0]['faces'][listener(key)])
    return d


def certify(key):
    d = local(key)
    cols,start = CASES[key]
    with ctx.workprec(224):
        x = [arb(v) for v in start]
        for _ in range(3):
            a,V = values(d,x,cols)
            step = V.inv()*a
            x = [(v-step[i,0]).mid() for i,v in enumerate(x)]
        a,V = values(d,x,cols)
        r = arb('1e-28')
        q = evaluate(d,x,r,cols)
        J = arb_mat([row[1:4] for row in q[:3]])
        M = arb_mat([row[1:] for row in q])
        B = V.inv()
        resid = B*a
        drift = arb_mat([[int(i==j) for j in range(3)] for i in range(3)])-B*J
        ratio = max((abs(resid[i,0])/r+sum(abs(drift[i,j]) for j in range(3))).abs_upper()
                    for i in range(3))
        if not (ratio<1 and abs(M.det())>0 and abs(J.det())>0):
            raise ArithmeticError((ratio,J.det(),M.det()))
        return dict(key=d.key,corners=d.local.tolist(),columns=cols,centres=[v.str(46) for v in x],
                    radius='1e-28',ratio_bound=float(ratio)*1.01,minor=J.det().str(14),full=M.det().str(14),
                    phases=[row[0].str(13) for row in q[3:]])


if __name__=='__main__':
    result = {k:certify(k) for k in CASES}
    print(result)
    (HERE/'polarity_support.json').write_text(json.dumps(result,indent=2)+'\n')
