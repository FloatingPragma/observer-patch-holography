"""Exact lower bounds for the Weave face gates by reduction modulo 101."""
from collections import Counter
from itertools import combinations, permutations
import json

import numpy as np


FACE = (0, 1, 5)
QUARTERS = (1, 1, 2, 1, 1, 2, 2, 1, 2, 2, 2, 2)
PRIME = 101
# sqrt(5), sqrt((5+sqrt(5))/2), sqrt((5-sqrt(5))/2), i
ROOT, Z, TWIST, I = 45, 5, 9, 10
HALF = 51
EYE = np.eye(5, dtype=np.int64)


def frame(root, norm):
    """Same order as chime.ports._frame, now over the finite field."""
    f = ((1+root)*HALF) % PRIME
    rows = [(0,1,f),(1,f,0),(-1,-f,0),(0,-1,-f),
            (1,-f,0),(f,0,1),(-f,0,-1),(-1,f,0),
            (0,1,-f),(f,0,-1),(-f,0,1),(0,-1,f)]
    return np.array(rows, dtype=np.int64)*pow(norm,-1,PRIME) % PRIME


N, M = frame(ROOT,Z), frame(-ROOT,TWIST)


def projectors():
    p = np.zeros((12,5,5), dtype=np.int64)
    q = np.zeros_like(p)
    for j, (n, (u,v,w)) in enumerate(zip(N,M)):
        x,y,z = n
        cross = np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        p[j,:3,:3] = (EYE[:3,:3]-np.outer(n,n)-I*cross)*HALF % PRIME
        q[j,3:,3:] = np.array([[1+w,u-I*v],[u+I*v,1-w]])*HALF % PRIME
    return p, q


P, Q = projectors()
H = (P-Q) % PRIME


def bracket_rank(generators):
    """Dimension after reduction. Insert pivots until invariant under every ad H."""
    basis = []

    def insert(x):
        for pos, v in basis:
            x = (x-x.flat[pos]*v) % PRIME
        pivots = np.flatnonzero(x)
        if len(pivots):
            pos = pivots[0]
            basis.append((pos, x*pow(int(x.flat[pos]),-1,PRIME) % PRIME))

    for g in generators:
        insert(g)
    # The list iterator also visits newly added pivots.
    for _, x in basis:
        for g in generators:
            insert((g@x-x@g) % PRIME)
    return len(basis)


def lie_rank(indices):
    return bracket_rank(H[list(indices)])


def pulse(index, phase):
    """phase is exp(i theta) reduced. Conjugation of this root means inversion."""
    return (EYE+(phase-1)*P[index]+(pow(phase,-1,PRIME)-1)*Q[index]) % PRIME


def jacobian(quarters=QUARTERS, face=FACE):
    """Columns U^{-1} dU/i in the 12 block entries other than the last diagonal."""
    forward, inverse = EYE, EYE
    result = []
    for j, t in enumerate(quarters):
        p = face[j % 3]
        v = inverse@H[p]@forward % PRIME
        result.append(np.r_[v[:3,:3].ravel(),v[3:,3:].ravel()[:-1]])
        forward = pulse(p,pow(I,t,PRIME))@forward % PRIME
        inverse = inverse@pulse(p,pow(I,-t,PRIME)) % PRIME
    return np.array(result).T


def determinant(matrix):
    a = matrix.copy()
    n = len(a)
    if a.shape != (n,n):
        raise ValueError('square matrix required')
    value = 1
    for i in range(n):
        rows = np.flatnonzero(a[i:,i])
        if not len(rows):
            return 0
        j = i+rows[0]
        if i!=j:
            a[[i,j]] = a[[j,i]]
            value = -value
        pivot = int(a[i,i])
        value = value*pivot % PRIME
        a[i+1:] = (a[i+1:]-a[i+1:,i,None]*pow(pivot,-1,PRIME)*a[i]) % PRIME
    return value


def turns():
    """Return the 60 permutations and a word in fifth turns for each."""
    # cos(2π/5)=(sqrt(5)−1)/4, sin(2π/5)=Z/2.
    phase = ((ROOT-1)*HALF**2 + I*Z*HALF) % PRIME
    opposite = [N.tolist().index((-v % PRIME).tolist()) for v in N]
    table = {tuple(v.ravel()): j for j,v in enumerate(H)}
    generators = []
    for p, q in enumerate(opposite):
        turn = pulse(q,pow(phase,-1,PRIME))@pulse(p,phase) % PRIME
        inverse = pulse(p,pow(phase,-1,PRIME))@pulse(q,phase) % PRIME
        changed = turn@H@inverse % PRIME
        generators.append(tuple(table[tuple(v.ravel())] for v in changed))
    start = tuple(range(12))
    words, todo = {start:()}, [start]
    while todo:
        current = todo.pop()
        for j, g in enumerate(generators):
            image = tuple(g[p] for p in current)
            if image not in words:
                words[image] = words[current]+(j,)
                todo.append(image)
    return words


def audit():
    ranks = {str(n):dict(sorted(Counter(lie_rank(subset)
                 for subset in combinations(range(12),n)).items())) for n in (1,2,3)}
    group = turns()
    minors = {''.join(map(str,f)):determinant(jacobian(face=f)) for f in permutations(FACE)}
    return dict(face=FACE, prime=PRIME, face_rank=lie_rank(FACE),
                rank_histograms=ranks, quarter_turns=QUARTERS,
                jacobian_determinant=determinant(jacobian()), all_orders=minors,
                turns=len(group), orbit=len({g[0] for g in group}),
                face_stabilizer=sum({g[i] for i in FACE}==set(FACE) for g in group))


if __name__=='__main__':
    print(json.dumps(audit(), indent=2))
