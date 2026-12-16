"""One coherent charge on the cell with its full integral field and no route controller."""

from functools import lru_cache
from fractions import Fraction

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh
import sympy as sp

from ..dipole import field
from ..dipole.return_path import LENGTH, GRAPH, step
from . import delivery

G = delivery.G
SCALE = delivery.SCALE
V = 1/12


@lru_cache(maxsize=1)
def projector():
    """Verify the rational orthogonal projector onto all closed edge currents."""
    b = sp.Matrix(field.INCIDENCE.astype(int).tolist())[:-1, :]
    p = sp.eye(30)-b.T*(b*b.T).inv()*b
    if b*p != sp.zeros(11, 30) or p != p.T or p*p != p:
        raise ArithmeticError("Cycle projection")
    if set(p.diagonal()) != {sp.Rational(19, 30)} or p.trace() != 19:
        raise ArithmeticError("Edge leverage")
    return np.array(p, dtype=float)


def bound(cycle):
    """Minimum of g k + beta (a-k)^2/k below a. Above a the first term suffices."""
    if cycle:
        projector()
    a, weight = (5, 19/30) if cycle else (3, 1)
    beta = V*weight**2/8
    return float(SCALE*2*a*(np.sqrt(beta*(G+beta))-beta))


def preparation(root, depth):
    """A variational subspace. Truncate the vectors, retain all 5g diagonal terms."""
    start = root, (0,)*30
    records = [start]
    index = {start: 0}
    left, right = [], []
    layer = 0
    for level in range(depth+1):
        stop = len(records)
        for i in range(layer, stop):
            u, n = records[i]
            for v in GRAPH[u]:
                k, sign = step(u, v)
                after = n[:k]+(n[k]+sign,)+n[k+1:]
                dest = v, after
                if dest not in index:
                    if level == depth:
                        continue
                    index[dest] = len(records)
                    records.append(dest)
                left.append(i)
                right.append(index[dest])
        layer = stop
    ports, fields = map(np.array, zip(*records, strict=True))
    if not np.array_equal(fields @ field.INCIDENCE.T, np.eye(12)[root]-np.eye(12)[ports]):
        raise ArithmeticError("Unbalanced charge")
    u = (fields*fields).sum(axis=1)
    if np.any(u < LENGTH[root, ports]):
        raise ArithmeticError("Below the minimum path price")
    n = len(records)
    a = sparse.csr_matrix((np.ones(len(left)), (left, right)), shape=(n, n))
    if (a-a.T).nnz or a.nnz != len(left):
        raise ArithmeticError("Nonreciprocal field")
    return ports, fields, a


def check(ports, fields, psi, root, cycle):
    """Calculate the uncertainty identity on all incident edges, including zero extensions."""
    p = projector() if cycle else np.eye(30)
    # For every oriented base link, compare two aligned lists of field outcomes.
    total = difference = means = mixed = observed = 0.
    for k, (i, j) in enumerate(field.EDGES):
        aligned = {}
        for t in np.flatnonzero((ports == i) | (ports == j)):
            side = int(ports[t] == j)
            n = fields[t].copy()
            n[k] -= side
            aligned.setdefault(n.tobytes(), [0., 0., n @ p[k]])[side] = psi[t]
        a, b, x = np.array(list(aligned.values())).T
        y = x+p[k, k]
        total += (a @ b)*p[k, k]
        difference += (a-b) @ (a-b)
        means += (b*b) @ y-(a*a) @ x
        mixed += (a-b) @ (b*y+a*x)
        observed += (a*x) @ (a*x)+(b*y) @ (b*y)
    predicted = 0 if cycle else 1-psi[ports == root] @ psi[ports == root]
    if abs(means-predicted) > 1e-10 or abs(total-means-mixed) > 1e-10:
        raise ArithmeticError("Current identity")
    full = (psi*psi) @ ((fields @ p)**2).sum(axis=1)
    if mixed**2 > 2*difference*observed+1e-10 or observed > full+1e-10:
        raise ArithmeticError("Uncertainty bound")
    return difference


def certificate(psi, u, adjacency):
    """Round the trial amplitudes and price their quotient with pi < 22/7."""
    z = [round(float(x)*10**7) for x in psi]
    norm = sum(x*x for x in z)
    if not norm:
        raise ArithmeticError("Zero witness")
    field_cost = sum(int(v)*x*x for v, x in zip(u, z, strict=True))
    a, b = adjacency.nonzero()
    exchange = 5*norm-sum(z[i]*z[j] for i, j in zip(a, b, strict=True))
    if exchange < 0:
        raise ArithmeticError("Invalid trial graph")
    return Fraction(66*exchange+7*field_cost, 14*norm)


def trial(root, depth):
    ports, fields, adjacency = preparation(root, depth)
    u = (fields*fields).sum(axis=1)
    h = sparse.diags(5*G+V*u)-G*adjacency
    _, vec = eigsh(h, k=1, which="SA", v0=np.ones(len(ports)), tol=1e-11)
    psi = vec[:, 0]
    psi /= np.linalg.norm(psi)
    k = float(5-psi @ (adjacency @ psi))
    electric = float((psi*psi) @ u/2)
    if depth <= 4:
        for cycle in (False, True):
            if abs(check(ports, fields, psi, root, cycle)-k) > 1e-10:
                raise ArithmeticError("Uncounted boundary edges")
    upper = float(psi @ (h @ psi))*SCALE
    if abs(upper-G*SCALE*k-electric) > 1e-10 or upper < max(bound(True), bound(False)):
        raise ArithmeticError("Inconsistent work price")
    proof = certificate(psi, u, adjacency)
    if depth == 7 and proof >= Fraction(704, 100):
        raise ArithmeticError("Upper witness too weak")
    return dict(root=root, depth=depth, states=len(ports), upper=upper, electric=electric,
                certified=str(proof))


if __name__ == "__main__":
    print("individual", bound(False), "cycle", bound(True))
    for mouth in (3, 0):
        for radius in (2, 4, 6, 7):
            print(trial(mouth, radius), flush=True)
