"""Design finite launches. Only their terminal frequencies enter the weighing."""

from math import atan2, cos, hypot, pi, sin

import numpy as np

from .guide import CELLS, DISTANT, N, RATE, WINDOW, X, increment

REACH = 82
LENGTH = 5
# Trial support only. No periodic identification and no reflection at the cutoff.
OFFSETS = np.r_[np.arange(-REACH, 0), np.arange(1, REACH+1)]


def blocks(d):
    """Centred L contact and ordinary U contact including half of each idle price."""
    g = RATE
    w = hypot(g, d/2)
    hop = 1j*g*sin(w)/w
    stay = np.exp(-0.5j*d)*(cos(w)+0.5j*d*sin(w)/w)
    charge = np.array([[stay, hop], [hop, stay.conjugate()]])
    rest = np.diag([1, np.exp(-1j*LENGTH*d/4)])
    neutral = np.array([[cos(g), 1j*sin(g)], [1j*sin(g), cos(g)]])
    return tuple(np.exp(-1j*g)*u for u in (rest @ charge @ rest, neutral))


def candidates(f, k):
    """Project a translation fibre onto 1 <= |y-x| <= REACH after a whole sweep."""
    lower, upper = blocks(increment(f))
    index = {(x, x+int(r)): j+len(OFFSETS)*x
             for x in (0, 1) for j, r in enumerate(OFFSETS)}

    def moves(x, y, parity):
        a = x + (1 if x % 2 == parity else -1)
        b = y + (1 if y % 2 == parity else -1)
        if a == y:
            # One active link sees both labels.
            yield x, y, lower[x % 2, x % 2]
            yield y, x, lower[y % 2, x % 2]
        else:
            for i in (x, a):
                for j in (y, b):
                    yield i, j, lower[i % 2, x % 2]*upper[j % 2, y % 2]

    u = np.zeros((len(index), len(index)), complex)
    for (x, y), col in index.items():
        for i, j, v in moves(x, y, 0):
            for h, l, w in moves(i, j, 1):
                cell = h//2
                row = index.get((h-2*cell, l-2*cell))
                if row is not None:
                    u[row, col] += np.exp(-1j*k*cell)*v*w
    values, vectors = np.linalg.eig(u)
    near = [j for (x, y), j in index.items() if abs(x-y) == 1]
    weight = (abs(vectors[near])**2).sum(axis=0)
    selected = np.flatnonzero((weight > 0.3) & (abs(values) > 1-1e-8))
    if len(selected) != 2:
        raise ValueError("The launch search did not isolate two compact trials")
    for j in sorted(selected, key=lambda j: -np.angle(values[j])):
        a = vectors[:, j].reshape(2, -1)
        a *= np.exp(-1j*np.angle(a[0, REACH]))
        v = np.zeros((N, N), complex)
        for x in WINDOW:
            v[x, x+OFFSETS] = a[x % 2]*np.exp(1j*k*((x-X)//2))/np.sqrt(CELLS)
        yield v


def reference(f):
    """A low single at zero cell phase and a remote uniform upper."""
    lower, _ = blocks(increment(f))
    values, columns = np.linalg.eig(lower @ lower)
    j = np.argmax(values.real)
    mode = columns[:, j]
    mode *= np.exp(-1j*np.angle(mode[0]))
    v = np.zeros((N, N), complex)
    for x in WINDOW:
        v[x, DISTANT-4:DISTANT+6] = mode[x % 2]/(CELLS*np.sqrt(2))
    return v, float(-np.angle(values[j]))


def edge_reference(f, k, mesh=4096):
    """Prepare a separated pair with the same total translation phase."""
    lower, upper = blocks(increment(f))

    def waves(turn, q):
        odd = np.broadcast_to(turn, (mesh, 2, 2)).copy()
        odd[:, 0, 1] *= np.exp(-1j*q)
        odd[:, 1, 0] *= np.exp(1j*q)
        values, columns = np.linalg.eig(odd @ turn)
        # Complementary low and high frequencies lie in [0, 2 pi).
        angles = (-np.angle(values)+1e-10) % (2*pi)-1e-10
        idx = angles.argmin(axis=1)
        return angles[np.arange(mesh), idx], columns[np.arange(mesh), :, idx]

    q = np.arange(mesh)*(2*pi/mesh)
    a, left = waves(lower, q)
    b, right = waves(upper, k-q)
    price = a+b
    # Select the first minimum within numerical resolution, preserving ties.
    j = int(np.flatnonzero(price <= min(price)+1e-11)[0])
    x = np.array(WINDOW)
    y = x + DISTANT-X
    u = left[j, x % 2]*np.exp(1j*q[j]*((x-X)//2))
    w = right[j, y % 2]*np.exp(1j*(k-q[j])*((y-DISTANT)//2))
    v = np.zeros((N, N), complex)
    v[np.ix_(x, y)] = np.outer(u, w)/CELLS
    v *= np.exp(-1j*np.angle(v[X, DISTANT]))
    return v, j, float(price[j])


def continuum(f, k, mesh=4096):
    """Enclose all separated L and U angles at fixed total cell phase."""
    d = increment(f)
    w = hypot(RATE, d/2)
    p = (RATE*sin(w)/w)**2
    beta = (LENGTH-2)*d/2 + 2*atan2(d*sin(w)/(2*w), cos(w))
    q = np.arange(mesh)*(2*pi/mesh)
    a = np.arccos((1-p)*cos(beta)-p*np.cos(q))
    b = np.arccos(np.clip((1-np.cos(k-q))/2, -1, 1))
    centre = pi + LENGTH*d/2
    # Each free step has just one momentum-dependent hopping factor.
    margin = 2*pi/mesh + 1e-10
    return [float(centre-max(a+b)-margin), float(centre+max(a+b)+margin)]
