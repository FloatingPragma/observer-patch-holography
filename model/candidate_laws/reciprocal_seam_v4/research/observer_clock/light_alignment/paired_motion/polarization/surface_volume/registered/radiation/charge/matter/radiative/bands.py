"""Path-resolved current and vacuum response on a periodic owner product."""

from math import prod

import numpy as np

from .. import plane
from ... import modes

X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
BETA = np.kron(Z, np.eye(2))
GAMMA = np.array([np.kron(X, a) for a in (X, Y, Z)])
C = plane.C
EVEN = np.array([1/3, 1/3, 1/3, C])
ODD = np.array([[1/np.sqrt(6), 1/np.sqrt(2), 0],
                [-1/np.sqrt(6), 1/np.sqrt(2), 0],
                [2/np.sqrt(6), 0, 0], [0, 0, 3*C]])/3
HOP = (-EVEN[:, None, None]*BETA+1j*np.einsum("uv,vij->uij", ODD, GAMMA))/2


def dagger(a):
    return np.swapaxes(a.conj(), -1, -2)


def wave(u, v):
    """Price of one displacement divided by kappa and the principal frequency."""
    _, b, skew, _ = modes.step(u, v)
    strength = u*(1-v/8)+v*(1-v/16)
    sine = np.sqrt(strength*(1-strength/4))
    if np.any(b <= 0) or np.any(strength >= 4):
        raise ArithmeticError("Unstable field")
    return (np.divide(-skew, (u+v)*sine, out=np.zeros_like(sine), where=strength > 0),
            np.arctan2(sine, 1-strength/2))


def axes(k):
    """Each horizontal step uses two links via a common down owner."""
    x, y, z = k.T
    phase = np.column_stack((x, y, x-y, z))
    path = np.zeros((len(k), 4, 5), complex)
    for i, (start, end) in enumerate(((1, 0), (2, 0), (1, 2))):
        path[:, i, start] = 1
        path[:, i, end] = -np.exp(1j*phase[:, i])
    path[:, 3, 3] = 1
    return phase, path


def projectors(k):
    """Yield wave projectors on the three horizontal and two vertical links."""
    x, y, z = k.T
    phase = np.column_stack((np.ones(len(k)), np.exp(-1j*x), np.exp(-1j*y)))
    d = np.stack((np.ones_like(phase), -phase), axis=1)
    eigen, frames = np.linalg.eigh(d @ dagger(d))
    s = 1-np.exp(-1j*z)
    delta = abs(s)**2
    null = np.roll(phase, -1, axis=1)-np.roll(phase, 1, axis=1)
    f = (abs(null)**2).sum(axis=1)
    zero = (x == 0) & (y == 0)
    column = null[:, :, None]
    transverse = np.zeros((len(k), 5, 5), complex)
    transverse[~zero, :3, :3] = (column[~zero] @ dagger(column[~zero]))/f[~zero, None, None]
    transverse[zero, :3, :3] = np.eye(3)-1/3
    yield "horizontal", transverse, *wave(f/9, 2*delta/3)
    for j, label in enumerate(("acoustic", "optical")):
        lam = eigen[:, j].copy()
        excluded = zero if j == 0 else np.zeros(len(k), bool)
        lam[excluded] = 1
        u = frames[:, :, j:j+1]
        lower = np.sqrt(lam[:, None, None])
        mixed = np.concatenate(((dagger(d) @ u)*s[:, None, None]/lower, -lower*u), axis=1)
        mixed /= np.sqrt((lam+delta)[:, None, None])
        mixed[excluded] = 0
        v = 2*(lam+delta)/3
        v[excluded] = 0
        yield label, mixed @ dagger(mixed), *wave(0., v)


def inputs(k):
    """Matrices for the free sign and a hop emitting into each link."""
    phase, paths = axes(k)
    ex = np.exp(-1j*phase[:, :, None, None])
    h = (np.einsum("ij,jkl->ikl", np.sin(phase) @ ODD, GAMMA)
         + ((1-np.cos(phase)) @ EVEN)[:, None, None]*BETA)
    e = np.sqrt(np.real(np.trace(h @ h, axis1=1, axis2=2))/4)
    sign = np.divide(h, e[:, None, None], out=np.zeros_like(h), where=e[:, None, None] > 0)
    current = np.einsum("bde,bdij->beij", paths, ex*HOP-dagger(HOP))
    return paths, e, sign, current


def projection(k):
    paths, e, sign, current = inputs(k)
    data = {}
    for label, proj, weight, omega in projectors(k):
        atten = (paths @ proj @ dagger(paths)).diagonal(axis1=1, axis2=2).real
        damp = weight*(atten @ EVEN)/2
        # The vacuum contraction and the intermediate one-quantum state have
        # different denominators. Exclude the zero shell from this contraction.
        factor = np.divide(weight, e+omega, out=np.zeros_like(weight), where=e > 0)
        acted = sign[:, None] @ current
        # For matrix multiplication sum the shared spinor index, not external slots.
        weighted = (proj.transpose(0, 2, 1) @ acted.reshape(len(k), 5, -1)).reshape(current.shape)
        virtual = (dagger(current) @ weighted).sum(axis=1)
        correction = -(factor[:, None, None]*virtual).sum(axis=0)
        pair = np.sum(np.divide(weight*C**2, 2*omega, out=np.zeros_like(weight),
                                where=(e == 0) & (omega > 0)))
        data[label] = damp.sum(), correction, pair
    delta = 2-2*np.cos(k[:, 2])
    f = 2*(3-np.cos(k[:, 0])-np.cos(k[:, 1])-np.cos(k[:, 0]-k[:, 1]))
    a = 3+delta
    green = np.divide(a, f+delta*(6+delta), out=np.zeros_like(a), where=e > 0)
    return np.sum(green*sign[:, 0, 0].real), data


def coefficients(shape):
    n = prod(shape)
    if len(shape) != 3 or min(shape) < 1:
        raise ValueError("Check periodic owner counts")
    yz = np.array(np.meshgrid(*map(plane.phases, shape[1:]), indexing="ij")).reshape(2, -1).T
    static = 0.
    answers = {}
    for x in plane.phases(shape[0]):
        core, terms = projection(np.column_stack((np.full(len(yz), x), yz)))
        static += core/n
        for key, (loss, correction, pair) in terms.items():
            a, b, d = answers.get(key, (0., np.zeros((4, 4), complex), 0.))
            answers[key] = (a+loss/n, b+correction/n, d+pair/n)
    parts = {}
    for key, (attenuation, correction, pair) in answers.items():
        virtual = np.trace(BETA @ correction).real/4
        if np.linalg.norm(correction-virtual*BETA) > 1e-10:
            raise ArithmeticError("The zero-slot matrix needs more than a rail splitting")
        parts[key] = dict(vacuum=attenuation, virtual=virtual, pair=pair)
    return static, parts


def leading(shape, use=("horizontal", "acoustic", "optical")):
    static, data = coefficients(shape)
    vacuum = static+sum(data[s]["vacuum"] for s in use)
    mass = vacuum+sum(data[s]["virtual"] for s in use)
    pair = sum(data[s]["pair"] for s in use)
    if mass <= 0:
        raise ArithmeticError("Check the active rail")
    root = np.hypot(mass, pair)
    work = pair+2*root-mass
    curvature = C**2*(2*(1+pair/root)/(root-pair)-1/mass)
    return dict(static=static, vacuum=vacuum, mass=mass, pair=pair,
                work=work, product=work*curvature, parts=data)


if __name__ == "__main__":
    for dims in ((1, 1, 2), (1, 1, 3), (2, 1, 2), (2, 2, 2),
                 (3,)*3, (4,)*3, (8,)*3, (16,)*3, (32,)*3):
        print(dims, leading(dims))
