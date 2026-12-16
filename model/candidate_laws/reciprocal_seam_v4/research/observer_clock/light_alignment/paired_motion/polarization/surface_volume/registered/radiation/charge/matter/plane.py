"""Two separate spectral measures and a joint test of their depth registration."""

from math import cos, gcd, pi, sin, sqrt

import numpy as np

from .. import geometry, release, transport

C = sqrt(2/3)
KAPPA = 9*transport.CHI
BOXES = ((3, 3, 3), (4, 4, 4), (7, 7, 7), (12, 12, 12), (5, 7, 8))
WORK_BIN = 1e-6
MOMENT_ERR = 1e-6


def phases(size):
    return 2*pi*np.fft.fftfreq(size)


def horizontal(x, y):
    """Two signed currents, the even current and the owner Laplace splitting."""
    return ((sin(x)-sin(y)+2*sin(x-y))/(3*sqrt(6)),
            (sin(x)+sin(y))/(3*sqrt(2)),
            (3-cos(x)-cos(y)-cos(x-y))/3,
            abs(1+np.exp(1j*x)+np.exp(1j*y)))


def bulk(shape, stride=1, even=1):
    """Signed beta coefficient in kappa. The first cost uses its magnitude."""
    nx, ny, nz = shape
    if gcd(stride, nz) != 1:
        raise ValueError("A single material cycle is required")
    z = phases(nz)
    delta = 4*np.sin(z/2)**2
    total = 0.
    for x in phases(nx):
        for y in phases(ny):
            u, v, r, split = horizontal(x, y)
            keep = (x != 0) | (y != 0) | (z != 0)
            a = 3+delta[keep]
            g = a/((a-split)*(a+split))
            k = z[keep]*stride
            w = even*(r+C*(1-np.cos(k)))
            norm = np.sqrt(u*u+v*v+(C*np.sin(k))**2+w*w)
            if np.min(norm) < 1e-10:
                raise ValueError("Extra zero orbitals change the perturbation space")
            total += g @ (w/norm)
    return total/(nx*ny*nz)


def moments(nodes, weights, depth):
    """Chebyshev returns. A surface spectrometer supplies nodes and signed weights."""
    return np.polynomial.chebyshev.chebvander(nodes, depth-1).T @ weights


def records(x, y, cycle):
    """Diagonalize the free current and both electric branches at one plane only."""
    depth = len(cycle)
    unit = np.eye(depth)
    edge = unit[:, cycle]
    # edge |j> = |cycle[j]>. Keep the field in its original registration.
    even = (edge+edge.T)/2
    odd = (edge.T-edge)/(2j)
    u, v, r, split = horizontal(x, y)
    w = r*unit+C*(unit-even)
    p = np.array([[0, 1], [1, 0]])
    q = np.array([[0, -1j], [1j, 0]])
    b = np.diag([1., -1.])
    spin = np.kron(u*p+v*q, unit)+np.kron(b, C*odd)
    h = np.kron(p, spin)+np.kron(np.kron(b, np.eye(2)), w)
    energies, vectors = np.linalg.eigh(h)
    beta = np.array([1, 1, -1, -1])
    weight = beta @ abs(vectors[::depth])**2 / 4
    weight *= np.where(abs(energies) < 1e-10, 0, np.sign(energies))
    nodes = 1-(energies**2-u*u-v*v-r*r)/(2*C*(r+C))
    matter = moments(nodes, weight, depth)
    electric = np.zeros(depth)
    lap = 2*unit-np.roll(unit, 1, axis=0)-np.roll(unit, -1, axis=0)
    for band in (3-split, 3+split):
        costs, basis = np.linalg.eigh(lap+band*unit)
        # A uniformly returned net charge removes both bands at total zero.
        keep = (x != 0) | (y != 0) | (abs(costs-band) > 1e-10)
        values = abs(basis[0, keep])**2/(2*costs[keep])
        electric += moments(1-(costs[keep]-band)/2, values, depth)
    return matter, electric


def successor(depth, stride=1):
    return (np.arange(depth)+stride) % depth


def return_map(shape, cycle):
    nx, ny, depth = shape
    at = 0
    visited = set()
    if sorted(cycle) != list(range(depth)):
        raise ValueError("Depth transfer must preserve individual bookings")
    for _ in range(depth):
        visited.add(at)
        at = cycle[at]
    if len(visited) != depth:
        raise ValueError("Disconnected layer order")
    data = [records(x, y, cycle) for x in phases(nx) for y in phases(ny)]
    return np.array(data)


def joint_work(electric, cycle):
    """Incoherent mixture of single adjacent dipoles. Each source pays the field."""
    depth = len(cycle)
    return 2*KAPPA*np.mean(electric[0]-electric[(cycle-np.arange(depth)) % depth])


def detector(shape, moment_data, observed, stream=48):
    """Allow a full last-place error on every moment. Retain all signs."""
    depth = shape[2]
    a, b = moment_data.transpose(1, 0, 2)
    first = np.mean(np.sum(a*b, axis=1))
    pad = MOMENT_ERR*np.mean(np.sum(abs(a)+abs(b)+MOMENT_ERR, axis=1))
    line = b.mean(axis=0)
    cost = line[0]-line[1]
    eps = 2*MOMENT_ERR
    found = {}
    for home in geometry.HOMES:
        _, price, _ = release.calibrate(home, stream)
        k = 9*price
        work = 2*k*(cost+np.array([-eps, eps]))
        seen = (round(observed/WORK_BIN)+np.array([-.5, .5]))*WORK_BIN
        # Each wrong edge costs at least the difference to separation two.
        reject = None
        if depth >= 4:
            second = min(line[1]-line[2:-1])
            reject = 2*k[0]*(cost-eps+(second-eps)/depth)
        fits = work[0] <= seen[1] and seen[0] <= work[1]
        unique = fits and (reject is None or seen[1] < reject)
        found[home] = dict(work=work, seen=seen, other_min=reject,
                           aligned=bool(unique),
                           linear=k*(first+np.array([-pad, pad])) if unique else None)
    return found


def experiment(shape, stride=1):
    cycle = successor(shape[-1], stride)
    data = return_map(shape, cycle)
    cost = joint_work(data[:, 1].mean(axis=0), cycle)
    measured = detector(shape, np.round(data, 6), cost)
    return dict(shape=shape, stride=stride, direct=KAPPA*bulk(shape, stride),
                cost=cost, readers=measured)


if __name__ == "__main__":
    for box in BOXES:
        print(experiment(box))
    print(experiment((7, 7, 7), 2))
