"""All filled orbitals, vacancies and pair rearrangements on a short depth ring."""

from functools import lru_cache
from itertools import combinations
from math import comb

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from ... import read
from .. import geometry, release
from . import plane


@lru_cache(maxsize=None)
def basis(slots, count):
    return tuple(sum(1 << i for i in occupied)
                 for occupied in combinations(range(slots), count))


def add(slots, count, site):
    """Raise one occupation with the sign from all earlier occupied slots."""
    target = {bits: j for j, bits in enumerate(basis(slots, count+1))}
    start = basis(slots, count)
    mask = 1 << site
    entries = [(target[bits | mask], i, (-1)**(bits & (mask-1)).bit_count())
               for i, bits in enumerate(start) if not bits & mask]
    row, col, sign = zip(*entries, strict=True)
    return sparse.csr_matrix((np.array(sign, float), (row, col)), (len(target), len(start)))


def current(n, spin, even):
    shift = np.roll(np.eye(n), 1, axis=0)
    w = even*(np.eye(n)-(shift+shift.T)/2)
    j = spin*(shift.T-shift)/2
    # Multiply the second rail basis by i for a real matrix.
    return plane.C*np.block([[w, j], [j.T, -w]])


def species(n, count, spin, even):
    single = current(n, spin, even)
    raise_at = [add(2*n, count-1, i) for i in range(2*n)]
    kinetic = sum(single[i, j]*(raise_at[i] @ raise_at[j].T)
                  for i, j in zip(*np.nonzero(single), strict=True))
    bits = np.array(basis(2*n, count))
    occup = ((bits[:, None] >> np.arange(2*n)) & 1)
    return kinetic, occup[:, :n]+occup[:, n:]-1


def field(n):
    """Real-space Gauss solve including all three parallel horizontal links."""
    eye = np.eye(n)
    lap = 2*eye-np.roll(eye, 1, axis=0)-np.roll(eye, -1, axis=0)
    product = np.block([[lap+3*eye, -3*eye], [-3*eye, lap+3*eye]])
    source = np.vstack([eye-1/n, np.zeros_like(eye)])
    return source.T @ np.linalg.pinv(product, hermitian=True) @ source


def components(n, counts, even):
    left, a = species(n, counts[0], 1, even)
    right, b = species(n, counts[1], -1, even)
    kinetic = sparse.kronsum(right, left, format="csr")
    excess = (a[:, None]+b[None, :]).reshape(-1, n)
    work = np.sum((excess @ field(n))*excess, axis=1)
    return kinetic, work


def diagonalize(kinetic, work, kappa, count):
    h = kinetic+sparse.diags(kappa*work, format="csr")
    init = np.random.default_rng(2026120202).normal(size=len(work))
    values, states = eigsh(h, k=count, which="SA", v0=init, tol=1e-13)
    residual = np.linalg.norm(h @ states-states*values, axis=0)
    if max(residual) > 1e-10:
        raise ArithmeticError("Unresolved eigenspace")
    return values, states


def projection(n, excess, even):
    """First-order free reference energy, including the filled nonzero modes."""
    k = plane.phases(n)
    v = np.sin(k)
    w = even*(1-np.cos(k))
    unit = np.hypot(v, w)
    negative = np.zeros((n, 2, 2), complex)
    negative[1:, 0, 0] = (1-w[1:]/unit[1:])/2
    negative[1:, 1, 1] = (1+w[1:]/unit[1:])/2
    negative[1:, 1, 0] = negative[1:, 0, 1] = -v[1:]/(2*unit[1:])
    total = 0.
    for load in (1+excess, 1):
        negative[0] = np.diag([load == 2, load >= 1])[::even, ::even]
        for j in range(1, n):
            delta = 2-2*np.cos(k[j])
            g = .5*(1/delta+1/(6+delta))
            vacancies = np.eye(2)-np.roll(negative, j, axis=0)
            total += g*np.trace(negative @ vacancies, axis1=1, axis2=2).real.sum()
    return total/n


def measure(n, change, ground, target, kinetic, work, kappa, reference):
    """Transfer at plane zero to or from spin up. Keep no-clicks and sidebands."""
    e0, init = ground
    e1, final = target
    eye = sparse.eye(comb(2*n, n))
    result = []
    for site in (0, n):
        raise_at = add(2*n, n if change == 1 else n-1, site)
        transfer = sparse.kron(raise_at if change == 1 else raise_at.T, eye)
        vector = transfer @ init
        missed = init-transfer.T @ vector
        moved = vector @ vector
        lowest = (vector @ final)**2
        paid = vector @ (kinetic @ vector)+(kappa*work-e0) @ vector**2
        stopped = missed @ (reference @ missed)-e0*(missed @ missed)
        if abs(moved+missed @ missed-1) > 1e-11:
            raise ArithmeticError("Transfer branches do not exhaust the input")
        result.append(dict(weights=np.maximum([lowest, moved-lowest, 1-moved], 0),
                           transfer_work=paid, other_work=paid-(e1-e0)*lowest,
                           blocked_work=stopped, controller_work=paid+stopped))
    return result


def solve(n, even=1, fraction=1.):
    if n not in (3, 4) or even not in (-1, 0, 1) or (not even and n == 4):
        raise ValueError("Use the reserved shells")
    kappa = plane.KAPPA*fraction
    levels = {}
    ground = {}
    fields = {}
    detector = {}
    for q in (0, 1, -1, 2):
        counts = (n+1, n-1) if q == 2 else (n+q, n)
        kinetic, work = components(n, counts, even)
        values, states = diagonalize(kinetic, work, kappa, 6)
        levels[q] = values
        ground[q] = (values[0], states[:, 0])
        fields[q] = kappa*work @ states[:, 0]**2
        if q == 0:
            reference = kinetic+sparse.diags(kappa*work, format="csr")
        if q in (1, -1) and even and fraction > 0:
            detector[q] = measure(n, q, ground[0], ground[q], kinetic, work, kappa, reference)
    base = min(levels[0][0], levels[2][0])
    free = -2*np.linalg.eigvalsh(current(n, 1, even))[-n:].sum()
    return dict(gap={q: levels[q][0]-base for q in (1, -1)},
                field={q: fields[q]-fields[0] for q in (1, -1)},
                neutral=base-free, spin_gap=levels[2][0]-base,
                levels={q: v-base for q, v in levels.items()}, ports=detector)


def readings(n, actual):
    """Resolve first line work and count all three outcomes at both homes."""
    result = {}
    for home in geometry.HOMES:
        rng, price, _ = release.calibrate(home, 50-n)
        rate = 9*price
        linear = rate*plane.bulk((1, 1, n))
        reports = {}
        for q in (1, -1):
            centre = round(float(actual["gap"][q])/plane.WORK_BIN)*plane.WORK_BIN
            costs = centre+plane.WORK_BIN*np.array([-.5, .5])
            ports = []
            for port in actual["ports"][q]:
                counts = rng.multinomial(read.TRIALS, port["weights"])/read.TRIALS
                ports.append(np.clip(counts[:, None]+np.array([-1, 1])*read.ERROR/2, 0, 1))
            reports[q] = dict(work=costs, bins=ports)
        result[home] = dict(linear=linear, reports=reports)
    return result


if __name__ == "__main__":
    for depth in (4, 3):
        data = solve(depth)
        print(depth, data, readings(depth, data))
        print("trials", [plane.KAPPA*projection(depth, q, 1) for q in (0, 1, -1)])
        print("linear", plane.KAPPA*plane.bulk((1, 1, depth)))
        print("reduced", solve(depth, fraction=.001)["gap"])
        print("reversed", solve(depth, even=-1)["gap"])
    print("omitted", solve(3, even=0))
