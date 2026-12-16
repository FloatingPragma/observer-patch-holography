"""Check the star permutations and rotate the actual charge placement in a control."""

from collections import defaultdict

import numpy as np
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from ...interchange.fork import AXES, I
from ..survey import dynamics
from . import pulse


def stars(data):
    adjacent = defaultdict(list)
    for i, j in data.edges:
        adjacent[i].append(j)
        adjacent[j].append(i)
    count = 0
    worst = 0.
    volumes = []
    for i, ends in adjacent.items():
        if len(ends) != 16:
            continue
        count += 1
        moves = data.terminals[ends] != data.terminals[i]
        single = moves.sum(axis=1) == 1
        if single.sum() != 4:
            raise ValueError("Check the single steps")
        rays = data.positions[ends]-data.positions[i]
        sight = data.optics[ends]-data.optics[i]
        for sign in (1, -1):
            targets = np.array([[0, 1, 0], [0, 0, 1], [sign*np.sqrt(3)/2, .5, 0]])
            selected = np.linalg.norm(rays[None, :, :]-targets[:, None, :], axis=2).argmin(axis=1)
            if np.max(abs(rays[selected]-targets)) > 1e-10:
                raise ValueError("Missing oriented triple")
            volumes.append(sign*np.linalg.det(sight[selected]))
        for transform in (np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]),
                          np.diag([-1, 1, -1])):
            images = rays @ transform.T
            d = np.linalg.norm(images[:, None, :]-rays[None, :, :], axis=2)
            permutation = d.argmin(axis=1)
            if (np.max(d.min(axis=1)) > 1e-10 or len(set(permutation)) != 16 or
                    not np.array_equal(moves[permutation], moves[:, ::-1])):
                raise ValueError("Incompatible star")
            worst = max(worst, float(np.max(abs(sight @ transform.T-sight[permutation]))))
    if not count or worst > 1e-8:
        raise ValueError("No matching optical stars")
    return dict(count=count, error=worst, volume=[float(min(volumes)), float(max(volumes))])


def echo(lap, prices, v):
    """Ordinary motion with an unequal hold versus the specified mean generator."""
    waves = []
    balanced = []
    for side in range(2):
        price = prices[:, side]
        other = prices[:, 1-side]
        waves.append(expm_multiply(-8j*(lap+diags(price)), v))
        # Two half holds with intervening and restoring exchanges. Motion off here.
        balanced.append(v*np.exp(-4j*price)*np.exp(-4j*other))
    return dict(split=float(np.linalg.norm((prices[:, 0]-prices[:, 1])*v)),
                mismatch=float(np.linalg.norm(balanced[0]-balanced[1])),
                bias=float(abs(np.vdot(*waves))**2),
                difference=float(.5*np.sum(abs(abs(waves[0])**2-abs(waves[1])**2))))


def tagged(left, right, protocol=pulse.FOUR, parity=-1):
    """Keep the two assignments in increasing occupied order at each output."""
    basis = pulse.outcomes(protocol)
    if protocol == pulse.ONE:
        raise ValueError("Two charges required")
    swap = np.eye(4)[[0, 2, 1, 3]]
    state = np.zeros(4*len(basis), complex)
    state[:4] = np.kron(left, right)
    for links, time in protocol:
        h = np.zeros((len(state), len(state)))
        for k, row in enumerate(basis):
            for i, j in links:
                if (i in row) == (j in row):
                    continue
                moved = [j if x == i else i if x == j else x for x in row]
                end = basis.index(tuple(sorted(moved)))
                hop = parity*swap if moved[0] > moved[1] else np.eye(4)
                start = slice(4*k, 4*k+4)
                h[start, start] += np.eye(4)
                h[4*end:4*end+4, start] -= hop
        np.testing.assert_array_equal(h, h.T)
        state = expm((-1j*dynamics.RATE*time)*h) @ state
    counts = np.sum(abs(state.reshape(-1, 4))**2, axis=1)
    np.testing.assert_allclose(counts.sum(), 1., atol=1e-13)
    return float(pulse.contrast(protocol, counts))


def reversal(quarter, cross=None):
    """Keep the same two gates in each order. Compare all incoming placements."""
    phase = np.diag([1., 1j])
    half = quarter @ quarter
    if cross is None:
        cross = phase @ half @ phase.conj().T
    difference = (half @ cross-cross @ half)/2
    p = np.linalg.eigvalsh(difference.conj().T @ difference)
    return dict(miss=float(abs(quarter[0, 0])**2), across=float(abs(cross[0, 0])**2),
                dark=p.tolist())


def orientation(start, phase_sign):
    """Signed readout from paired occupations alone. The phase drive is external."""
    b = np.array([0., 1.])

    def drive(angle):
        return start*np.array([1., np.exp(1j*angle)])

    c = drive(phase_sign*np.pi/3)
    ordinary = [tagged(u, v) for u, v in ((start, b), (b, c), (c, start))]
    changed = [tagged(drive(angle), c) for angle in (-np.pi/2, np.pi/2)]
    return dict(ordinary=ordinary, changed=changed, oriented=-2*(changed[0]-changed[1]))


def commands():
    native = dynamics.Sector([(0, 1)], {0: 5, 1: 4}, [0])
    x = native.launch()
    h = native.hamiltonian-np.diag(native.electric)
    mix = expm(-1j*h)
    half = mix @ mix
    phase = np.diag([1., 1j])
    y = phase @ half @ phase.conj().T
    # Spatial X,Y,Z assigned to the three analyzed placement contrasts -X,Y,-Z.
    a, b, c = -AXES[0], AXES[1], -AXES[2]
    for op, targets in ((mix, (a, c, -b)), (y, (-a, b, -c))):
        for axis, target in zip((a, b, c), targets):
            np.testing.assert_allclose(op @ axis @ op.conj().T, target, atol=1e-14)
    pair = mix @ x
    offset = np.diag([1., np.exp(1j*np.pi/3)]) @ pair
    table = []
    for left, right in ((x, x), (x, y @ x), (x, pair), (pair, offset)):
        scores = [tagged(left, right, protocol) for protocol in (pulse.THREE, pulse.FOUR)]
        table.append([float(abs(left.conj() @ right)**2), *scores])
    signals = {name: [orientation(start, s) for s in (1, -1)]
               for name, start in (("balanced", pair), ("detuned", native.evolve(1)),
                                   ("sharp", x))}
    return dict(placement=table, triples=signals, sharp=reversal(half, y), balanced=reversal(mix),
                native=reversal(expm(-1j*native.hamiltonian)))
