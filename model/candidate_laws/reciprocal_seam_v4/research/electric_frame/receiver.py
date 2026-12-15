"""Direct site test of a quarter-turn kick along the third axis, in both senses."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from ...dynamics import RATE
from ..charged_words.words import N, group
from . import axis

COUNT = 4
SITES = 4


def permutation(index):
    return sparse.csc_matrix((np.ones(N), (index, np.arange(N))), shape=(N, N))


def operators():
    """Use the native stabilizer on the lower. All other spatial directions are uniform."""
    w = group()
    h = axis.fixed()[1]
    y = np.eye(5, dtype=complex)[:, 4]
    for u in axis.pulses(h):
        y = u @ y
    eye = sparse.eye(N, format="csc")
    total = sparse.csc_matrix((N, N), dtype=complex)
    for k in w.vertices:
        # g -> Z V g h. Build a single permutation, including all 120 inputs.
        images = w.table[w.central, w.table[k, w.table[:, h]]]
        diff = eye-y[-1].conjugate()*permutation(images)
        total += (diff.conj().T @ diff)*(RATE/24)
    shift = np.roll(np.eye(SITES), 1, axis=0)
    d = permutation(w.table[w.third])
    flag = .5j*(d-d.T)
    travel = sum(sparse.kron(np.eye(SITES)-matrix, eye+s*flag)
                 for s, matrix in ((1, shift), (-1, shift.T)))*(RATE/6)
    diagonal = sparse.kron(np.eye(SITES), total)
    block = sparse.bmat([[diagonal, travel], [travel.conj().T, -diagonal]], format="csc")
    return total, block


def read(hand):
    if hand not in (1, -1):
        raise ValueError("Choose the orientation of the kick")
    w = group()
    m, h = operators()
    # This one time comparison is repeated, with no supplied right or spin projector.
    u = expm_multiply(-3j*m, np.eye(N))
    v = np.eye(N)[:, w.unit]
    for _ in range(64):
        v = (v+u @ v)/2
    yield_rate = float(np.vdot(v, v).real)
    v /= np.sqrt(yield_rate)
    initial = np.kron(np.ones(SITES)/np.sqrt(SITES), v)
    low = np.r_[initial, 0*initial]
    kick = np.tile(np.repeat((1j*hand)**np.arange(SITES), N), 2)
    start = low*kick
    final = expm_multiply(-1j*COUNT*h, start)
    pulled = final*kick.conj()
    second = final[N*SITES:].reshape(SITES, N)
    turn = w.table[w.first]
    contrast = np.vdot(second, 1j*second[:, np.argsort(turn)]).real
    transfer = float(np.linalg.norm(second)**2)

    def energy(x):
        return float(np.vdot(x, h @ x).real)

    return dict(transfer=transfer, plus=float(transfer+contrast)/2,
                minus=float(transfer-contrast)/2, accepted=yield_rate,
                inputs=energy(low), kick=energy(start)-energy(low),
                residual=energy(final)-energy(start), undo=energy(pulled)-energy(final))


def compare(forecast, seed=701):
    if forecast["count"] != COUNT or forecast["hold"] != (0., 0., np.pi/2):
        raise ValueError("Use the third-axis comparison at the specified count")
    r, s = read(1), read(-1)
    rates = (r["transfer"], s["transfer"], r["plus"], s["plus"])
    keys = ("transfer", "transfer", "forward", "reverse")
    rng = np.random.default_rng(seed)
    n = forecast["trials"]
    k = rng.binomial(n, rates)
    for key, x in zip(keys, k/n, strict=True):
        a, b = forecast["prediction"][key]
        if not a-forecast["error"] <= x <= b+forecast["error"]:
            raise ValueError("The site measurement contradicted the impulse fit")
    return dict(seed=seed, hits=k.tolist(), forward=r, reverse=s)
