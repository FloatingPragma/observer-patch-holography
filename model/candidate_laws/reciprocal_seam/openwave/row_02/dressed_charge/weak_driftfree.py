"""Passive two-cut motion and energy spectroscopy of every four-slot stop."""

from math import comb, pi, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.sparse import coo_matrix
from sympy import Matrix, eye

from . import weak_rest as w

t = w.t
c, u = t.c, t.u
SEED = 79044661258217
WORDS = np.array([[7, 6, i, 34] for i in (26, 27, 29, 30)])
FIELD = np.array([-69, -78, -12, -9, -99, -93, 0, 0])
SCALE = 168
WEIGHTS = {
    1: (1158, -4226, -4658, -1533, -212, -11),
    .5: (-23979, 196339, 352025, 201190, 50544, 5389, 224, 3),
}
TESTS = np.vstack((np.eye(4), [(np.eye(4)[i]+np.eye(4)[j])/sqrt(2) for i, j in w.PAIRS]))
WAITS = tuple(range(1, 11))


def local(gain):
    """Expand all 74 exchanges. Store every row strictly inside the last shell."""
    edges = c.EDGES+u.EXTRA
    radix = 37**np.arange(3, -1, -1)
    index = np.full(37**4, -1, np.int32)
    index[WORDS@radix] = np.arange(4)
    words = WORDS
    start = 0
    stops = [4]
    rows, cols, data = [], [], []
    for _ in WEIGHTS[gain]:
        shell = words[start:]
        for a, b in edges:
            i, = np.nonzero(((shell == a) | (shell == b)).any(axis=1))
            p = np.arange(37)
            p[a], p[b] = b, a
            target = p[shell[i]]
            target[:, 1:3].sort()
            code = target@radix
            moved = index[code] != i+start
            rows.append(i[moved]+start)
            cols.append(code[moved])
            rate = gain if (a, b) in t.LINKS else 1
            data.append(np.full(moved.sum(), int(-84*rate)))
        codes = np.unique(np.concatenate(cols[-len(edges):]))
        unseen = codes[index[codes] < 0]
        start = len(words)
        index[unseen] = start+np.arange(len(unseen))
        words = np.vstack((words, (unseen[:, None]//radix) % 37))
        stops.append(len(words))
    i, j, z = np.concatenate(rows), index[np.concatenate(cols)], np.concatenate(data)
    cuts = c.shift(words, third=True).astype(int)//3
    field = ((42*cuts+FIELD)*cuts).sum(axis=1)
    diag = field-5*SCALE
    np.add.at(diag, i, -z)
    return stops, i, j, z, diag, cuts[:, 1]+cuts[:, 2]


def moments(gain):
    """Integer moments of 168(H−5) and scaled even derivatives of Q."""
    k = len(WEIGHTS[gain])
    stops, i, j, z, d, q = local(gain)
    powers = [np.eye(4, dtype=int).astype(object)]
    for s in range(1, 2*k+1):
        radius = min(s, 2*k-s)
        # On the outward leg apply the transpose of the stored interior rows.
        # On the inward leg every destination already has a complete row.
        n = stops[min(radius, s-1)]
        p = powers[-1]
        a = np.zeros((stops[radius], 4), object)
        a[:n] = d[:n, None]*p[:n]
        mask = i < n
        h, l = (j[mask], i[mask]) if s <= k else (i[mask], j[mask])
        np.add.at(a, h, z[mask, None]*p[l])
        powers.append(a)
    charges = []
    for r in range(1, k+1):
        mat = 0
        for s in range(r+1):
            x, y = powers[s], powers[2*r-s]
            n = len(x)
            proj = x.T@(q[:n, None]*y[:n])
            mat += (-1)**(r+s)*comb(2*r, s)*(proj if s == r else proj+proj.T)
        charges.append(Matrix(mat))
    return [Matrix(v[:4]) for v in powers], charges


def positive(a):
    return a == a.T and all(a[:i, :i].det() > 0 for i in range(1, 5))


def certificate(gain):
    """Exact witnesses for charge drift, the first detecting order and energy rank."""
    powers, charges = moments(gain)
    weights = WEIGHTS[gain]
    k = len(weights)
    witness = sum((x*z*SCALE**(2*(k-1-j))
                   for j, (x, z) in enumerate(zip(charges, weights, strict=True))), 0*eye(4))
    if not positive(10000*witness-sum(map(abs, weights))*SCALE**(2*k)*eye(4)):
        raise ArithmeticError("Unresolved charge drift")
    # Real mixed input with every lower derivative zero.
    a = Matrix([list(m) for m in charges[:-1]])
    x = 2*eye(4)
    if gain == 1:
        x[0, 3] = x[3, 0] = -1
    v = x.reshape(16, 1)
    y = v-a.T*(a*a.T).inv()*a*v
    if not positive(y.reshape(4, 4)) or any(a*y):
        raise ArithmeticError("Lower orders detected the control")
    upper = list(zip(*np.triu_indices(4)))
    energy = Matrix([[m[i, j] for i, j in upper] for m in powers[:10]])
    parity = Matrix([[int(i == j-1 and i % 2 == 0) for i, j in upper]])
    if not energy.det() or not energy[:9, :].col_join(parity).det():
        raise ArithmeticError("Unresolved energy rank")
    return dict(order=2*k, energy_rank=10, lower_orders_tied=True)


def acceleration(gain):
    return (gain**2*np.diag([1, -1, 1, -1])/2
            + gain*np.kron(np.diag([6, -5]), u.PAULI[0])/56)


def archive():
    return json.loads(Path(w.__file__).with_suffix(".json").read_bytes())


def pooled(records, v, op):
    """Expectation and simultaneous count error from the archived slot settings."""
    z = np.asarray(records)[:, 1:]
    e = t.error(min(z.sum(axis=1)))
    z = z/z.sum(axis=1, keepdims=True)
    b = v.conj().T@op@v
    # Subtract a multiple of the identity before taking absolute weights.
    a = np.diag(b).real
    center = (a.max()+a.min())/2
    coeff = np.array([[b[i, j].real, b[i, j].imag] for i, j in w.PAIRS]).ravel()
    value = a@z[0]+coeff@(z[1:, 0]-z[1:, 1])
    return np.array([value, e*(sum(abs(a-center))+sum(abs(coeff)))])


def overlaps(b, app, gain):
    """Passive relative phases against hold at energy 12, including every departure."""
    rows = t.selection(b)
    if not np.array_equal(b.words[rows], WORDS):
        raise ArithmeticError("Unexpected charge preparation")
    h = b.kinetic.copy()
    h.setdiag(h.diagonal()+b.energy-12)
    if gain != 1:
        for swap in app[2]:
            i = np.flatnonzero(swap != np.arange(len(swap)))
            a = coo_matrix((np.full(len(i), (1-gain)/2), (i, swap[i])), shape=h.shape)
            h += a
            d = h.diagonal()
            d[i] -= (1-gain)/2
            h.setdiag(d)
    h.data /= 15
    source = np.zeros((len(b.words), 4))
    source[rows] = np.eye(4)
    returns = u.transfer(h, source, lambda a: a[rows], WAITS)
    return np.stack((returns.real, returns.imag), axis=1).reshape(-1, 4, 4)


def energy_reader(cal):
    """Use only the ten real slot preparations, including the six positive sums."""
    rows = np.array([[t.decode(row) for row in group] for group in cal])
    means, err = rows[:, :, 0], np.max(rows[:, :, 1])
    ops = np.stack([np.diag(d) for d in means[:, :4]])
    for n, (i, j) in enumerate(w.PAIRS):
        ops[:, i, j] = ops[:, j, i] = means[:, n+4]-(means[:, i]+means[:, j])/2
    coeff = np.linalg.lstsq(ops.reshape(len(ops), -1).T,
                            t.PARITY.real.ravel()/2, rcond=None)[0]
    residual = np.linalg.norm(np.einsum("i,ijk->jk", coeff, ops)-t.PARITY/2, 2)
    return coeff, float(residual+7*err*sum(abs(coeff)))


def read(records, setting, gain, bank):
    """Decode all first successes. No later flag or applied field is used."""
    v = w.align(w.support(records)[0], setting)[0]
    signal, error = t.decode(bank["clock"])
    lo, hi = np.arccos([signal+error, signal-error])
    clock = np.array([(lo+hi)/2, (hi-lo)/2])
    delta = max(abs(gain-lo), abs(gain-hi))
    a = pooled(records, v, acceleration(gain))
    a[1] += delta*(gain+delta+6/56)
    h = np.diag([155, 149, 149, 154])/28+(gain-1)*np.eye(4)/2-gain*t.PARITY/2
    energy = pooled(records, v, h)
    energy[1] += delta
    signed = [t.decode(z)/(2*t.ETA) for z in bank["current"]]
    derivative = np.array([-137/60, 5, -5, 10/3, -5/4, 1/5])/t.STEP
    slope = t.linear(derivative, signed)
    slope[1] += 30*(30*t.STEP)**5/6
    q = [3*t.decode(z) for z in bank["charge"]]
    coeff, radius = energy_reader(bank["standards"])
    value, e = t.linear(coeff, [t.decode(row) for row in bank["energy"]])
    lower, upper = t.interval(value, radius+e)
    inertia = [1/(hi*upper), 1/(lo*lower)] if lower > 0 and lo > 0 else None
    return dict(predicted=t.interval(*a), current_slope=t.interval(*t.calibrated(slope, clock)),
                displacement=t.interval(*t.linear(np.array([-1., 1.]), q)),
                mean_energy=t.interval(*energy),
                coefficient_norm=float(sum(abs(coeff))),
                energy_response=[lower, upper], inertia=inertia)


def report(b, incoming, seed=SEED):
    prior = archive()
    records = prior["calibration"]
    p, _ = w.support(records)
    app = t.apparatus(b)
    prob = float(np.linalg.norm(incoming)**2)
    rng = np.random.default_rng(seed)
    out = []
    for gain in WEIGHTS:
        table = overlaps(b, app, gain)
        standards = [[t.tally(rng, prob, z@a@z) for z in TESTS] for a in table]
        for label, setting in (("sixth", pi/6), ("quarter", pi/4)):
            x = w.align(p, setting)[0]@incoming/sqrt(prob)
            delay = list(t.delay(b, app, x, gain, 0))
            clock = prior[label]["unit" if gain == 1 else "half"]["clock"]
            bank = dict(standards=standards, clock=clock,
                        energy=[t.tally(rng, prob, np.vdot(x, a@x).real) for a in table],
                        current=[t.tally(rng, prob, 2*t.ETA*j) for _, j, _ in delay],
                        charge=[t.tally(rng, prob, (delay[k][2]-1)/3) for k in (0, -1)])
            out.append(dict(gain=gain, setting=setting, records=bank,
                            **read(records, setting, gain, bank)))
    return out


def run():
    b = u.book()
    basis, spin = u.frame()
    matrix, = t.t.r.propagate(b, basis, t.selection(b), True, waits=[34], side=0)
    return report(b, matrix@u.launch(spin))


if __name__ == "__main__":
    print(json.dumps(dict(seed=SEED, trials=t.TRIALS,
                          certificates=[certificate(gain) for gain in WEIGHTS],
                          runs=run()), allow_nan=False, indent=2))
