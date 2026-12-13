"""Neutral vacancy work, a coherent occupied-pair rotation and two stationary prices."""

from functools import cache
from itertools import product
import json
from math import acos, log, sqrt

import numpy as np
from scipy import sparse

from . import weak_interchange as charts, weak_inventory as inv

c, rail = inv.c, inv.rail
FREE = ~np.isin(c.WORDS, rail.PORTS).any(axis=1)
D = c.WORDS[:, 3]
HERE = c.INDEX[inv.WORDS[:, [0, 1, 2, 4]] @ c.KEY]
PAIRS = ((1, 7), (5, 4))
HAD = (rail.X+rail.Z)/sqrt(2)
SEED, TRIALS = 79044661258239, 2**44
LOG = log(1024/.01)


@cache
def blank():
    """Columns in Z[sqrt(5)] before the two-hole check. D is the fourth mark."""
    a = c.angular.w.ob.marker.geometry()[0].astype(np.int64)
    x = np.eye(12, dtype=np.int64)[:, list(rail.PORTS)]
    x = x-x[charts.INVERT]
    y = a@x
    i, j, k = c.WORDS[:, :3].T

    def wedge(u, v):
        return (u[j]-u[i])*(v[k]-v[i])-(u[k]-u[i])*(v[j]-v[i])

    u = 5*wedge(*x.T)+wedge(*y.T)
    v = wedge(x[:, 0], y[:, 1])+wedge(y[:, 0], x[:, 1])
    twice = c.chamber()[0]
    assert np.array_equal(twice@u, 10*u-10*v) and np.array_equal(twice@v, 10*v-2*u)
    assert u@u+5*(v@v) == 9*3840 and u@v == 0
    return u, v, (u+sqrt(5)*v)/(3*sqrt(3840))


def negative_count(a):
    """Integer inertia by diagonal dominance after a rounded trial congruence."""
    assert np.array_equal(a, a.T)
    q = np.rint(np.linalg.eigh(a)[1]*2**17).astype(np.int64)
    size = int(max(abs(q).sum(0).max(), abs(q).sum(1).max()))
    assert size**2*int(abs(a).sum(1).max()) < 2**63
    m = q.T@(a@q)
    assert np.all(2*abs(np.diag(m)) > abs(m).sum(1))
    return int(np.count_nonzero(m.diagonal() < 0))


def vacancy_bounds():
    """Check all blank columns, including nonuniform D and every rotation type."""
    k = c.chamber()[0].astype(np.int64)
    eye = sparse.eye(len(D), dtype=np.int64, format="csr")
    a, b = [c.matrix(c.action(p)) for p in (charts.TURN, charts.HALF[charts.INVERT])]
    for g in (a, b):
        assert (g@g != eye).nnz == (k@g != g@k).nnz == g[FREE][:, ~FREE].nnz == 0
    assert (a@b != b@a).nnz == 0
    tests = [(np.ones(len(D), bool), 6, 1), (FREE, 199, 25), (~FREE, 71, 10)]
    sizes, counts = np.zeros(3, int), np.zeros(3, int)
    for i, j in product((-1, 1), repeat=2):
        s = ((eye+i*a)@(eye+j*b)).tocsr()
        s.eliminate_zeros()
        s.sort_indices()
        live = np.flatnonzero(s.diagonal())
        rows = live[s.indices[s.indptr[live]] == live]
        for t, (mask, x, y) in enumerate(tests):
            lift = s[:, rows[mask[rows]]]
            assert lift[~mask].nnz == 0
            assert (lift.T@lift).nnz == lift.shape[1]
            sizes[t] += lift.shape[1]
            counts[t] += negative_count((lift.T@(y*k-x*eye)@lift).toarray())
    assert sizes.tolist() == [1980, 840, 1140] and counts.tolist() == [3, 0, 0]
    # Three exact ground columns by rotation of the supplied wedge.
    u, v, _ = blank()
    # Modulo 11, sqrt(5) maps to 4. A nonzero minor proves independence.
    group = c.angular.actions()[0]
    orbit = np.column_stack([c.matrix(c.action(group[i]))@(u+4*v) for i in (0, 7, 23)])
    x, y, z = orbit[[135, 252, 1755]]
    assert int(x@np.cross(y, z)) % 11
    return counts.tolist()


def phase_bound():
    """A phase change costs at least half the new dark-rail probability."""
    u, v, _ = blank()
    live = FREE & ((u != 0) | (v != 0))
    k = c.chamber()[0][live][:, live].toarray().astype(np.int64)
    u, v = u[live], v[live]
    # Upper enclosure of diagonal 64*(2K w)/w by rationalizing each ratio.
    x, y = k@u, k@v
    den = u*u-5*v*v
    assert len(u) == 560 and abs(den).min() > 0
    a, b = (x*u-5*y*v)*np.sign(den), (y*u-x*v)*np.sign(den)
    lo, scale = 2236067, 10**6
    assert lo**2 < 5*scale**2 < (lo+1)**2
    upper = 64*(a*scale+b*lo+np.maximum(b, 0))
    lower = 64*k+np.diag((-upper)//(scale*abs(den))-64)
    assert negative_count(lower) == 1
    return .5


def stages():
    b = blank()[2]
    clear = b*FREE
    phase = clear*(1-2*np.isin(D, (2, 6)))
    # On a D/colour pair conjugate a partial exchange by opposite phases.
    changed = clear.astype(complex)
    middle, result = changed.copy(), changed.copy()
    z = (1599+80j)/1601
    for i, j in PAIRS:
        assert tuple(sorted((i, j))) in c.angular.CELL_SEAMS
        dest, sign = c.exchange(i, j)
        x = np.flatnonzero((D == i) & np.any(c.WORDS[:, :3] == j, axis=1))
        y = dest[x]
        xy = np.r_[x, y]
        changed[y] *= 1j
        middle[xy] = z.conjugate()*(z.real*changed[xy]+1j*z.imag*sign[xy]*changed[dest[xy]])
        result[xy] = z*middle[xy]
        result[y] *= -1j
    assert max(abs(result.imag)) < 1e-14
    return dict(ground=b, blocked=b-clear, plain=clear, phase=phase, first=changed,
                partial=middle, rotate=result.real)


def insert(w):
    return w[HERE, None]*(inv.WORDS[:, 3, None] == rail.PORTS)


@cache
def operators():
    eye = sparse.eye(len(inv.WORDS))
    k = sum(eye-inv.exchange(*edge) for edge in c.angular.CELL_SEAMS)/2
    b = np.repeat(c.line_basis(1)/sqrt(8), 8, axis=0)
    upper = np.column_stack([sqrt(4/7)*(b+b[inv.SWAP]), sqrt(4/9)*(b-b[inv.SWAP])])
    return k, {40: inv.next_line(), 33: upper}


def price(w, k):
    return float(np.vdot(w, k@w).real/np.vdot(w, w).real)


def work():
    stages0 = stages()
    p = float(stages0["plain"]@stages0["plain"])
    costs = {name: price(w, c.chamber()[0]/2) for name, w in stages0.items()}
    for name in ("plain", "phase", "rotate"):
        post = insert(stages0[name])
        gram = post.T @ (operators()[0]@post)/p
        np.testing.assert_allclose(gram, np.eye(2)*gram[0, 0], atol=1e-12, rtol=0)
        costs[name+"_arrival"] = float(gram[0, 0])
    return p, costs


def signal(w, sector):
    _, subspaces = operators()
    q = subspaces[sector]
    m = q.T @ insert(w)
    p = HAD.T @ (m.T@m) @ HAD
    np.testing.assert_allclose(p, np.diag(p.diagonal()), atol=1e-14, rtol=0)
    return m, p.diagonal()

def error(n):
    return sqrt(LOG/(2*n))+1e-11


def interval(x, radius):
    return [float(x-radius), float(x+radius)]


def costs(rng, p, energies):
    """Use independent copies at each stop. Measure a uniformly chosen odd exchange."""
    records = {}
    for name, value in energies.items():
        prob = 1 if name == "ground" else (1-p if name == "blocked" else p)
        n = int(rng.binomial(TRIALS, prob))
        k = int(rng.binomial(n, value/30))
        records[name] = dict(retained=n, odd=k, bound=interval(30*k/n, 30*error(n)))
    return records


def balance(readings):
    """Include the blocked outcome, propagating its frequency only once."""
    p = readings["plain"]["retained"]/TRIALS
    frequencies = interval(p, error(TRIALS))
    result = {}
    for name in ("plain", "phase", "rotate", "plain_arrival", "phase_arrival", "rotate_arrival"):
        weights = [q*x+(1-q)*y-z for q, x, y, z in product(
            frequencies, *(readings[k]["bound"] for k in (name, "blocked", "ground")))]
        result[name] = [min(weights), max(weights)]
    return result


def separate(rng, m, sector, p):
    """Read both actual line weights without attenuation in opposite input banks."""
    k, subspaces = operators()
    q = subspaces[sector]
    e = price(q[:, 0], k)
    np.testing.assert_allclose(k@q, e*q, atol=1e-12, rtol=0)
    # A pass band below 4.985, even inversion and the four-type admit
    # these two prices. A separate all-pairs flag keeps the two lines apart.
    _, pairs, inversion = inv.chamber()[2]
    np.testing.assert_allclose(pairs@q, sector*q, atol=1e-11, rtol=0)
    np.testing.assert_allclose(inversion@q, q, atol=1e-12, rtol=0)
    records = []
    for v in (q@m@HAD).T:
        rate = float(v@v)
        n = int(rng.binomial(TRIALS, p))
        arrived = int(rng.binomial(n, rate/p))
        # Invert the two-sided Bernstein bound with mean at most the
        # observed count plus its radius. Keep an outward slack of 1e-14.
        radius = (4*LOG+sqrt(2*arrived*LOG))/TRIALS+1e-14
        row = dict(clear=n, passed=arrived, rate=interval(arrived/TRIALS, radius))
        if arrived:
            odd = int(rng.binomial(arrived, price(v, k)/30))
            row.update(odd=odd, price=interval(30*odd/arrived, 30*error(arrived)))
        records.append(row)
    return records


def clock(rng, price, p=1., rate=1.):
    """Held exposure of one quarter on the unit dimer clock."""
    clear = int(rng.binomial(TRIALS, p))
    n = int(rng.binomial(clear, rate/p))
    passed = int(rng.binomial(n, (1+np.cos(price/4))/2))
    bounds = [4*acos(np.clip(2*(passed/n+u*error(n))-1, -1, 1)) for u in (1, -1)]
    return dict(clear=clear, n=n, plus=passed, price=bounds)


def correlations(rng, m, sector, p, marked=False, half=False):
    """CHSH on the complete successful population, with an upstream filter on C=40."""
    filt = HAD@np.diag([1/80, 1])@HAD if sector == 40 else np.eye(2)
    incoming = m@filt
    pass_r = np.sum(filt*filt)/2
    rate = np.sum(incoming*incoming)/2
    # Check and count the vacancy first. R records refusals independently.
    clear = int(rng.binomial(TRIALS, p))
    sent = int(rng.binomial(clear, pass_r))
    accepted = int(rng.binomial(sent, rate/(p*pass_r)))
    signs = inv.instrument(half, phase=sector == 40)[1]
    bank = np.zeros((2, 2, 2, 2))
    for j, a in enumerate(rail.AXES[:2]):
        if marked:
            a = np.diag(a.diagonal())
        for k, op in enumerate(signs):
            for r, s in np.ndindex(2, 2):
                leg = np.eye(2)+(-1)**r*a.T
                eye = np.eye(len(op))
                effect = (eye+(-1)**s*(op+op.conj().T)/2)/2
                bank[j, k, r, s] = np.trace(leg@incoming.T@effect@incoming).real/(4*rate)
    np.testing.assert_allclose(bank.sum((2, 3)), np.ones((2, 2)), atol=1e-12, rtol=0)
    draws = rng.multinomial(accepted, bank.ravel()/4).reshape(bank.shape)
    totals = draws.sum(axis=(2, 3))
    mean = 2*np.trace(draws, axis1=2, axis2=3)/totals-1
    radius = sum(2*error(n) for n in totals.flat)
    return dict(clear=clear, sent=sent, accepted=accepted, signs=draws.tolist(),
                score=interval(mean.sum()-2*mean[1, 1], radius))


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    source = c.delivery()
    rail.routes("00")
    rng = np.random.default_rng(SEED)
    p, energies = work()
    readings = costs(rng, p, energies)
    blocks = {}
    states = stages()
    for sector in (40, 33):
        q = operators()[1][sector]
        e = price(q[:, 0], operators()[0])
        lines = {}
        for name in ("plain", "phase", "rotate"):
            lines[name] = separate(rng, signal(states[name], sector)[0], sector, p)
        m, rates = signal(states["rotate"], sector)
        block = dict(lines=lines, clock=clock(rng, e, p, rates[0]), half_clock=clock(rng, e/2, p, rates[0]))
        for name, marked, half in (("spin", False, False), ("marked", True, False), ("half", False, True)):
            block[name] = correlations(rng, m, sector, p, marked, half)
        blocks[sector] = block
    return dict(seed=SEED, trials=TRIALS, source=source, vacancy=vacancy_bounds(),
                phase_lower=phase_bound(), clear_rate=p, work=readings, balance=balance(readings),
                standard=clock(rng, 1), blocks=blocks)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
