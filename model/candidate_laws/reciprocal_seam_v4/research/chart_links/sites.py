"""An independent site receiver and a one-pair electric converter."""

from math import pi, sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, expm_multiply

from ... import charts
from ...dynamics import RATE, Sector
from ..charged_words.words import group
from . import graph, source

SIZE = 6
WAIT = 2


def local():
    """Sum the difference effects of individual edges on all incoming columns."""
    h = np.zeros((graph.N, graph.N), complex)
    for i, j, a in graph.links():
        h[i, i] += RATE
        h[j, j] += RATE
        h[j, i] -= RATE*a
        h[i, j] -= RATE*a.conjugate()
    return sparse.csr_matrix(h)


def routing(weak=False):
    """Use the original booked projectors on the common and transformed first ports."""
    w = group()
    h = charts.booked_generators()
    selected = h[:, 3:, 3:] if weak else h[:, :3, :3]
    threshold = .5 if weak else .25
    result = []
    for j in graph.section()[0]:
        blade = selected[w.ports[j][0]]
        result.append(1 if np.trace(blade @ selected[0]).real > threshold else -1)
    return np.array(result)


def operator(weak=False):
    """Move each opposite-rail input to its actual receiving neighbour."""
    n = graph.N
    d = SIZE*n
    m = sparse.kron(sparse.eye(SIZE), local())
    x = np.arange(d)
    y = (x+n*np.tile(routing(weak), SIZE)) % d
    shift = sparse.csr_matrix((np.ones(d), (y, x)), shape=(d, d))
    step = RATE*(sparse.eye(d)-shift)
    return sparse.bmat([[m, step], [step.T, -m]], format="csr")


def counts(hand, weak=False):
    """Impulse on a uniform first rail followed by a local position and turn read."""
    if hand not in (1, -1):
        raise ValueError("Specify a direction of the impulse")
    x, _ = source.prepare()
    start = np.kron(np.exp(2j*pi*hand*np.arange(SIZE)/SIZE)/sqrt(SIZE), x)
    h = operator(weak)
    y = expm_multiply(-1j*WAIT*h, np.r_[start, 0*start])
    b = y[len(start):].reshape(SIZE, graph.N)
    turn = graph.generator(group().third, left=True)
    split = np.linalg.norm(b+1j*b @ turn.T, axis=1)**2/4
    return dict(transfer=float(np.linalg.norm(b)**2), joint=float(split.sum()),
                individual=split.tolist())


def pulse(f, t, prices):
    """Zero or one transferred lower. Keep every address in the selected inventory."""
    s = Sector([(0, 1)], {0: 5, 1: 0}, [f])
    m = local()
    x, _ = source.prepare()
    if prices in (0, 1):
        empty = m if prices == 0 else sparse.csr_matrix(graph.pieces()[1])
        blank = sparse.block_diag((empty, m), format="csr")
        field = sparse.kron(sparse.diags(s.electric), graph.I)
        exchange = sparse.kron(s.hamiltonian-np.diag(s.electric), sparse.eye(graph.N))
        high = np.r_[x, 0*x]
        target = np.r_[0*x, x]
        split = graph.N
    elif prices == 2:
        # A rank-one port between a filled and an empty rail, with a single transfer latch.
        pair = sparse.kron(m, graph.I)+sparse.kron(graph.I, m.T)
        blank = sparse.block_diag((np.zeros((1, 1)), pair), format="csr")
        field = sparse.diags(np.r_[s.electric[0], np.full(pair.shape[0], s.electric[1])])
        high = np.r_[1., np.zeros(pair.shape[0])]
        target = np.r_[0., np.kron(x, x.conj())]
        split = 1
        exchange = None
    else:
        raise ValueError("Use the reference, the added charge or a pair")
    # Keep the dense rank-one term as an action, including its diagonal part.
    base = (blank+field).tocsr()
    if exchange is None:
        v = (high-target)[:, None]

        def apply(z):
            return base @ z+RATE*v @ (v.conj().T @ z)

        def one(z):
            return apply(z.reshape(-1, 1)).ravel()

        h = LinearOperator(base.shape, matvec=one, matmat=apply, rmatvec=one,
                           rmatmat=apply, dtype=complex)
        trace = base.diagonal().sum()+2*RATE
    else:
        h = base+exchange
        trace = h.diagonal().sum()
    y, back = expm_multiply(-1j*t*h, np.column_stack((high, target)), traceA=-1j*t*trace).T
    arrival = float(np.linalg.norm(y[split:])**2)
    recovery = float(np.linalg.norm(back[:split])**2)

    def gain(u):
        return float((np.vdot(y, u @ y)-np.vdot(high, u @ high)).real)

    on = float(np.vdot(high, h @ high-base @ high).real)
    off = -float(np.vdot(y, h @ y-base @ y).real)
    if abs(gain(blank)+gain(field)-on-off) > 1e-9:
        raise ValueError("A controller or a lost conversion was not counted")
    return dict(arrival=arrival, recovery=recovery, on=on, off=off, electric=gain(field),
                chart=gain(blank), residual=float(arrival-abs(np.vdot(target, y))**2))


def replay(motion, work, seed=757):
    if (motion["size"], motion["wait"]) != (SIZE, WAIT):
        raise ValueError("Wrong receiver booking")
    rng = np.random.default_rng(seed)
    receiver, wire = [], []
    for hand, bounds in zip((1, -1), motion["forecast"], strict=True):
        row = counts(hand)
        for key in ("transfer", "joint"):
            k = int(rng.binomial(motion["trials"], row[key]))
            row[key+"_hits"] = k
            a, b = bounds[key]
            if not a-motion["error"] <= k/motion["trials"] <= b+motion["error"]:
                raise ValueError("A directional prediction failed")
        receiver.append(row)
    for r in work["predicted"]:
        row = pulse(r["field"], r["t"], r["prices"])
        k = int(rng.binomial(work["trials"], row["arrival"]))
        a, b = r["interval"]
        if not a-work["error"] <= k/work["trials"] <= b+work["error"]:
            raise ValueError("A charged link prediction failed")
        wire.append(dict(**row, hits=k))
    return dict(seed=seed, receiver=receiver, wire=wire, weak=[counts(i, True) for i in (1, -1)])
