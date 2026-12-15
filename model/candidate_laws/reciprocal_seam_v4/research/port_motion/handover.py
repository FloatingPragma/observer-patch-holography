"""Prepare and deliver one stock with active or echoed contacts. No spectral filter."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..balanced_tip import charge
from ..open_guide import return_clock as clock
from ..pair_guide import plan, source
from . import exterior, ports, release
from .handover_plan import MIN_YIELD, ROUNDS, SEED, STOP, TRIALS

WAIT = np.diag(np.repeat([0., 9/PHASE_DENOMINATOR], 12))
SWAP = np.eye(24)[np.roll(np.arange(24), 12)]
ERROR = sqrt(log(2*2048/.01)/(2*TRIALS))+1e-8


def mean(h, x):
    return float(np.vdot(x, h @ x).real)


def contact(h, *, echo=True):
    """Both alternatives take two counts. Leave the electric terms active."""
    y = expm(-2j*h)
    x = SWAP if echo else np.eye(24)
    idle = x @ expm(-1j*WAIT) @ x @ expm(-1j*WAIT)
    return (idle+y)/2, (idle-y)/2


def prepare(h, z, *, echo=True):
    """Retain the first refusal of each attempt, including the returned electric price."""
    keep, fail = contact(h, echo=echo)
    x = np.kron(z, np.eye(12)[:, :1])
    active = keep-fail
    initial = mean(WAIT, x)
    work = 0.
    failures = []
    for _ in range(ROUNDS):
        y = active @ x
        work += (mean(h-WAIT, x)-mean(h-WAIT, y))/2
        no = fail @ x
        failures.append((float(np.linalg.norm(no)**2), mean(WAIT, no)))
        x = keep @ x
    prob = float(np.linalg.norm(x)**2)
    if not prob > 0 or abs(prob+sum(w for w, _ in failures)-1) > 1e-10:
        raise ValueError("Missing filter outcome")
    retained = mean(WAIT, x)
    if abs(initial+work-retained-sum(w for _, w in failures)) > 1e-10:
        raise ValueError("Unbalanced switch")
    return x/sqrt(prob), dict(success=prob, failures=failures, paid=work,
                              initial=initial, retained=retained)


def send(x, *, echo=True):
    """One vacancy per destination seat. Exchange all pairs over two counts."""
    i = np.eye(24)
    h = np.kron(np.eye(2), WAIT)+RATE*np.kron([[1, -1], [-1, 1]], i)
    flip = np.kron(np.eye(2), SWAP if echo else i)
    step = flip @ expm(-1j*h)
    y = step @ step @ np.vstack((x, np.zeros_like(x)))
    if np.linalg.norm(y[:24]) > 1e-10:
        raise ValueError("Donor retained part of the transfer")
    return y[24:]


def orders(h, y):
    """Apply a bearing amplitude twice with a fresh finite filter after each visit."""
    f = np.linalg.matrix_power(contact(h)[0], ROUNDS)
    u, v = [f*np.tile(axis, 2) for axis in ports.bearings().T[:2]]
    x = u @ (v @ y)
    z = v @ (u @ y)
    plus, minus = [np.linalg.norm(t)**2/4 for t in (x+z, x-z)]
    return np.array([plus, minus, 1-plus-minus])


def delay(h, y, unit, rng):
    """Return frequency per two counts relative to the electrically echoed path."""
    keep, fail = contact(h)
    relative = (keep+fail).conj().T @ (keep-fail)
    amplitudes = [np.vdot(y, np.linalg.matrix_power(relative, k) @ y) for k in clock.OFFSETS]
    rates = .5+.5*(np.asarray(amplitudes)[:, None]*clock.SETTINGS).real
    hits = rng.binomial(TRIALS, np.clip(rates, 0., 1.))
    freq = clock.line(hits, TRIALS, ERROR+1e-7)
    return dict(counts=hits.tolist(), frequency=freq,
                price=[f/2+4.5*z for f, z in zip(freq, unit, strict=True)])


def terminal(op, y, side, rng, ref):
    """Read one uniformly chosen far port, without a coherent angular recombiner."""
    blank = np.diag(np.repeat([0., 0., 1., 1., 0., 0.], 12))
    full = blank+np.pad(y @ y.conj().T, ((0, 48), (0, 48)))
    occ = release.positions(op, STOP, blank, full)[:, 2].mean(axis=1)
    k = rng.binomial(TRIALS, occ)
    delta = 24*(k[1]-k[0])/TRIALS
    far = (delta-48*ERROR, delta+48*ERROR)
    angles = [charge.phase(0, (2*side-1)*3*j) for j in range(3)]
    u = expm(-1j*STOP*op)
    samples = []
    for j in range(12):
        read = u[[48+j, 60+j]]
        b = read @ blank @ read.conj().T
        w = [exterior.distribution(b, read @ (a-blank) @ read.conj().T) for a in (blank, full)]
        samples.append(np.array(w) @ charge.fringes(angles))
    clicks = rng.binomial(TRIALS, np.mean(samples, axis=0))
    scale = charge.divide(exterior.reading(clicks, trials=TRIALS), ref)
    return dict(occupied=k.tolist(), far=far, probe=clicks.tolist(),
                per_excess=charge.divide(tuple(12*t for t in scale), far))


def work(a, y, rng, cal):
    """Measure exchange and tip separately, retaining the whole received input."""
    overlap = np.vdot(y[:12], a @ y[12:]).real/5
    counts = rng.binomial(TRIALS, [.5-overlap, np.linalg.norm(y[12:])**2])
    estimates = []
    for sign, g, z in zip((-1, 1), cal["gain"], cal["unit"], strict=True):
        odd, tip = np.clip(counts/TRIALS+sign*ERROR, 0., 1.)
        estimates.append(2*g*odd+9*z*tip)
    return dict(counts=counts.tolist(), price=estimates)


def bank(side, z, rng, cal, ref):
    a = ports.links(3 if side else -3)
    h = release.generator(side, links=a)[:24, :24]
    op = release.generator(side, links=a, settings=((-2, 1, 3), (-1, 0, 2))[side])
    dest = op[:24, :24]
    x, book = prepare(h, z)
    outcomes = rng.multinomial(TRIALS, [*[v for v, _ in book["failures"]], book["success"]])
    if outcomes[-1]/TRIALS-ERROR < MIN_YIELD:
        raise ValueError("Too few successful transfers")
    y = send(x)
    price = delay(dest, y, cal["unit"], rng)
    signs = rng.multinomial(TRIALS, orders(dest, y))
    rho = y @ y.conj().T
    plus = .5-.5*np.trace(rho @ rho).real
    bare = send(x, echo=False)
    unbalanced, _ = prepare(h, z, echo=False)
    return dict(filter=book, outcomes=outcomes.tolist(), delay=price, order=signs.tolist(),
                plus=float(plus), flight=terminal(op, y, side, rng, ref),
                exchange=rng.binomial(TRIALS, np.clip(plus, 0., 1.)),
                meter=work(a, y, rng, cal),
                work=mean(dest, y), activation=mean(dest-WAIT, y),
                no_relay_echo=mean(dest, bare), no_filter_echo=mean(dest, send(unbalanced)))


def run():
    rng = np.random.default_rng(SEED)
    cal = plan.calibrate()
    ref = exterior.reference(rng)
    pair = source.Pair()
    rows = []
    for n in plan.LOADS:
        for side in range(2):
            z = release.launch(pair, n, side)[1]
            rows.append(dict(load=n, side=side, **bank(side, z, rng, cal, ref["unit"])))
    return dict(rows=rows, trials=TRIALS, reference=ref, rounds=ROUNDS, seed=SEED, error=ERROR)
