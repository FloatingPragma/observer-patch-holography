"""Weigh a moving lower by a push from another lower and two charge counts."""

from math import sqrt

import numpy as np

from . import formation as m
from .meter import bounds, iv, probability

# Inner and even launches suffice because the interior current has trace zero.
INPUTS = np.array([[1., 0.], [1/sqrt(2), 1/sqrt(2)]])
PULSES = (1, 2, 3, 4)
HIGH_FIELD = .01
REPEATS = 24


def action(f, source=True, extra=0.):
    """Route the second lower across all four cells, echo, then undo the route."""
    words, fields = m.preparation(f, -3-f)
    prices = []
    for pos in range(1, 9):
        x, e = list(words[pos]), list(fields[pos])

        def exchange(j):
            t = m.swap_term(x[j], x[j+1], e[j])
            x[j], x[j+1], e[j] = t.left, t.right, t.flux

        # Rotate the vacancy at 7 to 15. Transpose 6 and 15 on source trials.
        move = list(range(7, 15))
        if source:
            move += [*range(6, 15), *range(13, 5, -1)]
        for j in move:
            exchange(j)
        price = 0.
        for _ in range(2):
            price += sum(a*a/m.PHASE_DENOMINATOR + extra*max(0, abs(a)-3) for a in e)
            for j in range(7, 15, 2):
                exchange(j)
        for j in reversed(move):
            exchange(j)
        assert tuple(x) == words[pos] and tuple(e) == fields[pos]
        prices.append(price)
    return np.array(prices)


def pulse(prices, n):
    """Reverse cell order during the pulse for positive momentum."""
    a = prices.reshape(4, 2)
    if n > 0:
        a = a[::-1]
    return np.exp(-1j*abs(n)*a.ravel())


def fringe(z):
    """Equal inputs one cell apart, terminal even signs in two quadratures."""
    rates = []
    for i in range(6):
        rates.append([abs(z[i]+q*z[i+2])**2/4 for q in (1, -1j)])
    assert np.max(np.ptp(rates, axis=0)) < 1e-12
    return np.round(rates[0], 11).tolist()


def launch(hold):
    """Forget a sum of uniform delays on one localized cell. Keep both lines."""
    states = np.array([np.outer(v, v) for v in INPUTS])
    for _ in range(REPEATS):
        parts = [states]
        for _ in range(3):
            parts.append(hold @ parts[-1] @ hold.conj().T)
        states = sum(parts)/4
    return np.tile(states, (1, 4, 4))/4


def crossings(z, u, states):
    """All launches count. Read the charge to the right of 4131 after each sweep."""
    v = z[:, None]*states*z.conj()
    bank = []
    for _ in range(2):
        v = u @ v @ u.conj().T
        bank.extend(np.trace(v[:, 4:, 4:], axis1=1, axis2=2).real)
    return np.round(bank, 11).tolist()


def current(bank, tilt):
    """Reconstruct the zero-pitch lower polarization from two real inputs."""
    x = 1/iv.sqrt(1+tilt**2)
    a, b, c, d = map(probability, bank)
    return 4*x*(b-.5+tilt*(a-.5)), 4*x*(d-b+tilt*(c-a))


def fit(nodes, values, x):
    """Interpolate the odd current divided by sine at three measured cosines."""
    result = 0
    for i, v in enumerate(values):
        for j, t in enumerate(nodes):
            if i != j:
                if abs(nodes[i]-t).a < .2:
                    raise ValueError("Unresolved impulse separation")
                v = v*(x-t)/(nodes[i]-t)
        result += v
    return result


def estimate(blank, banks):
    """Use only the right-of-cut probabilities. Infer even the push from motion."""
    if len(banks) != 4:
        raise ValueError("Three impulse pairs and one check required")
    if len(blank) != 4 or any(abs(probability(p)-.5).a > 0 for p in blank):
        raise ValueError("Moving blank")
    plus, minus = banks[0]
    inner = probability(plus[0])-probability(minus[0])
    even = probability(plus[1])-probability(minus[1])
    if even.a < .01:
        raise ValueError("Unresolved push")
    tilt = inner/even
    odd = []
    for plus, minus in banks:
        a, b = current(plus, tilt), current(minus, tilt)
        odd.append([(x-y)/2 for x, y in zip(a, b, strict=True)])
    if odd[0][0].a <= .05:
        raise ValueError("Unresolved push")
    c = odd[1][0]/(2*odd[0][0])
    if not (.7 < c.a and c.b < .85):
        raise ValueError("Outside calibrated impulse")
    s = iv.sqrt(1-c**2)
    angle = iv.atan2(s, c)
    nodes, rows = [], []
    x, y = iv.mpf(1), iv.mpf(0)
    for first, second in odd:
        x, y = x*c-y*s, x*s+y*c
        if y.a <= .1:
            raise ValueError("Unresolved sine")
        nodes.append(x)
        rows.append(second/y)
        if abs(first/y-odd[0][0]/s).a > 0:
            raise ValueError("Missed first current")
    first = odd[0][0]/s
    predicted = fit(nodes[:3], rows[:3], nodes[3])*y
    observed = odd[3][1]
    if abs(predicted-observed).a > 0:
        raise ValueError("Missed held-out current")
    second = fit(nodes[:3], rows[:3], 1)
    if second.a <= 0:
        raise ValueError("Unresolved recoil")
    q = (1-iv.sqrt(second/first))/2
    if not (-.5 < q.a and q.b < .5):
        raise ValueError("Outside calibrated rotation")
    inertia = (1+q)/first
    w = iv.atan2(iv.sqrt(1-q**2), q)/2
    g = w/iv.sqrt(1+tilt**2)
    h = g*tilt**2/(1+iv.sqrt(1+tilt**2))
    # Test the inferred push against a single quadratic price on all writes.
    field = (144*tilt*g/angle-9)/6
    return dict(tilt=bounds(tilt), push=bounds(angle),
                fourth_prediction=bounds(predicted), fourth_observed=bounds(observed),
                first=bounds(first),
                second=bounds(second), half_trace=bounds(q), inertia=bounds(inertia),
                gain=bounds(g), lower_shift=bounds(h), implied_field=bounds(field))


def panel(f, layers, rate=m.RATE, extra=0.):
    # The extra price vanishes on all writes in the single-lower sector.
    _, step = m.flight(f, -3-f, layers, rate=rate)
    u = step(0, 1)[1:9, 1:9]
    assert np.linalg.norm(u.conj().T @ u-np.eye(8)) < 1e-12
    _, first = m.flight(f, -3-f, layers[:1], rate=rate)
    states = launch(first(0, 1)[1:3, 1:3])
    blank = action(f, False, extra)
    price = action(f, True, extra)
    waiting = pulse(blank, 1)
    assert np.max(abs(waiting-waiting[0])) < 1e-12
    rest = crossings(waiting, u, states)
    banks = [[crossings(pulse(price, sign*n), u, states) for sign in (1, -1)] for n in PULSES]
    return dict(field=f, blank=rest, readings=banks, measured=estimate(rest, banks),
                blank_signs=fringe(waiting), push_signs=fringe(pulse(price, 1)))


def read(mounted=False):
    links = m.waves.wiring(mounted)
    layers = m.visits(links)
    rows = []
    for f in (-1, -2, 0, -3):
        strict = m.supply(links, m.exterior(links, m.preparation(f, -3-f)[1][0]))
        rows.append(dict(strict=strict, **panel(f, layers)))
    return dict(release=m.step.s.RELEASE, manifest_sha256=m.step.PIN, archive_sha256=m.step.DIGEST,
                level=4, seed=m.step.s.SEED, path=list(m.PATH), visits=layers, pulses=list(PULSES),
                delay_sums=REPEATS, panels=rows, high_price=HIGH_FIELD, high=panel(-1, layers, extra=HIGH_FIELD),
                reduced=panel(-1, layers, rate=.8*m.RATE), electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
