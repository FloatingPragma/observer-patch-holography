"""A single contact launches the charged comparison across every pair of cells."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from ....dynamics import RATE, Sector
from ....research.free_records.box import cli
from . import formation as m
from . import gap_meter as meter

FIELDS = (-1, -2, 0, -3)
ROUTES = tuple(product(range(0, 8, 2), repeat=2))
# A phase paid on an active pair of equal labels, charged on the held counts only.
SURCHARGE = .0002


def matching(f, b, rate=RATE, equal=0., *, active=range(0, 15, 2)):
    """The packed word and every single transfer. Keep all fifteen link prices."""
    words, fields = m.preparation(f, b)
    index = {w: i for i, w in enumerate(words)}
    price = np.sum(np.square(fields), axis=1)/m.PHASE_DENOMINATOR
    h = np.diag(price-price[0])
    for j in active:
        for i, (word, field) in enumerate(zip(words, fields, strict=True)):
            x = m.swap_term(word[j], word[j+1], field[j])
            k = index[word[:j]+(x.left, x.right)+word[j+2:]]
            assert fields[k] == field[:j]+(x.flux,)+field[j+1:]
            if i == k:
                h[i, i] += equal
            else:
                h[i, i] += rate
                h[i, k] -= rate
    return expm(-1j*h)


def local(f):
    """Independent sharp launch on the first right cell, followed by two detectors."""
    a, b = m.PATH[8:10]
    s = Sector([(a, b)], {a: 5, b: 0}, [f])
    v = s.evolve(1)
    return [round(float(abs(v[1])**2), 11),
            round(float(abs(v[0]-v[1])**2/2), 11)]


def route(i, j):
    """Each transposition sends the inner site to the selected cell or back."""
    table = np.arange(64).reshape(8, 8)
    table[[0, i]] = table[[i, 0]]
    table[:, [0, j]] = table[:, [j, 0]]
    return np.r_[0, 1+table.ravel()]


def filter_bank(unit, source, right):
    """Average unconditional detector probabilities over the actual delay choices."""
    weights = np.ones(1)
    for _ in range(meter.REPEATS):
        weights = np.convolve(weights, np.full(4, .25))
    long = np.linalg.matrix_power(unit, meter.LAG)
    results = []
    for i, j in ROUTES:
        swap = route(i, j)
        v = source[swap]
        u = long @ v
        early, late = [], []
        for n in range(len(weights)+1):
            early.append(right(v[swap]))
            if n < len(weights):
                late.append(right(u[swap]))
            v, u = unit @ v, unit @ u
        bank = np.round(weights @ np.array([early[:-1], early[1:], late]), 10)
        results.append(bank)
    return np.array(results)


def panel(links, layers, f, b):
    balance = m.exterior(links, m.preparation(f, b)[1][0])
    strict = m.supply(links, balance)
    source, sweep = m.flight(f, b, layers)
    right = m.terminal(b)
    unit = matching(f, b)
    banks = filter_bank(unit, source, right)
    # Store one shared bank only after comparing every terminal probability.
    assert np.max(abs(banks-banks[0])) < 2e-10
    pair = local(f)
    opening = right(source)
    wait = right(sweep(0, 0) @ source)
    ports = m.mobile(source, sweep(0, 1), right)
    observed = meter.read(pair, banks[0], ports, opening, wait)
    # Both mobile arms use the extra layer. Keep the finite end spectrum.
    stops = [m.short(source, sweep(*live), right) for live in ((0, 0), (1, 0), (0, 1))]
    finite = m.meter.predict(*stops)
    delayed = m.delayed(source, sweep(1, 1), finite["target"], right)
    return dict(field=f, bridge=b, strict=strict, local=pair, opening=opening,
                wait=wait, ports=ports, filtered=banks[0].tolist(), reading=observed,
                lowest_finite_transfer_per_sweep=finite["target"],
                delayed=delayed, finite=m.meter.resolve(delayed, opening, finite),
                held_one=right(unit @ source),
                half_exchange_one=right(matching(f, b, RATE/2) @ source))


def read(mounted=False):
    links = m.waves.wiring(mounted)
    layers = m.visits(links)
    rows = [panel(links, layers, f, -3-f) for f in FIELDS]
    source, _ = m.flight(-1, -2, layers)
    right = m.terminal(-2)
    extra = filter_bank(matching(-1, -2, equal=SURCHARGE), source, right)
    assert np.max(abs(extra-extra[0])) < 2e-10
    return dict(release=m.step.s.RELEASE, manifest_sha256=m.step.PIN,
                archive_sha256=m.step.DIGEST, level=4, seed=m.step.s.SEED,
                holders=list(m.PATH), priorities=[links[e] for e in m.EDGES],
                routes=[[m.PATH[7-i], m.PATH[8+j]] for i, j in ROUTES],
                resolution=m.meter.ERROR, delay_sums=meter.REPEATS, lag=meter.LAG,
                panels=rows, equal_price=SURCHARGE, equal_filtered=extra[0].tolist(),
                equal_gap=meter.bounds(meter.gap(extra[0])), electron_rest_energy=None)


if __name__ == "__main__":
    cli(read, __file__)
