"""Measure both single costs from detector returns, then predict the joint history."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from .. import motion, supply
from . import fork

STOP = 8
STOPS = (16, 32, 64)
ARMS = ("withdraw", "add")
ERR = motion.pad()+1e-10
# Order from the initial A and reference B. First bit withdraws, second adds.
INDEX = [fork.WORDS.index(tuple(sorted((2*a, 3-2*b)))) for a, b in product(range(2), repeat=2)]


def interval(hits):
    return np.clip(hits/motion.COPIES+np.array([-ERR, ERR]), 0., 1.)


def blank(rate, rng):
    """Uncharged upper against a vacancy. The same reduced service in both comparisons."""
    neutral = supply.dynamics.Sector([(0, 1)], {0: 4, 1: 0}, [0])
    h = neutral.hamiltonian*rate/supply.dynamics.RATE
    if not 0 < STOP*rate < np.pi/2:
        raise ValueError("Check the blank clock branch")
    p = abs(expm(-1j*STOP*h)[1, 0])**2
    hits = int(motion.draw(rng, p))
    if abs(hits/motion.COPIES-p) > ERR:
        raise ValueError("Check the blank calibration")
    return dict(hits=hits, rates=p, gamma=np.arcsin(np.sqrt(interval(hits)))/STOP)


def evolve(tree, strength, rate, arms, stop, shift=0.):
    """No changes of generator between the two named observations."""
    terms = tree.terms(strength, 0., shift)
    switches = [getattr(tree, a) for a in arms]
    for name, s in zip(arms, switches, strict=True):
        terms[name] = rate*(np.eye(len(s))-s)
    h = sum(terms.values())
    start = fork.START
    visit = expm(-1j*stop*h)
    state = visit[:, start]
    populations = abs(state[INDEX])**2
    signs = []
    second, pulse_work = [], []
    for arm, s in zip(arms, switches, strict=True):
        destination = fork.FLAGS[:, 2 if arm == "withdraw" else 1]
        # A quarter phase on the destination and an unbiased mixing visit,
        # on independent copies after the stop. Ask only for a charge.
        rotated = (1-destination+1j*destination)*state
        plus = np.linalg.norm(destination*(rotated+1j*(s @ rotated)))**2/2
        if abs(2*plus-1-np.vdot(state, s @ state).real) > 1e-11:
            raise ValueError("The seat analyser missed the signed exchange")
        signs.append(plus)
        if len(arms) == 1:
            for phase in (1., 1j, -1j):
                probe = (1-destination+phase*destination)*state
                draw = (np.vdot(probe, h @ probe)-h[start, start]).real
                out = visit @ probe
                if abs(np.vdot(out, h @ out)-h[start, start]-draw) > 1e-10:
                    raise ValueError("Check work of the intermediate comparison")
                pulse_work.append(draw)
                second.append(np.linalg.norm(destination*out)**2)
    work = {k: (np.vdot(state, m @ state)-m[start, start]).real for k, m in terms.items()}
    if abs(populations.sum()-1) > 1e-11 or abs(sum(work.values())) > 1e-11:
        raise ValueError("A branch or a work contribution is missing")
    return dict(populations=populations, signs=np.array(signs), changes=work,
                continued=np.array(second), probe_work=pulse_work)


def signed_price(gamma, transfer, twice, plus, minus):
    """Recover the sign from three continuations without the ideal sign detector."""
    prob = interval(transfer)
    twice_prob = interval(twice)
    if min(prob[0], twice_prob[0]) <= 0:
        raise ValueError("No resolved transfer")
    difference = interval(plus)-interval(minus)[::-1]
    corners = [g*x/(2*np.sqrt(y)*p) for g, x, y, p in
               product(gamma, difference, twice_prob, prob)]
    return np.array([min(corners), max(corners)])


def measure(tree, strength, rate, rng, shift=0.):
    zero = blank(rate, rng)
    singles = {}
    for name, cell in zip(ARMS, (2, 1), strict=True):
        outputs = evolve(tree, strength, rate, [name], STOP, shift)
        values = np.r_[outputs["populations"][cell], outputs["continued"]]
        counts = motion.draw(rng, values)
        price = signed_price(zero["gamma"], *counts)
        if max(abs(counts/motion.COPIES-values)) > ERR:
            raise ValueError("Inspect single cost frequencies")
        # Bound the detuning by two single-trunk increments.
        if STOP*np.hypot(zero["gamma"][1], 9/fork.UNIT) >= np.pi/2:
            raise ValueError("Unresolved continuation branch")
        singles[name] = dict(readout=outputs, hits=counts, price=price)
    return dict(blank=zero, singles=singles)


def radii(band):
    lower, upper = band
    return (lower+upper)/2, (upper-lower)/2


def forecast(readings, first, stop):
    """Independent two-level prediction. No stem, target or simulated array enters."""
    gamma, dg = radii(readings["blank"]["gamma"])
    credit = -supply.bill(first)/fork.UNIT
    probability, signs = np.ones(1), []
    uncertainty = 0.
    for arm in ARMS:
        price, dp = radii(readings["singles"][arm]["price"])
        half = (price-credit)/2
        omega = np.hypot(gamma, half)
        p = (gamma*np.sin(stop*omega)/omega)**2
        probability = np.kron(probability, [1-p, p])
        signs.append(.5+half*p/gamma)
        uncertainty += stop*np.hypot(dg, dp/2)
    return dict(rates=np.r_[probability, signs], width=uncertainty+ERR)


def ledger(tree, strength, gamma, hits):
    """Reconstruct mean energy changes from terminal seats and two more seat tests."""
    p = hits/motion.COPIES
    amounts, radius = {}, {}
    for label, field in tree.parts.items():
        differences = field[INDEX]-field[fork.START]
        amounts[label] = differences @ p[:4]
        radius[label] = np.linalg.norm(differences, 1)*ERR
    # At zero singular value the two opposed exchanges sum to twice
    # the projector on the empty and doubly occupied pair.
    amounts["holding"] = -strength*(p[1]+p[2])
    radius["holding"] = 2*strength*ERR
    g, dg = radii(gamma)
    for reading, arm in zip(p[4:], ARMS, strict=True):
        amounts[arm] = g*(1-2*reading)
        radius[arm] = dg+2*g*ERR
    total, width = sum(amounts.values()), sum(radius.values())
    if abs(total) > width:
        raise ValueError("Charge records leave uncompensated work")
    return dict(amounts=amounts, radius=radius, total=total, width=width)


def verify(tree, strength, rate, predictions, rng, gamma):
    trials = {}
    for stop, prediction in predictions.items():
        outcome = evolve(tree, strength, rate, ARMS, stop)
        p = outcome["populations"]
        hits = np.r_[rng.multinomial(motion.COPIES, p/p.sum()),
                     motion.draw(rng, outcome["signs"])]
        observed = hits/motion.COPIES
        if max(abs(observed-np.r_[p, outcome["signs"]])) > ERR:
            raise ValueError("Inspect joint frequencies")
        error = abs(observed-prediction["rates"])
        margin = max(error)-prediction["width"]
        work = ledger(tree, strength, gamma, hits)
        trials[stop] = dict(outputs=outcome, hits=hits, prediction=prediction, work=work,
                            error=error, margin=margin)
    return trials


def scan(links, strength, rate, readings, rng):
    predictions = {f: {t: forecast(readings, f, t) for t in STOPS} for f in range(-3, 1)}
    records = {f: verify(fork.Fork(links, f), strength, rate, table, rng, readings["blank"]["gamma"])
               for f, table in predictions.items()}
    if max(row["margin"] for scan in records.values() for row in scan.values()) > 0:
        raise ValueError("The pair missed a reserved prediction")
    return records


def experiments(links, strength, rate, rng):
    store = fork.Fork(links, None)
    readings = measure(store, strength, rate, rng)
    data = scan(links, strength, rate, readings, rng)
    # Control 1. Shorten the trunk and let this instrument make its own forecasts.
    altered = measure(fork.Fork(links-1, None), strength, rate, rng)
    predicted = {t: forecast(altered, -2, t) for t in STOPS}
    short = verify(fork.Fork(links-1, -2), strength, rate, predicted, rng, altered["blank"]["gamma"])
    if max(row["margin"] for row in short.values()) <= 0:
        raise ValueError("The changed trunk escaped the joint test")
    # Control 2. A price per lower on this array vanishes for a neutral promotion.
    shifted = measure(store, strength, rate, rng, shift=1/fork.UNIT)
    if shifted["singles"]["withdraw"]["price"][1] >= shifted["singles"]["add"]["price"][0]:
        raise ValueError("The single readings failed to separate the offset")
    return dict(training=readings, scan=data, shorter=altered, control=short, shifted=shifted)
