"""Delay-resolved delivery and three local measurements on a six-home release."""

import itertools

import numpy as np
from scipy.linalg import expm

from ...row_26 import neutral_collision, response_ranges as ranges
from ....dynamics import PHASE_DENOMINATOR, RATE

GROUP = 4077605815
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
HOMES = [1359201938, 1359201939, 1359201950, 1359203431, 1359201945, 1359203430]
RECEIVERS = (3, 5)
DIRECTIONS = ("direction", "phase", "centre")
BOOKING = 5
TRAIN = 64
FUTURE = (67, 79, 97, 127)
DRAWS = 2**48
SEED = GROUP


def apparatus(field, *, half=False):
    key, homes = ranges.v.find(GROUP)
    if homes.tolist() != HOMES or ranges.v.o.ci.g.PIN != MANIFEST:
        raise ValueError("Unexpected group or archive")
    _, sector, gates, lower, state = ranges.md.second.apparatus(key, field)
    if sector.layers != ((0, 1), (2, 3, 4)) or sector.edges[2] != (0, 1):
        raise ValueError("Wrong visits")
    if half:
        electric = np.diag(sector.electric)
        gates = [expm(-.5j*(sector._generator(m)+electric)) for m in sector.layers]
    return sector, gates, lower, state[:, 1:]


def booking(sector, gates, basis, stop):
    """The recorded alternative is either admitted or refused, in both arms."""
    x = basis
    for j in range(stop):
        x = gates[j % 2] @ x
    eligible = np.array([w[:2] == (0, 5) for w in sector.words])
    parked = eligible[:, None]*x
    return x-parked, parked, parked[sector.swaps[2]]


def detector(gates, lower, branches, stop=BOOKING):
    """Effects on the three launches for each choice, receiver and stop."""
    history = []
    x = np.concatenate(branches, axis=1)
    for lag in range(1, FUTURE[-1]+1):
        x = gates[(stop+lag-1) % 2] @ x
        if lag > TRAIN and lag not in FUTURE:
            continue
        arms = x.reshape(len(x), 3, 3)
        f = np.einsum("wai,wr,waj->arij", arms.conj(), lower[:, RECEIVERS], arms)
        history.append(f[1:]+f[0])  # incoherent sum with all refusals
    return np.stack(history, axis=2)


def meters(sector, gates, branches, *, half=False):
    """Score only admitted trials, with zero on every refusal."""
    b, a = gates[1], gates[0]
    cycle = a @ b
    identity = np.eye(len(b))
    effects, weights = [], []
    for edge, flux in enumerate(np.array(sector.fluxes).T):
        # For a field score use a coin with probability E²/max E².
        scale = np.max(flux**2)
        field = np.diag(flux**2/scale)
        odd = (identity-identity[sector.swaps[edge]])/2
        if edge in sector.layers[0]:
            odd = b.conj().T @ odd @ b
        for meter, weight in (
            ((field+b.conj().T @ field @ b)/2, scale/PHASE_DENOMINATOR),
            (odd, RATE/2 if half else RATE),
        ):
            delayed = ranges.md.finite(cycle, meter)
            effects.append([x.conj().T @ delayed @ x for x in branches[1:]])
            weights.append(weight)
    return np.stack(effects, axis=1), np.array(weights)


def pilots():
    eye = np.eye(3)
    pairs = [ranges.pure((eye[i]+z*eye[j])/np.sqrt(2))
             for i, j in itertools.combinations(range(3), 2) for z in (1, 1j)]
    return [*map(ranges.pure, eye), *pairs]


def matched(admission):
    """Preserve the visible two-mode block and the whole admission probability."""
    crosses = []
    for q in ranges.Q.T:
        x = np.outer(1j*q, ranges.S)
        crosses.append(x+x.conj().T)
    a, b = [np.trace(admission @ m).real for m in crosses]
    if np.hypot(a, b) < 1e-10:
        raise ValueError("No resolved admission direction")
    tilt = (a*crosses[1]-b*crosses[0])/(4*np.hypot(a, b))
    return np.eye(3)/3-tilt, np.eye(3)/3+tilt


def probes(admission):
    inputs = {}
    for w in (1/3, 2/3):
        for h in (.5, 1, 2):
            k = w*np.diag([h*h, 1])/(1+h*h)
            inputs[f"{round(3*w)}/3 at {h}"] = (
                ranges.Q @ k @ ranges.Q.T+(1-w)*ranges.pure(ranges.S))
    inputs.update({x: ranges.ARMS[x] for x in ("twinA", "twinB")})
    inputs["minus"], inputs["plus"] = matched(admission)
    return inputs


def instruments(field, half=False):
    s, gates, lower, basis = apparatus(field, half=half)
    branches = booking(s, gates, basis, BOOKING)
    action, weights = meters(s, gates, branches, half=half)
    parked = branches[1]
    return (parked.conj().T @ parked, detector(gates, lower, branches), action), weights


def sample(effects, inputs, rng):
    """Independent synthetic binomial totals, including the trials scored zero."""
    return [rng.binomial(DRAWS, np.einsum("...ij,kji->k...", m, inputs).real)
            for m in effects]


def signs(inputs, rng):
    """Three odd rates and the positive rate of the ordered comparison."""
    rates = np.stack([neutral_collision.single(x) for x in inputs])
    rates[:, 3] = (rates[:, 3]+1)/2
    if not np.all((-1e-12 <= rates) & (rates <= 1+1e-12)):
        raise ValueError("Invalid sign probabilities")
    return rng.binomial(DRAWS, np.clip(rates, 0, 1))


def panel(field, rng):
    law, weights = instruments(field)
    inputs = probes(law[0])
    rows = list(inputs.values())
    changed, _ = instruments(field, half=True)
    # Separate follow-up stream. Preserve every draw of the delivery forecast.
    extra = np.random.default_rng([SEED, abs(field), 1])
    directions = [ranges.ARMS[x] for x in ("plus", "phase", "centre")]
    return dict(
        field=field, names=list(inputs), weights=weights,
        pilots=sample(law, pilots(), rng), held=sample(law, rows, rng),
        control=sample([changed[1]], rows, rng)[0],
        directions=sample([law[1]], directions, extra)[0],
        signs=signs([*pilots(), *rows, *directions], extra),
    )
