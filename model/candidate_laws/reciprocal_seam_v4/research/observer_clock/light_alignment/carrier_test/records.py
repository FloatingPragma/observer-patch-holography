"""Local sign records and two independent challenges on fresh paid launches."""

from math import log, sqrt

import numpy as np


PILOT = 2**14
SHOTS = 2**16
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
LIMIT = sqrt(3)
# Two contacts. The pilot has 18 entries. Bound both scores and each mark rate.
PILOT_ERROR = sqrt(2*log(2*18/.002)/PILOT)
UNIT_ERROR = sqrt(log(2*6/.008)/(2*SHOTS))
HOME_ERROR = 3*UNIT_ERROR
CUT_ERROR = np.hypot(2+LIMIT, 4)*UNIT_ERROR


def responses(link):
    """Predicted products with the reference analyzer transposed."""
    if link.shape != (2, 2) or np.linalg.norm(link.conj().T @ link-np.eye(2)) > 1e-12:
        raise ValueError("A two-component link is required")
    pair = link.T.ravel()/sqrt(2)
    return np.array([[np.vdot(pair, np.kron(a.T, b) @ pair).real for a in PAULI]
                     for b in PAULI])


def frame(signs):
    """Fit a proper rotation from nine pilot sums alone. Never fit a reflection."""
    u, _, vh = np.linalg.svd(signs)
    u[:, -1] *= np.linalg.slogdet(u @ vh)[0]
    return u @ vh


def products(rng, n, mean):
    return 2*rng.binomial(n, np.clip((1+mean)/2, 0., 1.))-n


def pilot(rng, link_response, hit):
    hits = rng.binomial(PILOT, hit, size=(3, 3))
    return products(rng, hits, link_response)


def challenge(rng, route, matched):
    """Keep mark failures. Terminal and intermediate trials use disjoint copies."""
    mark = np.mean(route["mark"])
    tip, back = route["arrivals"]
    if not (0 <= min(tip, back, route["first_tip"]) and
            max(tip, back, route["first_tip"]) <= mark <= 1):
        raise ValueError("Inconsistent hit probabilities")
    # Random reference axis and the corresponding decoded analyzer on each trial.
    # Return one row for each of the two fair phase choices.
    rows = []
    ordinary = rng.binomial(SHOTS, .5)
    for phase, (n, p, mean) in enumerate(((ordinary, tip, matched), (SHOTS-ordinary, back, 1.))):
        m = rng.binomial(n, mark)
        h = rng.binomial(m, p/mark) if m else 0
        # Both endpoints read the charge. The simulated sector has no losses.
        rows.append([n, m, h, int(products(rng, h, mean)), h if phase == 0 else m-h])
    # Stop on the first count and read both possible destinations.
    m = rng.binomial(SHOTS, mark)
    t = rng.binomial(m, route["first_tip"]/mark) if m else 0
    return dict(end=rows, cut=[SHOTS, m, t, int(products(rng, t, matched)), m-t, m-t])


def scores(records):
    """Receiver calculation. Only frequencies and sign sums enter."""
    end = np.asarray(records["end"])
    n, m, t, sign_tip, r, sign_root = records["cut"]
    if n != SHOTS or sum(end[:, 0]) != n:
        raise ValueError("Lost a launch")
    for total, marked, hits, signs, tips in end:
        if not (0 <= abs(signs) <= hits <= marked <= total and 0 <= tips <= marked
                and (hits-signs) % 2 == 0):
            raise ValueError("Inconsistent terminal counts")
    if not (0 <= m <= n and abs(sign_root) <= r and abs(sign_tip) <= t and r+t <= m
            and (t-sign_tip) % 2 == (r-sign_root) % 2 == 0):
        raise ValueError("Inconsistent stop counts")
    _, marked, hits, signs, _ = end.sum(axis=0)
    # Twice the fair mean gives the sum of the terminal Bell weights.
    home = ((hits+3*signs)/2-1.5*marked)/n
    # Compare tip frequencies under 0 and pi, including every initial miss.
    difference = 2*(end[0, 4]-end[1, 4])/n
    cut = ((t+r+3*(sign_tip+sign_root))/2-(1+LIMIT)*m)/n+difference
    return dict(home=float(home), cut=float(cut))


def access(records):
    """Lower bound on the coupling between the two successful memory subspaces."""
    excess = scores(records)["cut"]-CUT_ERROR
    high = min(1., records["cut"][1]/SHOTS+UNIT_ERROR)
    if excess <= 0:
        return 0.
    return (LIMIT+excess/high)**2/2-1


def prediction(route):
    """Lower score bounds, including the pilot, the flight errors and count noise."""
    high = route["mark"][1]
    tip, back = np.array(route["arrivals"])-route["radius"]
    if tip <= 0:
        raise ValueError("No tip calibration")
    loss = min(1., (6*PILOT_ERROR/tip)**2/8)
    home = tip*(1-loss)+back-1.5*high
    first = route["first_tip"]+route["first_radius"]
    contrast = tip+back-high
    cut = contrast+(1-LIMIT)*high-2*first*loss
    return dict(frame_loss=float(loss), home_floor=float(home-HOME_ERROR),
                cut_floor=float(cut-CUT_ERROR))


def replay(route, seed):
    rng = np.random.default_rng(seed)
    link, _ = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
    response = responses(link)
    signs = pilot(rng, response, route["arrivals"][0])
    calibrated = frame(signs)
    matched = np.trace(calibrated.T @ response)/3
    observations = challenge(rng, route, matched)
    return dict(pilot=signs.tolist(), reports=observations, scores=scores(observations),
                access_floor=access(observations), prediction=prediction(route))
