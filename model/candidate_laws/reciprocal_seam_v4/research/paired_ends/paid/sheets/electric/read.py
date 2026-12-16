"""Read the neutral visitor without the charged price, period or band data."""

from math import asin, log, pi, sqrt

import numpy as np

from ...read import Unresolved, intersects
from .. import bench, reader, store
from . import BINS, PHASES, TIMES, TRIALS, UNIT

LOG = log(2*65536/.01)
EPS = sqrt(LOG/(2*TRIALS))+1e-11
RADIUS = sqrt(2)*EPS
SIGNS = np.array([-1., 1.])


def counts(table, shape):
    a = np.asarray(table)
    if a.shape != shape or a.dtype.kind not in "iu" or np.any(a < 0) or np.any(a > TRIALS):
        raise ValueError("Malformed visitor totals")
    return a.astype(np.int64)


def fringe(rows):
    a = counts(rows, (len(TIMES), len(PHASES)))/TRIALS
    if np.max(abs(a[:, :2].sum(axis=1)-a[:, 2:].sum(axis=1))) > 4*EPS:
        raise Unresolved("Phase settings do not share a gain")
    return ((a[:, 1]-a[:, 0])+1j*(a[:, 3]-a[:, 2]))/2


def gain(empty, sea, loaded):
    diff = loaded-sea
    if min(abs(empty), abs(sea)) <= RADIUS or abs(diff) <= 2*RADIUS:
        raise Unresolved("Missing carrier or charge response")
    angle = abs(np.angle(-diff**2/(sea*empty)))
    bound = (2*asin(2*RADIUS/abs(diff))+asin(RADIUS/abs(sea))
             +asin(RADIUS/abs(empty)))
    if angle > bound:
        raise Unresolved("Electric phases fail the reflection identity")
    denominator = np.sqrt((abs(sea)-SIGNS*RADIUS)*(abs(empty)-SIGNS*RADIUS))
    return (abs(diff)+2*SIGNS*RADIUS)/(2*denominator)


def weigh(empty, sea, loaded):
    observed = [gain(*row) for row in zip(*map(fringe, (empty, sea, loaded)), strict=True)]
    first, second = observed[:2]
    cosine = second/(2*first[::-1])
    if cosine[1] >= 1:
        raise Unresolved("No positive price on the short branch")
    mass = np.arccos(cosine[::-1])/TIMES[0]
    if mass[1] >= 1:
        raise Unresolved("Price above the registered short branch")
    overlap = first/np.sin(TIMES[0]*mass[::-1])
    if overlap[1] >= 1:
        raise Unresolved("No physical overlap")
    checks = []
    for t, reading in zip(TIMES[2:], observed[2:], strict=True):
        # Lipschitz bound remains valid across a maximum or a node.
        mid = abs(np.sin(t*mass.mean()))
        span = np.clip(mid+SIGNS*t*np.ptp(mass)/2, 0, 1)
        checks.append(bool(intersects(reading, overlap*span)))
    return dict(rest=mass, overlap=overlap, held=checks)


def frequency(hits, total):
    if not 0 <= hits <= total or total <= 0:
        raise ValueError("Invalid trial counts")
    # Chernoff with D(x||p) >= (sqrt(x)-sqrt(p))^2.
    return np.clip(sqrt(hits/total)+SIGNS*sqrt(LOG/total), 0, 1)**2


def work(record):
    a = counts(record["resolved"], (BINS+3,))
    if a.sum() != TRIALS or a[-1] == TRIALS:
        raise ValueError("Missing or inconsistent work outcomes")
    flipped = TRIALS-a[-1]
    bank, visitor, store_loss = 512*counts(record["balance"], (3,))/TRIALS-1
    error = 512*EPS
    if abs(bank+visitor-store_loss) > 3*error:
        raise Unresolved("Target, visitor and store fail the work balance")
    rate = flipped/TRIALS+SIGNS*EPS
    if rate[0] <= 0:
        raise Unresolved("No resolved visitor flip")
    return dict(mean=(bank+SIGNS*error)/rate[::-1],
                release=(-visitor+SIGNS*error)/rate[::-1], rate=rate,
                n=flipped, bins=a[:-1])


def audit(data, scale):
    sea, loaded, other = (work(data[key]) for key in ("sea", "loaded", "orthogonal"))
    m, overlap = scale["rest"], scale["overlap"]
    q = 2*m
    # Cover all rounded bins intersecting the predicted first pair line.
    i, j = np.floor((q+SIGNS*bench.WIDTH)*UNIT+.5).astype(int)
    if not 0 < i <= j <= BINS:
        raise Unresolved("Predicted line outside the work window")

    def interval(trial, low, high):
        return frequency(trial["bins"][low:high].sum(), trial["n"])

    initial = interval(sea, i, j+1)
    restored = interval(other, i, j+1)
    blocked = interval(loaded, i, j+1)
    elastic = interval(loaded, 0, 1)
    predicted = overlap**2
    measured = sea["mean"]-loaded["mean"][::-1]
    return dict(mean_fall=measured, expected=q*overlap, window=[int(i), int(j)],
                pair=initial, blocked=blocked, elastic=elastic, orthogonal=restored,
                below=interval(sea, 0, i), release=sea["release"],
                balance=bool(intersects(sea["release"], loaded["release"], other["release"])
                             and intersects(sea["rate"], loaded["rate"], other["rate"])),
                mean_pass=bool(measured[0] > 0 and intersects(measured, q*overlap)
                               and intersects(sea["mean"], other["mean"])),
                line_pass=bool(intersects(initial, restored, predicted, elastic)
                               and blocked[1] < initial[0] and not sea["bins"][:i].any()))


def infer(data):
    for key in ("loaded", "orthogonal"):
        rejected = np.asarray(data[key]["refusals"])
        if (rejected.shape != (len(TIMES)*len(PHASES)+4,) or rejected.dtype.kind not in "iu"
                or np.any(rejected < 0)):
            raise ValueError("Missing offer counts")
    admission, accepted, refused, total = counts(data["offer"], (4,))/TRIALS
    if admission <= EPS or abs(512*(accepted+refused-total)-1) > 1536*EPS:
        raise Unresolved("Initial offers fail the balance")
    result = weigh(*(data[key]["echo"] for key in ("empty", "sea", "loaded")))
    result["control"] = bool(np.max(abs(fringe(data["sea"]["echo"])
                                        -fringe(data["orthogonal"]["echo"]))) <= 2*RADIUS)
    result["work"] = audit(data, result)
    result["admission"] = admission+SIGNS*EPS
    result["refused_work"] = 512*refused-1+SIGNS*(512*EPS)
    result["direct"] = store.debit(reader.mean(data["direct"], (2,)))
    return result
