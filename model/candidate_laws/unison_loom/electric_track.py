"""Follow the last vacancy or double from detector firings and electric readings."""

from collections import defaultdict
from dataclasses import dataclass
import json

import numpy as np
from scipy.special import logsumexp, rel_entr

from . import balance, maxwell_sky, reader
from .connection import S
from .latency import packet
from .law import BOOKINGS
from .load_signal import Visits

PANELS = ("electric", "maxwell", "dipole", "fine")


def bits(mask):
    return sum(1 << int(i) for i in np.flatnonzero(mask))


def sites(field):
    while field:
        bit = field & -field
        yield bit.bit_length()-1
        field ^= bit


def circuit(mesh):
    """Two endpoint bits and the subset finishing its appointments here."""
    for e in np.concatenate(mesh.visits):
        i, j = (1 << int(k) for k in mesh.pair[e])
        p, q = mesh.slot[e]
        yield i, j, i*int(p == 2) + j*int(q == 2)


def branch(field, lone, edge):
    """Unchanged or moved with equal weights. No outputs means annihilation."""
    occupied = field & edge
    if occupied == edge:
        if lone & edge:
            return ()
    elif occupied:
        moved = lone ^ edge if lone & edge else lone
        return ((field, lone, .5), (field ^ edge, moved, .5))
    return ((field, lone, 1.),)


def follow(weights, gates, fired):
    """Observe the trigger pattern and continued operation. No hand values enter."""
    states = {(f, x, 0): p for (f, x), p in weights.items()}
    # An unoccupied site without a firing stays empty throughout this write.
    possible = fired
    for field, _ in weights:
        possible |= field
    for i, j, last in gates:
        if not (i | j) & possible:
            continue
        out = defaultdict(float)
        for (f, x, seen), p in states.items():
            for new, y, prob in branch(f, x, i | j):
                active = seen | (f ^ new)
                if active & ~fired or last & fired & ~active:
                    continue
                out[new, y, active] += p*prob
        states = out
    total = sum(p for (_, _, mask), p in states.items() if mask == fired)
    if np.any(np.asarray(total) <= 0):
        raise ValueError("impossible continuation")
    return {(f, x): p/total for (f, x, mask), p in states.items() if mask == fired}


def forecast(field, lone, gates, homes):
    """Marginalize over all offers for a full write, including the first loss."""
    # A discrepancy can only meet an opposite on its forward cone. For each
    # possible position keep only inputs needed for a future such encounter.
    reach = lone
    cone = []
    for i, j, _ in gates:
        edge = i | j
        cone.append((edge, reach))
        if reach & edge:
            reach |= edge
    selected = []
    needed = {1 << x: 0 for x in sites(reach)}
    for edge, before in reversed(cone):
        if not (edge & before or any(edge & row for row in needed.values())):
            continue
        selected.append((edge, needed))
        previous = {}
        for k in sites(before):
            x = 1 << k
            required = needed[x]
            if x & edge:
                required |= edge | needed[x ^ edge]
            elif required & edge:
                required |= edge
            previous[x] = required
        needed = previous

    states = {(field & needed[lone], lone): 1.}
    result = np.zeros(homes+1)
    for edge, keep in reversed(selected):
        out = defaultdict(float)
        for (f, x), p in states.items():
            ways = branch(f, x, edge)
            if not ways:
                result[-1] += p
            for new, y, prob in ways:
                out[new & keep[y], y] += p*prob
        states = out
    for (_, x), p in states.items():
        result[x.bit_length()-1] += p
    if abs(result.sum()-1) > 1.e-11:
        raise ArithmeticError("lost forecast probability")
    return result


def sources(key, n):
    """Columns mark the one minority and the complete opposite population."""
    field, lone = key
    out = np.zeros((n, 2))
    out[lone.bit_length()-1, 0] = 1
    out[list(sites(field ^ lone)), 1] = 1
    return out


def green(D):
    """Return the inverse graph Laplacian on zero-sum readings."""
    n = len(D)
    return np.linalg.inv(D @ D.T + 1/n) - 1/n


@dataclass(frozen=True)
class Launch:
    initial: np.ndarray
    occupied: int
    sign: int
    gates: tuple
    metrics: dict


def update(prior, mean, closing, metric, gain):
    """Use only the outward sums. Loop circulation drops out at every home."""
    if closing is None or gain == 0:
        return prior
    residual = closing - gain*mean
    score = np.log(list(prior.values())) - S/2*((residual @ metric)*residual).sum(1)
    return dict(zip(prior, np.exp(score-logsumexp(score)), strict=True))


def track(launch, reports):
    """Yield both estimates before asking for the next closing or trigger pattern."""
    n = len(launch.initial)
    initial = {(launch.occupied, 1 << k): 1/launch.occupied.bit_count()
               for k in sites(launch.occupied)}
    # Each compatible layout carries one weight per reader. Propagate its
    # allowed transitions once, retaining all alternatives with positive weight.
    weights = {key: np.full(len(launch.metrics), p) for key, p in initial.items()}
    for mask, closing in reports:
        if mask is not None:
            weights = follow(weights, launch.gates, mask)
        keys = tuple(weights)
        columns = np.stack([sources(k, n) for k in keys])
        mean = launch.sign*(columns[:, :, 0]-columns[:, :, 1]) - launch.initial
        futures = np.stack([forecast(f, x, launch.gates, n) for f, x in keys])
        row = {}
        for i, name in enumerate(launch.metrics):
            prior = {key: weights[key][i] for key in keys}
            gain = {"firings": 0, "reversed": -1}.get(name, 1)
            post = update(prior, mean, closing, launch.metrics[name], gain)
            for key, value in post.items():
                weights[key][i] = value
            p = np.array(list(post.values()))
            row[name] = (np.einsum("i,ijk->jk", p, columns), p @ futures)
        yield row


def read(key):
    """Separate the instrument input from the validation records."""
    info, tape, signs, *_ = packet(key)
    visits = Visits(key)  # Check both copies, all slot transitions and the stop.
    initial = np.asarray(info["initial_loads"])-1
    sign = -int(np.sign(initial.sum()))
    start = np.vstack([initial, np.asarray(visits.ends[:-1])-1])
    eligible = np.flatnonzero(np.sum(start == sign, axis=1) == 1)
    if not sign or not len(eligible):
        return None
    t = int(eligible[0])
    if not np.array_equal(eligible, np.arange(t, len(start))):
        raise ValueError("unmatched lone interval")
    D = balance.design(info)[0]
    G = green(D)
    V = maxwell_sky.instrument(info)[1]
    low = V @ V.T
    metrics = dict(firings=G, electric=G, reversed=G, maxwell=low,
                   dipole=V[:, :3] @ V[:, :3].T, fine=G-low)
    launch = Launch(initial, bits(start[t]), sign, tuple(circuit(reader.layout(info))), metrics)
    closing = tape["close"] @ D.T
    reports = [(None if i == t else bits(signs[i-1]),
                None if i == 0 else closing[i-1]) for i in eligible]
    # At t the two meters average to a check independent of preceding closings.
    opening = (tape["lo"][t:]+tape["hi"][t:]) @ D.T/2
    labels = np.stack([start[t:] == sign, start[t:] == -sign], axis=2).astype(float)
    if sign in (np.asarray(visits.ends[-1])-1):
        raise ValueError("minority persists past stop")
    return t+1, launch, reports, labels, opening


def centered(a):
    return a-a.mean(axis=0)


def moments(estimate, truth, opening, metric, sign):
    """Two detector templates. Project out every time-independent field."""
    a, b = centered(estimate), centered(truth)
    gram = np.einsum("ij,tjk->tik", metric, a, optimize=True)
    cov = np.einsum("tni,tnj->ij", gram, a)/S
    response = np.einsum("tni,tnj->ij", gram, b)
    observation = np.einsum("tni,tn->i", gram, sign*opening)
    self_cost = (b[:, :, 0] @ metric*b[:, :, 0]).sum()/12
    return dict(cov=cov, response=response, observation=observation, cost=float(self_cost),
                labels=len(a))


def combine(items):
    cov = sum(item["cov"] for item in items)
    response = sum(item["response"] for item in items)
    obs = sum(item["observation"] for item in items)
    if np.linalg.matrix_rank(response) != 2:
        return None
    inv = np.linalg.inv(response)
    gain = inv @ obs
    uncertainty = inv @ cov @ inv.T
    contrast = np.array([1., -1.])
    unit = sum(item["cost"] for item in items)/sum(item["labels"] for item in items)
    return dict(gain=gain.tolist(), error=np.sqrt(np.diag(uncertainty)).tolist(),
                difference=float(gain[0]-gain[1]),
                difference_se=float(np.sqrt(contrast @ uncertainty @ contrast)),
                unit=unit)


def score(p, addresses):
    """Report a tie at the worst rank in its group. Include a separate terminal bin."""
    matched = p[np.arange(len(p)), addresses]
    if np.any(matched <= 0):
        raise ValueError("assigned zero probability to a reading")
    ranks = np.sum(p >= matched[:, None]-1.e-13, axis=1)
    return dict(log=float(np.log(matched).sum()), first=int(np.sum(ranks == 1)),
                top5=int(np.sum(ranks <= 5)), unique=int(np.sum((p > 0).sum(1) == 1)),
                mean_rank=float(ranks.mean()), brier=float(np.sum(p*p)-2*matched.sum()+len(p)))


def analyze(key):
    data = read(key)
    if data is None:
        return dict(eligible=False), None
    label, launch, reports, truth, opening = data
    rows = list(track(launch, reports))
    m, n = truth.shape[:2]
    locations = np.argmax(truth[:, :, 0], axis=1)
    later = np.r_[locations[1:], n]
    # At full information, predict the same next reading with the actual current
    # loads revealed, still withholding every offer of the upcoming write.
    exact = np.stack([forecast(bits(t.sum(1)), bits(t[:, 0]), launch.gates, n)
                      for t in truth])
    result = dict(eligible=True, first=label, labels=m, sign=launch.sign,
                  candidates=launch.occupied.bit_count(), distinct=len(set(locations)),
                  full=score(exact, later), best_sum=float(exact.max(axis=1).sum()))
    raw = {}
    for name, metric in launch.metrics.items():
        estimates, predicted = map(np.stack, zip(*(r[name] for r in rows), strict=True))
        if name in PANELS:
            raw[name] = moments(estimates, truth, opening, metric, launch.sign)
        if np.any((exact > 0) & (predicted <= 0)):
            raise ValueError("missed a possible future")
        result[name] = dict(current=score(estimates[:, :, 0], locations),
                            next=score(predicted, later),
                            regret=float(rel_entr(exact, predicted).sum()),
                            final=float(predicted[-1, -1]))
    return result, raw


def run(level):
    rows, products = {}, []
    for l, seed in BOOKINGS:
        if l == level:
            key = f"L{l}-{seed}"
            rows[key], raw = analyze(key)
            if raw is not None:
                products.append(raw)
    longest = max(r["electric"]["labels"] for r in products)

    def combine_all(shorter):
        return {name: combine([r[name] for r in products
                               if not shorter or r[name]["labels"] < longest])
                for name in PANELS}
    return dict(histories=rows, pooled=combine_all(False), shorter=combine_all(True))


if __name__ == "__main__":
    print(json.dumps({l: run(l) for l in (1, 2)}, allow_nan=False, indent=2))
