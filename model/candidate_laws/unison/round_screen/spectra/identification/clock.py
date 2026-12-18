"""Two disjoint detector banks estimate a hidden interval from its endpoints."""

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.special import xlogy

from .response import Response

SPAN = 12


def intervals(hands):
    """Intervals bounded by actual sign reads at the same origin. Exclude seals."""
    home, stop = np.nonzero(hands.T)
    keep = home[:-1] == home[1:]
    return stop[:-1][keep], stop[1:][keep], home[1:][keep]


def calibrate(hands):
    start, stop, home = intervals(hands)
    groups = []
    for axis in (0, 1):
        selected = ((stop - start) == 1) & (home % 2 == axis)
        groups.append(hands[stop[selected], home[selected]])
    angle = None
    if all(len(g) for g in groups):
        x, y = [float(a.mean()) for a in groups]
        if x or y:
            angle = float(np.arctan2(-y, x))
    return dict(angle=angle, counts=[len(g) for g in groups])


def divide(faces, model):
    """Use only the adjacency of delivered corner IDs. Break ties by ID."""
    n = model.slope.shape[1]
    graph = csr_matrix((np.ones(len(model.edges)), model.edges.T), shape=(n, n))
    origins = np.asarray([faces[0], faces[-1]]).ravel()
    dist = shortest_path(graph, directed=False, unweighted=True, indices=origins)
    contrast = dist[:3].min(axis=0) - dist[3:].min(axis=0)
    return np.array_split(np.argsort(contrast, kind="stable"), 2)


def restrict(model, corners):
    """Discard cross-bank comparisons, even from the opening forecast."""
    keep = np.isin(model.edges, corners).all(axis=1)
    slope = model.slope[keep][:, corners]
    index = np.empty(model.slope.shape[1], dtype=int)
    index[corners] = np.arange(len(corners))
    return Response(index[model.edges[keep]], slope, model.pin, model.gain), keep


def unit(rows):
    norms = np.linalg.norm(rows, axis=1, keepdims=True)
    return np.divide(rows, norms, out=np.zeros_like(rows), where=norms > 0)


def read(model, rate, close, pin, targets, source):
    """Look up a starting snapshot by opaque row ID. No end address or sign."""
    similarities = np.empty((len(targets), SPAN))
    targets = unit(targets)
    for k in range(SPAN):
        rate, close, pin = model.advance(rate, close, pin)
        similarities[:, k] = np.einsum("ij,ij->i", unit(rate.T)[source], targets)
    return similarities.argmax(axis=1) + 1


def estimate(model, corners, tape, pairs):
    """One prediction per distinct endpoint pair. Reuse an opening for many ends."""
    bank, keep = restrict(model, corners)
    starts, source = np.unique(pairs[:, 0], return_inverse=True)
    out = np.empty(len(pairs), dtype=int)
    edges = np.flatnonzero(keep)
    for first in range(0, len(starts), 64):
        begin = starts[first:first+64]
        take = (source >= first) & (source < first + len(begin))
        end = pairs[take, 1]
        rate = tape["rate"][np.ix_(begin, corners, [1, 2])]
        out[take] = read(
            bank, rate[:, :, 0].T, tape["close"][np.ix_(begin, edges)].T,
            rate[:, :, 1].T, tape["rate"][end[:, None], corners, 1], source[take]-first)
    return out


def sign_scores(labels, home, signs, angle):
    """Compare frozen sign forecasts with even an in-sample constant per home."""
    if not len(home) or angle is None:
        return None
    expected = np.cos(labels * angle + (home % 2) * np.pi / 2)
    probability = (1 + 0.99 * expected) / 2
    hit = np.where(signs == 1, probability, 1 - probability)
    pos = np.bincount(home, weights=(signs == 1))
    count = np.bincount(home)
    use = count > 0
    pos, count = pos[use], count[use]
    base = np.sum(xlogy(pos, pos / count) + xlogy(count-pos, 1-pos / count))
    return dict(brier=float(np.mean((1-hit)**2)),
                log_over_constant=float(np.log(hit).sum() - base))


def compare(faces, model, tape, hands, calibration):
    start, stop, home = intervals(hands)
    eligible = (stop - start <= SPAN) & (stop - start > 1)
    pairs, copies = np.unique(np.column_stack((start[eligible], stop[eligible])),
                              axis=0, return_inverse=True)
    copies = copies.reshape(-1)
    gap = stop[eligible] - start[eligible]
    location = home[eligible]
    signs = hands[stop[eligible], location]
    output = dict(intervals=len(home), adjacent=int(np.sum(stop-start == 1)),
                  longer=int(np.sum(stop-start > SPAN)), scored=len(gap),
                  pairs=len(pairs), banks=[])
    if not len(gap):
        return output
    output["by_gap"] = np.bincount(gap, minlength=SPAN+1)[2:].tolist()
    angle = calibration["angle"]
    output["counted"] = sign_scores(gap, location, signs, angle)
    guesses = []
    for corners in divide(faces, model):
        estimate_by_pair = estimate(model, corners, tape, pairs)
        guess = estimate_by_pair[copies]
        guesses.append(guess)
        output["banks"].append(dict(
            corners=len(corners), exact=int(np.sum(guess == gap)),
            exact_pairs=int(np.sum(estimate_by_pair == pairs[:, 1] - pairs[:, 0])),
            exact_by_gap=np.bincount(gap[guess == gap], minlength=SPAN+1)[2:].tolist(),
            signs=sign_scores(guess, location, signs, angle)))
    output["agree"] = int(np.sum(guesses[0] == guesses[1]))
    output["both_exact"] = int(np.sum((guesses[0] == gap) & (guesses[1] == gap)))
    return output
