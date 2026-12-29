"""Infer contacts without coordinates, receipt addresses or local time stamps."""
from itertools import combinations

import numpy as np


def left_inverse(signs):
    """Use floats to propose a certificate. Only bounded integer checks admit it."""
    m, width = signs.shape
    if not (0 < width <= m <= 1024 and width % 3 == 0
            and np.all((signs == 1) | (signs == -1))):
        raise ValueError("Invalid source panel")
    inverse = np.linalg.pinv(signs)
    scale = 2**20
    if not np.all(abs(inverse) < 1024):
        raise ValueError("No rank certificate from unstable proposal")
    test = np.rint(scale*inverse).astype(np.int64) @ signs.astype(np.int64)
    # Entries <= 2^40 and absolute row sums <= 2^50. Strict row dominance
    # proves nonsingularity of the square product over the reals.
    if not np.all(2*abs(np.diag(test)) > abs(test).sum(1)):
        raise ValueError("No rank certificate")
    return inverse


def _bins(signs, inverse, arrivals):
    m, width = signs.shape
    if arrivals.ndim != 3 or arrivals.shape[0] != m or arrivals.shape[2] != 2:
        raise ValueError("Each detector supplies two sums per bin")
    y = arrivals.reshape(m, -1)
    weights = np.rint(inverse @ y)
    if not np.all((weights == 0) | (weights == 1)):
        raise ValueError("No binary route")
    bins = weights.astype(np.int64)
    if not np.array_equal(signs.astype(np.int64) @ bins, y):
        raise ValueError("Sum mismatch")
    bins = bins.reshape(width, -1, 2)
    if not np.all(bins.sum(1) == 1):
        raise ValueError("Each sign must appear once in each channel")
    own, received = bins.argmax(1).T
    if not np.all(own.reshape(-1, 3) == own[::3, None]):
        raise ValueError("Split author")
    return own[::3], received


def decode(signs, listeners):
    """Each listener supplies the same anonymous bin labels across releases."""
    inverse = left_inverse(signs)
    strings, copies = [], []
    for sums in listeners:
        author, terminal = _bins(signs, inverse, sums)
        strings.append(author)
        copies.append(terminal)
        holders = {key: i for i, key in enumerate(zip(*strings))}
        if len(holders) != len(author):
            continue
        try:
            peers = [holders[key] for key in zip(*copies)]
        except KeyError as exc:
            raise ValueError("Unknown receipt bin") from exc
        chart = [peers[k:k+3] for k in range(0, len(peers), 3)]
        for h, row in enumerate(chart):
            if len(set(row)) != 3 or h in row or any(h not in chart[j] for j in row):
                raise ValueError("Inconsistent reciprocal contacts")
        return chart, len(strings)
    raise ValueError("Listeners leave tied addresses")


def first_arrivals(chart):
    """Advance the copy rule until saturation, with no supplied release order."""
    result = []
    for home in range(len(chart)):
        reached, front, log = set(), {home}, []
        while front:
            log.append(sorted(front))
            reached.update(front)
            front = {peer for h in front for peer in chart[h]} - reached
        if len(reached) != len(chart):
            raise ValueError("Disconnected map")
        result.append(log)
    return result


def resolution(logs, upper):
    """Minimum for separating names by authored bins only."""
    n = len(logs)
    masks = []
    for log in logs:
        bins = {h: t for t, group in enumerate(log) for h in group}
        masks.append(sum(1 << k for k, (a, b) in enumerate(combinations(range(n), 2))
                         if bins[a] == bins[b]))
    tested = []
    for width in range(1, upper+1):
        winners, witness = 0, None
        for panel in combinations(range(n), width):
            ties = masks[panel[0]]
            for h in panel[1:]:
                ties &= masks[h]
            if not ties:
                winners += 1
                if witness is None:
                    witness = list(panel)
        tested.append(winners)
        if winners:
            return dict(example=witness, separating_panels=tested)
    raise ValueError("No separating panel")
