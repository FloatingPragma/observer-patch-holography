"""Predict a later vacancy reading using only earlier returns on five preparations."""

from math import ceil, log, sqrt

import numpy as np


TICKS = (256, 512, 1024, 1536, 2048, 3072, 4096, 6144, 8192)
ERROR = .002
LOCAL_ERROR = .001


def rms(z):
    return np.linalg.norm(z)/sqrt(len(z))


def disk(z):
    return z/np.maximum(1., abs(z))


def lower(early, radius, *, spread=0., targets=(2, 3)):
    """Score the observed means, or enclose every possible such score in a forecast."""
    if (early.shape != (5,) or not np.isfinite(early).all() or not 0 <= radius < 1
            or not targets or len(set(targets)) != len(targets)
            or any(t not in range(5) for t in targets)):
        raise ValueError("Invalid comparison")
    spread = np.broadcast_to(spread, early.shape)
    if not np.all(np.isfinite(spread) & (spread >= 0)):
        raise ValueError("Invalid forecast uncertainty")
    # Unit disk projection can only improve agreement with a contraction.
    g = disk(early)
    gap = rms(1-abs(g)**2+4*radius+2*spread)+2*rms(spread)
    amplitudes = np.fft.ifft(g**2)
    return float(max(0., np.linalg.norm(amplitudes[list(targets)])-gap-1e-12)**2)


def book(means, *, error=ERROR):
    """Select the strongest promise without seeing any localized launch outcomes."""
    if set(means) != set(TICKS) or not 0 < error < .1:
        raise ValueError("Incomplete clock grid")
    scores = {}
    for tick in TICKS:
        row = np.asarray(means[tick])
        if (row.shape != (5, 2) or not np.isrealobj(row)
                or not (abs(row) <= 1).all()):
            raise ValueError("Need five pairs of signed means")
        scores[tick] = lower(row[:, 0]+1j*row[:, 1], sqrt(2)*error)
    choice = max(scores, key=scores.get)
    return {"read_at": 2*choice, "lower": scores[choice]}


def individual(early, *, spread=0., error=LOCAL_ERROR):
    """Five localized lower bounds from the measured 5 by 5 compression."""
    if (early.shape != (5, 5) or not np.isfinite(early).all()
            or not np.isfinite(spread) or spread < 0 or not 0 < error < .1):
        raise ValueError("Invalid localized comparison")
    # spread bounds forecast to empirical matrix. The observer uses zero.
    radius = 5*sqrt(2)*error
    largest, *_, smallest = np.linalg.svd(early, compute_uv=False)
    if largest > 1+radius+spread+1e-10:
        raise ValueError("The reported compression excludes a contraction")
    defect = 1-min(1., max(0., smallest-radius-spread))**2
    gap = defect+(2+radius)*radius+(2+2*radius+spread)*spread
    far = (np.subtract.outer(np.arange(5), np.arange(5)) % 5)
    norm = np.linalg.norm((early @ early)*np.isin(far, [2, 3]), axis=0)
    return np.maximum(0., norm-gap-1e-12)**2


def book_each(means, *, error=LOCAL_ERROR):
    """Fix one appointment for all five starts by the weakest guarantee."""
    if set(means) != set(TICKS):
        raise ValueError("Incomplete clock grid")
    scores = {}
    for tick in TICKS:
        row = np.asarray(means[tick])
        if (row.shape != (5, 5, 2) or not np.isrealobj(row)
                or not (abs(row) <= 1).all()):
            raise ValueError("Need twenty-five pairs of signed means")
        scores[tick] = individual(row[:, :, 0]+1j*row[:, :, 1], error=error)
    choice = max(scores, key=lambda tick: min(scores[tick]))
    return {"read_at": 2*choice, "lower": scores[choice].tolist()}


def census(records, charge, *, spread=True):
    """Count arrivals, including failed checks and wrong occupation patterns."""
    if charge not in (0, 3):
        raise ValueError("Unknown signed coupling")
    expected = np.full(5, 8*charge % 13) if spread else np.array([0, charge, 0, 0, 0])
    stats = dict(failed=0, multiple=0, origin=0, adjacent=0, far=0)
    for start, record in records:
        if start not in range(5):
            raise ValueError("Unknown launch")
        if record is None:
            stats["failed"] += 1
            continue
        occupation, outward, outgoing, copies = map(np.asarray, record)
        if any(a.shape != (5,) or a.dtype.kind != "i"
               for a in (occupation, outward, outgoing, copies)):
            raise ValueError("Incomplete signed reports")
        if (any(np.any((a < 0) | (a >= 13)) for a in (outward, outgoing, copies))
                or not np.array_equal(outward, expected)):
            raise ValueError("Unexpected exterior or invalid residue")
        if np.any((occupation < 0) | (occupation > 2)):
            raise ValueError("Invalid occupation")
        if np.any((outgoing+copies) % 13):
            raise ValueError("Reciprocal link mismatch")
        if (occupation.sum() != 4
                or np.any((np.roll(outgoing, 1)-outgoing-outward-charge*(occupation-1)) % 13)):
            raise ValueError("Gauss or number mismatch")
        empty = np.flatnonzero(occupation == 0)
        if len(empty) != 1:
            stats["multiple"] += 1
            continue
        distance = int(empty[0]-start) % 5
        stats[("origin", "adjacent", "far", "far", "adjacent")[distance]] += 1
    if not sum(stats.values()):
        raise ValueError("No trials")
    return stats


def repetitions(floor, risk=.01, *, each=False):
    """Split the risk between all early trials and a later lower-tail check."""
    if not 0 < floor <= 1 or not 0 < risk < 1:
        raise ValueError("Need a nonzero bound and a risk budget")
    groups, error = (5, LOCAL_ERROR) if each else (1, ERROR)
    count = 10*len(TICKS)*groups
    return {"early_means": count, "per_mean": ceil(2*log(4*count/risk)/error**2),
            "groups": groups, "held_out_per_group": ceil(2*log(2*groups/risk)/floor**2),
            "threshold": floor/2}
