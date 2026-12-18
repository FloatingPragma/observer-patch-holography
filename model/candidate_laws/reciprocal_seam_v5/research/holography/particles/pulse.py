"""Infer a charge difference and spectator exchange from five centre frequencies."""

import json
from math import sqrt
import sys

import numpy as np

from . import detectors, exchange as ex, forecast
from ....base.electric import CHARGE_THIRDS, LOADS

CONTRASTS = (1, 3, 4)
# Per contrast: five coordinates, two projectors, four doubled-sector
# functionals and one held return. Plus six paired controls and two
# unperturbed contrast tests per opening.
BUDGET = detectors.COUNT*(12*len(CONTRASTS)+8)
SIZE = np.full(5, detectors.N_TEST)
I, T, U, V, C, D = np.eye(6)
W = I-ex.SIGN-ex.SYMMETRIC
PROBES = np.stack((T, U, V, C, D, ex.SIGN, ex.SYMMETRIC, W,
                   T-ex.SYMMETRIC+ex.SIGN, (U-V)/sqrt(3), 2*D/sqrt(3)))


def design(q):
    plain = ex.reader(q, ex.TEST)
    pulse = ex.reader(q, ex.TEST, offset=.001)
    return np.vstack((plain, pulse[1:])), pulse[:1]


def recover(q, five):
    """Estimate moments and predict a shifted stop from rates alone."""
    rows, target = design(q)
    values, widths = forecast.decode(rows, five, SIZE, PROBES, comparisons=BUDGET)
    predicted, error = forecast.decode(rows, five, SIZE, target, fresh=True, comparisons=BUDGET)
    return values, widths, predicted[:, 0], float(error[0])


def compatible(values, widths):
    """Necessary tests with simultaneous radii. False excludes, True leaves a tie."""
    moment = np.all(abs(values[:, :5]) <= 1+widths[:5], axis=1)
    p = values[:, 5:8]
    probability = np.all((p >= -widths[5:8]) & (p <= 1+widths[5:8]), axis=1)
    shortest = np.maximum(0, abs(values[:, 8:])-widths[8:])
    sphere = np.linalg.norm(shortest, axis=1) <= p[:, 2]+widths[7]
    return moment & probability & sphere


def sharp(values, widths):
    """Test sharp equality patterns only after the unrestricted inversion."""
    diff = abs(values[:, None, :5]-ex.STRATA[:, 1:])
    return np.all(diff <= widths[:5], axis=2)


def blind(five, withheld):
    """Neither charge nor a colour pattern enters the candidate set."""
    arms = [recover(q, five) for q in CONTRASTS]
    physical = np.column_stack([compatible(v, r) for v, r, _, _ in arms])
    matches = np.column_stack([abs(withheld-y) <= dy for _, _, y, dy in arms])
    return arms, physical, physical & matches


def ordinary(rates, shots=detectors.N_TEST, comparisons=BUDGET):
    """Uniform separation for load-one backgrounds, even with coherent colours."""
    x = rates @ np.array([-1, 2, -3])
    y = rates[:, 2]
    dx, dy = forecast.radius(np.array([14, 1])/shots, comparisons)
    dx += 36*forecast.NUMERIC
    dy += 6*forecast.NUMERIC
    # Sufficient, with a no-decision region. The physical ranges are certified
    # on the regular representation, or the trivial one for contrast three.
    q = np.zeros(len(y), dtype=int)
    q[y-dy > .52] = 3
    q[(y+dy < .52) & (x-dx > .483)] = 1
    q[(y+dy < .52) & (x+dx < .483)] = 4
    return q


def centre_charges(arms, final):
    """Return all signed central charges surviving the load-one alphabet."""
    stocks = [q for q, load in zip(CHARGE_THIRDS, LOADS, strict=True) if load == 1]
    allowed = {q: np.zeros(len(final), dtype=bool) for q in set(stocks)}
    for j, q in enumerate(CONTRASTS):
        values, radii, _, _ = arms[j]
        symmetric_possible = values[:, 6]+radii[6] >= 1
        for centre, take in allowed.items():
            for bg in allowed:
                if abs(centre-bg) == q:
                    # Three identical one-letter spectators force S+ = 1.
                    take |= final[:, j] & ((stocks.count(bg) > 1) | symmetric_possible)
    return allowed


def assess(records):
    five = np.column_stack((records.held, records.local[:, 1:]))
    arms, initial, final = blind(five, records.local[:, 0])
    unshifted = ordinary(records.held)
    charges = centre_charges(arms, final)
    multiplicity = sum(v.astype(int) for v in charges.values())
    # Unmask for scoring. Never choose between ties by the known contrast.
    truth = abs(records.charges[:, 0]-records.charges[:, 1])
    controls = forecast.radius(2/detectors.N_TEST, BUDGET)+2*forecast.NUMERIC
    if len(truth) > detectors.COUNT or not np.isin(truth, CONTRASTS).all():
        raise ValueError("Check count and contrast alphabet")
    result = {}
    for j, q in enumerate(CONTRASTS):
        take = truth == q
        v, r, y, dy = arms[j]
        ratio = abs(records.local[take, 0]-y[take])/dy
        resolved = take & final[:, j] & (final.sum(axis=1) == 1)
        patterns = sharp(v[resolved], r)
        ambiguous = patterns.sum(axis=1) != 1
        counts = patterns[~ambiguous].sum(axis=0)
        first = forecast.group_ids(q, records.early[resolved])
        sign = v[resolved, 5]
        result[q] = dict(
            n=int(sum(take)), excluded=int(sum(take & ~final[:, j])),
            unique_before=int(sum(take & initial[:, j] & (initial.sum(axis=1) == 1))),
            unique=int(sum(resolved)), held_failures=int(sum(ratio > 1)),
            held_radius=dy, max_ratio=float(ratio.max()),
            sign_radius=float(r[5]), symmetric_radius=float(r[6]),
            alternating=int(sum(sign > r[5])),
            nonsymmetric=int(sum(v[resolved, 6]+r[6] < 1)),
            sharp=counts.tolist(), sharp_unresolved=int(sum(ambiguous)),
            first_disagrees=int(sum(~ambiguous & (patterns.argmax(axis=1) != first))),
        )
    return dict(
        by_contrast=result,
        centres={q: dict(unique=int(sum(mask & (multiplicity == 1))),
                         excluded=int(sum(~mask & (records.charges[:, 0] == q))),
                         total=int(sum(records.charges[:, 0] == q)))
                 for q, mask in sorted(charges.items())},
        signed_ties=int(sum(multiplicity > 1)),
        surviving=np.bincount(final.sum(axis=1), minlength=4).tolist(),
        ordinary_unresolved=int(sum(unshifted == 0)),
        ordinary_wrong=int(sum((unshifted != 0) & (unshifted != truth))),
        common_misses=int(np.count_nonzero(abs(records.held-records.common) > controls)),
        local_differences=int(np.count_nonzero(abs(records.held-records.local) > controls)),
        control_radius=float(controls),
    )


if __name__ == "__main__":
    print(json.dumps(assess(detectors.read(sys.argv[1])), indent=2))
