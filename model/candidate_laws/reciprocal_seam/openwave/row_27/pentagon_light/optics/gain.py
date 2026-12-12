"""Local inversion of a static multiplier on every fully enrolled face."""

from hashlib import sha256
from fractions import Fraction as Q

import numpy as np
from scipy.sparse import csr_matrix

from .field import capture, UNIT
from ..atlas import require

STOP = 96


def estimates(s, samples, unit):
    """Use one nonzero contrast per face, independently of the area rule."""
    f = np.arange(samples.shape[1])
    pairs = np.array([(i, j) for i in f for j in s.dual[i]])
    deg = np.array([s.dual.degree(i) for i in f])
    adj = csr_matrix((np.ones(len(pairs), np.int64), pairs.T), shape=(len(f), len(f)))
    h = samples[2:-1]
    grad = deg * h - (adj @ h.T).T
    n = 2 + abs(grad).argmax(axis=0)
    d = grad[n - 2, f]
    a = -9 * (samples[n + 1, f] - 2 * samples[n, f] + samples[n - 1, f]) * np.sign(d)
    b = abs(d)
    require(np.all(b > deg) and np.all(a > 18), "Unidentified coefficient")
    # The two prediction classes are checked only after selecting the readings.
    norm = np.full(len(f), 6) if unit else deg
    require(np.all(abs(norm * a - 6 * b) <= 18 * norm + 6 * deg), "Rejected area rule")
    alternative = deg if unit else np.full(len(f), 6)
    excluded = abs(alternative * a - 6 * b) > 18 * alternative + 6 * deg
    require(np.array_equal(excluded, deg == 5), "Unresolved pentagon gain")
    lower = (a - 18) * norm / (6 * (b + deg))
    upper = (a + 18) * norm / (6 * (b - deg))
    discrepancy = np.maximum(upper - 1, 1 - lower)
    worst = int(np.argmax(discrepancy))
    ppb = int(np.ceil(discrepancy[worst] * 1e9))
    # Avoid floating decisions on the quoted bound. Products use Python integers.
    for x, y, r, k in zip(
        a.tolist(), b.tolist(), norm.tolist(), deg.tolist(), strict=True
    ):
        require(
            (x - 18) * r * 10**9 >= (10**9 - ppb) * 6 * (y + k)
            and (x + 18) * r * 10**9 <= (10**9 + ppb) * 6 * (y - k),
            "Loose quoted bound",
        )

    def witness(i):
        return dict(
            face=i,
            n=int(n[i]),
            numerator=int(a[i]),
            denominator=int(b[i]),
            degree=int(deg[i]),
        )

    return dict(
        faces=len(f),
        first=2,
        last=len(samples) - 1,
        history_sha256=sha256(samples.astype("<i8").tobytes()).hexdigest(),
        unresolved_at_64=int(np.sum(np.max(abs(grad[:62]), axis=0) <= deg)),
        rejected_other_rule=f[excluded].tolist(),
        worst_normalized_ppb=ppb,
        weakest=witness(worst),
        examples=[witness(i) for i in (0, 4, 9, 43, 21, 429, 152)],
    )


def intervention(det, rec, census, ref, traces):
    """On the same wiring, change only the chart's built-in area calibration."""
    altered = np.zeros_like(census)
    engine = type(det.step)(det.ch, area_rule="unit")
    rim = []
    marks = capture(
        det,
        rec["source"],
        rec["pickups"][:1],
        aperture=rim,
        stepper=engine,
        last=STOP,
        census=altered,
    )
    for n in range(1, 8):
        require(
            census[n, rec["receiver"]] == marks[n, 0]
            and rec["side_samples"][n - 1] == rim[n - 1],
            "Changed common front",
        )
    dif = int(marks[8, 0] - ref["sample"]["8"][0])
    require(abs(Q(3 * 17 * UNIT, 9**8) - dif) <= 1, "Isolated return mismatch")
    if traces is not None:
        traces["local"] = dict(native=census.tolist(), unit=altered.tolist())
    return dict(
        native=estimates(det.s, census, False),
        unit=estimates(det.s, altered, True),
        altered_eighth=int(marks[8, 0]),
        altered_sides=rim[-1],
        altered_excess=dif,
    )
