"""Can the radial phase imprint serve as a momentum on a single mass shell?"""

from hashlib import sha256
import json
from math import cos, log, pi, sqrt
from pathlib import Path

import numpy as np

from ..band_drift.band import ELL, TAGS, cold, develop
from ..band_drift.static import BALANCE
from ..boundary import HEIGHT, KAPPA
from ..sphere import SEED, Survey, Vacuum

HERE = Path(__file__).resolve().parent
COPIES = 2**36
STEP = pi / 12
# Three distinct charges, five probabilities each. Reserve 16 intervals.
ERR = sqrt(log(2 * 16 / 0.01) / (2 * COPIES)) + 1e-10


def forecast(x, y, offset=0.0):
    """Outward bounds from the two positive gains. Units of momentum divide out."""
    low, u = x
    v, w = y
    if not 0 < low <= u < v <= w or not 0 <= offset < 1:
        raise ValueError("Unresolved gains or dial zero")
    first = ((1 - offset) / u, (1 + offset) / low)
    second = ((4 - 2 * offset) / w, (4 + 2 * offset) / v)
    if second[0] <= first[1]:
        raise ValueError("Need separated positive gains and positive slope")
    slo, shi = (second[0] - first[1]) / (w - low), (second[1] - first[0]) / (v - u)
    blo, bhi = first[0] - shi * u, first[1] - slo * low
    if blo <= 0:
        raise ValueError("Rest intercept unresolved")

    def root(s, b, rhs):
        return 2 * rhs / (b + sqrt(b**2 + 4 * rhs * s))

    return dict(
        slope=[slo, shi],
        intercept=[blo, bhi],
        baseline_energy=[blo / (2 * shi), bhi / (2 * slo)],
        third=[
            root(shi, bhi, 9 - 3 * offset) - 1e-10,
            root(slo, blo, 9 + 3 * offset) + 1e-10,
        ],
    )


def read(counts, opposite=None):
    if len(counts) != 4 or any(x < 0 or x > COPIES for x in counts):
        raise ValueError("Expected four odd counters")

    def gain(i):
        m = 3 * (counts[i] - counts[0]) / COPIES
        return [m - 6 * ERR, m + 6 * ERR]

    result = forecast(gain(1), gain(2))
    result.update(first=gain(1), second=gain(2))
    lo, hi = result["third"]
    a, b = gain(3)
    report = dict(forecast=result, held=[a, b], disjoint=(a > hi or b < lo))
    if opposite is not None:
        if not 0 <= opposite <= COPIES:
            raise ValueError("Invalid opposite counter")
        small = min(counts[1], opposite)
        floor = 3 * (small - counts[0]) / COPIES - 6 * ERR
        if floor <= 0:
            raise ValueError("Unresolved opposite gain")
        # Comparing +1 to -1 removes the baseline counter.
        delta = 3 * abs(opposite - counts[1]) / COPIES + 6 * ERR
        offset = delta / floor
        possible = forecast(gain(1), gain(2), offset)
        left, right = possible["third"]
        report.update(
            offset_bound=offset,
            shifted_third=[left, right],
            shifted_disjoint=(b < left or a > right),
        )
    return report


def run():
    raw = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    m = json.loads(raw)
    prior = (HERE.parent / "band_drift/readings.json").read_bytes()
    r = json.loads(prior)
    assert m["release"] == r["release"] == "20261203-electric-seams-v1"
    assert sha256(raw).hexdigest() == r["manifest_sha256"]
    item = next(e for e in m["runs"] if e["seed"] == SEED and e["level"] == 4)
    assert item["archive_sha256"] == r["archive_sha256"]
    packet = next(
        e for e in r["packets"] if e["observer"] == 228 and e["width"] == 5.25
    )
    s = Survey(4)
    pos, y = develop(s)
    psi = cold(pos, 0, 8 * HEIGHT, 5.25)
    assert 21 in s.faces[228] and np.count_nonzero(psi) == 204
    vac = Vacuum(s.full)
    seen = [set() for _ in range(3)]
    edges = []
    for i, j in s.full.seams:
        if not (psi[i] or psi[j]):
            continue
        assert i not in BALANCE and j not in BALANCE
        if y[i] > y[j]:
            i, j = j, i
        direction = 1 + round(2 * (pos[j, 0] - pos[i, 0]))
        h = round((y[j] - y[i]) / ELL)
        assert h == (2 if direction == 1 else 1)
        assert abs(y[j] - y[i] - h * ELL) < 1e-10
        assert not seen[direction].intersection((i, j))
        seen[direction].update((i, j))
        d = vac.kick(i, j)
        edges.append((psi[i], psi[j], h, float(d @ d)))
    assert all(set(np.flatnonzero(psi)) <= group for group in seen)
    rng = np.random.default_rng(122026)
    reverse_rng = np.random.default_rng(122027)
    rows = {}
    for q in sorted({q for _, q, _ in TAGS}):
        # Fresh copies, uniform matching. Trace over the electric record.
        def odd(j):
            return (
                sum(
                    a * a
                    + b * b
                    - 2 * a * b * np.exp(-q * q * u / (4 * KAPPA)) * cos(h * j * STEP)
                    for a, b, h, u in edges
                )
                / 6
            )

        probabilities = [odd(j) for j in range(4)]
        signal = packet["signals"][str(q)]
        assert abs((1.5 - 3 * probabilities[0]) - signal["gain"]) < 1e-8
        counts = [int(rng.binomial(COPIES, p)) for p in probabilities]
        assert max(abs(a / COPIES - p) for a, p in zip(counts, probabilities)) < ERR
        reverse = int(reverse_rng.binomial(COPIES, odd(-1)))
        assert abs(reverse / COPIES - odd(-1)) < ERR
        rows[str(q)] = dict(odd=counts, reverse=reverse, **read(counts, reverse))
    return dict(
        release=m["release"],
        manifest_sha256=sha256(raw).hexdigest(),
        archive_sha256=item["archive_sha256"],
        prior_sha256=sha256(prior).hexdigest(),
        observer=228,
        level=4,
        width=5.25,
        edges=len(edges),
        copies=COPIES,
        step=STEP,
        probability_error=ERR,
        charge_in_thirds=rows,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
