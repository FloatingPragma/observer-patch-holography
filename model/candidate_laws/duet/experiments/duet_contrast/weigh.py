"""Read the amount of stationary work from two disjoint types of question.

Only the bidder and its partners enter. The direction is read after
fitting the two amounts. The source endpoints are given, its bill withheld.
"""

from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from math import exp, fsum, log, log1p, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).parent
RECEIPT = HERE / "work.json"
RESERVED = (2, 9)


@cache
def layout():
    # A separately delivered address book supplies only the layout.
    from model.candidate_laws.duet.openwave.echo.archive import layout as published

    edges, _, addr = published()
    A = np.zeros((20, 20), int)
    for i, j in edges:
        A[i, j] = A[j, i] = 1
    assert np.all(A.sum(axis=1) == 3)
    # Count walks backwards from each instrument to either endpoint.
    numerator = sum(np.linalg.matrix_power(A, k) * 4 ** (4 - k) for k in range(5))
    profile = (numerator[:, 0] + numerator[:, 1]) / 4**5
    assert np.linalg.matrix_rank(numerator) == 20
    assert profile.sum() == 2 * (1 - (3 / 4) ** 5)
    return addr, A, profile


def rate(i, q, scale):
    return exp((3 + sqrt(5) - q - scale * layout()[2][i]) / 32)


def prediction(h, scale, gate):
    friends = list(map(int, np.flatnonzero(layout()[1][h])))
    p = rate(h, 8, scale)
    success = [rate(j, 6, scale) for j in friends]
    if gate:
        success = [1 - v for v in success]
    s = sum(success)
    return dict(
        neighbours=friends, probabilities=[v / s for v in success], ready=p, mean_ticks=82.5 / s
    )


def fit(counter):
    def score(a):
        return fsum(
            n * (log(r) if bit else log1p(-r))
            for (i, q, bit), n in counter.items()
            for r in [rate(i, q, a)]
        )

    def slope(a):
        return fsum(
            n * layout()[2][i] * (-1 if bit else rate(i, q, a) / (1 - rate(i, q, a))) / 32
            for (i, q, bit), n in counter.items()
        )

    def change(left, right, test):
        for _ in range(50):
            mid = (left + right) / 2
            if test(mid):
                left = mid
            else:
                right = mid
        return float((left + right) / 2)

    high = 2.0
    cutoff = score(1) - log(200)
    while score(high) >= cutoff or slope(high) > 0:
        high *= 2
    best = change(0, high, lambda a: slope(a) > 0)
    return dict(
        answers=counter.total(),
        ready=sum(n for (i, q, b), n in counter.items() if b),
        estimate=best,
        lower=0.0 if score(0) >= cutoff else change(0, 1, lambda a: score(a) < cutoff),
        upper=change(1, high, lambda a: score(a) > cutoff),
        log_unit_over_blank=score(1) - score(0),
    )


def trials():
    raw = gzip.decompress((HERE / "releases.gz").read_bytes())
    arms = list(product(range(2), range(2), range(20))) + list(product(range(2), (2, 3), RESERVED))
    return sha256(raw).hexdigest(), zip(arms, json.loads(raw), strict=True)


def collect():
    contacts = layout()[0]
    counters = {name: Counter() for name in ("face", "load")}
    arrivals = {}
    digest, runs = trials()
    free = guided = 0
    for (gate, arm, h), (cut, rows) in runs:
        guided += cut
        free += len(rows) - cut
        ticks = 0
        # The booked release supplies a common start on h's own tape.
        for k, i, j, mask, out, q, q2, *_ in rows[cut:]:
            homes = contacts[k, i, j]
            if h not in homes:
                continue
            ticks += (mask >> homes.index(h)) & 1
            if gate and arm < 2 and h not in RESERVED and k in (0, 1):
                counter = counters[("load", "face")[k]]
                for pos, x in enumerate(homes):
                    counter[x, q[pos], (mask >> pos) & 1] += 1
            if q2 != q:
                assert k == 2 and q[j] == 8 and q2[j] == 7 and homes[j] == h
                arrivals[gate, arm, h] = dict(ticks=ticks, receiver=homes[1 - j])
                break
        assert (gate, arm, h) in arrivals
    fits = {k: fit(v) for k, v in counters.items()}
    forecasts = {}
    for gate, h in product(range(2), RESERVED):
        forecasts[f"{gate}-{h}"] = dict(
            predicted_by_face=prediction(h, fits["face"]["estimate"], gate),
            unit=prediction(h, 1.0, gate),
            blank=prediction(h, 0.0, gate),
            measured=[arrivals[gate, a, h] for a in range(4)],
        )
    return dict(
        raw_sha256=digest,
        guided=guided,
        free=free,
        estimates=fits,
        reserved=forecasts,
        profile=layout()[2].tolist(),
    )


def verify():
    from model.candidate_laws.duet.receipts import same

    rec = collect()
    assert same(rec, json.loads(RECEIPT.read_bytes()))
    return rec


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    if "--write" in sys.argv and not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(collect(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(verify()["estimates"], indent=2))
