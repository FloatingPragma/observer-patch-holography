"""A randomized first setting and later position on the traveller's ready clock."""

import gzip
from hashlib import sha256
import json
from math import log, sqrt

import numpy as np

from ..calorimeter import flight
from ..frames import forecast, launch
from . import fresh, registration

LIMIT = (3 + sqrt(5)) / 4
HORIZONS = (0, 4, 16, 64)
ARCHIVES = (
    (
        launch.OUT,
        96,
        "3e662e452abf572dac6dc70e327d92c79f240586d53d0a1ed287a11b2da2de09",
    ),
    (
        launch.SECOND,
        48,
        "d39d5d0c0ba30746d5ce0d83288fc4a60de966b1735636b9ec5aef5583555063",
    ),
)


def axes(rows):
    edges = {tuple(forecast.PAIRS[row[1]]) for row in rows if row[0] != 1}
    assert len(edges) == 30
    d, g, *_ = registration.chart(sorted(edges))
    c = sqrt(5) / 3
    near = list(map(int, np.flatnonzero(d[0] == 1)))
    assert near == [1, 4, 6]
    x = {j: (g[j] - c * g[0]) / (1 - c * c) for j in near}
    result = {}
    for j in near:
        left, right = [h for h in near if h != j]
        z = (x[left] - x[right]) / sqrt(3)
        projection = np.column_stack((x[j], z))
        assert np.allclose(projection[[0, j]], [[0, 0], [1, 0]], atol=1e-14)
        assert abs(np.max(np.abs(x[j])) - LIMIT) < 1e-14
        result[j] = projection
    return result


def follow(sign, rows, chart):
    """Walk successive local lists. A move counts at its departing end once."""
    home = elapsed = b = 0
    opportunity = residual = variation = 0.0
    offers = 0
    start = 0
    at = {}
    for row in rows:
        kind, address, setting, mask, status = row[:5]
        homes = (
            sorted(set(forecast.MEMBERS[address]))
            if flight.KINDS[kind] == "face"
            else forecast.PAIRS[address]
        )
        if home not in homes:
            continue
        end = homes.index(home)
        ready = (mask >> end) & 1
        if b:
            elapsed += ready
        outcome = flight.OUT[status]
        stopped = outcome == "strict"
        if stopped:
            assert kind == 0 and mask == 3 and len(row) == 9
        if outcome == "odd":
            assert kind == 0 and mask == 3 and len(row) in (5, 7)
            peer = homes[1 - end]
            move = int(len(row) == 7)
            assert move == int(setting == int((home > peer) != (sign < 0)))
            # Eligibility precedes the setting in probability. Only the first
            # eligible question names the axis. Later settings accumulate noise.
            if not b:
                assert home == elapsed == 0
                projection = chart[peer]
                b = 2 * move - 1
                start = 2 * move
            else:
                delta = float(projection[peer, 0] - projection[home, 0])
                opportunity += b * delta
                residual += b * (2 * move - 1) * delta
                variation += delta**2
                offers += 1
            if move:
                home = peer
        if b and (ready or stopped):
            x, z = projection[home]
            score = 2 * b * x
            assert abs(score - start - opportunity - residual) < 1e-10
            # The last live home supplies the position on cancellation.
            if elapsed in HORIZONS or stopped:
                for k in HORIZONS:
                    if elapsed == k or (stopped and elapsed < k):
                        at[k] = (
                            score,
                            opportunity,
                            residual,
                            variation,
                            offers,
                            2 * b * z,
                            int(stopped),
                            b,
                        )
        if stopped:
            if not b:
                return {k: (0, 0, 0, 0, 0, 0, 1, 0) for k in HORIZONS}
            assert len(at) == len(HORIZONS)
            return at
    raise AssertionError("missing cancellation")


def summary(records):
    n = len(records)
    result = {}
    for k in HORIZONS:
        y, a, r, v, m, z, stopped, b = np.array([entry[k] for entry in records]).T
        variation = float(v.sum())
        result[str(k)] = dict(
            response=float(y.mean()),
            se=float(y.std(ddof=1) / sqrt(n)),
            opportunity=float(a.mean()),
            opportunity_se=float(a.std(ddof=1) / sqrt(n)),
            residual=float(r.mean()),
            residual_scale=sqrt(variation) / n,
            residual_bound=sqrt(
                2 * (n + variation) * (log(3 / 0.05) + 0.5 * log(1 + variation / n))
            )
            / n
            if k
            else 0.0,
            offers=int(m.sum()),
            transverse=float(z.mean()),
            transverse_se=float(z.std(ddof=1) / sqrt(n)),
            cancelled=int(stopped.sum()),
        )
    return dict(
        n=n,
        hoeffding=2 * LIMIT * sqrt(2 * log(6 / 0.05) / n),
        moves=int(sum(b > 0)),
        holds=int(sum(b < 0)),
        horizons=result,
    )


def verify():
    batches = []
    fixed_chart = None
    for path, n, digest in ARCHIVES:
        data = gzip.decompress(path.read_bytes())
        assert sha256(data).hexdigest() == digest
        trials = json.loads(data)
        assert len(trials) == n
        chart = axes(trials[0][1])
        if fixed_chart is None:
            fixed_chart = chart
        else:
            for home, axis in fixed_chart.items():
                assert np.array_equal(chart[home], axis)
        records = []
        for index, (sign, rows, _) in enumerate(trials):
            assert sign == 2 * (index % 2) - 1
            records.append(follow(sign, rows, chart))
        batches.append(records)
    all_records = batches[0] + batches[1]
    pooled = summary(all_records)
    assert (pooled["moves"], pooled["holds"]) == (77, 67)
    assert [s["cancelled"] for s in pooled["horizons"].values()] == [0, 0, 6, 61]
    assert [s["offers"] for s in pooled["horizons"].values()] == [0, 203, 754, 2427]

    # Keep the later releases separate. Retain the original chart and horizons.
    assert fresh.START == len(all_records) == 144 and fresh.N == 192
    data = gzip.decompress(fresh.OUT.read_bytes())
    assert (
        sha256(data).hexdigest()
        == "c6c3bf748497aaf7574605170c58067ab8c1bb11b0af1e2e540f1843bcc725e8"
    )
    trials = json.loads(data)
    assert len(trials) == fresh.N
    new = []
    for index, (sign, rows, _) in enumerate(trials, fresh.START):
        assert sign == 2 * (index % 2) - 1
        new.append(follow(sign, rows, fixed_chart))
    return dict(
        pooled=pooled,
        first=summary(batches[0]),
        second=summary(batches[1]),
        new=summary(new),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
