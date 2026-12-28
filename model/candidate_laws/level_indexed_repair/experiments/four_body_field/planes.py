"""Two exact plane fits of every three- and four-unit exposure, with station clocks."""

import gzip
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path

if __package__:
    from . import metric
else:
    import metric

HERE = Path(__file__).parent
PINS = {
    "records": "0334b1d9c084c82815707bb8c6f3063c5e95cb2cae095f694ea8d8e8853d60f0",
    "triple-records": "12f1cb17804d2c2ef369f23fb1830da41b2ecf5e4b375afa9dd75c9803dbfd28",
    "plane-null": "db44695ac537c6809685b613f58dc924f639612dd3b4d4bdb102e3699392be6d",
}


def read(name):
    raw = (HERE / (name + ".json.gz")).read_bytes()
    assert sha256(raw).hexdigest() == PINS[name]
    return json.loads(gzip.decompress(raw))


def verify(arm, chart):
    seed, grants, points = chart
    assert (seed, grants) == (arm["seed"], arm["plan"])
    parents, tracks, _ = metric.read(arm)
    keys = sorted(parents)
    assert all(len(p) == 3 and all(type(q) is int for q in p) for p in points)
    pos = dict(zip(keys, points, strict=True))
    # Transitive closure by bit sets in the proposed time ordering. Verify all
    # input edges increase strictly before using that order for the recursion.
    index = {e: 1 << k for k, e in enumerate(keys)}
    past = {}
    for e in sorted(keys, key=lambda x: pos[x][0]):
        past[e] = 0
        for p in parents[e]:
            assert pos[p][0] < pos[e][0]
            past[e] |= past[p] | index[p]

    links = ordered = separate = 0
    minimum = None
    for a, b in combinations(keys, 2):
        t, x, y = (u - v for u, v in zip(pos[a], pos[b]))
        d = t * t - x * x - y * y
        # The second chart changes the time scale relative to both distances.
        other = 251**2 * t * t - 250**2 * (x * x + y * y)
        if past[b] & index[a] or past[a] & index[b]:
            assert other > 0
            ordered += 1
            if a[:3] == b[:3]:
                assert a[3] == 0 and b[3] == 1
                assert d == 0, "internal payment is not null"
                links += 1
            else:
                assert d > 4
        else:
            assert d < 0 and other < 0
            separate += 1
        minimum = min(minimum, abs(other)) if minimum is not None else abs(other)
    assert links == sum(k[3] for k in keys)

    # Reuse the full timelike verifier for the second fit. For the first, the
    # squared margin >4 also lets any chosen station double its proper period.
    for track in tracks.values():
        marks = metric.relative_times(track)
        for a, b in zip(track, track[1:]):
            assert 0 < 2 * (marks[b] - marks[a]) <= 2
            assert metric.interval(pos[a], pos[b]) > 4
    result = metric.check(
        arm,
        dict(
            seed=seed,
            plan=grants,
            dimension=2,
            events=keys,
            integerCoordinates=[[251 * t, 250 * x, 250 * y] for t, x, y in points],
            properPairs=ordered,
            incomparable=separate,
            minimumSignedIntervalSquared=minimum,
        ),
    )
    assert result["workingPayments"] == links
    return (len(keys), ordered, separate, links, result["wholeClockTicks"])


def replay():
    arms = read("records") + read("triple-records")
    charts = read("plane-null")
    assert len(arms) == len(charts) == 6
    rows = [verify(arm, chart) for arm, chart in zip(arms, charts, strict=True)]
    return tuple(map(sum, zip(*rows)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("events, ordered, incomparable, internal payments, full ticks", replay())
