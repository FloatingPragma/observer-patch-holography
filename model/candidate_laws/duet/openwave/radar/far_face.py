"""Two passive reserve reports two contacts away from a settled sector.

Use a scalar interval recursion for every possible history of the unobserved
hands. The detector uses only incoming prices on the indicated face.
"""

from functools import lru_cache
from itertools import combinations_with_replacement
import json
import numpy as np
from flint import arb, ctx

from . import settled_words, timed_pair

SCALE = 100_000_000
FACES = {2: (9, 8, 13), 3: (8, 6, 12), 4: (7, 2, 12)}
HIDDEN = tuple(FACES)
SAMPLES = 1_300_000
SINGLE_PRICE = 660_000_000


def slots():
    for pivot, (site, f, receiver) in FACES.items():
        view = settled_words.FACES[f]
        assert site in view and receiver in view
        assert (
            sum(
                w
                for op, w in timed_pair.SLOTS.items()
                if op.kind == "face" and op.index == f
            )
            == 25
        )
        assert all(
            not (
                receiver in (homes := timed_pair.GRAPH.actors(op))
                and set(homes).intersection(HIDDEN)
            )
            for op in timed_pair.SLOTS
        )
        assert any(set(e) == {pivot, site} for e in timed_pair.GRAPH.mesh.pair)
    pairs = []
    for op, w in timed_pair.SLOTS.items():
        if op.kind == "reserve":
            assert w == 2
            a, b = timed_pair.GRAPH.actors(op)
            pairs.append((b, a) if op.choice else (a, b))
    assert len(set(pairs)) == len(pairs) == 60
    return pairs


@lru_cache(None)
def chain():
    points = list(combinations_with_replacement(range(20), 4))
    assert len(points) == 8855
    index = {p: i for i, p in enumerate(points)}
    n = np.array([np.bincount(p, minlength=20) for p in points])
    edges = []
    for a, b in slots():
        for i in np.flatnonzero(n[:, a]):
            t = list(points[i])
            t.remove(a)
            edges.append((i, index[tuple(sorted(t + [b]))], a, b))
    s, y, a, b = np.array(edges, dtype=np.int64).T
    assert len(s) == 92400 and np.bincount(s).max() == 12
    return n, s, y, a, b


def weights(target, triplet):
    n, s, _, a, b = chain()
    prices = 12 + n[s, a] + n[s, b]
    with ctx.workprec(128):
        gamma = (3 + arb(5).sqrt()) / 2
        low = [gamma] * 20
        high = low.copy()
        for i in HIDDEN:
            if i != target or triplet:
                low[i] = arb(0)
        if triplet:
            high[target] = arb(1)
        table = np.zeros((2, 20, 20, 17), np.int64)
        for i, j in slots():
            for p in range(13, 17):
                for k, score in enumerate((low, high)):
                    x = 2 * SCALE * ((score[i] + score[j] - arb(p) / 2) / 16).exp()
                    bound = round(float(x)) + (1 if k else -1)
                    assert 0 < bound <= 2 * SCALE
                    assert x < bound if k else x > bound
                    table[k, i, j, p] = bound
    return table[:, a, b, prices]


def envelopes(target, triplet, event):
    """Iterate outward-rounded sub- and supersolutions on a 49-slot scale."""
    n, s, y, *_ = chain()
    low, high = weights(target, triplet)
    assert 0 < low.min() and np.all(low <= high) and high.max() <= 2 * SCALE
    assert 73 * SCALE**2 < np.iinfo(np.int64).max
    levels = []
    for upper in (False, True):
        u = np.full(len(n), SCALE * int(upper), dtype=np.int64)
        for _ in range(32):
            diff = u[y] - u[s]
            rates = (
                np.where(diff > 0, high, low)
                if upper
                else np.where(diff > 0, low, high)
            )
            total = (25 * event + 24 * u) * SCALE
            np.add.at(total, s, diff * rates)
            div = 49 * SCALE
            u = (total + (div - 1 if upper else 0)) // div
            assert u.min() >= 0 and u.max() <= SCALE
        levels.append(u)
    return np.stack(levels)


def detector(target):
    site, face, receiver = FACES[target]
    view = settled_words.FACES[face]
    n = chain()[0]
    first = n[:, site] == 1
    known = first & (n[:, view].sum(1) == 4)
    assert first.sum() == 1330 and known.sum() == 20
    reward = SCALE * (n[:, site] == 0)
    bounds = np.array([envelopes(target, t, reward) for t in (False, True)])
    adjusted = reward + (3 * SCALE // 10) * (n[:, site] > 1)
    other = np.array([envelopes(target, t, adjusted) for t in (False, True)])
    low = int(other[0, 0, first].min())
    high = int(other[1, 1, first].max())
    # Only the price at 'site' is used. Extra T marks in the exterior
    # can change both influx and outflow. Count an increase at 3/10.
    assert low > 16_830_000 and high < 16_814_000
    assert np.all(bounds[:, 0] <= bounds[:, 1])
    gaps = bounds[0, 0] - bounds[1, 1]
    assert np.min(gaps[first]) > 180_000
    assert np.min(gaps[known]) > 360_000
    intervals = bounds[:, :, first].sum(axis=2)
    den = int(SCALE * first.sum())
    assert intervals[0, 0] * 1000 > 165 * den and intervals[1, 1] * 1000 < 162 * den
    thresholds = {
        "".join(str(e) for e in n[i, view]): int(bounds[0, 0, i] + bounds[1, 1, i])
        for i in np.flatnonzero(known)
    }
    return dict(
        receiver=receiver,
        face=face,
        site=site,
        stationary=(intervals / den).tolist(),
        weighted=[low / SCALE, high / SCALE],
        min_gap=float(gaps[known].min() / SCALE),
        twice_threshold=thresholds,
    )


def receipt():
    """Extract projected prices from the archived comparisons, not late time forecasts."""
    from hashlib import sha256
    import gzip
    from . import order_clock

    body = gzip.decompress(order_clock.ARCHIVE.read_bytes())
    assert sha256(body).hexdigest() == order_clock.DIGEST
    cases = json.loads(body)
    sim = timed_pair.GRAPH
    results = {}
    for target, (site, face, home) in FACES.items():
        marks = settled_words.FACES[face]
        summary = []
        for rows in cases:
            stock = [0] * 20
            stock[3] = stock[4] = 1
            views = []
            full = 0
            start = next(
                j
                for j, r in enumerate(rows)
                if order_clock.flight.OUT[r[4]] == "strict"
            )
            for k, i, c, _, out in rows[start + 1 :]:
                op = order_clock.law.Opportunity(order_clock.flight.KINDS[k], i, c)
                pair = sim.actors(op)
                if op.kind == "face" and i == face:
                    views.append((stock[site], sum(stock[h] for h in marks)))
                action = order_clock.flight.OUT[out]
                if action == "released":
                    assert sum(stock) == 2 and i == 0
                    stock[pair[c]] += 2
                if action == "transferred":
                    a, b = pair[c], pair[1 - c]
                    assert stock[a] > 0
                    full += int(a == home and stock[a] == 4)
                    stock[a] -= 1
                    stock[b] += 1
            armed = False
            used = eligible = miss = 0
            for (value, total), (following, _) in zip(views, views[1:]):
                armed |= total >= 3
                if value == 1:
                    eligible += 1
                    used += int(armed)
                    miss += int(following == 0)
            summary.append([len(views), eligible, miss, used, full])
        results[str(target)] = np.sum(summary, axis=0).tolist()
    return results


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    result = {str(i): detector(i) for i in FACES}
    with ctx.workprec(128):
        error = (-arb(SAMPLES) * arb(".0036") ** 2 / 2).exp()
        assert error < 1 / arb(4096)
        assert 13 * error < arb(".01")
        assert (1 - arb(".306") * (1 - error)) ** 13 < arb(".01")
        blind = (-2 * arb(SINGLE_PRICE) * arb(".00008") ** 2).exp()
        assert blind < 1 / arb(4096)
    return dict(
        archive=receipt(),
        sites=result,
        samples=SAMPLES,
        error=float(error),
        single_price_error=float(blind),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
