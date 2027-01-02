"""Cross-check the tree clock on archived single-payment chains at Level 202."""
from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PATHS = HERE.parents[1] / "openRSI" / "thermal" / "shells" / "common_rates.json.gz"
DIGEST = "99582fef992a6241b6d5c72c98fa06553a8a6425bdb2e6c18f8ad950359ff012"


def residuals(p):
    """Cumulative 2G - L at each station. Position zero is a grant."""
    prev = {}
    m = [None]
    for j in range(1, len(p)):
        u = p[j]
        if u not in prev:
            m.append(0)
        else:
            i = prev[u]
            interior = Counter(p[i+1:j])
            assert u not in interior
            gaps = 1 + sum(n-1 for n in interior.values())
            assert gaps == j-i-len(interior)
            m.append(m[i] + 2*gaps - (j-i))
        prev[u] = j
    return m


def pair_fits(p, m):
    # At t=1 with one common unit, translate A with respect to B.
    a = [i for i in range(1, len(p)) if p[i] == 5170]
    b = [i for i in range(1, len(p)) if p[i] == 4720]
    assert len(a) >= 2 and len(b) >= 2
    lo = [j+m[j]-i-m[i] for i in a for j in b if i > j]
    hi = [j+m[j]-i-m[i] for i in a for j in b if i < j]
    return not lo or not hi or max(lo) < min(hi)


def verify_origins(p, m, scale, sign):
    """Exhibit weakly ordered dates at one endpoint, entirely in integers."""
    offset = dict.fromkeys(p[1:], 0)
    for i in range(1, len(p)-1):
        a, b = p[i:i+2]
        step = scale + sign*(m[i+1]-m[i])
        offset[b] = max(offset[b], offset[a]-step)
    dates = [scale*i + sign*m[i] + offset[p[i]] for i in range(1, len(p))]
    assert all(x <= y for x, y in zip(dates, dates[1:]))


def limits(p, m):
    # Opposite contacts require a strictly positive sum, independent of origins.
    def delta(i, j):
        assert p[i:i+2] == p[j:j+2][::-1]
        return m[i+1]-m[i] + m[j+1]-m[j]

    assert p[340:342] == [450, 521] and delta(340, 5) == -94
    assert p[341:343] == [521, 596] and delta(341, 4) == 98


def ratios(p, m):
    a, b = [1, 29, 47, 59], [2, 46, 54, 60]
    for u, ids in ((4947, a), (4726, b)):
        assert [i for i in range(1, len(p)) if p[i] == u][:4] == ids
    assert a[0] < b[0] < b[1] < a[2] < a[3] < b[3]

    def closed(i, j):
        edges = Counter(zip(p[i:j], p[i+1:j+1]))
        assert all(edges[v, u] == n for (u, v), n in edges.items())
        return j-i, m[j]-m[i]

    assert closed(1, 47) == (46, -16)
    assert closed(47, 59) == (12, 0)
    assert closed(2, 46) == (44, 4)
    assert closed(46, 60) == (14, -8)
    assert Q(46, 12) > Q(44, 14)
    assert Q(46-16, 12) < Q(44+4, 14-8)
    # At fixed reciprocal cost a single directed bias can change the split.
    assert sum((u, v) == (4947, 4726) for u, v in zip(p[1:29], p[2:30])) == 1
    assert 4947 not in p[2:29]


def owned(p):
    """Count first receipts once per station on the whole release."""
    seen = set()
    twice = [0]
    for i, u in enumerate(p[1:], 1):
        fresh = u not in seen
        seen.add(u)
        twice.append(2*(i-len(seen)))
        assert twice[i]-twice[i-1] == (0 if fresh else 2)
    if p[0] == 5172:
        spans = [(1, 47), (47, 59), (2, 46), (46, 60)]
        assert [twice[j]-twice[i] for i, j in spans] == [52, 14, 50, 18]
    return len(seen), len(p)-1-len(seen)


def check():
    raw = decompress(PATHS.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    paths = json.loads(raw)
    assert len(paths) == len({p[0] for p in paths}) == 520
    assert sum(map(len, paths)) == 229132
    assert tuple(map(sum, zip(*(owned(p) for p in paths)))) == (96427, 132185)
    for p in paths:
        m = residuals(p)
        assert pair_fits(p, m)
        # At t=1 every release contains at least one failing pair.
        cheapest = {}
        for i in range(1, len(p)-1):
            edge = p[i], p[i+1]
            step = 1 + m[i+1] - m[i]
            cheapest[edge] = min(cheapest.get(edge, step), step)
        assert any(cost + cheapest[v, u] <= 0 for (u, v), cost in cheapest.items()
                   if (v, u) in cheapest)
        verify_origins(p, m, 47, 1)
        verify_origins(p, m, 49, -1)
        if p[0] == 450:
            limits(p, m)
        if p[0] == 5172:
            ratios(p, m)
    assert {450, 5172} <= {p[0] for p in paths}
    return len(paths), Q(-1, 49), Q(1, 47)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Releases and open limits for the common gain model", check())
