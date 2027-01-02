"""Predict every exterior total and four new chains from 50 weights. See PREDICT.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import ceil
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIGEST = "e760b9f96558f24907aa8c58cd373cba8475fef631c895b911a4d9736470c996"


def reduce_profile(mu, links, inner):
    """Recover fractions from outside, then the least nonnegative legal representative."""
    known, left, layers = {}, set(inner), []
    while left:
        layer = {}
        for v in mu.keys() | known.keys():
            missing = left.intersection(links[v])
            if len(missing) != 1:
                continue
            (u,) = missing
            total = mu[v] if v in mu else 3 * known[v]
            frac = (total - sum(known.get(t, 0) for t in links[v])) % 1
            assert layer.setdefault(u, frac) == frac
        assert layer
        layers.append(len(layer))
        known.update(layer)
        left.difference_update(layer)
    assert layers == [23, 28, 24, 20, 17, 13, 8, 7, 5]
    z = known.copy()
    # For a measured positive profile a feasible upper bound exists.
    # Guard against malformed input with a coarse independent iteration cap.
    for _ in range(10000):
        stable = True
        for u in sorted(inner):
            step = ceil(sum(z.get(v, 0) for v in links[u]) / 3 - z[u])
            if step > 0:
                z[u] += step
                stable = False
        if stable:
            break
    assert stable
    q = {}
    for u in inner | mu.keys():
        diff = mu.get(u, 0) + 3 * z.get(u, 0) - sum(z.get(v, 0) for v in links[u])
        assert diff >= 0 and diff == int(diff)
        if diff:
            q[u] = int(diff)
    assert sum(q.values()) == sum(mu.values())
    assert all(0 <= q.get(u, 0) <= 2 for u in inner)
    return q


def route(q, links, hand, inner):
    queue = Counter(q)
    paid = Counter()
    while queue:
        u, n = queue.popitem()
        for _ in range(n):
            v = links[u][(hand[u] + paid[u]) % 3]
            paid[u] += 1
            if v in links:
                queue[v] += 1
    assert min(paid[u] for u in inner) > 0
    # Every last paid door must lead to collection along other last doors.
    leads = set()
    for u in paid:
        path = set()
        while u in links and u not in leads:
            assert paid[u] > 0 and u not in path
            path.add(u)
            u = links[u][(hand[u] + paid[u] - 1) % 3]
        leads.update(path)
    return paid


def predict(mu, inner, links, hand):
    q = reduce_profile(mu, links, inner)
    paid = route(q, links, hand, inner)
    # The actual grants are all inside. Synthetic rim grants must not be subtracted.
    exterior = {u: (paid[u], paid[u]) for u in links if u not in inner}
    print(
        "Representative grants on rim",
        sum(q.get(v, 0) for v in mu),
        "minimum issues inside",
        min(paid[u] for u in inner),
    )
    chains = []
    for _ in range(4):
        chain = []
        u = 1360
        while u in links:
            chain.append(u)
            door = (hand[u] + paid[u]) % 3
            paid[u] += 1
            u = links[u][door]
        chains.append(chain)
    return exterior, chains


def check():
    run_path(str(HERE / "acquire_prediction.py"))["forecast"]()
    R = run_path(str(HERE / "radial.py"))
    _, links, hand, _, _ = R["read"]()
    plan = run_path(str(HERE / "acquire_profiles.py"))
    _, watched, centres, _ = plan["design"](R["G"], links)
    inner = centres | {v for u in centres for v in links[u]}
    rim = {v for u in inner for v in links[u]} - inner
    assert watched.isdisjoint(inner | rim)
    M = run_path(str(HERE / "moments.py"))
    raw = decompress((HERE / "moments.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == M["DIGEST"]
    rev, survey = json.loads(raw)[0]

    def profile(key):
        _, _, w = M["read"](survey[key], rev, links, inner, rim)
        return M["sweep"](w, links, inner, rim)

    pre, original = predict(profile("north"), inner, links, hand)
    exterior, chains = predict(profile("inside"), inner, links, hand)
    assert len(exterior) == 6281 and len(original[0]) == 3124
    assert [pre[u][0] for u in (381, 2013, 1122, 1465)] == [152, 156, 185, 114]
    assert [exterior[u][0] for u in (381, 2013, 1122, 1465)] == [152, 156, 188, 114]
    assert list(map(len, chains)) == [110, 2648, 932, 1099]
    assert set(chains[0]).isdisjoint({381, 2013, 1122, 1465})
    assert [i for i, u in enumerate(chains[1]) if u == 381] == [1243, 1291, 1299]
    assert [i for i, u in enumerate(chains[3]) if u == 2013] == [755, 757, 759]

    # Consult held readings only after computing predictions.
    raw = decompress((HERE / "prediction.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    counts, held = json.loads(raw)
    assert chains == held
    for u, row in zip(links, counts, strict=True):
        if u in exterior:
            assert exterior[u] == tuple(row)
    print(
        "Exterior totals",
        len(exterior),
        "payments",
        sum(map(len, chains)),
        "changed exterior sites",
        sum(pre[u] != row for u, row in exterior.items()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
