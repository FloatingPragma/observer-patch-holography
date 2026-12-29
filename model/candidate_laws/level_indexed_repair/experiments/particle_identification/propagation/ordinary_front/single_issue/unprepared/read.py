"""Score the shell receivers from both words of each working payment."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE / "paths.py"))
S = MODEL["SOURCE"]


def decode(tape, charts, depths, drains, radius, bit):
    u = S
    route = [u]
    seen = {}
    draws = []
    data = iter(bytes.fromhex(tape))
    for w in data:
        assert w >> 3 == bit and w & 7 < 3 and depths[u] < radius
        k = w & 7
        if u in seen:
            assert k == seen[u]
        else:
            draws.append(k)
        seen[u] = (k + 1) % 3
        v = charts[str(u)][0][k]
        route.append(v)
        if v is None:
            assert next(data, None) is None
            break
        r = next(data)
        assert r >> 3 == bit and 3 <= r & 7 < 6
        assert charts[str(v)][1][(r & 7) - 3] == u
        assert v not in drains
        u = v
    steps = len(route) - 1
    hit = route[-1] is not None and depths[route[-1]] == radius
    assert steps == radius + 4 or hit or route[-1] is None
    return route, (steps if hit else None), "".join(str(i) for i in draws)


def independent_walk(doors, depths, drains, radius, limit):
    dist = Counter({S: 1})
    hits = Counter()
    for t in range(1, limit + 1):
        after = Counter()
        for u, n in dist.items():
            for v in doors[u]:
                if v in drains:
                    continue
                if depths[v] == radius:
                    hits[t] += n
                else:
                    after[v] += n
        dist = after
    return {t: Fraction(n, 3**t) for t, n in hits.items()}


def read(level):
    data = json.loads(gzip.decompress((HERE / f"level{level}.json.gz").read_bytes()))
    for radius in (4, 12):
        row = data["radii"][str(radius)]
        ds, depths = MODEL["chart"](level, radius)
        drains = set(row["drains"])
        limit = radius + 4
        for u, peers in ds.items():
            if u not in drains:
                assert data["charts"][str(u)][0] == [
                    None if v in drains else v for v in peers
                ]

        def check(raw, bit=1):
            return decode(raw, data["charts"], depths, drains, radius, bit)

        theory, endpoints = MODEL["distribution"](
            ds, depths, drains, radius, limit, True
        )
        fresh = independent_walk(ds, depths, drains, radius, limit)
        assert fresh[radius] == theory[radius]
        assert row["blank"] == ""
        assert check(row["erased"], 0) == check(row["seeded"][0])
        sampled = Counter()
        returns = 0
        for raw in row["seeded"]:
            route, t, _ = check(raw)
            sampled[t] += 1
            if route[2] == S:
                returns += 1
                assert route[3] != route[1]
        assert len(row["seeded"]) == (2048 if level == 202 and radius == 12 else 64)
        if radius == 4:
            weights = Counter()
            for key, book in row["representatives"].items():
                _, t, initial = check(book)
                assert initial.startswith(key)
                weights[t] += Fraction(1, 3 ** len(key))
            keys = sorted(row["representatives"])
            assert all(not b.startswith(a) for a, b in zip(keys, keys[1:]))
            assert dict(weights) == theory
        elif level == 202:
            outcomes = Counter()
            for key, book in row["representatives"].items():
                route, t, initial = check(book)
                assert initial == key and t == radius and len(key) == radius
                outcomes[route[-1]] += 1
            assert {
                u: n * 3 ** (limit - radius) for u, n in outcomes.items()
            } == endpoints
            assert Counter(outcomes.values()) == {1: 6, 6: 12, 15: 12, 20: 6}
            assert [theory[t] for t in (12, 14, 16)] == [
                Fraction(14, 19683),
                Fraction(3097, 1594323),
                Fraction(44690, 14348907),
            ]
            assert [fresh[t] for t in (12, 14, 16)] == [
                Fraction(14, 19683),
                Fraction(1232, 531441),
                Fraction(21982, 4782969),
            ]
        print(
            level,
            radius,
            "shell",
            sum(t == radius and u not in drains for u, t in depths.items()),
            "rotors",
            [str(theory[t]) for t in range(radius, limit + 1, 2)],
            "seeded",
            [sampled[t] for t in range(radius, limit + 1, 2)],
            "immediate returns",
            returns,
        )
        if level == 202 and radius == 12:
            print("default distances", [depths[x] for x in check(row["seeded"][0])[0]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (4, 5, 202):
        read(level)
