"""Bounded Level 202 registration of three live priorities and seven local rings."""

import json

import numpy as np

from .registration import HERE, digest
from .wave_source import fork

HUB = 1549354128
RINGS = 7
EARLIER = HERE / "outer_chart.json"


def support(read):
    # Trace both sides of every enrolled dart and cover the backwards cones.
    start = [(HUB, p) for p in sorted(read(HUB))]

    def opposite(x):
        a, p = x
        b, live = read(a)[p]
        q = fork.OTHER[p]
        assert read(b)[q] == (a, live)
        return b, q

    front = start + list(map(opposite, start))
    areas = []
    rank = {}
    bounds = []
    for _ in range(RINGS):
        after = set()
        for dart in front:
            if dart in rank:
                continue
            region = fork.cells(read, dart)
            assert not rank.keys() & region and len(region) % 6 == 0
            rank.update(dict.fromkeys(region, len(areas)))
            areas.append(len(region) // 6)
            after.update(map(opposite, region))
        front = sorted(after - rank.keys())
        bounds.append(len(areas))
    links = []
    for a, i in sorted(rank.items()):
        b = opposite(a)
        j = rank.get(b, -1)
        if not read(a[0])[a[1]][1]:
            assert i == j
        elif i != j and (j < 0 or a < b):
            links.append([*a, *b, i, j])
    return {"areas": areas, "upto": bounds, "field": links}


def collect():
    import functools

    run = fork.RUN
    manifest = run / "manifest.json"
    assert digest(manifest) == fork.MANIFEST
    src = json.loads(manifest.read_bytes())
    n = src["owners"]
    seen = {}
    raw = fork.mounted()

    @functools.cache
    def read(a):
        deck = raw(a)
        keys = fork.PORTS[:3] if 3 in deck else fork.PORTS[3:]
        seen[str(a)] = [keys[0]] + [
            deck[k][0] * (1 if deck[k][1] else -1) for k in keys
        ]
        return deck

    original = json.loads(EARLIER.read_bytes())
    assert original["manifest_sha256"] == fork.MANIFEST
    details = support(read)
    for key in seen.keys() & original["ports"].keys():
        assert seen[key] == original["ports"][key]
    assert support(fork.cached(seen)) == details

    def table(file, dtype, width=1):
        return np.memmap(
            run / "material" / file,
            mode="r",
            dtype=dtype,
            shape=(n, width) if width > 1 else (n,),
        )

    names = table("keys.u64", "<u8")
    ports = table("ports.u8", "u1", 3)
    rows = table("rows.u8", "u1", 48)

    def priority(a, b):
        i = int(np.searchsorted(names, a))
        assert names[i] == a
        (j,) = [k for k, p in enumerate(ports[i]) if read(a)[int(p)] == (b, True)]
        return int.from_bytes(rows[i, 8 + 2 * j : 10 + 2 * j].tobytes(), "little")

    pairs = []
    for p, (b, live) in read(HUB).items():
        assert live
        f, r = priority(HUB, b), priority(b, HUB)
        assert f == r and f > 0
        pairs.append([b, p, f, r])
    assert len({x[2] for x in pairs}) == 3
    return {
        "release": src["release"],
        "run": src["run"],
        "manifest_sha256": fork.MANIFEST,
        "registration_sha256": digest(EARLIER),
        "hub": HUB,
        "visits": sorted(pairs, key=lambda x: x[2]),
        "ports": dict(sorted(seen.items())),
        "support": details,
    }


if __name__ == "__main__":
    print(json.dumps(collect(), separators=(",", ":")))
