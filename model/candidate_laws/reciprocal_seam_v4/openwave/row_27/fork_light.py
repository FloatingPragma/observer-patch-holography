"""The first available electric aperture outside the Level 202 B–D fork."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
OBS = Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
RUN = OBS / "20261203-electric-seams-v1/observations/level202-r3000"
FORK = (
    1549354427,
    1549354425,
    1549354378,
    1549354381,
    1549354383,
    1549354430,
    1549354373,
)
G = FORK[-1]
P = 1549354416
# Regular local cyclic order of ports, with a simultaneous reversal immaterial.
PORTS = (3, 1, 10, 0, 2, 8)
OTHER = dict(zip(PORTS, PORTS[3:] + PORTS[:3], strict=True))
TURN = dict(zip(PORTS, (1, 10, 3, 2, 8, 0), strict=True))


def mounted():
    """Read only the required rows of the existing slice via sorted native keys."""
    import numpy as np

    raw = (RUN / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == MANIFEST
    n = json.loads(raw)["owners"]

    def table(file, dtype, k=1):
        shape = (n,) if k == 1 else (n, k)
        return np.memmap(RUN / "material" / file, mode="r", dtype=dtype, shape=shape)

    names = table("keys.u64", "<u8")
    ports = table("ports.u8", "u1", 3)
    links = table("neighbors.u32", "<u4", 3)
    back = table("reverse.u8", "u1", 3)
    rows = table("rows.u8", "u1", 48)

    @cache
    def read(a):
        i = int(np.searchsorted(names, a))
        assert int(names[i]) == a and rows[i, 47] == 1
        deck = {}
        for j, b in enumerate(links[i]):
            assert b < n
            p, k = int(ports[i, j]), int(back[i, j])
            assert links[b, k] == i and back[b, k] == j and ports[b, k] == OTHER[p]
            live = (int(rows[i, 7]) >> j) & (int(rows[b, 7]) >> k) & 1
            deck[p] = int(names[b]), bool(live)
        return deck

    return read


def cells(read, seed):
    """Walk each elementary face, crossing an unserved port to merge its mate."""
    queue = [seed]
    darts = set()
    for start in queue:
        if start in darts:
            continue
        edge = start
        for _ in range(6):
            assert edge not in darts
            darts.add(edge)
            a, p = edge
            b, live = read(a)[p]
            if not live:
                queue.append((b, OTHER[p]))
            edge = (b, TURN[OTHER[p]])
        assert edge == start
    return darts


def chart(read):
    # F,H at G, X,Y complete the aperture at P.
    regions = [cells(read, seed) for seed in ((G, 3), (G, 1), (P, 8), (P, 0))]
    area = [len(w) // 6 for w in regions]
    rank = {dart: k for k, w in enumerate(regions) for dart in w}
    assert len(rank) == 6 * sum(area)
    vertices = sorted({a for a, _ in rank})
    record = {}
    for a in vertices:
        deck = read(a)
        keys = PORTS[:3] if 3 in deck else PORTS[3:]
        assert set(deck) == set(keys)
        # Each line gives port group and three neighbour names, negated if absent.
        record[str(a)] = [keys[0]] + [
            deck[p][0] * (1 if deck[p][1] else -1) for p in keys
        ]

    incidence = {}
    for (a, p), f in rank.items():
        b, live = read(a)[p]
        q = OTHER[p]
        assert read(b)[q] == (a, live)
        j = rank.get((b, q))
        if not live:
            assert j == f
            continue
        if a < b or j is None:
            incidence[a, p] = tuple(int(i == f) - int(i == j) for i in range(4))
    lap = [
        [sum(v[i] * v[j] for v in incidence.values()) for j in range(4)]
        for i in range(4)
    ]
    for a in FORK[:-1]:
        assert all(rank[a, p] == 0 for p in read(a))
    return record, area, lap, incidence


def cached(record):
    def read(a):
        head, *names = record[str(a)]
        keys = PORTS[:3] if head == 3 else PORTS[3:]
        assert keys[0] == head
        return {p: (abs(b), b > 0) for p, b in zip(keys, names, strict=True)}

    return read


def taps(area, lap, source, detector):
    """One and two unprobed steps. All terms through this order are interior."""
    u = [Q(x, a) for x, a in zip(source, area, strict=True)]
    v = [Q(x, a) for x, a in zip(detector, area, strict=True)]
    first = sum(b * x for b, x in zip(detector, u, strict=True)) / 3
    second = (
        2 * first
        - sum(v[i] * lap[i][j] * u[j] for i in range(4) for j in range(4)) / 27
    )
    return first, second


def held(fast, left, right):
    """G's first three writes for two settings. Scale and late return."""
    gap = left - right
    return 4 * fast / (9 * gap), gap**2 / (4 * fast)


def experiment(read):
    record, area, lap, _ = chart(read)
    s = (1, -1, 0, 0)
    apertures = {8: (0, 0, 1, -1), 0: (0, -1, 0, 1), 2: (0, 1, -1, 0)}
    replies = {}
    for port, r in apertures.items():
        z = taps(area, lap, s, r)
        d = next(t for t, x in enumerate(z, 1) if x)
        out = z[d - 1]
        back = taps(area, lap, r, s)[d - 1]
        replies[str(port)] = {
            "at_P": list(map(str, z)),
            "echo_at_G_write": 2 * d,
            "leading_echo": str(out * back),
        }
        if d == 1:
            self_first = taps(area, lap, r, r)[0]
            replies[str(port)]["echo_at_3"] = str(2 * out * z[1] + out**2 * self_first)
    inferred, late = held(
        Q(replies["0"]["leading_echo"]),
        Q(replies["0"]["echo_at_3"]),
        Q(replies["2"]["echo_at_3"]),
    )
    return {
        "run": "level202-r3000",
        "manifest_sha256": MANIFEST,
        "seed": 2026120202,
        "ports": record,
        "area_FHXY": area,
        "laplacian_FHXY": lap,
        "P_ports": replies,
        "inferred_F": str(inferred),
        "prediction_8_at_4": str(late),
        "G_self_first": str(taps(area, lap, s, s)[0]),
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    opt = parser.parse_args()
    reader = mounted() if opt.mounted else cached(json.loads(OUT.read_bytes())["ports"])
    print(json.dumps(experiment(reader), indent=2))
