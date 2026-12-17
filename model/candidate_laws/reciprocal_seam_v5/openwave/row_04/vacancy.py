"""One terminal vacancy question on a whole three-home v5 release component."""

import json
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

from ... import dynamics
from ..world import lens_archive
from . import panel, selector

DATA = Path(__file__).with_suffix(".json")
L, C, R = LINE = (1561781143, 1561781142, 1561781225)
WALLS = (1561781148, 1561781227)
EDGES = ((C, L), (C, R))


def extract(folder=panel.stream.DEFAULT.parent):
    """Optional mounted check. Index only the five owners and their causal inputs."""
    assert (
        sha256((folder / "manifest.json").read_bytes()).hexdigest() == panel.stream.PIN
    )

    def table(name, dtype, width):
        return np.memmap(folder / "material" / name, dtype, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    adj = table("neighbors.u32", "<u4", 3)
    rows = table("rows.u8", "u1", 48)
    visits = table("visits.u8", "u1", 12)
    fields = table("electric.i8", "i1", 8)
    joined = np.memmap(
        folder.parents[1] / "receiver-analysis/v5-matched.bin", panel.stream.ROW, "r"
    )
    saved = {}

    class Orders(dict):
        def __missing__(self, k):
            i, j = bisect_left(keys, k), bisect_left(joined["k"], k)
            assert keys[i] == joined[j]["k"] == k
            saved[k] = [
                k,
                i,
                list(map(int, keys[adj[i]])),
                rows[i, :24].tobytes().hex(),
                visits[i].tobytes().hex(),
                fields[i].tobytes().hex(),
                j,
                joined[j].tobytes().hex(),
            ]
            self[k] = order(saved[k])
            return self[k]

    selector.predecessors(Orders(), LINE + WALLS)
    return {
        "manifest": panel.stream.PIN,
        "join": panel.assess.HASH,
        "columns": [
            "home",
            "index",
            "peers",
            "row24",
            "visits",
            "electric",
            "join_index",
            "joined",
        ],
        "rows": sorted(saved.values()),
    }


def order(record):
    peers, row = record[2:4]
    return sorted(
        (d, h) for d, h in zip(panel.ranks(bytes.fromhex(row)), peers, strict=True) if d
    )


def read():
    data = json.loads(DATA.read_bytes())
    assert data["manifest"] == panel.stream.PIN and data["join"] == panel.assess.HASH
    assert (
        sha256((panel.ROOT / "manifest.json").read_bytes()).hexdigest()
        == data["manifest"]
    )
    homes = {row[0]: row for row in data["rows"]}
    # The World reader accepts short keys and reads row bytes and joined reports.
    view = lens_archive.ldc({k - lens_archive.BASE: v for k, v in homes.items()})
    assert len(view["views"]) == 28
    orders = {k: order(v) for k, v in homes.items()}
    assert [tuple(h for _, h in orders[k]) for k in LINE] == [
        (C,),
        (L, WALLS[0], R),
        (WALLS[1], C),
    ]
    edges = selector.predecessors(orders, LINE + WALLS)
    assert set(homes) == {k for _, i, j in edges for k in (i, j)}
    ballots = {k: bytes.fromhex(v[3])[14:22][::-1] for k, v in homes.items()}
    for k in homes:
        pairs = [
            sorted((ballots[i], ballots[j]), reverse=True)
            for _, i, j in edges
            if k in (i, j)
        ]
        assert pairs == sorted(pairs, reverse=True)
    return homes, edges


def launches(leaf=4, centre=4):
    """Native primary, all fresh placements. Keep the two exterior load reports."""
    homes, edges = read()
    ids = sorted(homes)
    labels = {k: bytes.fromhex(row[4])[0] for k, row in homes.items()}
    labels[L], labels[C] = leaf, centre
    offers = [(ids.index(i), ids.index(j)) for _, i, j in edges]
    internal = [next(k for k, e in enumerate(edges) if e[1:] == link) for link in EDGES]
    mass = Counter()
    for (word, fields, tape), z in dynamics.primary(
        [labels[k] for k in ids], offers, [0] * len(offers)
    ).items():
        prob = Fraction(1, 2 ** sum(abs(x - y) for _, _, x, y, _ in tape))
        assert abs(float(prob) - abs(z) ** 2) < 1e-14
        wall = tuple(word[ids.index(i)] for i in WALLS)
        order = tuple(word[ids.index(i)] for i in LINE)
        mass[wall, order, tuple(fields[k] for k in internal)] += prob
    assert sum(mass.values()) == 1
    return mass


def sector(word, flux):
    return dynamics.Sector(EDGES, dict(zip(LINE, word, strict=True)), flux)


def vacancy(n):
    """Exact prediction at L after n periods. cos(theta) = sqrt(7)/4."""
    # T_n(cos(theta)), divided by sqrt(7) for odd n.
    last, curr = Fraction(1), Fraction(1, 4)
    for j in range(n):
        last, curr = curr, (7 if j % 2 == 0 else 1) * curr / 2 - last
    if n % 2:
        return Fraction(23, 108) + 4 * (last - Fraction(1, 12)) ** 2 / 3
    return (26 - 14 * last - 12 * last**2) / 63


if __name__ == "__main__":
    print({k: p for k, p in launches().items() if k[0] == (6, 6)})
    print([str(vacancy(n)) for n in range(9)])
