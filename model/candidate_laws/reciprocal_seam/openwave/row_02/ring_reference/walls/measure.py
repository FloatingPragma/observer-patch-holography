"""Find charge boundaries without choosing an origin, then weigh all sixteen words."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sympy as sp

from .....electric import CHARGE_THIRDS, ElectricField, repair_terms
from ...catalogue_balance import listeners as l

OUT = Path(__file__).with_name("readings.json")
BASE = 1553752000
RIM = [
    664,
    688,
    644,
    968,
    971,
    970,
    973,
    965,
    1010,
    1011,
    1009,
    1020,
    1014,
    1015,
    1013,
    1021,
    1018,
    997,
    999,
    996,
]
BYPASS = [[970, 1017, 1019, 1018], [997, 1005, 1002, 1013]]
OWNERS = RIM + [x for route in BYPASS for x in route[1:-1]]
EDGES = [(a, b) for p in [RIM + [RIM[0]], *BYPASS] for a, b in zip(p, p[1:])]
OPEN = EDGES[:20:5]
STOCK = dict(zip(OWNERS, [6, 0, 1, 2, 3] * 4 + [4] * 4, strict=True))


def authenticate(collider):
    get = l.native(l.ARCHIVE, collider.resolve() / "docs/LSS")
    l.geometry(get)
    idx = {x: l.A + x - RIM[0] for x in OWNERS}
    actual = set()
    witness = []
    for x, i in idx.items():
        key, peers, ports, back, row, e = get(i)
        assert key == BASE + x
        for y, j in idx.items():
            if j not in peers:
                continue
            s = peers.index(j)
            t = back[s]
            _, others, otherports, rev, r, f = get(j)
            assert (others[t], rev[t]) == (i, s)
            if row[7] >> s & r[7] >> t & 1:
                assert row[4 + s] >> 4 == r[4 + t] >> 4 in (0, 1) and f[t] == -e[s]
                actual.add((x, y))
                if (x, y) in OPEN:
                    witness.append(
                        dict(
                            contact=[x, y],
                            ports=[ports[s], otherports[t]],
                            initial=[row[0], r[0]],
                            guard=row[s + 4] >> 4,
                        )
                    )
    assert actual == set(EDGES) | {(b, a) for a, b in EDGES}
    return witness


def experiment():
    def active(word):
        return [(x, y) for x, y in EDGES if len(repair_terms(word[x], word[y])) > 1]

    assert active(STOCK) == OPEN
    terms = repair_terms(6, 0)
    counts = Counter()
    for branch in product(terms, repeat=4):
        for t in branch:
            assert (t.left, t.right, t.flux, 2 * t.amplitude) in (
                (5, 4, 0, -1),
                (4, 5, 3, 1),
            )
        counts[tuple(int(t.flux) // 3 for t in branch)] += 1
    assert len(counts) == 16 and set(counts.values()) == {16}
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in EDGES] for i in OWNERS])
    lift = d.T * (d * d.T + sp.ones(len(OWNERS))).inv()

    def q(word):
        return sp.Matrix([CHARGE_THIRDS[word[i]] for i in OWNERS])

    start = lift * q(STOCK)
    trials = {}
    for bits in sorted(counts):
        labels = STOCK.copy()
        raw = start.copy()
        for j, ((x, y), bit) in enumerate(zip(OPEN, bits, strict=True)):
            labels[x], labels[y] = (4, 5) if bit else (5, 4)
            raw[5 * j] += 3 * bit
        assert not active(labels)
        assert d * raw == q(labels)
        field = ElectricField(EDGES, dict(zip(EDGES, map(F, raw), strict=True)))
        windows = [int(field.enclosed((RIM + RIM)[i : i + 5])) for i in range(20)]
        assert all(x == 0 for i, x in enumerate(windows) if i % 5 != 1)
        assert windows[1::5] == [3 * (bits[(j + 1) % 4] - bits[j]) for j in range(4)]
        e = lift * q(labels)
        # Midpoint work uses the contact means only. Compare all 26 links separately.
        cost = sum((start[5 * i] + e[5 * i]) * b / 12 for i, b in enumerate(bits))
        assert cost == (e.dot(e) - start.dot(start)) / 36
        trials["".join(map(str, bits))] = dict(
            hits={str(RIM[i]): x for i, x in enumerate(windows) if x},
            stationary_contacts=list(map(str, e[0:20:5, 0])),
            excess=str(cost),
        )
    return dict(
        release=l.RELEASE,
        run=l.RUN,
        manifest_sha256=l.MANIFEST,
        block=l.BLOCK,
        index_sha256=l.INDEX,
        scope="Commissioned stocks on enrolled contacts. Zero-circulation field work only.",
        base=BASE,
        rim=RIM,
        bypass=BYPASS,
        probability="1/16",
        reference=str(start.dot(start) / 36),
        trials=trials,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = (
        json.dumps(dict(archive=authenticate(args.collider), **experiment()), indent=2)
        + "\n"
    )
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
