"""Independent source-conditioned receiver records and an entangled three-site challenge."""

import argparse
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LOG = math.log(2 * 2**19 / 0.01)
IDS = list(itertools.product(range(3), repeat=3))
INDEX = {v: i for i, v in enumerate(IDS)}


def margin(n):
    return math.sqrt(LOG / (2 * n))


def source_counts(folder):
    raw = (folder / "row_05/charged_receiver/counts.json.gz").read_bytes()
    assert (
        hashlib.sha256(raw).hexdigest()
        == "2fcb1080e0380bc60340e063780671f03c5e76d2012858fdd5ec8e2ca9f14177"
    )
    d = json.loads(gzip.decompress(raw))
    trials = cases = 0
    worst = 0.0
    ranges = {k: [] for k in ("native_clear", "native_at_neighbor", "planted_clear")}
    for banks in d["sources"].values():
        for lab in range(2):
            for name, read in banks.items():
                arm, prepared, axis = name.split("/")
                h = read[lab]
                assert len(h) == 4 * 2 * 4 * 9 and sum(h) == d["starts"]
                trials += sum(h)
                denom = s_clear = s_geographic = 0
                for sign in range(2):
                    for address in (1, 2):
                        dist = []
                        for hand in (0, 2):
                            off = ((hand * 2 + sign) * 4 + address) * 9
                            by_clear = [0] * 3
                            for a, b in itertools.product(range(3), repeat=2):
                                k = h[off + a * 3 + b]
                                out = a if address == 1 else b
                                by_clear[out] += k
                                denom += k
                                s_clear += (hand - 1) * (out - 1) * k
                                s_geographic += (hand - 1) * (b - 1) * k
                            dist.append(by_clear)
                        if arm == "native" and prepared == "1":
                            cases += 1
                            left, right = dist
                            n, m = sum(left), sum(right)
                            for x, y in zip(left, right):
                                err = abs(x / n - y / m)
                                assert err <= margin(n) + margin(m)
                                worst = max(worst, err)
                if prepared == "1" and axis == "0":
                    if arm == "native":
                        ranges["native_clear"].append(s_clear / denom)
                        ranges["native_at_neighbor"].append(s_geographic / denom)
                    if arm == "orbital_transfer":
                        ranges["planted_clear"].append(s_clear / denom)
    print(
        "original starts",
        trials,
        "clear full-distribution sign/address strata",
        cases,
        "largest absolute hand-dependent category difference",
        worst,
    )
    print(
        "pooled source-station ranges", {k: (min(v), max(v)) for k, v in ranges.items()}
    )


def nz(v):
    return sum(abs(x) ** 2 for x in v)


def swapped(v, a, b):
    out = []
    for ix in IDS:
        w = list(ix)
        w[a], w[b] = w[b], w[a]
        out.append(v[INDEX[tuple(w)]])
    return out


def rotation(labels, s, active):
    if not active:
        return [[float(i == j) for j in range(3)] for i in range(3)]
    g = (1 + (1 if s == 0 else -1) * math.sqrt(5)) / 2
    axes = {0: (0, 1, g), 1: (1, g, 0), 5: (g, 0, 1)}
    a, b = (axes[i] for i in sorted(labels))
    cross = (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )
    v = [
        -math.pi / 5 * (math.sqrt(2) * (x + y) / 4 + z / 4)
        for x, y, z in zip(a, b, cross)
    ]
    ang = math.sqrt(nz(v))
    u = [x / ang for x in v]
    hat = ((0, -u[2], u[1]), (u[2], 0, -u[0]), (-u[1], u[0], 0))
    return [
        [
            math.cos(ang) * int(i == j)
            + (1 - math.cos(ang)) * u[i] * u[j]
            + math.sin(ang) * hat[i][j]
            for j in range(3)
        ]
        for i in range(3)
    ]


def local(v, a, k):
    out = []
    for ix in IDS:
        w = list(ix)
        x = 0j
        for j in range(3):
            w[a] = j
            x += k[ix[a]][j] * v[INDEX[tuple(w)]]
        out.append(x)
    return out


def density(v, sites):
    other = [i for i in range(3) if i not in sites]
    result = {}
    for who in itertools.product(range(3), repeat=len(other)):
        indexed = []
        for rest in itertools.product(range(3), repeat=len(sites)):
            x = [0, 0, 0]
            for i, j in zip(other, who):
                x[i] = j
            for i, j in zip(sites, rest):
                x[i] = j
            indexed.append(v[INDEX[tuple(x)]])
        for i, a in enumerate(indexed):
            for j, b in enumerate(indexed):
                result[i, j] = result.get((i, j), 0j) + a * b.conjugate()
    return result


def branch(v, mark, edge, change):
    mass = nz(v)
    i, j = edge
    flags = []
    for at in edge:
        rho = density(v, [at])
        purity = sum(abs(t) ** 2 for t in rho.values()) / mass**2
        flags.append(max(0.0, (1 - purity) / 2))
    flip = swapped(v, i, j)
    out = {}
    for sgn in (1, -1):
        if mark in (i, j):
            w = j if mark == i else i
            paths = {mark: [x / 2 for x in v], w: [sgn * x / 2 for x in flip]}
        else:
            paths = {mark: [(a + sgn * b) / 2 for a, b in zip(v, flip)]}
        idle = flags[0] * flags[1] if sgn == -1 else 1.0
        for active, p in ((0, idle), (1, 1 - idle)):
            for pos, part in paths.items():
                if p * nz(part) < 1e-16:
                    continue
                labels = ([0, 1, 5][i], [0, 1, 5][j])
                after = local(
                    local(part, i, rotation(labels, int(pos == i), active)),
                    j,
                    rotation(labels, int(pos == j), active),
                )
                if change:
                    after = swapped(after, i, j)
                out[sgn, active, pos] = [math.sqrt(p) * x for x in after]
    assert abs(sum(nz(x) for x in out.values()) - mass) < 2e-13
    return out


def trajectories(hand, change):
    v = [
        (
            (1 if a == 0 else 1j * hand if a == 1 else 0)
            * ((1, 1j, 1)[b] if b == c else 0)
        )
        / math.sqrt(6)
        for a, b, c in IDS
    ]
    assert abs(nz(v) - 1) < 1e-14
    # The two clear stocks start in a pure Bell state with maximally mixed
    # marginals and retain all their correlations in the comparison below.
    assert abs(sum(abs(x) ** 2 for x in density(v, [1]).values()) - 1 / 3) < 1e-14
    assert abs(sum(abs(x) ** 2 for x in density(v, [1, 2]).values()) - 1) < 1e-14
    levels = []
    paths = {(0,): v}
    for step, edges in enumerate(((0, 1), (1, 2), (2, 0))):
        updated = {}
        for old, psi in paths.items():
            for record, phi in branch(
                psi, old[-1], edges, change and step == 0
            ).items():
                updated[(*old, *record)] = phi
        assert abs(sum(nz(x) for x in updated.values()) - 1) < 3e-13
        levels.append(updated)
        paths = updated
    return levels


def spectator():
    for changed in (False, True):
        plus, minus = trajectories(1, changed), trajectories(-1, changed)
        for t, (pos, neg) in enumerate(zip(plus, minus)):
            assert pos.keys() == neg.keys()
            weighted = massdiff = maxconditional = 0.0
            for history in pos:
                p, q = pos[history], neg[history]
                a, b = nz(p), nz(q)
                clear = [s for s in range(3) if s != history[-1]]
                x, y = density(p, clear), density(q, clear)
                delta = math.sqrt(sum(abs(x[k] - y[k]) ** 2 for k in x))
                weighted += delta
                massdiff += abs(a - b)
                if min(a, b) > 1e-10:
                    maxconditional = max(
                        maxconditional,
                        math.sqrt(sum(abs(x[k] / a - y[k] / b) ** 2 for k in x)),
                    )
            if not changed:
                assert weighted < 2e-12 and massdiff < 2e-12 and maxconditional < 1e-10
            elif t == 0:
                assert weighted > 0.5
            print(
                "changed",
                changed,
                "depth",
                t + 1,
                "public histories",
                len(pos),
                "sum record-weighted clear density differences",
                weighted,
                "max normalized difference",
                maxconditional,
            )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("openwave", nargs="?", type=Path, default=ROOT)
    source_counts(ap.parse_args().openwave)
    spectator()
