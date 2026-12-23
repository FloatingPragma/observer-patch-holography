"""Exact sender contributions on the active parent graph. Print the receipt."""

from collections import Counter
from fractions import Fraction as F
import json
from math import comb, lcm

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime.sphere import adjacency, sphere
from . import certificate, mixtures

PARTITIONS = ((5, 8, 3), (4, 10, 3), (2, 20, 6))
HALVES = (71, 72, 75, 76, 78, 79, 82)


def window(writes, m, k):
    if writes < 1 + m * k:
        raise ValueError("missing active versions")
    return list(range(1, 2 + m * k, k))


def panel():
    # read() calls active_chain on every block up to the final active digest,
    # using one parent table throughout. LENGTH only sets a minimum for read().
    parents, records = certificate.deliveries()
    pinned = json.loads((certificate.HERE / "measured.json").read_bytes())
    del pinned["certificate"]
    if records != pinned:
        raise ValueError("changed manifest or active record")
    for law in records.values():
        for key, row in law["records"].items():
            for m, k, _ in PARTITIONS:
                window(row["writes"], m, k)
            if key == "L2-6093":
                for k in HALVES:
                    window(row["writes"], 2, k)
    return parents, records


def graph(level):
    links = adjacency(sphere(level))
    return np.column_stack((np.arange(len(links)), links))


def distances(parents):
    n = len(parents)
    if not 2 <= n <= 1280 or np.any((parents < 0) | (parents >= n)):
        raise ValueError("outside graph domain")
    edges = np.zeros((n, n), dtype=bool)
    edges[np.arange(n)[:, None], parents] = True
    if not (edges.diagonal().all() and np.array_equal(edges, edges.T)):
        raise ValueError("require reciprocal contacts and self imports")
    # Unweighted lengths are integers <= n-1, exactly representable.
    d = shortest_path(edges, unweighted=True)
    if not np.isfinite(d).all():
        raise ValueError("disconnected graph")
    return d.astype(np.int64)


def local(distance, z):
    return comb(max(0, z + 1 - 2 * max(1, distance)), 2)


def columns(d, x, centres, lengths):
    """For sender x return (events, local, front) at each requested centre."""
    if not 1 <= min(lengths) <= max(lengths) <= 164:
        raise ValueError("outside count domain")
    # Sort destinations into whole shells, dropping only the sender.
    y = d[x].argsort()[1:]
    lag = d[x, y]
    sizes = np.bincount(lag)[1:].tolist()
    starts = np.cumsum([0] + sizes[:-1])
    denominator = lcm(*sizes)
    factors = np.array([denominator // s for s in sizes], dtype=object)
    h = np.maximum(1, d[centres, x])
    cost = h[:, None] + lag + np.maximum(1, d[np.ix_(centres, y)])
    result = {}
    for z in lengths:
        slots = np.maximum(0, z + 1 - 2 * h).tolist()
        # int64 through shell sums: cost <= 3*1279, sums <= 165*1280.
        # All products and divisions after reduction use Python integers.
        sends = np.add.reduceat(np.maximum(0, z + 1 - cost), starts, axis=1)
        result[z] = [
            (n, comb(n, 2), F(a, denominator))
            for n, a in zip(slots, sends.astype(object) @ factors, strict=True)
        ]
    return result


def ceiling(m):
    return F(7, 5 * m**4)


def weighted(terms):
    short = long = F()
    for gain, a, b in terms:
        if gain < 0:
            raise ValueError("negative gain")
        short += gain * a
        long += gain * b
    if min(short, long) <= 0:
        raise ValueError("need positive readings")
    return short, long


def fits(short, long, m, scale, power=4):
    """Unit short durations, additive long duration."""
    return scale > 0 and all(
        6 * abs(v - target) <= target
        for v, target in [(short, scale)] * m + [(long, scale * m**power)]
    )


def sharp(d, m, k, radius, outside):
    scale = F(6, 5 * m**4)
    examples = []
    for i, row in enumerate(d):
        terms = []
        sources = []
        for r, mass in ((radius, 1 - outside), (k // 2, outside)):
            x = int(np.flatnonzero(row == r)[0])
            a, b = local(r, k), local(r, m * k)
            if not b or (r > radius and a):
                raise ValueError("invalid pair support")
            gain = mass / b
            terms.append((gain, a, b))
            sources.append(dict(x=x, distance=r, gain=str(gain), S=a, L=b))
        short, long = weighted(terms)
        if (short, long) != (ceiling(m), 1) or not fits(short, long, m, scale):
            raise ValueError(f"unattained share at {i}")
        examples.append(sources)
    return dict(centres=len(examples), i=0, local=examples[0], C=str(scale))


def balls(d):
    # Store only the smallest ratio and one attaining (centre, sender)
    # per channel and exact distance. Zero long columns carry no mass.
    best = {k: [[None] * 3 for _ in range(r + 1)] for _, k, r in PARTITIONS}
    for x, row in enumerate(d):
        centres = np.flatnonzero(row <= max(r for _, _, r in PARTITIONS))
        counts = columns(d, x, centres, (8, 10, 20, 40))
        for j, i in enumerate(centres.tolist()):
            r = int(row[i])
            for _, k, radius in PARTITIONS:
                if r > radius:
                    continue
                here = best[k][r]
                for c, (a, b) in enumerate(zip(counts[k][j], counts[40][j], strict=True)):
                    if b:
                        candidate = (F(a, b), i, x)
                        if here[c] is None or candidate < here[c]:
                            here[c] = candidate

    cases = []
    for m, k, radius in PARTITIONS:
        minima = {}
        tails = []
        for shell in best[k]:
            for name, value in zip(mixtures.CHANNELS, shell, strict=True):
                if value is not None:
                    minima[name] = min(value, minima.get(name, value))
            rho = min(minima.values())[0]
            tails.append(max(F(), 1 - ceiling(m) / rho) if rho else F())
        cases.append(dict(
            versions=window(41, m, k), m=m, k=k, radius=radius, ceiling=str(ceiling(m)),
            minima={name: dict(ratio=str(r), i=i, x=x) for name, (r, i, x) in minima.items()},
            outside_by_radius=list(map(str, tails)),
            equality=sharp(d, m, k, radius, tails[-1]),
        ))
    return cases


def bounds(e, diameter, k):
    q = 2 * e + diameter
    u, v = k + 1 - 2 * e, 2 * k + 1 - 2 * e
    if not 1 <= e <= diameter or k < q or u < 2:
        raise ValueError("outside diameter theorem")
    return F(u, v), F(comb(u, 2), comb(v, 2)), F(k + 1 - q, 2 * k + 1 - q)


def split(d, k, writes):
    diameter = int(d.max())
    groups = {}
    excluded = 0
    for i, row in enumerate(d):
        x = int(row.argmax())
        e = int(row[x])
        lower = min(bounds(e, diameter, k))
        a, b = local(e, k), local(e, 2 * k)
        lo = max(F(6 * a, 7), F(6 * b, 112))
        hi = min(F(6 * a, 5), F(6 * b, 80))
        fail = lower > ceiling(2)
        if lower > F(a, b) or fail == (lo <= hi):
            raise ValueError(f"unresolved diameter comparison at {i}, {k}")
        if not fail and not fits(a, b, 2, lo):
            raise ValueError("invalid calibration")
        excluded += fail
        if e not in groups:
            groups[e] = dict(
                lower=str(lower), status="excluded" if fail else "witness",
                i=i, farthest=x, S=a, L=b, C=[] if fail else [str(lo), str(hi)],
            )
    result = dict(versions=window(writes, 2, k), excluded=excluded, by_e=groups)
    floor = min(F(g["lower"]) for g in groups.values())
    if any(F(g["S"], g["L"]) == floor for g in groups.values()):
        result["minimum"] = str(floor)
        result["error_at_least"] = str((16 * floor - 1) / (16 * floor + 1))
    return result


def report():
    parents, records = panel()
    if not np.array_equal(np.sort(parents, axis=1), np.sort(graph(2), axis=1)):
        raise ValueError("different labelled graph")
    levels = {}
    for level in (1, 2, 3):
        d = distances(parents if level == 2 else graph(level))
        levels[f"L{level}"] = dict(
            scope="all deliveries" if level == 2 else "graph only",
            centres=len(d), diameter=int(d.max()),
            eccentricities=dict(Counter(d.max(axis=1).tolist())), partitions=balls(d),
        )
        if level == 2:
            writes = min(law["records"]["L2-6093"]["writes"] for law in records.values())
            long = {k: split(d, k, writes) for k in HALVES}
            a, b = [local(int(d[0, 208]), z) for z in (82, 164)]
            if not fits(a, b, 2, 780, power=3):
                raise ValueError("cubic control failed")
            cubic = dict(i=0, x=208, k=82, channel="local", S=a, L=b, C=780, power=3)
    return dict(
        base="b7e5c8b117a2d21c98536f1bf488f1b147a57f39", question=1407,
        pilot_sha256="063dd0afdd4493cc7a7b7e9757966565e60827ba30e1957e2494761ab0739920",
        receivers=[0, 319], deliveries=records, tolerance="1/6",
        gains="stationary nonnegative per centre, sender and channel",
        power=4, witness_durations="unit parts, additive whole",
        common=levels, halves=dict(
            record="L2-6093", laws=sorted(records), ceiling=str(ceiling(2)),
            cases=long, cubic_control=cubic,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, sort_keys=True))
